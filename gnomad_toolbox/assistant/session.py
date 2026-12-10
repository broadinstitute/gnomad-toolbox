"""
One local Hail session that reads the public gnomAD bucket without credentials.

The release Hail Tables are read in place from ``gs://gcp-public-data--gnomad`` with
the Google Cloud Storage connector (``fs.gs.auth.type=UNAUTHENTICATED``), so no
Google account, project, or billing is involved and only the partitions a query
needs are downloaded.
"""

import os
from typing import Any, Dict, Mapping, Optional
from urllib.parse import unquote, urlparse

import hail as hl

from gnomad_toolbox.assistant.environment import check_runtime

_INITIALIZED = False
# The session is local, so nothing needs to reach Spark from the network: no Spark
# web UI (it listens on every interface, with no login and job kill enabled), and
# the driver listens on loopback only.
LOCAL_SPARK_CONF = {
    "spark.ui.enabled": "false",
    "spark.driver.bindAddress": "127.0.0.1",
    "spark.driver.host": "127.0.0.1",
}


def cache_dir() -> str:
    """
    Return the directory for Hail's temporary files, its log, and cached tool outputs.

    :return: ``$GNOMAD_TOOLBOX_CACHE_DIR``, or ``~/.cache/gnomad-toolbox``.
    """
    path = os.environ.get("GNOMAD_TOOLBOX_CACHE_DIR") or os.path.join(
        os.path.expanduser("~"), ".cache", "gnomad-toolbox"
    )
    os.makedirs(path, exist_ok=True)
    return path


def gcs_spark_conf(environ: Optional[Mapping[str, str]] = None) -> Dict[str, str]:
    """
    Build the Spark settings that let the GCS connector read the public bucket.

    Reads are unauthenticated. If ``HTTPS_PROXY`` is set, the connector is pointed at
    the proxy, since the JVM does not read proxy environment variables itself.

    :param environ: Environment to read (default ``os.environ``).
    :return: Spark configuration for ``hl.init(spark_conf=...)``.
    """
    environ = os.environ if environ is None else environ
    conf = {"spark.hadoop.fs.gs.auth.type": "UNAUTHENTICATED"}
    proxy = environ.get("HTTPS_PROXY") or environ.get("https_proxy")
    if proxy:
        url = urlparse(proxy)
        conf["spark.hadoop.fs.gs.proxy.address"] = f"{url.hostname}:{url.port}"
        if url.username:
            conf["spark.hadoop.fs.gs.proxy.username"] = unquote(url.username)
            conf["spark.hadoop.fs.gs.proxy.password"] = unquote(url.password or "")
    return conf


def init_hail(master: str = "local[*]") -> None:
    """
    Start the local Hail session once per process.

    Java and the GCS connector are checked first, so a missing or mismatched one
    fails with its fix instead of a JVM error. The JVM's temporary directory follows
    ``$TMPDIR`` when it is set, so Spark writes where the Python process may write.

    :param master: Spark master. Default uses all local cores.
    :return: None.
    :raises SetupError: If Java or the GCS connector is missing or mismatched.
    """
    global _INITIALIZED
    if _INITIALIZED:
        return
    check_runtime()
    tmp = os.environ.get("TMPDIR")
    options = os.environ.get("JAVA_TOOL_OPTIONS", "")
    if tmp and "java.io.tmpdir" not in options:
        os.environ["JAVA_TOOL_OPTIONS"] = f"{options} -Djava.io.tmpdir={tmp}".strip()
    root = cache_dir()
    hl.init(
        backend="spark",
        master=master,
        quiet=True,
        spark_conf={**gcs_spark_conf(), **LOCAL_SPARK_CONF},
        tmp_dir=os.path.join(root, "hail-tmp"),
        local_tmpdir=os.path.join(root, "hail-tmp"),
        log=os.path.join(root, "hail.log"),
        idempotent=True,
    )
    _INITIALIZED = True


def spark_context() -> Optional[Any]:
    """
    Return the Spark context of the session, for job progress and cancelling jobs.

    :return: pyspark SparkContext, or None before init_hail has started the session.
    """
    return hl.current_backend().sc if _INITIALIZED else None
