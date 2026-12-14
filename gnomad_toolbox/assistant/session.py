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
from hail.utils.java import Env
from pyspark import SparkContext

from gnomad_toolbox.assistant.environment import check_runtime
from gnomad_toolbox.load_data import cache_dir

_INITIALIZED = False
# The session is local, so nothing needs to reach Spark from the network: no Spark
# web UI (it listens on every interface, with no login and job kill enabled), and
# the driver listens on loopback only.
LOCAL_SPARK_CONF = {
    "spark.ui.enabled": "false",
    "spark.driver.bindAddress": "127.0.0.1",
    "spark.driver.host": "127.0.0.1",
}
# Hail's temporary directory and log, under the cache directory.
HAIL_TMP = "hail-tmp"
HAIL_LOG = "hail.log"


def driver_memory(environ: Optional[Mapping[str, str]] = None) -> str:
    """
    Choose the Java heap of the local session.

    Spark's default heap (1 GB) makes collecting a gene's full rows about 3 times
    slower than 4 GB. The heap is only taken as it is used, but a container's
    machine may have little memory (Podman's has 2 GB by default), so the default is
    half the memory, between 1 and 4 GB.

    :param environ: Environment to read (default ``os.environ``).
    :return: ``$GNOMAD_TOOLBOX_DRIVER_MEMORY`` (e.g. "8g"), else the default, e.g. "4g".
    """
    environ = os.environ if environ is None else environ
    if environ.get("GNOMAD_TOOLBOX_DRIVER_MEMORY"):
        return environ["GNOMAD_TOOLBOX_DRIVER_MEMORY"]
    try:
        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (AttributeError, OSError, ValueError):
        return "4g"
    return f"{max(1, min(4, total // 2**31))}g"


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
    If the session's Java process has stopped since it started (it can, after the
    computer sleeps for hours), a new session is started.

    :param master: Spark master. Default uses all local cores.
    :return: None.
    :raises SetupError: If Java or the GCS connector is missing or mismatched.
    """
    global _INITIALIZED
    if _INITIALIZED:
        if session_alive():
            return
        _forget_session()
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
        spark_conf={
            **gcs_spark_conf(),
            **LOCAL_SPARK_CONF,
            "spark.driver.memory": driver_memory(),
        },
        tmp_dir=os.path.join(root, HAIL_TMP),
        local_tmpdir=os.path.join(root, HAIL_TMP),
        log=os.path.join(root, HAIL_LOG),
        idempotent=True,
    )
    _INITIALIZED = True


def session_alive() -> bool:
    """
    Check that the session has started and its Java process still answers.

    :return: True if Hail is started and its JVM answered a call.
    """
    if not _INITIALIZED:
        return False
    try:
        hl.current_backend().sc._jvm.java.lang.System.currentTimeMillis()
    except Exception:  # A stopped JVM refuses the gateway's connection.
        return False
    return True


def _forget_session() -> None:
    """
    Drop a session whose Java process has stopped, so the next start makes a new one.

    Hail and pyspark keep the session and its Java gateway in class attributes, and
    ``hl.stop()`` cannot finish without the JVM, so they are cleared here.

    :return: None.
    """
    global _INITIALIZED
    gateway = SparkContext._gateway
    try:
        hl.stop()
    except Exception:  # Stopping calls the JVM that has stopped.
        pass
    try:
        if gateway is not None:
            gateway.close()
    except Exception:  # Only the Python side of the gateway is left to close.
        pass
    Env._hc = None
    Env._dummy_table = None
    Env._seed_generator = None
    SparkContext._active_spark_context = None
    SparkContext._gateway = None
    SparkContext._jvm = None
    _INITIALIZED = False


def spark_context() -> Optional[Any]:
    """
    Return the Spark context of the session, for job progress and cancelling jobs.

    :return: pyspark SparkContext, or None before init_hail has started the session.
    """
    return hl.current_backend().sc if _INITIALIZED else None
