"""
``gnomad-toolbox doctor``: check that this machine can run the toolbox's Hail session.

Each check says what it found and, when something is wrong, the exact fix.
"""

import os
import sys
import tempfile
import urllib.request
from importlib import metadata
from typing import List

from gnomad_toolbox.assistant.environment import (
    FAIL,
    OK,
    SKIP,
    WARN,
    Check,
    hail_native_check,
    runtime_checks,
    spark_defaults,
    spark_home,
)
from gnomad_toolbox.assistant.runner import run_code
from gnomad_toolbox.assistant.session import HAIL_LOG
from gnomad_toolbox.load_data import cache_dir

# A small file of the exomes release table, read over HTTPS like the connector does.
BUCKET_PROBE = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/ht/exomes/"
    "gnomad.exomes.v4.1.1.sites.ht/metadata.json.gz"
)

LIVE_CODE = """from gnomad_toolbox.load_data import get_gnomad_release

ht = get_gnomad_release(dataset="variant", data_type="exomes")
result = ht.globals.version
"""


def _version(package: str) -> str:
    """
    Return an installed package's version.

    :param package: Distribution name.
    :return: Version, or "not installed".
    """
    try:
        return metadata.version(package)
    except metadata.PackageNotFoundError:
        return "not installed"


def python_check() -> Check:
    """
    Report the Python version and the main packages.

    :return: Check.
    """
    packages = ", ".join(f"{p} {_version(p)}" for p in ("hail", "gnomad", "pyspark"))
    return Check(
        "Python", OK, f"{sys.version.split()[0]} ({sys.executable}); {packages}"
    )


def mcp_check() -> Check:
    """
    Check that the MCP server's dependency is installed.

    :return: Check.
    """
    version = _version("mcp")
    if version == "not installed":
        return Check(
            "MCP server",
            WARN,
            "the mcp package is not installed, so gnomad-toolbox-mcp cannot run (the "
            "CLI can)",
            f"{sys.executable} -m pip install 'mcp>=2.3,<3'",
        )
    return Check("MCP server", OK, f"mcp {version}")


def defaults_check() -> Check:
    """
    Check that Hail sessions started outside the toolbox also read without credentials.

    The toolbox's own session always sets ``fs.gs.auth.type=UNAUTHENTICATED``; this
    is about ``hl.init()`` in your own code, such as the example notebooks.

    :return: Check.
    """
    path = os.path.join(spark_home(), "conf", "spark-defaults.conf")
    auth = spark_defaults().get("spark.hadoop.fs.gs.auth.type")
    if auth == "UNAUTHENTICATED":
        return Check("Spark defaults", OK, "fs.gs.auth.type is UNAUTHENTICATED")
    found = f"is {auth}" if auth else "is not set"
    return Check(
        "Spark defaults",
        WARN,
        f"fs.gs.auth.type {found}: the toolbox sets UNAUTHENTICATED itself, but your "
        "own hl.init() (e.g. in the notebooks) will not read the bucket anonymously",
        f"add the line `spark.hadoop.fs.gs.auth.type UNAUTHENTICATED` to {path}",
    )


def cache_check() -> Check:
    """
    Check that the cache directory (Hail's temporary files, log, cached outputs) is writable.

    :return: Check.
    """
    try:
        path = cache_dir()
        with tempfile.NamedTemporaryFile(dir=path):
            pass
    except OSError as e:
        return Check(
            "Cache",
            FAIL,
            f"cannot write the cache directory: {e}",
            "set GNOMAD_TOOLBOX_CACHE_DIR to a writable directory",
        )
    return Check("Cache", OK, path)


def bucket_check() -> Check:
    """
    Check that the public bucket is reachable over HTTPS without credentials.

    :return: Check.
    """
    request = urllib.request.Request(BUCKET_PROBE, method="HEAD")
    try:
        with urllib.request.urlopen(request, timeout=20):
            pass
    except (OSError, ValueError) as e:
        return Check(
            "Public bucket",
            FAIL,
            f"cannot read {BUCKET_PROBE}: {e}",
            "check the network; behind a proxy, set HTTPS_PROXY (the toolbox passes "
            "it to the connector)",
        )
    return Check(
        "Public bucket",
        OK,
        "gs://gcp-public-data--gnomad is reachable without credentials",
    )


def live_check() -> Check:
    """
    Start Hail and read the exomes release table's globals from the bucket.

    :return: Check.
    """
    out = run_code(LIVE_CODE, use_cache=False)
    if not out["ok"]:
        return Check(
            "Live read",
            FAIL,
            out["error"],
            f"see the Hail log, {os.path.join(cache_dir(), HAIL_LOG)}",
        )
    return Check(
        "Live read",
        OK,
        f"read gnomAD v{out['result']} exomes globals from the bucket in "
        f"{out['runtime_s']} s",
    )


def run_checks(offline: bool = False, live: bool = False) -> List[Check]:
    """
    Run every check.

    :param offline: Skip the network check.
    :param live: Also start Hail and read a release table (about a minute).
    :return: Checks, in order.
    """
    checks = [python_check(), *runtime_checks(), hail_native_check()]
    checks += [defaults_check(), mcp_check()]
    checks.append(cache_check())
    if offline:
        checks.append(Check("Public bucket", SKIP, "--offline"))
    else:
        checks.append(bucket_check())
    if not live:
        checks.append(
            Check(
                "Live read", SKIP, "add --live to start Hail and read a release table"
            )
        )
    elif any(c.status == FAIL for c in checks):
        checks.append(Check("Live read", SKIP, "fix the failures above first"))
    else:
        checks.append(live_check())
    return checks


def format_checks(checks: List[Check]) -> str:
    """
    Format checks as text, with the fix under each failure and warning.

    :param checks: Output of :func:`run_checks`.
    :return: Text.
    """
    lines = []
    for c in checks:
        label = c.status.upper() if c.status == FAIL else c.status
        lines.append(f"{label:<5} {c.name}: {c.detail}")
        if c.fix and c.status in (FAIL, WARN):
            lines.append(f"      fix: {c.fix}")
    failed = sum(c.status == FAIL for c in checks)
    if failed:
        lines += [
            "",
            f"{failed} problem{'s' if failed > 1 else ''} found. Fix and rerun "
            "`gnomad-toolbox doctor`, or use the container image, which has Java and "
            "the connector set up (README, 'Getting started').",
        ]
    else:
        lines += ["", "No problems found."]
    return "\n".join(lines) + "\n"
