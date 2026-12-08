"""
Checks of what the local Hail session needs to start: Java and the GCS connector.

:func:`gnomad_toolbox.assistant.session.init_hail` runs :func:`check_runtime` before
starting Hail, so a missing or mismatched Java fails with its fix instead of a JVM
error, and ``gnomad-toolbox doctor`` reports the same checks with a few more.
"""

import glob
import os
import platform
import re
import shutil
import struct
import subprocess
import sys
import zipfile
from dataclasses import dataclass
from typing import Dict, List, Mapping, Optional

import hail as hl
import pyspark

OK, WARN, FAIL, SKIP = "ok", "warn", "fail", "skip"

# gcs-connector 3.1.x is the newest line built for Java 11 (4.x needs Java 17). The
# Dockerfile installs the same jar; tests check that the two agree.
CONNECTOR_VERSION = "3.1.24"
CONNECTOR_URL = (
    "https://repo1.maven.org/maven2/com/google/cloud/bigdataoss/gcs-connector/"
    f"{CONNECTOR_VERSION}/gcs-connector-{CONNECTOR_VERSION}-shaded.jar"
)
CONNECTOR_SHA256 = "5620c3792efe43f43590c8da4dff8b892e91eaab69dee0a06c6ebcfdf70e4ae3"
CONNECTOR_INSTALLER = "https://broad.io/install-gcs-connector"

# Hail's install docs for the release tested here (0.2.135) ask for Java 11.
HAIL_DOCS_JAVA = 11

GET_HELP = (
    "Run `gnomad-toolbox doctor` to check the whole setup, or use the container "
    "image, which has Java and the connector set up (README, 'Getting started')."
)


class SetupError(RuntimeError):
    """The local Hail session cannot start; the message says how to fix it."""


@dataclass
class Check:
    """
    Result of one setup check.

    :param name: What was checked.
    :param status: ``ok``, ``warn``, ``fail``, or ``skip``.
    :param detail: What was found.
    :param fix: How to fix a failure or warning.
    """

    name: str
    status: str
    detail: str
    fix: str = ""


@dataclass
class Java:
    """
    The Java that Spark will start.

    :param path: Java executable, if one was found.
    :param source: Where it came from (``JAVA_HOME=...`` or ``PATH``).
    :param version: Major version (8, 11, 17, ...), if it could be read.
    :param problem: Why it cannot be used, if it cannot.
    """

    path: Optional[str]
    source: str
    version: Optional[int] = None
    problem: str = ""


def parse_java_version(text: str) -> Optional[int]:
    """
    Read the major Java version from ``java -version`` output.

    :param text: Output, e.g. ``openjdk version "11.0.23" 2024-04-16``. Old releases
        report 1.x (``java version "1.8.0_392"`` is Java 8).
    :return: Major version, or None if there is no version line.
    """
    m = re.search(r'version "(\d+)(?:\.(\d+))?', text)
    if not m:
        return None
    major = int(m.group(1))
    return int(m.group(2) or 0) if major == 1 else major


def find_java(environ: Optional[Mapping[str, str]] = None) -> Java:
    """
    Find the Java that Spark will start and read its version.

    Spark runs ``$JAVA_HOME/bin/java`` when ``JAVA_HOME`` is set, even if ``java`` on
    ``PATH`` is a different one, and ``java`` on ``PATH`` otherwise.

    :param environ: Environment to read (default ``os.environ``).
    :return: The Java found, with a problem if it cannot be used.
    """
    env = os.environ if environ is None else environ
    home = env.get("JAVA_HOME")
    if home:
        path, source = os.path.join(home, "bin", "java"), f"JAVA_HOME={home}"
        if not os.access(path, os.X_OK):
            return Java(
                None,
                source,
                problem=(
                    f"JAVA_HOME is set to {home}, which has no bin/java (Spark uses "
                    "JAVA_HOME before PATH)"
                ),
            )
    else:
        path, source = shutil.which("java", path=env.get("PATH")), "PATH"
        if not path:
            problem = "no Java: JAVA_HOME is not set and there is no java on PATH"
            return Java(None, source, problem=problem)
    try:
        proc = subprocess.run(
            [path, "-version"],
            capture_output=True,
            text=True,
            timeout=60,
            env=None if environ is None else dict(environ),
        )
    except (OSError, subprocess.SubprocessError) as e:
        return Java(path, source, problem=f"`{path} -version` failed: {e}")
    output = proc.stderr + proc.stdout
    if proc.returncode != 0:
        # For example, macOS's java stub when no Java is installed.
        lines = [
            line
            for line in output.splitlines()
            if line.strip() and not line.startswith("Picked up")
        ]
        why = lines[0] if lines else f"exit code {proc.returncode}"
        return Java(path, source, problem=f"`{path} -version` failed: {why}")
    return Java(path, source, parse_java_version(output))


def jar_java_version(path: str, prefix: str, sample: int = 200) -> Optional[int]:
    """
    Return the Java version a jar's classes were built for.

    :param path: Jar file.
    :param prefix: Package directory of the jar's own classes, e.g. ``is/hail/``
        (bundled third-party classes can be built for older Java).
    :param sample: Number of classes to read.
    :return: Highest Java major version among the sampled classes, or None.
    """
    majors = []
    with zipfile.ZipFile(path) as z:
        names = [n for n in z.namelist() if n.startswith(prefix)]
        for name in [n for n in names if n.endswith(".class")][:sample]:
            with z.open(name) as f:
                head = f.read(8)
            if head[:4] == b"\xca\xfe\xba\xbe":
                majors.append(struct.unpack(">H", head[6:8])[0])
    # Class file version 52 is Java 8, 55 is Java 11, 61 is Java 17.
    return max(majors) - 44 if majors else None


def spark_home(environ: Optional[Mapping[str, str]] = None) -> str:
    """
    Return the Spark installation Hail uses: ``$SPARK_HOME``, else pyspark's own.

    :param environ: Environment to read (default ``os.environ``).
    :return: Directory.
    """
    env = os.environ if environ is None else environ
    return env.get("SPARK_HOME") or os.path.dirname(pyspark.__file__)


def connector_jars(environ: Optional[Mapping[str, str]] = None) -> List[str]:
    """
    Return the GCS connector jars on Spark's class path.

    :param environ: Environment to read (default ``os.environ``).
    :return: Paths.
    """
    jars = os.path.join(spark_home(environ), "jars", "gcs-connector*.jar")
    return sorted(glob.glob(jars))


def spark_defaults(environ: Optional[Mapping[str, str]] = None) -> Dict[str, str]:
    """
    Read Spark's ``spark-defaults.conf``, where the connector installer sets auth.

    :param environ: Environment to read (default ``os.environ``).
    :return: Settings, or an empty dict if there is no file.
    """
    env = os.environ if environ is None else environ
    conf_dir = env.get("SPARK_CONF_DIR") or os.path.join(spark_home(environ), "conf")
    path = os.path.join(conf_dir, "spark-defaults.conf")
    if not os.path.exists(path):
        return {}
    out = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            parts = line.split(None, 1)
            if len(parts) == 2 and not parts[0].startswith("#"):
                out[parts[0]] = parts[1].strip()
    return out


def hail_version() -> str:
    """
    Return Hail's version without the build hash.

    :return: Version, e.g. ``0.2.135``.
    """
    return hl.version().split("-")[0]


def hail_jar() -> str:
    """
    Return the path of Hail's jar.

    :return: Path.
    """
    return os.path.join(os.path.dirname(hl.__file__), "backend", "hail-all-spark.jar")


def hail_java_version() -> Optional[int]:
    """
    Return the Java version Hail's jar was built for.

    :return: Java major version, or None if the jar cannot be read.
    """
    jar = hail_jar()
    return jar_java_version(jar, "is/hail/") if os.path.exists(jar) else None


def hail_native_check(system: str = "", machine: str = "") -> Check:
    """
    Check whether Hail's jar has its native library for this platform.

    The toolbox's lookups do not load it (checked by logging the JVM's class loading
    while the recipes ran), so a missing library is only a warning.

    :param system: Operating system (default: this one), e.g. ``Linux``.
    :param machine: CPU (default: this one), e.g. ``aarch64``.
    :return: Check.
    """
    system, machine = system or platform.system(), machine or platform.machine()
    if system == "Darwin":
        lib = "darwin/libhail.dylib"
    else:
        lib = f"{system.lower()}-{machine.replace('_', '-')}/libhail.so"
    with zipfile.ZipFile(hail_jar()) as z:
        found = lib in z.namelist()
    if found:
        return Check("Hail native code", OK, lib)
    return Check(
        "Hail native code",
        WARN,
        f"Hail {hail_version()} has no native library for {system} {machine}. The "
        "toolbox's lookups do not use it, but Hail methods that need it will fail",
        "for Hail's supported platform, use linux/amd64 (e.g. build the image with "
        "--platform linux/amd64)",
    )


def connector_fix(
    java_version: Optional[int], environ: Optional[Mapping[str, str]] = None
) -> str:
    """
    Say how to install a connector that runs on the Java found.

    :param java_version: Java major version, if known.
    :param environ: Environment to read (default ``os.environ``).
    :return: Fix text with the exact command.
    """
    jars = os.path.join(spark_home(environ), "jars")
    if java_version and java_version >= 17:
        return (
            f"curl -sSL {CONNECTOR_INSTALLER} | {sys.executable} - --auth-type "
            "UNAUTHENTICATED"
        )
    return (
        f"install gcs-connector {CONNECTOR_VERSION}, the newest built for Java 11 "
        f"(the {CONNECTOR_INSTALLER} script fetches 4.x, which needs Java 17): "
        f"curl -fL -o {os.path.join(jars, os.path.basename(CONNECTOR_URL))} "
        f"{CONNECTOR_URL}"
    )


def java_check(java: Java) -> Check:
    """
    Check that the Java Spark will start can run Hail.

    :param java: Result of :func:`find_java`.
    :return: Check.
    """
    fix = (
        f"install Java {HAIL_DOCS_JAVA} (e.g. Temurin, https://adoptium.net) and set "
        "JAVA_HOME to it"
    )
    if java.problem:
        return Check("Java", FAIL, java.problem, fix)
    where = f"{java.path}, from {java.source}"
    if java.version is None:
        return Check("Java", WARN, f"could not read the version of {where}")
    needs = hail_java_version()
    if needs and java.version < needs:
        return Check(
            "Java",
            FAIL,
            f"Java {java.version} ({where}); Hail {hail_version()} needs Java {needs}+",
            fix,
        )
    if java.version != HAIL_DOCS_JAVA:
        return Check(
            "Java",
            WARN,
            f"Java {java.version} ({where}); Hail's install docs ask for Java "
            f"{HAIL_DOCS_JAVA}, so other versions may not work",
            fix,
        )
    return Check("Java", OK, f"Java {java.version} ({where})")


def connector_check(java: Java, environ: Optional[Mapping[str, str]] = None) -> Check:
    """
    Check that one GCS connector is installed and that it runs on the Java found.

    :param java: Result of :func:`find_java`.
    :param environ: Environment to read (default ``os.environ``).
    :return: Check.
    """
    jars = connector_jars(environ)
    if not jars:
        where = os.path.join(spark_home(environ), "jars")
        return Check(
            "GCS connector",
            FAIL,
            f"no gcs-connector jar in {where}, so Hail cannot read gs:// paths",
            connector_fix(java.version, environ),
        )
    for jar in jars:
        needs = jar_java_version(jar, "com/google/cloud/hadoop/")
        if java.version and needs and java.version < needs:
            return Check(
                "GCS connector",
                FAIL,
                f"{os.path.basename(jar)} needs Java {needs}+, but Spark's Java is "
                f"{java.version}",
                f"remove {jar} and {connector_fix(java.version, environ)}; or use "
                f"Java {needs}+",
            )
    names = ", ".join(os.path.basename(j) for j in jars)
    if len(jars) > 1:
        return Check(
            "GCS connector",
            WARN,
            f"several connector jars ({names}); Spark loads whichever comes first",
            "keep one: " + connector_fix(java.version, environ),
        )
    return Check("GCS connector", OK, names)


def runtime_checks(environ: Optional[Mapping[str, str]] = None) -> List[Check]:
    """
    Check Java and the GCS connector, which the local Hail session needs.

    :param environ: Environment to read (default ``os.environ``).
    :return: Java and connector checks.
    """
    java = find_java(environ)
    return [java_check(java), connector_check(java, environ)]


def check_runtime(environ: Optional[Mapping[str, str]] = None) -> None:
    """
    Raise if the local Hail session cannot start, saying how to fix it.

    :param environ: Environment to read (default ``os.environ``).
    :return: None.
    :raises SetupError: If Java or the GCS connector is missing or mismatched.
    """
    failed = [c for c in runtime_checks(environ) if c.status == FAIL]
    if failed:
        lines = [f"{c.name}: {c.detail.rstrip('.')}. Fix: {c.fix}." for c in failed]
        raise SetupError("\n".join(["Hail cannot start.", *lines, GET_HELP]))
