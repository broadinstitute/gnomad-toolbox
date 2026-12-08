"""Offline tests of the setup checks, `gnomad-toolbox doctor`, and the container image."""

import hashlib
import os
import re
import shlex
import struct
import subprocess
import sys
import urllib.error
import zipfile

import pytest

from gnomad_toolbox.assistant import doctor, environment, runner, session
from gnomad_toolbox.assistant.environment import (
    CONNECTOR_SHA256,
    CONNECTOR_URL,
    FAIL,
    OK,
    SKIP,
    WARN,
    Check,
    Java,
    SetupError,
    connector_check,
    find_java,
    hail_native_check,
    jar_java_version,
    java_check,
    parse_java_version,
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def refuse(*args, **kwargs):
    """Stand in for anything a test must not call."""
    raise AssertionError("must not be called")


def fake_java(tmp_path, output: str, code: int = 0) -> str:
    """
    Make a JAVA_HOME whose bin/java prints the given ``-version`` output.

    :param tmp_path: Directory to create it in.
    :param output: Text printed to stderr.
    :param code: Exit code.
    :return: JAVA_HOME.
    """
    home = tmp_path / "jdk"
    (home / "bin").mkdir(parents=True)
    java = home / "bin" / "java"
    lines = " ".join(shlex.quote(line) for line in output.splitlines())
    # Shell builtins only, since tests run it with a minimal PATH.
    java.write_text(f"#!/bin/sh\nprintf '%s\\n' {lines} >&2\nexit {code}\n")
    java.chmod(0o755)
    return str(home)


def make_jar(path, prefix: str, major: int) -> str:
    """
    Make a jar with one class of the given class file version under ``prefix``.

    :param path: Jar path.
    :param prefix: Package directory of the class.
    :param major: Class file major version (55 is Java 11, 61 is Java 17).
    :return: Jar path.
    """
    with zipfile.ZipFile(path, "w") as z:
        z.writestr(
            f"{prefix}A.class", b"\xca\xfe\xba\xbe\x00\x00" + struct.pack(">H", major)
        )
        z.writestr("org/bundled/B.class", b"\xca\xfe\xba\xbe\x00\x00\x00\x41")
    return str(path)


@pytest.mark.parametrize(
    "text, version",
    [
        ('openjdk version "11.0.23" 2024-04-16\nOpenJDK Runtime Environment', 11),
        ('Picked up JAVA_TOOL_OPTIONS: -Xmx1g\nopenjdk version "21" 2023-09-19', 21),
        ('java version "1.8.0_392"', 8),
        ('openjdk version "17-ea" 2021-03-16', 17),
        ("no version here", None),
    ],
)
def test_parse_java_version(text, version) -> None:
    """Major versions are read from every `java -version` format, including 1.x."""
    assert parse_java_version(text) == version


def test_find_java_prefers_java_home(tmp_path) -> None:
    """Spark runs $JAVA_HOME/bin/java when JAVA_HOME is set."""
    home = fake_java(tmp_path, 'openjdk version "11.0.23" 2024-04-16')
    java = find_java({"JAVA_HOME": home, "PATH": "/nonexistent"})
    assert java == Java(os.path.join(home, "bin", "java"), f"JAVA_HOME={home}", 11)


def test_find_java_problems(tmp_path) -> None:
    """A JAVA_HOME without java, no java at all, and a failing java are problems."""
    java = find_java({"JAVA_HOME": str(tmp_path / "gone"), "PATH": "/usr/bin"})
    assert "has no bin/java (Spark uses JAVA_HOME before PATH)" in java.problem
    java = find_java({"PATH": str(tmp_path)})
    assert java.path is None and "no java on PATH" in java.problem
    home = fake_java(
        tmp_path,
        "The operation couldn't be completed. Unable to locate a Java Runtime.\n"
        "Please visit http://www.java.com for information on installing Java.",
        code=1,
    )
    java = find_java({"PATH": os.path.join(home, "bin")})
    assert java.source == "PATH"
    assert java.problem.endswith("Unable to locate a Java Runtime.")


def test_jar_java_version_reads_only_the_jars_own_classes(tmp_path) -> None:
    """The class file version of the given package decides; bundled classes do not."""
    jar = make_jar(tmp_path / "c.jar", "com/google/cloud/hadoop/", 61)
    assert jar_java_version(jar, "com/google/cloud/hadoop/") == 17
    assert jar_java_version(jar, "org/bundled/") == 21
    assert jar_java_version(jar, "is/hail/") is None
    assert environment.hail_java_version() >= 8


def test_java_check() -> None:
    """Java 11 passes, other versions warn, and a missing Java fails with the fix."""
    assert java_check(Java("/j/bin/java", "PATH", 11)).status == OK
    check = java_check(Java("/j/bin/java", "PATH", 17))
    assert check.status == WARN and "ask for Java 11" in check.detail
    check = java_check(Java(None, "PATH", problem="no Java"))
    assert check.status == FAIL and "install Java 11" in check.fix


def test_connector_check(tmp_path) -> None:
    """A connector built for newer Java fails with the command for a 3.1.x jar."""
    env = {"SPARK_HOME": str(tmp_path)}
    (tmp_path / "jars").mkdir()
    check = connector_check(Java("/j", "PATH", 11), env)
    assert check.status == FAIL and "no gcs-connector jar" in check.detail
    assert CONNECTOR_URL in check.fix
    check = connector_check(Java("/j", "PATH", 17), env)
    assert "install-gcs-connector" in check.fix and CONNECTOR_URL not in check.fix

    jar = make_jar(
        tmp_path / "jars" / "gcs-connector-4.0.12-shaded.jar",
        "com/google/cloud/hadoop/",
        61,
    )
    check = connector_check(Java("/j", "PATH", 11), env)
    assert check.status == FAIL
    assert "gcs-connector-4.0.12-shaded.jar needs Java 17+" in check.detail
    assert check.fix.startswith(f"remove {jar} and install gcs-connector 3.1.24")
    assert connector_check(Java("/j", "PATH", 17), env).status == OK

    make_jar(
        tmp_path / "jars" / "gcs-connector-3.1.24-shaded.jar",
        "com/google/cloud/hadoop/",
        55,
    )
    assert connector_check(Java("/j", "PATH", 17), env).status == WARN


def test_init_hail_stops_before_hail_with_the_fix(monkeypatch, tmp_path) -> None:
    """Without a usable Java, init_hail raises the fix instead of starting the JVM."""
    monkeypatch.setenv("JAVA_HOME", str(tmp_path / "gone"))
    monkeypatch.setattr(session, "_INITIALIZED", False)
    monkeypatch.setattr(session.hl, "init", refuse)
    with pytest.raises(SetupError) as e:
        session.init_hail()
    text = str(e.value)
    assert text.startswith("Hail cannot start.\nJava: JAVA_HOME is set to")
    assert "Fix: install Java 11" in text and "gnomad-toolbox doctor" in text


def test_runner_keeps_setup_errors_whole(monkeypatch, tmp_path) -> None:
    """Setup errors reach the CLI and MCP clients untruncated, fix included."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    message = "Hail cannot start.\n" + "x" * 700 + "\nFix: the end."

    def fail():
        raise SetupError(message)

    monkeypatch.setattr(runner, "init_hail", fail)
    out = runner.run_code("result = 1", use_cache=False)
    assert not out["ok"] and out["error"] == f"SetupError: {message}"


def test_doctor_skips_the_live_read_after_a_failure(monkeypatch) -> None:
    """--offline skips the network, and --live waits until the setup checks pass."""
    monkeypatch.setattr(
        doctor, "runtime_checks", lambda: [Check("Java", FAIL, "no Java", "fix it")]
    )
    monkeypatch.setattr(doctor, "bucket_check", refuse)
    monkeypatch.setattr(doctor, "run_code", refuse)
    checks = {c.name: c for c in doctor.run_checks(offline=True, live=True)}
    assert checks["Public bucket"].status == SKIP
    assert checks["Live read"] == Check(
        "Live read", SKIP, "fix the failures above first"
    )


def test_bucket_check_reports_network_errors(monkeypatch) -> None:
    """An unreachable bucket fails with a hint about proxies."""

    def offline(*args, **kwargs):
        raise urllib.error.URLError("no route")

    monkeypatch.setattr(doctor.urllib.request, "urlopen", offline)
    check = doctor.bucket_check()
    assert check.status == FAIL and "HTTPS_PROXY" in check.fix


def test_format_checks() -> None:
    """Failures are upper-case with the fix below, then a count and where to go."""
    text = doctor.format_checks(
        [Check("Java", FAIL, "no Java", "install it"), Check("Cache", OK, "/c")]
    )
    assert text.splitlines()[:3] == [
        "FAIL  Java: no Java",
        "      fix: install it",
        "ok    Cache: /c",
    ]
    assert "1 problem found." in text and "container image" in text
    assert doctor.format_checks([Check("Cache", OK, "/c")]).endswith(
        "No problems found.\n"
    )


def test_entrypoint_dispatch(tmp_path) -> None:
    """`mcp` and `ui` start the servers, shells run as given, the rest go to the CLI."""
    for name in ("gnomad-toolbox", "gnomad-toolbox-mcp"):
        exe = tmp_path / name
        exe.write_text(f'#!/bin/sh\necho {name} "$@"\n')
        exe.chmod(0o755)
    env = {**os.environ, "PATH": f"{tmp_path}{os.pathsep}{os.environ['PATH']}"}
    entrypoint = os.path.join(ROOT, "docker", "entrypoint.sh")

    def run(*args: str) -> str:
        return subprocess.run(
            [entrypoint, *args], env=env, capture_output=True, text=True, check=True
        ).stdout.strip()

    assert run("mcp") == "gnomad-toolbox-mcp"
    assert run("ui") == "gnomad-toolbox ui --host 0.0.0.0 --no-browser"
    assert run("ui", "--port", "9000").endswith("--no-browser --port 9000")
    assert run("variant", "1-55051215-G-GA") == "gnomad-toolbox variant 1-55051215-G-GA"
    assert run("--help") == "gnomad-toolbox --help"
    assert run() == "gnomad-toolbox"
    assert run("sh", "-c", "echo shell") == "shell"


def test_hail_native_check() -> None:
    """Platforms without Hail's native library get a warning, not a failure."""
    assert hail_native_check("Linux", "x86_64").status == OK
    assert hail_native_check("Darwin", "arm64").status == OK
    check = hail_native_check("Linux", "aarch64")
    assert check.status == WARN and "--platform linux/amd64" in check.fix


def dockerfile() -> str:
    """
    Read the Dockerfile.

    :return: Its text.
    """
    with open(os.path.join(ROOT, "Dockerfile"), encoding="utf-8") as f:
        return f.read()


def test_dockerfile_matches_the_checked_connector() -> None:
    """The image installs the connector version and checksum the doctor recommends."""
    text = dockerfile()
    assert (
        f"install_connector.py \\\n    {CONNECTOR_URL} \\\n    {CONNECTOR_SHA256}"
        in text
    )


def test_dockerfile_builds_anywhere() -> None:
    """
    The Dockerfile works with Podman, Docker without BuildKit, and Apple's container.

    No BuildKit-only syntax; fully qualified base images, since Podman will not guess a
    registry without a terminal; and no fixed platform, so it builds for the host CPU.
    """
    text = dockerfile()
    assert not text.startswith("# syntax=")
    code = "\n".join(line for line in text.splitlines() if not line.startswith("#"))
    for syntax in ("--chmod", "--checksum", "--mount", "<<", "--platform"):
        assert syntax not in code, syntax
    images = re.findall(r"^FROM (\S+)", text, re.MULTILINE)
    assert len(images) == 2 and all(i.startswith("docker.io/library/") for i in images)


def test_install_connector(tmp_path) -> None:
    """The build step installs the jar only if its checksum matches."""
    jar = tmp_path / "gcs-connector-9.9.9-shaded.jar"
    jar.write_bytes(b"jar bytes")
    spark = tmp_path / "spark"
    (spark / "jars").mkdir(parents=True)
    script = os.path.join(ROOT, "docker", "install_connector.py")

    def install(sha: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [sys.executable, script, jar.as_uri(), sha, "--spark-home", str(spark)],
            capture_output=True,
            text=True,
        )

    out = install("0" * 64)
    assert out.returncode == 1 and "expected 000" in out.stderr
    assert not list((spark / "jars").iterdir())
    out = install(hashlib.sha256(b"jar bytes").hexdigest())
    assert out.returncode == 0, out.stderr
    assert (spark / "jars" / jar.name).read_bytes() == b"jar bytes"
    conf = (spark / "conf" / "spark-defaults.conf").read_text()
    assert conf == "spark.hadoop.fs.gs.auth.type UNAUTHENTICATED\n"


def test_docker_context_has_what_the_dockerfile_copies() -> None:
    """Every COPY source exists and is let through by .dockerignore."""
    with open(os.path.join(ROOT, ".dockerignore"), encoding="utf-8") as f:
        allowed = [line[1:].strip().rstrip("/") for line in f if line.startswith("!")]
    with open(os.path.join(ROOT, "Dockerfile"), encoding="utf-8") as f:
        copies = [line.split()[1:-1] for line in f if line.startswith("COPY ")]
    sources = [s for args in copies if not args[0].startswith("--from") for s in args]
    sources = [s for s in sources if not s.startswith("--")]
    assert "gnomad_toolbox" in sources and "docker/install_connector.py" in sources
    for src in sources:
        assert os.path.exists(os.path.join(ROOT, src)), src
        assert any(re.match(rf"{re.escape(a)}(/|$)", src) for a in allowed), src


def test_constraints_pin_the_requirements() -> None:
    """docker/constraints.txt pins each image requirement at the same version."""

    def pins(name: str) -> dict:
        with open(os.path.join(ROOT, "docker", name), encoding="utf-8") as f:
            lines = [line.strip() for line in f if line.strip()[:1] not in ("", "#")]
        return dict(line.split("==") for line in lines)

    requirements, constraints = pins("requirements.txt"), pins("constraints.txt")
    assert len(constraints) > 100
    assert {k: constraints.get(k) for k in requirements} == requirements
