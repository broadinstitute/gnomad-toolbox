"""
Run toolbox code in the local Hail session and return its result with provenance.

The code is executed exactly as given, so the code shown to a user is the code that
produced the answer. It must assign its answer to a variable named ``result``: a
Hail Table (returned as its row count and first rows), a Hail expression (evaluated),
or a plain value. A dict of these is converted entry by entry.

The checks in :func:`check_code` are a guard against accidents (writing files,
exporting tables, shelling out), not a security sandbox: only run code you would run
yourself.
"""

import ast
import contextlib
import hashlib
import io
import json
import math
import os
import tempfile
import threading
import time
from importlib import metadata
from typing import Any, Dict, List

import hail as hl

from gnomad_toolbox.assistant.environment import SetupError
from gnomad_toolbox.assistant.functions import notes_for, toolbox_calls
from gnomad_toolbox.assistant.session import cache_dir, init_hail

ALLOWED_IMPORTS = {"hail", "gnomad_toolbox", "gnomad", "math", "collections", "typing"}
FORBIDDEN_NAMES = {
    "open",
    "exec",
    "eval",
    "compile",
    "__import__",
    "globals",
    "locals",
    "vars",
    "setattr",
    "delattr",
    "input",
    "breakpoint",
    "getattr",
}
# Modules that toolbox modules import themselves, so code could otherwise reach them
# as `module.os` or `from module import os`.
FORBIDDEN_MODULES = {
    "os",
    "sys",
    "subprocess",
    "shutil",
    "socket",
    "builtins",
    "importlib",
    "io",
    "pathlib",
    "tempfile",
}
# Ways into the JVM through Spark's py4j gateway, where Java can run commands.
JVM_ROUTES = {
    "_jvm",
    "_jhc",
    "_jbackend",
    "_gateway",
    "jvm",
    "java",
    "Env",
    "spark_context",
    "current_backend",
}
FORBIDDEN_ATTRS = {"stop", "init", "fs"} | JVM_ROUTES | FORBIDDEN_MODULES
FORBIDDEN_ATTR_WORDS = ("write", "export", "checkpoint", "hadoop_", "copy_log")
CACHE_VERSION = 1
# Printed output kept per run: enough for the schema of the largest release table.
MAX_STDOUT = 100_000
_RUN_LOCK = threading.Lock()


class CodeRejected(ValueError):
    """Code that the runner refuses to execute."""


def _forbidden(name: str) -> bool:
    """
    Return whether code may not use this attribute or imported name.

    :param name: Attribute name, or one part of an imported name.
    :return: True if the name is refused.
    """
    return (
        name in FORBIDDEN_ATTRS
        or name.startswith("__")
        or name == "*"
        or any(w in name for w in FORBIDDEN_ATTR_WORDS)
    )


def check_code(code: str) -> None:
    """
    Reject code that imports outside the toolbox stack, writes, or touches the session.

    :param code: Python code.
    :return: None.
    :raises CodeRejected: With the reason.
    """
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        raise CodeRejected(f"syntax error: {e}") from e
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = (
                [a.name for a in node.names]
                if isinstance(node, ast.Import)
                else [node.module or ""]
            )
            for name in names:
                if name.split(".")[0] not in ALLOWED_IMPORTS:
                    raise CodeRejected(f"import of {name!r} is not allowed")
            for alias in node.names:
                if any(_forbidden(part) for part in alias.name.split(".")):
                    raise CodeRejected(f"import of {alias.name!r} is not allowed")
        elif isinstance(node, ast.Name) and node.id in FORBIDDEN_NAMES:
            raise CodeRejected(f"{node.id}() is not allowed")
        elif isinstance(node, ast.Attribute):
            attr = node.attr
            if _forbidden(attr):
                raise CodeRejected(
                    f".{attr} is not allowed (no writes, exports, or session changes; "
                    "the Hail session is already running)"
                )
    if "result" not in {
        t.id
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        for t in node.targets
        if isinstance(t, ast.Name)
    }:
        raise CodeRejected("the code must assign its answer to a variable `result`")


def to_json(value: Any) -> Any:
    """
    Convert a Hail or Python value to JSON-serializable data.

    :param value: Value (Struct, Locus, Interval, set, dict, list, float, ...).
    :return: JSON-serializable value.
    """
    if isinstance(value, hl.Struct):
        return {k: to_json(v) for k, v in value.items()}
    if isinstance(value, hl.genetics.Locus):
        return f"{value.contig}:{value.position}"
    if isinstance(value, hl.utils.Interval):
        return str(value)
    if isinstance(value, (set, frozenset)):
        return sorted(to_json(v) for v in value)
    if isinstance(value, dict):
        return {str(to_json(k)): to_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_json(v) for v in value]
    if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
        return None
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    return str(value)


def collect(value: Any, limit: int) -> Any:
    """
    Run the actions needed to turn ``result`` into data.

    :param value: The code's ``result``.
    :param limit: Maximum rows returned per Table.
    :return: JSON-serializable data.
    """
    if isinstance(value, hl.Table):
        # One pass when the Table fits in the limit; count() only when it does not.
        rows = value.take(limit + 1)
        n_rows = len(rows) if len(rows) <= limit else value.count()
        return {
            "n_rows": n_rows,
            "rows": [to_json(r) for r in rows[:limit]],
            "truncated": n_rows > limit,
        }
    if isinstance(value, hl.expr.Expression):
        return to_json(hl.eval(value))
    if isinstance(value, dict):
        return {str(k): collect(v, limit) for k, v in value.items()}
    return to_json(value)


@contextlib.contextmanager
def record_reads(paths: List[str]):
    """
    Record every path passed to ``hl.read_table`` while the block runs.

    :param paths: List that receives the paths.
    :return: Context manager.
    """
    original = hl.read_table

    def read_table(path, *args, **kwargs):
        paths.append(path)
        return original(path, *args, **kwargs)

    hl.read_table = read_table
    try:
        yield
    finally:
        hl.read_table = original


def _cache_path(code: str, limit: int) -> str:
    """
    Return the cache file for a run.

    :param code: Python code.
    :param limit: Row limit.
    :return: Path of the cached output.
    """
    key = json.dumps(
        {
            "code": code,
            "limit": limit,
            "hail": hl.version(),
            "toolbox": metadata.version("gnomad_toolbox"),
            "cache": CACHE_VERSION,
        },
        sort_keys=True,
    )
    digest = hashlib.sha256(key.encode()).hexdigest()
    return os.path.join(cache_dir(), "outputs", f"{digest}.json")


def run_code(code: str, limit: int = 50, use_cache: bool = True) -> Dict[str, Any]:
    """
    Execute toolbox code and return its result, the code, and provenance.

    :param code: Python code that assigns ``result``.
    :param limit: Maximum rows returned per Table. Default is 50.
    :param use_cache: Whether to reuse and store outputs of identical earlier runs.
        Default is True.
    :return: Dict with 'ok', 'code', 'result' or 'error', 'tables_read',
        'toolbox_functions' (with their filter notes), 'runtime_s', and 'cache'.
    """
    out: Dict[str, Any] = {"code": code}
    try:
        check_code(code)
    except CodeRejected as e:
        return {**out, "ok": False, "error": f"rejected: {e}"}
    out["toolbox_functions"] = notes_for(toolbox_calls(code))

    path = _cache_path(code, limit)
    if use_cache and os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            cached = json.load(f)
        return {**out, **cached, "cache": f"hit (stored {cached['ran_at']})"}

    paths: List[str] = []
    namespace: Dict[str, Any] = {"__name__": "__toolbox_run__", "hl": hl}
    stdout = io.StringIO()
    # One run at a time: the session, read recording, and stdout capture are global.
    with _RUN_LOCK:
        start = time.time()
        try:
            init_hail()
            with record_reads(paths), contextlib.redirect_stdout(stdout):
                exec(compile(code, "<toolbox code>", "exec"), namespace)  # noqa: S102
                data = collect(namespace["result"], limit)
        except Exception as e:  # Any failure of the code is reported, not raised.
            return {
                **out,
                "ok": False,
                "error": _short_error(e),
                "tables_read": paths,
                "runtime_s": round(time.time() - start, 1),
            }
    record = {
        "ok": True,
        "result": data,
        "stdout": stdout.getvalue()[-MAX_STDOUT:],
        "tables_read": sorted(set(paths)),
        "runtime_s": round(time.time() - start, 1),
        "ran_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "hail_version": hl.version(),
    }
    if use_cache:
        _write_atomic(path, record)
    return {**out, **record, "cache": "miss"}


def _short_error(e: BaseException) -> str:
    """
    Shorten an exception, keeping Hail's one-line error summary when there is one.

    :param e: Exception.
    :return: Error text of at most 600 characters; setup errors are kept whole, since
        they end with the fix.
    """
    text = str(e)
    if isinstance(e, SetupError):
        return f"{type(e).__name__}: {text}"
    for line in text.splitlines():
        if line.startswith("Error summary:"):
            return f"{type(e).__name__}: {line[len('Error summary:'):].strip()}"
    return f"{type(e).__name__}: {text.strip()[:600]}"


def _write_atomic(path: str, record: Dict[str, Any]) -> None:
    """
    Write JSON so concurrent readers never see a partial file.

    :param path: Destination.
    :param record: Data.
    :return: None.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(path), suffix=".tmp")
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump(record, f)
    os.replace(tmp, path)


def run_code_from_file(path: str, limit: int = 50) -> Dict[str, Any]:
    """
    Run toolbox code stored in a file.

    :param path: Python file.
    :param limit: Maximum rows returned per Table.
    :return: See :func:`run_code`.
    """
    with open(path, encoding="utf-8") as f:
        return run_code(f.read(), limit=limit)
