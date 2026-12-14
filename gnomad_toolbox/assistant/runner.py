"""
Run toolbox code in the local Hail session and return its result with provenance.

The code is executed exactly as given, so the code shown to a user is the code that
produced the answer. It must assign its answer to a variable named ``result``: a
Hail Table (returned as its row count and first rows), a Hail expression (evaluated),
or a plain value. A dict of these is converted entry by entry. Code may also assign
a matplotlib Figure (from :mod:`gnomad_toolbox.plotting`) to ``figure``; it is
returned as an image.

The checks in :func:`check_code` are a guard against accidents (writing files,
exporting tables, shelling out), not a security sandbox: only run code you would run
yourself.

One run uses the session at a time. :func:`progress` reports what it is doing and
how far its Spark job has got, and :func:`cancel` stops it. A run whose Spark job
would need more than MAX_MINUTES more is stopped, and returns its code as a script for
a cluster (:func:`at_scale`).
"""

import ast
import base64
import contextlib
import difflib
import hashlib
import io
import json
import math
import os
import shutil
import stat
import sys
import tempfile
import threading
import time
from collections import OrderedDict
from importlib import metadata
from typing import Any, Dict, List, Optional, Tuple

import hail as hl
from matplotlib.figure import Figure

from gnomad_toolbox.assistant.environment import SetupError
from gnomad_toolbox.assistant.fields import RUNNING_AT_SCALE
from gnomad_toolbox.assistant.functions import (
    notes_for,
    public_functions,
    toolbox_calls,
)
from gnomad_toolbox.assistant.session import (
    HAIL_TMP,
    init_hail,
    session_alive,
    spark_context,
)
from gnomad_toolbox.filtering.constraint import get_all_gene_constraint
from gnomad_toolbox.load_data import cache_dir
from gnomad_toolbox.plotting import figure_bytes

ALLOWED_IMPORTS = frozenset(
    {"hail", "gnomad_toolbox", "gnomad", "math", "collections", "typing"}
)
FORBIDDEN_NAMES = frozenset(
    {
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
)
# Modules that toolbox modules import themselves, so code could otherwise reach them
# as `module.os` or `from module import os`.
FORBIDDEN_MODULES = frozenset(
    {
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
        "matplotlib",
    }
)
# Ways into the JVM through Spark's py4j gateway, where Java can run commands.
JVM_ROUTES = frozenset(
    {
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
)
# The runner, its caches, and the entry points that import it. Code may use the
# toolbox, but not the tool running it.
RUNNER_MODULES = frozenset({"assistant", "cli", "mcp_server"})
FORBIDDEN_ATTRS = (
    frozenset({"stop", "init", "fs"}) | JVM_ROUTES | FORBIDDEN_MODULES | RUNNER_MODULES
)
# Packages whose private (underscore) module names, such as the toolbox's caches,
# code may not read.
LIBRARIES = frozenset({"gnomad_toolbox", "gnomad", "hail"})
# savefig, print_png (and the other print_ methods of a figure's canvas) and imsave
# write a figure to a file; figure_bytes renders it in memory instead.
FORBIDDEN_ATTR_WORDS = (
    "write",
    "export",
    "checkpoint",
    "hadoop_",
    "copy_log",
    "savefig",
    "print_",
    "imsave",
)
CACHE_VERSION = 1
# Directory of the cached outputs, under the cache directory.
OUTPUTS = "outputs"
# clear_cache keeps Hail's temporary files changed within this many seconds: another
# process sharing the cache directory (the MCP server, a CLI run) may be using them.
KEEP_TMP_S = 3600
# Directories in Hail's temporary directory that runs share; clear_cache deletes
# their entries, not them.
SHARED_TMP_DIRS = ("aggregate_intermediates",)
# Image formats a figure can be returned in.
FIGURE_FORMATS = ("png", "svg", "pdf")
# Figures of the latest runs, by their code, so redraw_figure can render one in
# another format without running the code again.
MAX_KEPT_FIGURES = 16
_KEPT_FIGURES: "OrderedDict[str, Figure]" = OrderedDict()
# The constraint Table's gene symbols, read once, for suggesting a symbol in place of
# one that is not found.
_GENE_SYMBOLS: List[str] = []
# How alike two symbols must be to suggest one (difflib ratio; PCSK99 and PCSK9 are
# 0.91).
SIMILAR_SYMBOL_CUTOFF = 0.75
# Tables with keyed rows of at most this many scalar fields are counted and read in
# one pass. Wider rows (e.g. a whole release row, with VEP) are read in two: one pass
# over every row would decode all their fields.
ONE_PASS_MAX_FIELDS = 100
# Release tables already read, by path. Tables are immutable, and reading one's
# metadata takes about a second, so later runs reuse them.
_TABLES: Dict[str, hl.Table] = {}
# Printed output kept per run: enough for the schema of the largest release table.
MAX_STDOUT = 100_000
_RUN_LOCK = threading.Lock()
CANCELLED = "Cancelled: Spark stopped the Hail job."
# How often a cancelled run's new Spark jobs are cancelled, in seconds.
CANCEL_EVERY_S = 0.2
# A run is stopped when one of its Spark jobs is estimated to need more than this
# many minutes more: it reads most of a release table, which is work for a cluster.
# The environment variable changes it; 0 turns the check off.
MAX_MINUTES = 20.0
MAX_MINUTES_VAR = "GNOMAD_TOOLBOX_MAX_MINUTES"
# How long a Spark job runs before its estimate is trusted, and how often it is
# checked, in seconds.
ESTIMATE_AFTER_S = 30.0
CHECK_EVERY_S = 2.0
CLUSTER_SCRIPT = '''\
"""
Run toolbox code on a Hail cluster and write its `result` under --output.

Submit it to a Dataproc cluster with gnomad-toolbox installed (see
https://hail.is/docs/0.2/cloud/google_cloud.html):

    hailctl dataproc submit CLUSTER_NAME THIS_FILE.py -- --output gs://YOUR_BUCKET/result

or, with Query-on-Batch (https://hail.is/docs/0.2/cloud/query_on_batch.html), run it
with python.
"""

import argparse

import hail as hl

from gnomad_toolbox.at_scale.common import save_result

parser = argparse.ArgumentParser()
parser.add_argument(
    "--output",
    required=True,
    help="Path for the result, without an extension, e.g. gs://YOUR_BUCKET/result.",
)
args = parser.parse_args()
# The cluster's Hail session: Dataproc's, or Query-on-Batch's after
# `hailctl config set query/backend batch`.
hl.init()

# The toolbox code, unchanged.
{code}

# A Table is written as a TSV (OUTPUT.tsv.bgz), anything else as JSON (OUTPUT.json).
save_result(result, args.output)
'''


class _Runs:
    """
    The runs of this process: which one holds the session, and what it is doing.

    Each run takes a ticket in order. Cancelling cancels every ticket issued so far:
    the run holding the session and the runs waiting for it. A run whose Spark job
    would take too long is stopped alone.
    """

    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.issued = 0
        self.active = 0
        self.cancel_upto = 0
        self.waiting = 0
        self.step = ""
        self.started = 0.0
        self.watching = False
        # Each Spark stage seen running: when it was first seen and its tasks done.
        self.stages: Dict[int, Tuple[float, int]] = {}
        # The run stopped as too long, and the Spark job's progress when it was.
        self.too_long = 0
        self.long_job: Dict[str, Any] = {}

    def stopping(self) -> bool:
        """Tell whether the run holding the session is being stopped (lock held)."""
        return 0 < self.active and (
            self.active <= self.cancel_upto or self.active == self.too_long
        )

    def ticket(self) -> int:
        """Take a ticket and wait for the session."""
        with self.lock:
            self.issued += 1
            self.waiting += 1
            return self.issued

    def start(self, ticket: int) -> bool:
        """Start a run that holds the session; False if it was cancelled meanwhile."""
        with self.lock:
            self.waiting -= 1
            if ticket <= self.cancel_upto:
                return False
            self.active, self.started, self.stages = ticket, time.time(), {}
            return True

    def set_step(self, text: str) -> None:
        """Say what the run is doing."""
        with self.lock:
            self.step = text

    def finish(self) -> None:
        """End the run."""
        with self.lock:
            self.active, self.step = 0, ""

    def cancelled(self, ticket: int) -> bool:
        """Tell whether a run was cancelled."""
        with self.lock:
            return ticket <= self.cancel_upto

    def long_job_of(self, ticket: int) -> Optional[Dict[str, Any]]:
        """Return the Spark job that stopped a run as too long, if it was."""
        with self.lock:
            return dict(self.long_job) if ticket == self.too_long else None


_RUNS = _Runs()


CODE_FILE = "<toolbox code>"
"""The file name the code runs under, to find its lines in a traceback."""


class CodeRejected(ValueError):
    """Code that the runner refuses to execute."""

    def __init__(self, message: str, at: Optional[Dict[str, int]] = None) -> None:
        """
        Refuse code, saying where in it when the reason is one place.

        :param message: Why the code is refused.
        :param at: Where (see :func:`_position`). Default is nowhere in particular.
        :return: None.
        """
        super().__init__(message)
        self.at = at or {}


def _position(
    lines: List[str],
    line: int,
    end_line: Optional[int],
    col: Optional[int],
    end_col: Optional[int],
) -> Dict[str, int]:
    """
    Say where a part of the code is, from Python's UTF-8 byte offsets.

    :param lines: The code's lines.
    :param line: Line the part starts on, from 1.
    :param end_line: Line it ends on.
    :param col: Byte offset it starts at, on its line.
    :param end_col: Byte offset it ends at, excluded.
    :return: Dict with 'line', and 'col' and 'end_col' (characters from 0, end
        excluded) when the part is on one line.
    """
    at = {"line": line}
    if (
        end_line == line
        and col is not None
        and end_col is not None
        and end_col > col
        and 0 < line <= len(lines)
    ):
        text = lines[line - 1].encode()
        at["col"], at["end_col"] = (
            len(text[:b].decode("utf-8", "ignore")) for b in (col, end_col)
        )
    return at


def _syntax_at(e: SyntaxError) -> Dict[str, int]:
    """
    Say where a syntax error is: its line, and the characters Python points at.

    :param e: The error, from parsing the code.
    :return: See :func:`_position`; empty if Python gave no line.
    """
    if not e.lineno:
        return {}
    at = {"line": e.lineno}
    if e.offset:
        # SyntaxError offsets count characters from 1.
        end = (
            e.end_offset
            if e.end_lineno == e.lineno and (e.end_offset or 0) > e.offset
            else e.offset + 1
        )
        at.update(col=e.offset - 1, end_col=end - 1)
    return at


def _error_at(e: BaseException, lines: List[str]) -> Dict[str, int]:
    """
    Find the line of the code that raised an error, and the expression it was in.

    :param e: Error raised while the code ran.
    :param lines: The code's lines.
    :return: See :func:`_position`; empty if no line of the code is in the traceback.
    """
    found = None
    tb = e.__traceback__
    while tb is not None:
        if tb.tb_frame.f_code.co_filename == CODE_FILE:
            found = tb
        tb = tb.tb_next
    if found is None:
        return {}
    # Python 3.11+ knows the columns of the expression that raised the error.
    positions = getattr(found.tb_frame.f_code, "co_positions", lambda: iter(()))()
    pos = next(
        (p for i, p in enumerate(positions) if i == found.tb_lasti // 2),
        (found.tb_lineno, None, None, None),
    )
    if pos[0] != found.tb_lineno:
        return {"line": found.tb_lineno}
    return _position(lines, *pos)


def _name_hint(e: BaseException, namespace: Dict[str, Any]) -> Optional[str]:
    """
    Suggest a fix for a name the code used but did not define.

    :param e: Error raised while the code ran.
    :param namespace: The code's variables when it failed.
    :return: The import to add, or the name it is close to; None for other errors,
        or if no name is close.
    """
    name = getattr(e, "name", None) if isinstance(e, NameError) else None
    if not name:
        return None
    functions = public_functions()
    defined = [n for n in namespace if not n.startswith("__")]
    match = (
        name
        if name in functions
        else next(
            iter(difflib.get_close_matches(name, defined + list(functions))), None
        )
    )
    if match is None:
        return None
    if match in namespace:
        return f"Did you mean `{match}`?"
    line = f"from {functions[match].__module__} import {match}"
    if match == name:
        return f"{name} is a toolbox function: import it first, with `{line}`."
    return (
        f"Did you mean `{match}`? It is a toolbox function: import it first, with "
        f"`{line}`."
    )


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


def _field_names(tree: ast.AST) -> set:
    """
    Return the names code can give fields: keyword arguments and strings.

    :param tree: Parsed code.
    :return: Names.
    """
    return {n.arg for n in ast.walk(tree) if isinstance(n, ast.keyword) and n.arg} | {
        n.value
        for n in ast.walk(tree)
        if isinstance(n, ast.Constant) and isinstance(n.value, str)
    }


def _library_name(name: str) -> bool:
    """
    Return whether a loaded toolbox, gnomad, or Hail module defines this name.

    :param name: Attribute name.
    :return: True if a module of these packages has it.
    """
    return any(
        name in vars(module)
        for key, module in list(sys.modules.items())
        if module is not None and key.split(".")[0] in LIBRARIES
    )


def _node_at(node: ast.AST, lines: List[str]) -> Dict[str, int]:
    """
    Say where a node of the parsed code is.

    :param node: Statement or expression.
    :param lines: The code's lines.
    :return: See :func:`_position`.
    """
    return _position(
        lines, node.lineno, node.end_lineno, node.col_offset, node.end_col_offset
    )


def check_code(code: str) -> None:
    """
    Reject code that imports outside the toolbox stack, writes, or touches the session.

    :param code: Python code.
    :return: None.
    :raises CodeRejected: With the reason, and where in the code when it is one
        place.
    """
    lines = code.split("\n")
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        where = f" on line {e.lineno}" if e.lineno else ""
        raise CodeRejected(f"syntax error{where}: {e.msg}", _syntax_at(e)) from e
    fields = _field_names(tree)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = (
                [a.name for a in node.names]
                if isinstance(node, ast.Import)
                else [node.module or ""]
            )
            for name in names:
                if name.split(".")[0] not in ALLOWED_IMPORTS:
                    raise CodeRejected(
                        f"import of {name!r} is not allowed", _node_at(node, lines)
                    )
            for alias in node.names:
                full = (
                    alias.name
                    if isinstance(node, ast.Import)
                    else f"{node.module}.{alias.name}"
                )
                if any(_forbidden(p) or p.startswith("_") for p in full.split(".")):
                    raise CodeRejected(
                        f"import of {full!r} is not allowed", _node_at(node, lines)
                    )
        elif isinstance(node, ast.Name) and node.id in FORBIDDEN_NAMES:
            raise CodeRejected(f"{node.id}() is not allowed", _node_at(node, lines))
        elif isinstance(node, ast.Attribute):
            attr = node.attr
            if _forbidden(attr):
                raise CodeRejected(
                    f".{attr} is not allowed (no writes, exports, or session changes; "
                    "the Hail session is already running)",
                    _node_at(node, lines),
                )
            if attr.startswith("_") and (attr not in fields or _library_name(attr)):
                raise CodeRejected(
                    f".{attr} is not allowed (private names are refused; a field "
                    "starting with _ must be created by this code, with a name the "
                    "libraries do not use)",
                    _node_at(node, lines),
                )
            if isinstance(node.ctx, (ast.Store, ast.Del)):
                raise CodeRejected(
                    f"setting .{attr} is not allowed (code may not change modules or "
                    "objects; use annotate or select for fields)",
                    _node_at(node, lines),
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


def _leaf_count(dtype: hl.HailType) -> int:
    """
    Count the scalar fields of a type, inside structs, tuples, and collections.

    :param dtype: Hail type.
    :return: Number of scalar fields (1 for a scalar).
    """
    if isinstance(dtype, (hl.tstruct, hl.ttuple)):
        return sum(_leaf_count(t) for t in dtype.types)
    if isinstance(dtype, (hl.tarray, hl.tset)):
        return _leaf_count(dtype.element_type)
    if isinstance(dtype, hl.tdict):
        return _leaf_count(dtype.key_type) + _leaf_count(dtype.value_type)
    return 1


def _step(label: str, what: str) -> None:
    """Say what the run is doing, e.g. "Table 2 of 3 (genomes): counting the rows"."""
    _RUNS.set_step(f"{label}: {what}" if label else what[0].upper() + what[1:])


def collect(value: Any, limit: int, label: str = "") -> Any:
    """
    Run the actions needed to turn ``result`` into data.

    :param value: The code's ``result``.
    :param limit: Maximum rows returned per Table.
    :param label: Which part of the result this is, for progress, e.g. "Table 2 of 3
        (genomes)".
    :return: JSON-serializable data.
    """
    if isinstance(value, hl.Table):
        if len(value.key) and _leaf_count(value.row.dtype) <= ONE_PASS_MAX_FIELDS:
            # One pass counts the rows and keeps the first ones in key order (as
            # take() returns them), instead of reading the rows again to count them.
            _step(label, "reading the rows")
            out = value.aggregate(
                hl.struct(
                    n=hl.agg.count(),
                    rows=hl.agg.take(value.row, limit, ordering=value.key),
                )
            )
            n_rows, rows = out.n, out.rows
        else:
            # Unkeyed (e.g. sorted) or wide rows: take() reads only the first rows,
            # and count() only when there are more, decoding none of their fields.
            _step(label, "reading the first rows")
            rows = value.take(limit + 1)
            if len(rows) <= limit:
                n_rows = len(rows)
            else:
                _step(label, "counting the rows")
                n_rows = value.count()
        return {
            "n_rows": n_rows,
            "rows": [to_json(r) for r in rows[:limit]],
            "truncated": n_rows > limit,
        }
    if isinstance(value, hl.expr.Expression):
        _step(label, "computing the result")
        return to_json(hl.eval(value))
    if isinstance(value, dict):
        lazy = [
            k for k, v in value.items() if isinstance(v, (hl.Table, hl.expr.Expression))
        ]
        return {
            str(k): collect(
                v,
                limit,
                (
                    f"Table {lazy.index(k) + 1} of {len(lazy)} ({k})"
                    if k in lazy and len(lazy) > 1
                    else label
                ),
            )
            for k, v in value.items()
        }
    return to_json(value)


@contextlib.contextmanager
def record_reads(paths: List[str]):
    """
    Record every path passed to ``hl.read_table`` while the block runs.

    A table read with no other arguments is read once per process and reused. Hail
    reads a persisted Table back from its temporary directory; those reads are not
    tables the code read, so they are neither recorded nor kept.

    :param paths: List that receives the paths.
    :return: Context manager.
    """
    original = hl.read_table

    def read_table(path, *args, **kwargs):
        if os.path.basename(str(path).rstrip("/")).startswith("persist_"):
            return original(path, *args, **kwargs)
        paths.append(path)
        if args or kwargs:
            return original(path, *args, **kwargs)
        if path not in _TABLES:
            _TABLES[path] = original(path)
        return _TABLES[path]

    hl.read_table = read_table
    try:
        yield
    finally:
        hl.read_table = original


class _ThreadStdout(io.TextIOBase):
    """Standard output that keeps one thread's writes and passes the rest on."""

    def __init__(self, captured: io.StringIO, other: Any) -> None:
        super().__init__()
        self.thread = threading.current_thread()
        self.captured = captured
        self.other = other

    def write(self, text: str) -> int:
        """Write to the capture from the capturing thread, else to the original."""
        if threading.current_thread() is self.thread:
            return self.captured.write(text)
        return self.other.write(text)

    def flush(self) -> None:
        """Flush the original."""
        self.other.flush()


@contextlib.contextmanager
def capture_stdout(captured: io.StringIO):
    """
    Capture what this thread prints while the block runs.

    Unlike contextlib.redirect_stdout, other threads keep printing where they did,
    e.g. the web server logging progress requests during a run.

    :param captured: Buffer that receives the output.
    :return: Context manager.
    """
    original = sys.stdout
    sys.stdout = _ThreadStdout(captured, original)
    try:
        yield
    finally:
        sys.stdout = original


def _cache_path(code: str, limit: int, figure_format: str = "png") -> str:
    """
    Return the cache file for a run.

    :param code: Python code.
    :param limit: Row limit.
    :param figure_format: Image format of the run's figure.
    :return: Path of the cached output.
    """
    key = json.dumps(
        {
            "code": code,
            "limit": limit,
            "figure_format": figure_format,
            "hail": hl.version(),
            "toolbox": metadata.version("gnomad_toolbox"),
            "cache": CACHE_VERSION,
        },
        sort_keys=True,
    )
    digest = hashlib.sha256(key.encode()).hexdigest()
    return os.path.join(cache_dir(), OUTPUTS, f"{digest}.json")


def figure_record(value: Any, figure_format: str) -> Optional[Dict[str, str]]:
    """
    Render the figure a run assigned, for JSON.

    :param value: The code's ``figure``, if any.
    :param figure_format: "png", "svg", or "pdf".
    :return: Dict with 'format' and 'data' (the image, base64-encoded), or None if
        the value is not a matplotlib Figure.
    """
    if not isinstance(value, Figure):
        return None
    data = figure_bytes(value, figure_format)
    return {"format": figure_format, "data": base64.b64encode(data).decode("ascii")}


def _keep_figure(code: str, value: Any) -> None:
    """
    Keep the figure a run drew, for redraw_figure.

    The oldest beyond MAX_KEPT_FIGURES are dropped. Call with _RUN_LOCK held.

    :param code: The run's code.
    :param value: The code's ``figure``, if any.
    """
    if not isinstance(value, Figure):
        return
    _KEPT_FIGURES[code] = value
    _KEPT_FIGURES.move_to_end(code)
    while len(_KEPT_FIGURES) > MAX_KEPT_FIGURES:
        _KEPT_FIGURES.popitem(last=False)


def redraw_figure(code: str, figure_format: str) -> Dict[str, Any]:
    """
    Draw the figure of code that ran before in an image format, e.g. to save it.

    A figure one of the latest runs in this process drew is rendered again at once.
    Otherwise (e.g. the answer came from the cache) the code runs again with
    ``figure_format``; that output is stored like any run's, so the next request is
    quick.

    :param code: Code that assigns ``figure``.
    :param figure_format: "png", "svg", or "pdf".
    :return: Dict with 'ok', and either 'figure' (see figure_record) and 'redrawn'
        ("kept", or the run's cache state), or 'error'.
    :raises ValueError: If the format is not one of FIGURE_FORMATS.
    """
    if figure_format not in FIGURE_FORMATS:
        raise ValueError(
            f"format must be one of {', '.join(FIGURE_FORMATS)}, not "
            f"{figure_format!r}."
        )
    # Rendering sets matplotlib's global style, so it waits for any run.
    with _RUN_LOCK:
        kept = _KEPT_FIGURES.get(code)
        if kept is not None:
            try:
                figure = figure_record(kept, figure_format)
            except Exception as e:  # A failed render is reported, not raised.
                return {"ok": False, "error": _short_error(e)}
            return {"ok": True, "figure": figure, "redrawn": "kept"}
    # The rows are not needed, so the run reads as few as it can.
    run = run_code(code, limit=1, figure_format=figure_format)
    if not run["ok"]:
        return {"ok": False, "error": run["error"]}
    if "figure" not in run:
        return {
            "ok": False,
            "error": "The code does not assign a matplotlib Figure to `figure`.",
        }
    return {"ok": True, "figure": run["figure"], "redrawn": run["cache"]}


def similar_gene_symbols(symbol: str, n: int = 5) -> List[str]:
    """
    Find the gene symbols closest in spelling to one that is not found.

    The symbols are those of the constraint Table, from get_all_gene_constraint: the
    first call in a process reads its local copy of the genes (about a second), or
    the release Table once if that copy is not kept yet (about 30 seconds).

    :param symbol: Gene symbol in any case, e.g. "PCSK99".
    :param n: Most symbols to return. Default is 5.
    :return: Symbols, closest first, e.g. ["PCSK9"]; [] if none is close enough or
        the genes cannot be read.
    """
    if not _GENE_SYMBOLS:
        with _RUN_LOCK:
            if not _GENE_SYMBOLS:
                try:
                    init_hail()
                    genes = get_all_gene_constraint().gene.collect()
                except Exception:  # Suggestions are extra: a failure gives none.
                    return []
                _GENE_SYMBOLS[:] = sorted({g for g in genes if g})
    by_upper = {g.upper(): g for g in _GENE_SYMBOLS}
    asked = symbol.strip().upper()
    matches = difflib.get_close_matches(
        asked, list(by_upper), n=n + 1, cutoff=SIMILAR_SYMBOL_CUTOFF
    )
    return [by_upper[m] for m in matches if m != asked][:n]


def run_code(
    code: str, limit: int = 50, use_cache: bool = True, figure_format: str = "png"
) -> Dict[str, Any]:
    """
    Execute toolbox code and return its result, the code, and provenance.

    :param code: Python code that assigns ``result``, and optionally ``figure``.
    :param limit: Maximum rows returned per Table. Default is 50.
    :param use_cache: Whether to reuse and store outputs of identical earlier runs.
        Default is True.
    :param figure_format: Image format of ``figure``: "png" (default), "svg", or
        "pdf".
    :return: Dict with 'ok', 'code', 'result' or 'error', 'tables_read',
        'toolbox_functions' (with their filter notes), 'runtime_s', and 'cache';
        'figure' (see :func:`figure_record`) if the code assigned one; 'cancelled'
        is true if :func:`cancel` stopped the run, and 'at_scale' (see
        :func:`at_scale`) is there if the run was stopped because a Spark job of it
        would take longer than :func:`max_job_s` allows. A failed run says where:
        'line' of the code (from 1), with 'col' and 'end_col' of the part Python
        points at (characters from 0, end excluded), or 'during' ("result" or
        "figure") if the code ran and the error came when Hail computed ``result``
        or the figure was drawn; and 'hint', a fix for a name the code did not
        define.
    """
    if figure_format not in FIGURE_FORMATS:
        raise ValueError(
            f"figure_format must be one of {', '.join(FIGURE_FORMATS)}, not "
            f"{figure_format!r}."
        )
    out: Dict[str, Any] = {"code": code}
    try:
        check_code(code)
    except CodeRejected as e:
        return {**out, "ok": False, "error": f"rejected: {e}", **e.at}
    out["toolbox_functions"] = notes_for(toolbox_calls(code))

    path = _cache_path(code, limit, figure_format)
    if use_cache:
        try:
            with open(path, encoding="utf-8") as f:
                cached = json.load(f)
        except FileNotFoundError:  # Not stored, or just deleted by clear_cache.
            pass
        else:
            return {**out, **cached, "cache": f"hit (stored {cached['ran_at']})"}

    paths: List[str] = []
    namespace: Dict[str, Any] = {"__name__": "__toolbox_run__", "hl": hl}
    stdout = io.StringIO()
    # One run at a time: the session, read recording, and stdout capture are global.
    ticket = _RUNS.ticket()
    with _RUN_LOCK:
        if not _RUNS.start(ticket):
            return {**out, "ok": False, "cancelled": True, "error": CANCELLED}
        start = time.time()
        stage = "setup"
        try:
            max_s = max_job_s()
            if max_s:
                threading.Thread(
                    target=_watch_time,
                    args=(ticket, max_s),
                    name="watch-run-time",
                    daemon=True,
                ).start()
            _RUNS.set_step("Running the code" if session_alive() else "Starting Hail")
            init_hail()
            _RUNS.set_step("Running the code")
            with record_reads(paths), capture_stdout(stdout):
                stage = "code"
                exec(compile(code, CODE_FILE, "exec"), namespace)  # noqa: S102
                stage = "result"
                data = collect(namespace["result"], limit)
                stage = "figure"
                figure = figure_record(namespace.get("figure"), figure_format)
                _keep_figure(code, namespace.get("figure"))
        except Exception as e:  # Any failure of the code is reported, not raised.
            failed = {
                **out,
                "ok": False,
                "tables_read": sorted(set(paths)),
                "runtime_s": round(time.time() - start, 1),
            }
            long_job = _RUNS.long_job_of(ticket)
            if _RUNS.cancelled(ticket):
                return {**failed, "cancelled": True, "error": CANCELLED}
            if long_job:
                return {
                    **failed,
                    "error": too_long_error(long_job),
                    "at_scale": at_scale(code),
                }
            where = (
                {"during": stage}
                if stage in ("result", "figure")
                else _error_at(e, code.split("\n"))
            )
            hint = _name_hint(e, namespace)
            return {
                **failed,
                "error": _short_error(e),
                **where,
                **({"hint": hint} if hint else {}),
            }
        finally:
            _RUNS.finish()
    record = {
        "ok": True,
        "result": data,
        "stdout": stdout.getvalue()[-MAX_STDOUT:],
        "tables_read": sorted(set(paths)),
        "runtime_s": round(time.time() - start, 1),
        "ran_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "hail_version": hl.version(),
    }
    if figure:
        record["figure"] = figure
    if use_cache:
        _write_atomic(path, record)
    return {**out, **record, "cache": "miss"}


def _spark_job() -> Optional[Dict[str, Any]]:
    """
    Report the Spark stages running now, as one job's progress.

    :return: Dict with 'stages', 'tasks' (partitions to process), 'done', 'running',
        'elapsed_s' (since the first of them was seen), and 'eta_s' (time left at
        the rate so far; None until a task is done); None if no stage is running.
    """
    sc = spark_context()
    if sc is None:
        return None
    try:
        tracker = sc.statusTracker()
        infos = [tracker.getStageInfo(i) for i in tracker.getActiveStageIds()]
    except Exception:  # The tracker is best-effort; no progress is not an error.
        return None
    infos = [i for i in infos if i is not None and i.numTasks]
    if not infos:
        return None
    now = time.time()
    with _RUNS.lock:
        for i in infos:
            _RUNS.stages.setdefault(i.stageId, (now, i.numCompletedTasks))
        seen = [_RUNS.stages[i.stageId] for i in infos]
    tasks = sum(i.numTasks for i in infos)
    done = sum(i.numCompletedTasks for i in infos)
    elapsed = now - min(t for t, _ in seen)
    # The rate counts only the tasks done while watching, so a stage first seen
    # half done does not look instant.
    rate = (done - sum(d for _, d in seen)) / elapsed if elapsed > 0 else 0
    return {
        "stages": len(infos),
        "tasks": tasks,
        "done": done,
        "running": sum(i.numActiveTasks for i in infos),
        "elapsed_s": round(elapsed, 1),
        "eta_s": round((tasks - done) / rate, 1) if rate > 0 else None,
    }


def progress() -> Dict[str, Any]:
    """
    Report what the run holding the session is doing, for a progress bar.

    :return: Dict with 'running', 'waiting' (runs waiting for the session),
        'stopping' (cancelled, or stopped as too long, but not stopped yet),
        'too_long' (stopped because it would take too long here), 'step' (e.g.
        "Starting Hail" or "Table 2 of 3 (genomes): counting the rows"), 'elapsed_s',
        and 'job' (see _spark_job; None between Spark jobs).
    """
    with _RUNS.lock:
        active, waiting, step = _RUNS.active, _RUNS.waiting, _RUNS.step
        started, stopping = _RUNS.started, _RUNS.stopping()
        too_long_now = bool(active) and active == _RUNS.too_long
    return {
        "running": bool(active),
        "waiting": waiting,
        "stopping": stopping,
        "too_long": too_long_now,
        "step": step,
        "elapsed_s": round(time.time() - started, 1) if active else None,
        "job": _spark_job() if active else None,
    }


def cancel() -> Dict[str, Any]:
    """
    Cancel the run holding the session and the runs waiting for it.

    Spark cancels the run's jobs, and every job it starts until it ends, so its code
    fails fast and the next run starts. Work outside Spark jobs (starting Hail,
    reading table metadata) finishes first.

    :return: Dict with 'cancelled': whether a run was running or waiting.
    """
    with _RUNS.lock:
        if not _RUNS.active and not _RUNS.waiting:
            return {"cancelled": False}
        _RUNS.cancel_upto = _RUNS.issued
    _start_stopping()
    return {"cancelled": True}


def _start_stopping() -> None:
    """Start cancelling the Spark jobs of a stopped run, unless that has started."""
    with _RUNS.lock:
        if _RUNS.watching:
            return
        _RUNS.watching = True
    threading.Thread(target=_stop_jobs, name="cancel-hail-jobs", daemon=True).start()


def _stop_jobs() -> None:
    """Cancel Spark jobs until no stopped run holds the session."""
    while True:
        # Stop watching under the same lock as the check, so a stop that comes in
        # meanwhile either is seen here or starts a new watcher.
        with _RUNS.lock:
            if not _RUNS.stopping():
                _RUNS.watching = False
                return
        try:
            sc = spark_context()
            if sc is not None:
                sc.cancelAllJobs()
        except Exception:  # A session that cannot cancel jobs has nothing to stop.
            with _RUNS.lock:
                _RUNS.watching = False
            return
        time.sleep(CANCEL_EVERY_S)


def max_job_s() -> Optional[float]:
    """
    Return how much longer a run's Spark job may need before the run is stopped.

    :return: Seconds, from ``$GNOMAD_TOOLBOX_MAX_MINUTES`` (default MAX_MINUTES); None
        if that is 0 or less, which turns the check off.
    :raises ValueError: If the variable is not a number.
    """
    value = os.environ.get(MAX_MINUTES_VAR, "").strip()
    try:
        minutes = float(value) if value else MAX_MINUTES
    except ValueError as e:
        raise ValueError(
            f"{MAX_MINUTES_VAR} must be a number of minutes (0 turns the check off), "
            f"not {value!r}."
        ) from e
    return minutes * 60 if minutes > 0 else None


def too_long(job: Optional[Dict[str, Any]], max_s: Optional[float]) -> bool:
    """
    Return whether a Spark job is estimated to need more than `max_s` seconds more.

    The estimate is trusted only after the job has run for ESTIMATE_AFTER_S, as its
    first tasks are slower (the JVM warms up, and table metadata is read).

    :param job: Progress of the running job (see _spark_job); None between jobs.
    :param max_s: Most time left allowed, in seconds; None for no limit.
    :return: True if the run should be stopped.
    """
    return bool(
        max_s
        and job
        and job["elapsed_s"] >= ESTIMATE_AFTER_S
        and job["eta_s"] is not None
        and job["eta_s"] > max_s
    )


def _watch_time(ticket: int, max_s: float) -> None:
    """
    Stop a run once a Spark job of it is estimated to need more than `max_s` more.

    Only this run is stopped; runs waiting for the session start after it.

    :param ticket: The run's ticket.
    :param max_s: Most time left allowed, in seconds.
    :return: None.
    """
    while True:
        time.sleep(CHECK_EVERY_S)
        with _RUNS.lock:
            if _RUNS.active != ticket:
                return
        job = _spark_job()
        if not too_long(job, max_s):
            continue
        with _RUNS.lock:
            # The run may have ended, and the job be the next run's.
            if _RUNS.active != ticket:
                return
            _RUNS.too_long, _RUNS.long_job = ticket, dict(job)
            _RUNS.step = (
                f"Stopping: this would take about {job['eta_s'] / 60:,.0f} more "
                "minutes here; it needs a cluster."
            )
        _start_stopping()
        return


def too_long_error(job: Dict[str, Any]) -> str:
    """
    Explain why a run was stopped as too long for this machine.

    :param job: Progress of the Spark job when it was stopped (see _spark_job).
    :return: Error text.
    """
    return (
        f"Stopped: this code would take about {job['eta_s'] / 60:,.0f} more minutes "
        f"on this machine (its Spark job had done {job['done']:,} of "
        f"{job['tasks']:,} tasks in {job['elapsed_s']:,.0f} s). Code that reads this "
        "much of a release table is work for a cluster: run the same code on "
        "Dataproc or with Hail Query-on-Batch; `at_scale` has the script and the "
        f"steps. {MAX_MINUTES_VAR}=0 turns this check off."
    )


def cluster_script(code: str) -> str:
    """
    Make a script that runs toolbox code on a Hail cluster and writes its result.

    :param code: Toolbox code that assigns ``result``, as run here.
    :return: Python script that starts the cluster's Hail session, runs the code
        unchanged, and writes ``result`` with
        :func:`gnomad_toolbox.at_scale.common.save_result`.
    """
    return CLUSTER_SCRIPT.replace("{code}", code.strip())


def at_scale(code: str) -> Dict[str, Any]:
    """
    Say how to run code on a cluster instead of this machine.

    :param code: Toolbox code that assigns ``result``.
    :return: Dict with 'script' (see :func:`cluster_script`) and the steps and links
        of RUNNING_AT_SCALE.
    """
    return {"script": cluster_script(code), **RUNNING_AT_SCALE}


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


def _disk_use(path: str) -> Tuple[int, int, float]:
    """
    Measure a file, or a directory and everything in it.

    :param path: File or directory.
    :return: Bytes it takes on disk, its number of files, and when it last changed
        (the latest change of it or anything in it).
    """
    paths = [path]
    if os.path.isdir(path) and not os.path.islink(path):
        for root, dirs, names in os.walk(path):
            paths += [os.path.join(root, n) for n in dirs + names]
    size = files = 0
    latest = 0.0
    for p in paths:
        try:
            st = os.lstat(p)
        except FileNotFoundError:  # Deleted meanwhile, e.g. by a run.
            continue
        latest = max(latest, st.st_mtime)
        if not stat.S_ISDIR(st.st_mode):
            size += getattr(st, "st_blocks", 0) * 512 or st.st_size
            files += 1
    return size, files, latest


def _answer_files() -> List[str]:
    """
    List the outputs run_code stored.

    :return: Their paths.
    """
    root = os.path.join(cache_dir(), OUTPUTS)
    if not os.path.isdir(root):
        return []
    return [os.path.join(root, n) for n in os.listdir(root) if n.endswith(".json")]


def _tmp_entries() -> List[str]:
    """
    List the entries of Hail's temporary directory, each deleted whole or kept whole.

    :return: Paths: each entry, with a shared directory's entries in place of it.
    """
    root = os.path.join(cache_dir(), HAIL_TMP)
    if not os.path.isdir(root):
        return []
    entries = []
    for name in os.listdir(root):
        path = os.path.join(root, name)
        if name in SHARED_TMP_DIRS and os.path.isdir(path):
            entries += [os.path.join(path, n) for n in os.listdir(path)]
        else:
            entries.append(path)
    return entries


def _total(measured: List[Tuple[str, Tuple[int, int, float]]]) -> Dict[str, int]:
    """
    Add up measured paths.

    :param measured: Paths with their _disk_use.
    :return: Dict with 'bytes' and 'files'.
    """
    return {
        "bytes": sum(use[0] for _, use in measured),
        "files": sum(use[1] for _, use in measured),
    }


def cache_usage() -> Dict[str, Any]:
    """
    Measure what the cache directory holds.

    :return: Dict with 'dir', and the 'bytes' on disk and 'files' of each of
        'answers' (the outputs run_code stored, which answer an identical run at
        once), 'hail_tmp' (Hail's temporary files), and 'kept' (the rest, which
        clear_cache keeps: local copies of reference tables and Hail's log).
    """
    root = cache_dir()
    answers = set(_answer_files())
    parts: Dict[str, List[Tuple[str, Tuple[int, int, float]]]] = {
        "answers": [],
        "hail_tmp": [],
        "kept": [],
    }
    for name in os.listdir(root):
        path = os.path.join(root, name)
        inside = [path]
        if name == OUTPUTS and os.path.isdir(path):
            inside = [os.path.join(path, n) for n in os.listdir(path)]
        for p in inside:
            part = (
                "answers"
                if p in answers
                else "hail_tmp" if name == HAIL_TMP else "kept"
            )
            parts[part].append((p, _disk_use(p)))
    return {"dir": root, **{part: _total(m) for part, m in parts.items()}}


def clear_cache() -> Dict[str, Any]:
    """
    Delete the outputs run_code stored and Hail's leftover temporary files.

    Local copies of reference tables and Hail's log are kept: the copies never change
    and save reading the bucket again, and the log explains failures. Hail's
    temporary files changed in the last KEEP_TMP_S seconds are kept too, as another
    process sharing the cache directory may be using them. Nothing is deleted while
    a run in this process holds the session.

    :return: Dict with 'ok'; then 'answers' and 'hail_tmp', the 'bytes' and 'files'
        deleted, and 'kept_tmp', those of the temporary files kept; or 'error', if a
        run holds the session.
    """
    if not _RUN_LOCK.acquire(blocking=False):
        return {
            "ok": False,
            "error": "A question is running. Clear the cache once it has finished.",
        }
    try:
        cutoff = time.time() - KEEP_TMP_S
        old, recent = [], []
        for path in _tmp_entries():
            use = _disk_use(path)
            (recent if use[2] > cutoff else old).append((path, use))
        answers = [(p, _disk_use(p)) for p in _answer_files()]
        for path, _ in answers + old:
            if os.path.isdir(path) and not os.path.islink(path):
                shutil.rmtree(path, ignore_errors=True)
            else:
                with contextlib.suppress(FileNotFoundError):
                    os.remove(path)
        return {
            "ok": True,
            "answers": _total(answers),
            "hail_tmp": _total(old),
            "kept_tmp": _total(recent),
        }
    finally:
        _RUN_LOCK.release()


def run_code_from_file(
    path: str, limit: int = 50, figure_format: str = "png"
) -> Dict[str, Any]:
    """
    Run toolbox code stored in a file.

    :param path: Python file.
    :param limit: Maximum rows returned per Table.
    :param figure_format: Image format of the code's ``figure``, if it has one.
    :return: See :func:`run_code`.
    """
    with open(path, encoding="utf-8") as f:
        return run_code(f.read(), limit=limit, figure_format=figure_format)
