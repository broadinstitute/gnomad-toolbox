"""
Grade Hail code written against the gnomAD release tables, offline and without Java.

The reply's Python code block runs against stand-in Hail Tables that have the exact
schemas and globals of the public v4.1.1 exomes/genomes and v4.1 joint release HTs
(``tests/fixtures/public``). Hail builds its query plan in Python, so a wrong field
name, wrong nesting, or a type error fails just as it would on the real table, with
Hail's own error message, and no JVM is needed. A small interpreter then runs the
query plan on synthetic rows taken from the question's test cases, so the grade
depends on what the code computes, not on how it is written.

Limits: only the IR nodes and functions in ``_EVAL``, ``_FUNCTIONS`` and
``_TYPED_FUNCTIONS`` are interpreted (anything else is reported as ungradable, not
wrong); actions such as ``count()`` or ``collect()`` cannot run; and the rows are
synthetic, so the grade says nothing about the code's performance on the real tables.

Usage (reads ``{"question": {...}, "reply": "..."}`` as JSON on stdin)::

    python -I evals/hail_grade.py < payload.json
"""

import ast
import bisect
import contextlib
import copy
import functools
import gzip
import io
import itertools
import json
import logging
import math
import operator
import os
import re
import sys
from typing import Any, Callable, Dict, Iterator, List, Optional, Tuple

import hail as hl
from hail import ir
from hail.backend.backend import Backend
from hail.context import HailContext
from hail.utils.java import Env

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIXTURES = os.path.join(ROOT, "tests", "fixtures", "public")
QUESTIONS_PATH = os.path.join(ROOT, "evals", "hail_questions.json")
PYTHON_TAGS = ("python", "python3", "py")
SCALA_SIMPLE = {
    "Int32": "int32",
    "Int64": "int64",
    "Float32": "float32",
    "Float64": "float64",
    "String": "str",
    "Boolean": "bool",
    "Call": "call",
}
SCALA_OPEN = {
    "Array": ("array<", ">"),
    "Set": ("set<", ">"),
    "Dict": ("dict<", ">"),
    "Interval": ("interval<", ">"),
    "Tuple": ("tuple(", ")"),
}
POSITION_SCALE = {"k": 1_000, "m": 1_000_000}
# Body of a locus interval string: CHR, CHR1-CHR2, CHR:POS1-POS2 or CHR1:POS1-CHR2:POS2.
LOCUS_INTERVAL_RE = re.compile(
    r"(?P<c1>[^:\-]+)(?::(?P<p1>[^:\-]+))?(?:-(?:(?P<c2>[^:\-]+):)?(?P<p2>[^:\-]+))?"
)


class Unsupported(Exception):
    """The interpreter does not implement an IR node or function."""


class HailRuntimeError(Exception):
    """An error Hail would raise at run time (missing dict key, index out of range)."""


class InvalidBounds(HailRuntimeError):
    """A locus outside its reference genome, or an interval with start after end."""


class _NoJVMBackend(Backend):
    """Backend that lets Hail build and type-check query plans but never runs them."""

    def __init__(self):
        super().__init__()
        self._flags: Dict[str, str] = {}
        self._functions: set = set()

    def validate_file(self, uri):
        pass

    def stop(self):
        pass

    def _rpc(self, action, payload):
        raise RuntimeError(
            f"{action} needs a JVM: actions such as count(), collect(), show(), "
            "and hl.eval on row fields cannot run in the grader"
        )

    def add_sequence(self, name, fasta_file, index_file):
        pass

    def remove_sequence(self, name):
        pass

    def add_liftover(self, name, chain_file, dest_reference_genome):
        pass

    def remove_liftover(self, name, dest_reference_genome):
        pass

    @property
    def logger(self):
        return logging.getLogger("hail")

    @property
    def fs(self):
        raise RuntimeError("no file system in the grader")

    def register_ir_function(self, name, *args):
        self._functions.add(name)

    def _is_registered_ir_function_name(self, name):
        return name in self._functions

    def persist_expression(self, expr):
        return expr

    def set_flags(self, **flags):
        self._flags.update(flags)

    def get_flags(self, *flags):
        return {k: self._flags[k] for k in flags if k in self._flags}

    @property
    def requires_lowering(self):
        return False


def init_hail() -> None:
    """Initialize Hail with the no-JVM backend (once per process)."""
    if Env._hc is None:
        HailContext.create(
            log=os.devnull,
            quiet=True,
            append=False,
            tmpdir=os.environ.get("TMPDIR", "/tmp"),
            local_tmpdir=os.environ.get("TMPDIR", "/tmp"),
            default_reference="GRCh38",
            global_seed=0,
            backend=_NoJVMBackend(),
        )


@functools.lru_cache(maxsize=None)
def load_spec() -> Dict[str, Any]:
    """
    Load evals/hail_questions.json (tables and questions).

    :return: Parsed JSON.
    """
    with open(QUESTIONS_PATH, encoding="utf-8") as f:
        return json.load(f)


def load_hail_questions() -> List[Dict[str, Any]]:
    """
    Load the Hail code-writing questions.

    :return: List of question dictionaries.
    """
    return load_spec()["questions"]


def table_info(table: str) -> Dict[str, str]:
    """
    Describe a release HT: fixture file stem, public path, and label for prompts.

    :param table: 'exomes', 'genomes', or 'joint'.
    :return: Dict with 'name', 'path', and 'label'.
    """
    return load_spec()["tables"][table]


def scala_to_python_type(s: str) -> str:
    """
    Convert a Hail type string from table metadata (Scala syntax) to Python syntax.

    :param s: Type such as ``Struct{a:Array[Int32],b:Locus(GRCh38)}``.
    :return: Type such as ``struct{a:array<int32>,b:locus<GRCh38>}``.
    """
    toks = re.findall(r"\w+|[{}\[\](),:]", s)
    out, closers, i = [], [], 0
    while i < len(toks):
        t = toks[i]
        nxt = toks[i + 1] if i + 1 < len(toks) else ""
        if nxt == ":":
            out.append(t)
        elif t in SCALA_OPEN and nxt == "[":
            out.append(SCALA_OPEN[t][0])
            closers.append(SCALA_OPEN[t][1])
            i += 1
        elif t == "]":
            out.append(closers.pop())
        elif t == "Struct" and nxt == "{":
            out.append("struct")
        elif t == "Locus" and nxt == "(":
            out.append(f"locus<{toks[i + 2]}>")
            i += 3
        else:
            out.append(SCALA_SIMPLE.get(t, t))
        i += 1
    return "".join(out)


@functools.lru_cache(maxsize=None)
def table_type(table: str) -> hl.ttable:
    """
    Read the type of a release HT from its recorded metadata.

    :param table: 'exomes', 'genomes', or 'joint'.
    :return: Hail table type.
    """
    path = os.path.join(FIXTURES, f"{table_info(table)['name']}.metadata.json.gz")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        spec = json.load(f)["table_type"]
    m = re.match(r"^Table\{global:(.*),key:\[(.*?)\],row:(.*)\}$", spec)
    globals_type, key, row_type = m.groups()
    init_hail()
    return hl.ttable(
        hl.dtype(scala_to_python_type(globals_type)),
        hl.dtype(scala_to_python_type(row_type)),
        key.split(","),
    )


def release_table(table: str) -> hl.Table:
    """
    Build a stand-in for a release HT: real schema, no data, no JVM.

    :param table: 'exomes', 'genomes', or 'joint'.
    :return: Hail Table whose query plans can be built but not run.
    """
    init_hail()
    reader = ir.TableNativeReader(table_info(table)["path"], None, False)
    return hl.Table(ir.TableRead(reader, _assert_type=table_type(table)))


def _from_json(value: Any, dtype: hl.HailType) -> Any:
    """
    Convert decoded globals or test-case JSON to interpreter values.

    :param value: JSON value. Dicts may be lists of {key, value} entries.
    :param dtype: Hail type of the value.
    :return: Python value (dict, list, frozenset, tuple, or scalar).
    """
    if value is None:
        return None
    if isinstance(dtype, hl.tstruct):
        unknown = set(value) - set(dtype)
        if unknown:
            raise ValueError(f"fields {sorted(unknown)} are not in {dtype}")
        return {k: _from_json(v, dtype[k]) for k, v in value.items()}
    if isinstance(dtype, hl.tdict):
        items = (
            value.items()
            if isinstance(value, dict)
            else ((e["key"], e["value"]) for e in value)
        )
        return {
            _from_json(k, dtype.key_type): _from_json(v, dtype.value_type)
            for k, v in items
        }
    if isinstance(dtype, hl.tset):
        return frozenset(_from_json(v, dtype.element_type) for v in value)
    if isinstance(dtype, hl.tarray):
        return [_from_json(v, dtype.element_type) for v in value]
    if isinstance(dtype, hl.ttuple):
        return tuple(_from_json(v, t) for v, t in zip(value, dtype.types))
    if isinstance(dtype, hl.tlocus):  # {"contig": ..., "position": ...}
        return dtype._convert_from_json(value)
    if dtype in (hl.tint32, hl.tint64):
        return int(value)
    if dtype in (hl.tfloat32, hl.tfloat64):
        return float(value)
    return value


@functools.lru_cache(maxsize=None)
def release_globals(table: str) -> Dict[str, Any]:
    """
    Load the real globals of a release HT (decoded from the public bucket).

    :param table: 'exomes', 'genomes', or 'joint'.
    :return: Globals as interpreter values.
    """
    path = os.path.join(FIXTURES, f"{table_info(table)['name']}.globals.json")
    with open(path, encoding="utf-8") as f:
        return _from_json(json.load(f)["globals"], table_type(table).global_type)


def extract_code(reply: str) -> Optional[str]:
    """
    Return the last Python code block of a reply (else the last untagged block).

    :param reply: Model reply.
    :return: Code, or None if the reply has no Python or untagged code block.
    """
    blocks: Dict[str, List[str]] = {"python": [], "untagged": []}
    lang, lines = None, None
    for line in (reply or "").splitlines():
        fence = line.strip().startswith("```")
        if lines is None and fence:
            lang, lines = line.strip()[3:].strip().lower(), []
        elif fence:
            kind = "python" if lang in PYTHON_TAGS else "untagged" if not lang else None
            if kind:
                blocks[kind].append("\n".join(lines) + "\n")
            lang, lines = None, None
        elif lines is not None:
            lines.append(line)
    found = blocks["python"] or blocks["untagged"]
    return found[-1] if found else None


def _short_error(e: BaseException) -> str:
    """
    Format an exception in one line.

    :param e: Exception.
    :return: 'Type: message', whitespace collapsed, at most 300 characters.
    """
    return re.sub(r"\s+", " ", f"{type(e).__name__}: {e}").strip()[:300]


@contextlib.contextmanager
def _stand_in_hail(table: str, read_paths: List[str]) -> Iterator[None]:
    """
    Make hl.read_table return stand-in tables, hl.init a no-op, and hl.eval work on globals.

    :param table: Table of the question, whose globals hl.eval sees.
    :param read_paths: Receives each path passed to hl.read_table.
    :return: Context manager.
    """

    def read_table(path, *args, **kwargs):
        read_paths.append(path)
        for name in ("joint", "genomes", "exomes"):
            if name in path:
                return release_table(name)
        raise FileNotFoundError(f"the grader has no stand-in table for {path}")

    def eval_globals(expr, *args, **kwargs):
        return _to_hail(
            evaluate(expr._ir, {"global": release_globals(table)}), expr.dtype
        )

    saved = {name: getattr(hl, name) for name in ("read_table", "init", "eval")}
    hl.read_table, hl.init, hl.eval = read_table, lambda *a, **k: None, eval_globals
    try:
        yield
    finally:
        for name, value in saved.items():
            setattr(hl, name, value)


def run_code(
    code: str, table: str
) -> Tuple[Optional[hl.Table], Optional[str], List[str]]:
    """
    Run reply code with ``ht`` bound to the stand-in table.

    Top-level bare calls (``result.show()``, ``print(...)``, ``hl.init()``) are
    dropped first, since they cannot change ``result``.

    :param code: Python code.
    :param table: 'exomes', 'genomes', or 'joint'.
    :return: Tuple of (result table or None, error or None, paths read).
    :raises Unsupported: If the code needs something the interpreter lacks.
    """
    read_paths: List[str] = []
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        return None, _short_error(e), read_paths
    tree.body = [
        s
        for s in tree.body
        if not (isinstance(s, ast.Expr) and isinstance(s.value, ast.Call))
    ]
    namespace = {"__name__": "__hail_eval__", "hl": hl, "ht": release_table(table)}
    try:
        with (
            _stand_in_hail(table, read_paths),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            exec(compile(tree, "<reply>", "exec"), namespace)  # noqa: S102
    except Unsupported:  # A limit of the grader (e.g. in hl.eval), not of the code.
        raise
    except (Exception, SystemExit) as e:  # Any failure of the reply's code is a grade.
        return None, _short_error(e), read_paths
    result = namespace.get("result")
    if not isinstance(result, hl.Table):
        return (
            None,
            f"`result` is {type(result).__name__}, not a Hail Table",
            read_paths,
        )
    return result, None, read_paths


# --- Interpreter -------------------------------------------------------------------


def _py(value: Any) -> Any:
    """
    Convert a Python value stored in a Hail Literal to an interpreter value.

    :param value: Literal value.
    :return: Interpreter value.
    """
    if isinstance(value, hl.Struct):
        return {k: _py(v) for k, v in value.items()}
    if isinstance(value, (set, frozenset)):
        return frozenset(_py(v) for v in value)
    if isinstance(value, list):
        return [_py(v) for v in value]
    if isinstance(value, tuple):
        return tuple(_py(v) for v in value)
    if isinstance(value, dict):
        return {_py(k): _py(v) for k, v in value.items()}
    return value


def _to_hail(value: Any, dtype: hl.HailType) -> Any:
    """
    Convert an interpreter value to what hl.eval returns (structs as hl.Struct).

    :param value: Interpreter value.
    :param dtype: Its Hail type.
    :return: Python value as hl.eval gives it.
    """
    if value is None:
        return None
    if isinstance(dtype, hl.tstruct):
        return hl.Struct(**{k: _to_hail(value[k], t) for k, t in dtype.items()})
    if isinstance(dtype, hl.ttuple):
        return tuple(_to_hail(v, t) for v, t in zip(value, dtype.types))
    if isinstance(dtype, hl.tarray):
        return [_to_hail(v, dtype.element_type) for v in value]
    if isinstance(dtype, hl.tset):
        return {_to_hail(v, dtype.element_type) for v in value}
    if isinstance(dtype, hl.tdict):
        return {
            _to_hail(k, dtype.key_type): _to_hail(v, dtype.value_type)
            for k, v in value.items()
        }
    return value


def _seq(value: Any) -> Optional[list]:
    """
    Iterate a container in Hail's order (sets and dict keys sorted).

    :param value: List, set, dict, or None.
    :return: List, or None if missing.
    """
    if value is None or isinstance(value, itertools.count):
        return value
    if isinstance(value, (set, frozenset)):
        return sorted(value, key=lambda v: (v is None, v))
    if isinstance(value, dict):
        return sorted(value.items(), key=lambda kv: (kv[0] is None, kv[0]))
    return list(value)


def _strict(f: Callable) -> Callable:
    """
    Wrap a function so that it returns missing if any argument is missing.

    :param f: Function of non-missing values.
    :return: Missing-propagating function.
    """

    def g(*args):
        return None if any(a is None for a in args) else f(*args)

    return g


def _land(a, b):
    """Hail's three-valued AND."""
    if a is False or b is False:
        return False
    return None if a is None or b is None else True


def _lor(a, b):
    """Hail's three-valued OR."""
    if a is True or b is True:
        return True
    return None if a is None or b is None else False


def _index_array(a, i, *rest):
    """Array indexing with Hail's negative indices and bounds error."""
    if a is None or i is None:
        return None
    if not -len(a) <= i < len(a):
        raise HailRuntimeError(f"array index {i} out of bounds for length {len(a)}")
    return a[i]


def _index(c, k, *rest):
    """Look up a dict key (failing as Hail does if absent) or index a string."""
    if c is None or k is None:
        return None
    if isinstance(c, dict):
        if k not in c:
            raise HailRuntimeError(f"key {k!r} not found in dictionary")
        return c[k]
    return _index_array(c, k)


def _get(d, k, default=None):
    """dict.get with Hail's missing semantics."""
    return None if d is None else d.get(k, default)


def _contains(c, x):
    """Membership in a set, array, dict (keys), or string, or a point in an interval."""
    if isinstance(c, hl.Interval):
        return _in_interval(c, x)
    return None if c is None else x in c


def _is_nan(v: Any) -> bool:
    """Whether a value is a float NaN."""
    return isinstance(v, float) and math.isnan(v)


def _extreme(pick: Callable) -> Callable:
    """
    Hail's max/min: of one collection (missing if empty or any element missing) or of two values.

    NaN wins, as in Hail.

    :param pick: Python max or min.
    :return: Missing-propagating function.
    """

    def f(*args):
        values = list(_seq(args[0])) if len(args) == 1 and args[0] is not None else args
        if args[0] is None or not values or any(v is None for v in values):
            return None
        return math.nan if any(_is_nan(v) for v in values) else pick(values)

    return f


def _extreme_ignore_missing(pick: Callable) -> Callable:
    """
    Hail's two-value max/min with filter_missing=True (the default). NaN wins.

    :param pick: Python max or min.
    :return: Function returning the non-missing value if only one is missing.
    """

    def f(a, b):
        if a is None or b is None:
            return b if a is None else a
        return math.nan if _is_nan(a) or _is_nan(b) else pick(a, b)

    return f


def _ignore_nan(f: Callable) -> Callable:
    """
    Hail's nanmax/nanmin: a max/min function that skips NaN (NaN only if all are NaN).

    :param f: Function from ``_extreme`` or ``_extreme_ignore_missing``.
    :return: Function of one collection or two values.
    """

    def g(*args):
        if len(args) == 1:
            values = _seq(args[0])
            if values is None:
                return f(None)
            kept = [v for v in values if not _is_nan(v)]
            return f(kept) if kept or not values else math.nan
        a, b = args
        return b if _is_nan(a) else a if _is_nan(b) else f(a, b)

    return g


def _arg_extreme(sign: int, unique: bool) -> Callable:
    """
    Hail's argmax/argmin: first index of the extreme, ignoring missing elements.

    :param sign: 1 for argmax, -1 for argmin.
    :param unique: Return missing on ties (hl.argmax(..., unique=True)).
    :return: Function of an array.
    """

    def f(a):
        values = [(sign * v, i) for i, v in enumerate(_seq(a) or []) if v is not None]
        if not values:
            return None
        top = max(v for v, _ in values)
        hits = [i for v, i in values if v == top]
        return None if unique and len(hits) > 1 else hits[0]

    return f


@functools.lru_cache(maxsize=None)
def _contig_order(rg_name: str) -> Dict[str, int]:
    """
    Map each contig of a reference genome to its index in the genome's contig order.

    :param rg_name: Reference genome name.
    :return: Dict of contig to index.
    """
    return {c: i for i, c in enumerate(hl.get_reference(rg_name).contigs)}


def _point_key(point: Any) -> Any:
    """
    Sort key for an interval point, ordering loci as Hail does (contig order, position).

    :param point: Locus, struct (dict or hl.Struct) of key fields, or scalar.
    :return: Comparable key.
    """
    if isinstance(point, hl.Locus):
        rg = point.reference_genome.name
        return (_contig_order(rg)[point.contig], point.position)
    if isinstance(point, (dict, hl.Struct)):
        return tuple(_point_key(v) for v in point.values())
    return point


def _in_interval(interval: Optional[hl.Interval], point: Any) -> Optional[bool]:
    """
    Whether an interval contains a point, as Hail's ``contains``.

    :param interval: Interval, or None if missing.
    :param point: Point of the interval's point type, or None if missing.
    :return: Whether the point is inside, or None if either is missing.
    """
    if interval is None or point is None:
        return None
    p, lo, hi = _point_key(point), _point_key(interval.start), _point_key(interval.end)
    return (lo <= p if interval.includes_start else lo < p) and (
        p <= hi if interval.includes_end else p < hi
    )


def _in_par(locus: hl.Locus) -> bool:
    """
    Whether a locus is in a pseudoautosomal region of its reference genome.

    :param locus: Locus.
    :return: True if inside one of the reference genome's PAR intervals.
    """
    return any(_in_interval(iv, locus) for iv in locus.reference_genome.par)


def _check_locus(contig: str, position: int, rg: hl.ReferenceGenome) -> hl.Locus:
    """
    Build a locus, raising as Hail does if it is not valid for the reference genome.

    :param contig: Contig.
    :param position: 1-based position.
    :param rg: Reference genome.
    :return: Locus.
    """
    if contig not in rg.lengths or not 1 <= position <= rg.lengths[contig]:
        raise InvalidBounds(f"invalid locus {contig}:{position} for {rg.name}")
    return hl.Locus(contig, position, rg)


def _check_interval(
    start: hl.Locus, end: hl.Locus, includes_start: bool, includes_end: bool
) -> hl.Interval:
    """
    Build a locus interval, raising as Hail does if its start is after its end.

    :param start: Start locus.
    :param end: End locus.
    :param includes_start: Whether the start is included.
    :param includes_end: Whether the end is included.
    :return: Interval (empty if start equals end and an end is excluded).
    """
    if _point_key(start) > _point_key(end):
        raise InvalidBounds(f"interval start {start} is after its end {end}")
    return hl.Interval(start, end, includes_start, includes_end)


def _parse_position(text: str, length: int) -> Tuple[int, bool]:
    """
    Parse a POS field of a locus interval string ('start', 'end', '1.6K', '29M', ...).

    :param text: POS field.
    :param length: Length of the position's contig, which 'end' stands for.
    :return: Tuple of (position, whether the field was 'end').
    """
    t = text.lower()
    if t in ("start", "end"):
        return (1, False) if t == "start" else (length, True)
    scale = POSITION_SCALE.get(t[-1:], 1)
    try:
        return round(float(t[:-1] if scale > 1 else t) * scale), False
    except ValueError:
        raise HailRuntimeError(f"invalid position {text!r}") from None


def _parse_locus_interval(s: str, rg: hl.ReferenceGenome) -> hl.Interval:
    """
    Parse a locus interval string with the grammar of ``hl.parse_locus_interval``.

    'CHR' is the whole contig and 'CHR1-CHR2' whole contigs; an 'end' position or a
    whole contig includes its end, other intervals are [start, end) unless the
    string is bracketed with '[', '(', ']' or ')'. Syntax errors and unknown contigs
    raise HailRuntimeError; invalid positions and a start after the end raise InvalidBounds.

    :param s: String such as 'chrX', 'chrX:1M-2M', or '[chr1:100-chr2:200]'.
    :param rg: Reference genome.
    :return: Interval of loci.
    """
    left = s[0] if s[:1] in ("[", "(") else ""
    right = s[-1] if s[-1:] in ("]", ")") else ""
    m = LOCUS_INTERVAL_RE.fullmatch(s[len(left) : len(s) - len(right)])
    if m is None or (m["p1"] is not None and m["p2"] is None):
        raise HailRuntimeError(f"invalid locus interval {s!r}")
    whole_contigs = m["p1"] is None
    c1 = m["c1"]
    c2 = (m["p2"] if whole_contigs else m["c2"]) or c1
    for contig in (c1, c2):
        if contig not in rg.lengths:
            raise HailRuntimeError(f"invalid locus interval {s!r}: no contig {contig}")
    if whole_contigs:
        start, end, includes_end = 1, rg.lengths[c2], True
    else:
        start = _parse_position(m["p1"], rg.lengths[c1])[0]
        end, includes_end = _parse_position(m["p2"], rg.lengths[c2])
    return _check_interval(
        _check_locus(c1, start, rg),
        _check_locus(c2, end, rg),
        left != "(",
        right == "]" if right else includes_end,
    )


def _locus(rtype: hl.tlocus, *args) -> Optional[hl.Locus]:
    """Hail's ``Locus`` function, used by hl.locus and hl.parse_locus."""
    if any(a is None for a in args):
        return None
    if len(args) == 1:
        contig, _, position = args[0].rpartition(":")
        if not position.isdigit():
            raise HailRuntimeError(f"invalid locus {args[0]!r}")
        args = (contig, int(position))
    return _check_locus(*args, rtype.reference_genome)


def _locus_interval(rtype: hl.tinterval, *args) -> Optional[hl.Interval]:
    """Hail's ``LocusInterval``: ``hl.parse_locus_interval`` or ``hl.locus_interval``."""
    *values, invalid_missing = args
    if any(v is None for v in values):
        return None
    rg = rtype.point_type.reference_genome
    try:
        if len(values) == 1:
            return _parse_locus_interval(values[0], rg)
        contig, start, end, includes_start, includes_end = values
        return _check_interval(
            _check_locus(contig, start, rg),
            _check_locus(contig, end, rg),
            includes_start,
            includes_end,
        )
    except InvalidBounds:
        if invalid_missing:
            return None
        raise


def _locus_alleles(rtype: hl.tstruct, s: Optional[str]) -> Optional[Dict[str, Any]]:
    """Hail's ``LocusAlleles``: ``hl.parse_variant``, e.g. 'chr1:100:A:T,G'."""
    if s is None:
        return None
    parts = s.split(":")
    if len(parts) < 4 or not parts[-3].isdigit():
        raise HailRuntimeError(f"invalid variant {s!r}")
    contig, position, ref, alts = ":".join(parts[:-3]), parts[-3], *parts[-2:]
    locus = _check_locus(contig, int(position), rtype["locus"].reference_genome)
    return {"locus": locus, "alleles": [ref, *alts.split(",")]}


def _interval(rtype: hl.tinterval, *args) -> Optional[hl.Interval]:
    """Hail's ``Interval`` function: ``hl.interval(start, end, ...)``."""
    if any(a is None for a in args):
        return None
    return hl.Interval(*args, point_type=rtype.point_type)


def _locus_test(test: Callable) -> Callable:
    """
    Wrap a test of (contig kind, in PAR) as a missing-propagating locus function.

    :param test: Function of (kind, in_par), kind being 'x', 'y', 'mt' or 'autosome'.
    :return: Function of a locus, as Hail's locus methods.
    """

    def f(locus):
        if locus is None:
            return None
        rg = locus.reference_genome
        kind = (
            "x"
            if locus.contig in rg.x_contigs
            else (
                "y"
                if locus.contig in rg.y_contigs
                else "mt" if locus.contig in rg.mt_contigs else "autosome"
            )
        )
        return test(kind, _in_par(locus))

    return f


_FUNCTIONS: Dict[str, Callable] = {
    "contig": _strict(lambda locus: locus.contig),
    "position": _strict(lambda locus: locus.position),
    "isAutosomal": _locus_test(lambda kind, par: kind == "autosome"),
    "isAutosomalOrPseudoAutosomal": _locus_test(
        lambda kind, par: kind == "autosome" or (kind in ("x", "y") and par)
    ),
    "inXPar": _locus_test(lambda kind, par: kind == "x" and par),
    "inXNonPar": _locus_test(lambda kind, par: kind == "x" and not par),
    "inYPar": _locus_test(lambda kind, par: kind == "y" and par),
    "inYNonPar": _locus_test(lambda kind, par: kind == "y" and not par),
    "isMitochondrial": _locus_test(lambda kind, par: kind == "mt"),
    "land": _land,
    "lor": _lor,
    "indexArray": _index_array,
    "index": _index,
    "get": _get,
    "contains": _contains,
    "isEmpty": _strict(lambda c: len(c) == 0),
    "toSet": _strict(frozenset),
    "dictToArray": _strict(lambda d: [tuple(kv) for kv in _seq(d)]),
    "keys": _strict(lambda d: [k for k, _ in _seq(d)]),
    "values": _strict(lambda d: [v for _, v in _seq(d)]),
    "keySet": _strict(lambda d: frozenset(d)),
    "toFloat64": _strict(float),
    "toFloat32": _strict(float),
    "toInt32": _strict(int),
    "toInt64": _strict(int),
    "startswith": _strict(lambda s, p: s.startswith(p)),
    "endswith": _strict(lambda s, p: s.endswith(p)),
    "lower": _strict(str.lower),
    "upper": _strict(str.upper),
    "strip": _strict(str.strip),
    "length": _strict(len),
    "str": _strict(str),
    "abs": _strict(abs),
    "max": _extreme(max),
    "min": _extreme(min),
    "max_ignore_missing": _extreme_ignore_missing(max),
    "min_ignore_missing": _extreme_ignore_missing(min),
    "nanmax": _ignore_nan(_extreme(max)),
    "nanmin": _ignore_nan(_extreme(min)),
    "nanmax_ignore_missing": _ignore_nan(_extreme_ignore_missing(max)),
    "nanmin_ignore_missing": _ignore_nan(_extreme_ignore_missing(min)),
    "argmax": _arg_extreme(1, unique=False),
    "argmin": _arg_extreme(-1, unique=False),
    "uniqueMaxIndex": _arg_extreme(1, unique=True),
    "uniqueMinIndex": _arg_extreme(-1, unique=True),
    "pow": _strict(lambda a, b: float(a) ** float(b)),
    "sqrt": _strict(math.sqrt),
    "log10": _strict(math.log10),
    "isnan": _strict(math.isnan),
}
_COMPARE = {
    "==": operator.eq,
    "!=": operator.ne,
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
}
_BINARY = {
    "+": operator.add,
    "-": operator.sub,
    "*": operator.mul,
    "/": operator.truediv,
    "//": operator.floordiv,
    "%": operator.mod,
}
# Functions that also need the node's return type (for its reference genome).
_TYPED_FUNCTIONS: Dict[str, Callable] = {
    "Locus": _locus,
    "LocusInterval": _locus_interval,
    "LocusAlleles": _locus_alleles,
    "Interval": _interval,
}


def _apply(node, env):
    typed = _TYPED_FUNCTIONS.get(node.function)
    f = _FUNCTIONS.get(node.function)
    if typed is None and f is None:
        raise Unsupported(f"Apply {node.function}")
    args = [evaluate(a, env) for a in node.args]
    return typed(node.return_type, *args) if typed else f(*args)


def _compare(node, env):
    l, r = evaluate(node.left, env), evaluate(node.right, env)
    if node.op in ("EQWithNA", "NEQWithNA"):
        return (l == r) if node.op == "EQWithNA" else (l != r)
    if node.op == "Compare":  # -1/0/1, missing sorts last (used by hl.sorted).
        if l is None or r is None:
            return int(l is None) - int(r is None)
        return int(l > r) - int(l < r)
    if node.op not in _COMPARE:
        raise Unsupported(f"comparison {node.op}")
    return None if l is None or r is None else _COMPARE[node.op](l, r)


def _binary(node, env):
    if node.op not in _BINARY:
        raise Unsupported(f"binary op {node.op}")
    l, r = evaluate(node.left, env), evaluate(node.right, env)
    return None if l is None or r is None else _BINARY[node.op](l, r)


def _unary(node, env):
    x = evaluate(node.x, env)
    if x is None:
        return None
    if node.op == "!":
        return not x
    if node.op == "-":
        return -x
    raise Unsupported(f"unary op {node.op}")


def _cast(node, env):
    v = evaluate(node.v, env)
    if v is None:
        return None
    if node._typ in (hl.tfloat32, hl.tfloat64):
        return float(v)
    if node._typ in (hl.tint32, hl.tint64):
        return int(v)
    return v


def _if(node, env):
    c = evaluate(node.cond, env)
    if c is None:
        return None
    return evaluate(node.cnsq if c else node.altr, env)


def _coalesce(node, env):
    for v in node.values:
        x = evaluate(v, env)
        if x is not None:
            return x
    return None


def _insert_fields(node, env):
    old = evaluate(node.old, env)
    if old is None:
        return None
    new = dict(old)
    new.update({k: evaluate(v, env) for k, v in node.fields})
    return new


def _select_fields(node, env):
    old = evaluate(node.old, env)
    return None if old is None else {k: old.get(k) for k in node.fields}


def _stream_map(node, env):
    a = _seq(evaluate(node.a, env))
    if a is None:
        return None
    return [evaluate(node.body, {**env, node.name: x}) for x in a]


def _stream_filter(node, env):
    a = _seq(evaluate(node.a, env))
    if a is None:
        return None
    return [x for x in a if evaluate(node.body, {**env, node.name: x}) is True]


def _stream_flat_map(node, env):
    a = _seq(evaluate(node.a, env))
    if a is None:
        return None
    out = []
    for x in a:
        out += _seq(evaluate(node.body, {**env, node.name: x})) or []
    return out


def _stream_fold(node, env):
    a = _seq(evaluate(node.a, env))
    if a is None:
        return None
    acc = evaluate(node.zero, env)
    for x in a:
        acc = evaluate(node.body, {**env, node.accum_name: acc, node.value_name: x})
    return acc


def _stream_zip(node, env):
    streams = [_seq(evaluate(s, env)) for s in node.streams]
    if any(s is None for s in streams):
        return None
    return [
        evaluate(node.body, {**env, **dict(zip(node.names, values))})
        for values in zip(*streams)
    ]


def _stream_range(node, env):
    start, stop, step = (evaluate(x, env) for x in (node.start, node.stop, node.step))
    return list(range(start, stop, step))


def _array_slice(node, env):
    a = evaluate(node.a, env)
    start, stop, step = (
        evaluate(x, env) if x is not None else None
        for x in (node.start, node.stop, node.step)
    )
    return None if a is None else a[start:stop:step]


def _to_dict(node, env):
    a = _seq(evaluate(node.a, env))
    return None if a is None else {k: v for k, v in a}


def _array_sort(node, env):
    a = _seq(evaluate(node.a, env))
    if a is None:
        return None

    def less(x, y):
        return evaluate(node.compare, {**env, node.l_name: x, node.r_name: y}) is True

    return sorted(
        a, key=functools.cmp_to_key(lambda x, y: -1 if less(x, y) else int(less(y, x)))
    )


def _lower_bound(node, env):
    if node.on_key:
        raise Unsupported("LowerBoundOnOrderedCollection on a dict or set")
    a = _seq(evaluate(node.ordered_collection, env))
    x = evaluate(node.elem, env)
    if a is None or x is None:
        return None
    # Missing values sort last, so the defined ones are a sorted prefix.
    return bisect.bisect_left([v for v in a if v is not None], x)


_EVAL: Dict[str, Callable] = {
    "I32": lambda n, env: n.x,
    "I64": lambda n, env: n.x,
    "F32": lambda n, env: n.x,
    "F64": lambda n, env: n.x,
    "Str": lambda n, env: n.x,
    "TrueIR": lambda n, env: True,
    "FalseIR": lambda n, env: False,
    "NA": lambda n, env: None,
    "Literal": lambda n, env: _py(n.value),
    "EncodedLiteral": lambda n, env: _py(n._value),
    "Ref": lambda n, env: env[n.name],
    "GetField": lambda n, env: (lambda o: None if o is None else o.get(n.name))(
        evaluate(n.o, env)
    ),
    "GetTupleElement": lambda n, env: (lambda o: None if o is None else o[n.idx])(
        evaluate(n.o, env)
    ),
    "MakeStruct": lambda n, env: {k: evaluate(v, env) for k, v in n.fields},
    "MakeArray": lambda n, env: [evaluate(a, env) for a in n.args],
    "MakeTuple": lambda n, env: tuple(evaluate(a, env) for a in n.elements),
    "InsertFields": _insert_fields,
    "SelectFields": _select_fields,
    "Let": lambda n, env: evaluate(n.body, {**env, n.name: evaluate(n.value, env)}),
    "If": _if,
    "Coalesce": _coalesce,
    "IsNA": lambda n, env: evaluate(n.value, env) is None,
    "Cast": _cast,
    "Apply": _apply,
    "ApplyComparisonOp": _compare,
    "ApplyBinaryPrimOp": _binary,
    "ApplyUnaryPrimOp": _unary,
    "ArrayRef": lambda n, env: _index_array(evaluate(n.a, env), evaluate(n.i, env)),
    "ArrayLen": lambda n, env: (lambda a: None if a is None else len(a))(
        evaluate(n.a, env)
    ),
    "ArraySlice": _array_slice,
    "ArraySort": _array_sort,
    "ToArray": lambda n, env: _seq(evaluate(n.a, env)),
    "ToStream": lambda n, env: _seq(evaluate(n.a, env)),
    "CastToArray": lambda n, env: _seq(evaluate(n.a, env)),
    "ToSet": lambda n, env: (lambda a: None if a is None else frozenset(a))(
        _seq(evaluate(n.a, env))
    ),
    "ToDict": _to_dict,
    "LowerBoundOnOrderedCollection": _lower_bound,
    "StreamMap": _stream_map,
    "StreamFilter": _stream_filter,
    "StreamFlatMap": _stream_flat_map,
    "StreamFold": _stream_fold,
    "StreamZip": _stream_zip,
    "StreamRange": _stream_range,
    "StreamIota": lambda n, env: itertools.count(
        evaluate(n.start, env), evaluate(n.step, env)
    ),
    "StreamTake": lambda n, env: (lambda a, k: None if a is None else a[:k])(
        _seq(evaluate(n.a, env)), evaluate(n.n, env)
    ),
}


def evaluate(node: ir.IR, env: Dict[str, Any]) -> Any:
    """
    Evaluate a Hail value IR with Hail's missing-value semantics (None = missing).

    :param node: Value IR.
    :param env: Bound names, e.g. {'row': {...}, 'global': {...}}.
    :return: Value.
    """
    # Look up the class and then its bases (e.g. Hail's TopLevelReference is a Ref).
    for cls in type(node).__mro__:
        f = _EVAL.get(cls.__name__)
        if f is not None:
            return f(node, env)
    raise Unsupported(type(node).__name__)


def evaluate_table(
    tir: ir.TableIR, row: Dict[str, Any], globals_: Dict[str, Any]
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """
    Run a table query plan on a single input row.

    :param tir: Table IR whose source is the stand-in TableRead.
    :param row: Input row.
    :param globals_: Input globals.
    :return: Tuple of (output rows, output globals).
    """
    name = type(tir).__name__
    if name == "TableRead":
        return [row], globals_
    if name in (
        "TableKeyBy",
        "TableOrderBy",
        "TableDistinct",
        "TableRepartition",
        "TableHead",
    ):
        rows, g = evaluate_table(tir.child, row, globals_)
        return (rows[: tir.n] if name == "TableHead" else rows), g
    if not hasattr(tir, "child"):
        raise Unsupported(name)  # e.g. a join with a second table.
    rows, g = evaluate_table(tir.child, row, globals_)
    if name == "TableMapRows":
        return [evaluate(tir.new_row, {"row": r, "global": g}) for r in rows], g
    if name == "TableFilter":
        keep = [evaluate(tir.pred, {"row": r, "global": g}) is True for r in rows]
        return [r for r, k in zip(rows, keep) if k], g
    if name == "TableFilterIntervals":
        fields = list(tir.point_type)
        hits = [
            any(_in_interval(iv, {f: r[f] for f in fields}) for iv in tir.intervals)
            for r in rows
        ]
        return [r for r, hit in zip(rows, hits) if hit == tir.keep], g
    if name == "TableMapGlobals":
        return rows, evaluate(tir.new_globals, {"global": g})
    if name == "TableRename":
        return [{tir.row_map.get(k, k): v for k, v in r.items()} for r in rows], {
            tir.global_map.get(k, k): v for k, v in g.items()
        }
    if name == "TableExplode":
        out = []
        for r in rows:
            parent = r
            for field in tir.path[:-1]:
                parent = parent.get(field) or {}
            for x in _seq(parent.get(tir.path[-1])) or []:
                out.append(_explode_set(r, tir.path, x))
        return out, g
    raise Unsupported(name)


def _explode_set(row: Dict[str, Any], path: List[str], value: Any) -> Dict[str, Any]:
    """
    Copy a row with the field at ``path`` replaced by one exploded element.

    :param row: Row.
    :param path: Field path.
    :param value: Element value.
    :return: New row.
    """
    new = dict(row)
    if len(path) == 1:
        new[path[0]] = value
    else:
        new[path[0]] = _explode_set(row[path[0]], path[1:], value)
    return new


# --- Test cases and grading --------------------------------------------------------


def _index_dict(table: str, prefix: List[str], array: str) -> Dict[str, int]:
    """
    Find the globals dict that indexes a row array (e.g. freq -> freq_index_dict).

    :param table: 'exomes', 'genomes', or 'joint'.
    :param prefix: Struct path above the array, e.g. ['joint'] for joint.freq.
    :param array: Array field name, 'freq' or 'faf'.
    :return: Mapping of key to index.
    """
    g = release_globals(table)
    if prefix:
        g = g[f"{prefix[-1]}_globals"]
    return g[f"{array}_index_dict"]


def _assign(obj: Dict[str, Any], parts: List[str], value: Any, table: str, prefix):
    """
    Set a value in a synthetic row at a path like ``freq[afr_adj].AF``.

    ``name[*]`` sets every element and ``name[key]`` the element at the key's index
    in the matching index dict; arrays are created with the dict's length.

    :param obj: Struct (dict) to update.
    :param parts: Remaining path parts.
    :param value: Value to set.
    :param table: Table of the question.
    :param prefix: Struct path above ``obj``.
    :return: None.
    """
    m = re.match(r"^(\w+)(?:\[(\*|\w+)\])?$", parts[0])
    name, key = m.groups()
    if key is None:
        if len(parts) == 1:
            obj[name] = value
        else:
            _assign(obj.setdefault(name, {}), parts[1:], value, table, prefix + [name])
        return
    index = _index_dict(table, prefix, name)
    arr = obj.setdefault(name, [{} for _ in range(max(index.values()) + 1)])
    targets = range(len(arr)) if key == "*" else [index[key]]
    for i in targets:
        if len(parts) == 1:
            arr[i] = copy.deepcopy(value)
        else:
            _assign(arr[i], parts[1:], value, table, prefix + [name])


def build_row(table: str, spec: Dict[str, Any]) -> Dict[str, Any]:
    """
    Build a synthetic row from a test case.

    Unset fields are missing, except the table's 'defaults' in hail_questions.json:
    fields that are never missing in the release, such as filters (PASS).

    :param table: 'exomes', 'genomes', or 'joint'.
    :param spec: Mapping of path to value, applied in order.
    :return: Row checked against (and converted with) the table's row type.
    """
    row: Dict[str, Any] = {}
    defaults = load_spec()["tables"][table].get("defaults", {})
    for path, value in {**defaults, **spec}.items():
        _assign(row, path.split("."), value, table, [])
    return _from_json(row, table_type(table).row_type)


def _same(got: Any, want: Any) -> bool:
    """
    Compare a computed value with the expected one (floats with tolerance).

    :param got: Computed value.
    :param want: Expected value.
    :return: Whether they match.
    """
    if isinstance(want, bool) or isinstance(got, bool):
        return got is want
    if isinstance(want, float) or isinstance(got, float):
        return got is not None and math.isclose(got, want, rel_tol=1e-6, abs_tol=1e-12)
    return got == want


def check_case(case: Dict[str, Any], rows: List[Dict[str, Any]]) -> List[str]:
    """
    Compare a case's output rows with its expectations.

    :param case: Test case with 'name', optional 'kept' (default true) and 'fields'.
    :param rows: Output rows for the case's input row.
    :return: Failure messages.
    """
    kept, want = bool(rows), case.get("kept", True)
    if kept != want:
        return [f"{case['name']}: expected {'kept' if want else 'dropped'}"]
    failures = []
    for field, value in case.get("fields", {}).items():
        if field not in rows[0]:
            failures.append(f"{case['name']}: result has no field {field!r}")
        elif not _same(rows[0][field], value):
            failures.append(
                f"{case['name']}: {field} = {rows[0][field]!r}, expected {value!r}"
            )
    return failures


def grade_code(question: Dict[str, Any], code: Optional[str]) -> Dict[str, Any]:
    """
    Grade Hail code for one question.

    :param question: Question with 'table' and 'cases'.
    :param code: Python code (None if the reply had no code block).
    :return: Dict with 'correct', 'status' (pass, wrong, error, no_code, or
        ungradable), 'detail', and 'read_paths'.
    """
    if code is None:
        return {"correct": False, "status": "no_code", "detail": "no python code block"}
    try:
        result, error, read_paths = run_code(code, question["table"])
    except Unsupported as e:
        detail = f"grader cannot interpret {e}; check by hand"
        return {"correct": False, "status": "ungradable", "detail": detail}
    out = {"read_paths": read_paths}
    if error:
        return {**out, "correct": False, "status": "error", "detail": error}
    globals_ = release_globals(question["table"])
    failures = []
    for case in question["cases"]:
        row = build_row(question["table"], case["set"])
        try:
            rows, _ = evaluate_table(result._tir, row, globals_)
        except Unsupported as e:
            detail = f"grader cannot interpret {e}; check by hand"
            return {**out, "correct": False, "status": "ungradable", "detail": detail}
        except HailRuntimeError as e:
            failures.append(f"{case['name']}: {e}")
            continue
        failures += check_case(case, rows)
    if failures:
        detail = f"{len(failures)} check(s) failed: " + "; ".join(failures)
        return {**out, "correct": False, "status": "wrong", "detail": detail[:400]}
    detail = f"all {len(question['cases'])} cases pass"
    return {**out, "correct": True, "status": "pass", "detail": detail}


def grade_reply(question: Dict[str, Any], reply: Optional[str]) -> Dict[str, Any]:
    """
    Grade a model reply: extract its last Python block and grade the code.

    :param question: Question dictionary.
    :param reply: Model reply.
    :return: Grade dictionary (see grade_code), plus 'code'.
    """
    code = extract_code(reply or "")
    return {**grade_code(question, code), "code": code}


def main() -> None:
    """Grade one reply read from stdin as JSON and print the grade as JSON."""
    payload = json.load(sys.stdin)
    grade = grade_reply(payload["question"], payload["reply"])
    sys.stdout.write(json.dumps(grade) + "\n")


if __name__ == "__main__":
    main()
