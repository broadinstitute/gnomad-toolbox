"""Offline tests for the assistant's session settings, code runner, and catalogue."""

import ast
import base64
import gzip
import io
import json
import os
import re
import threading
import time
from collections import OrderedDict
from types import SimpleNamespace

import hail as hl
import pytest
from hail import ir
from matplotlib.figure import Figure

from evals.hail_grade import (
    _from_json,
    build_row,
    evaluate_table,
    init_hail,
    release_globals,
    release_table,
    scala_to_python_type,
)
from gnomad_toolbox import plotting
from gnomad_toolbox.assistant import runner, session
from gnomad_toolbox.assistant.functions import (
    FUNCTION_NOTES,
    function_docs,
    list_toolbox_functions,
    toolbox_calls,
)
from gnomad_toolbox.assistant.runner import (
    CANCELLED,
    CodeRejected,
    _Runs,
    cancel,
    capture_stdout,
    check_code,
    collect,
    progress,
    run_code,
    to_json,
)
from gnomad_toolbox.assistant.session import gcs_spark_conf
from gnomad_toolbox.filtering.constraint import (
    _gene_symbol_case,
    get_gene_constraint,
)
from gnomad_toolbox.filtering.frequency import filter_by_max_af
from tests.conftest import PUBLIC

OK_CODE = """import hail as hl
from gnomad_toolbox.filtering.variant import get_single_variant

ht = get_single_variant("chr1-55051215-G-GA", data_type="exomes", version="4.1.1")
result = ht.select(AF=ht.freq[ht.freq_index_dict["adj"]].AF)
"""


def test_gcs_conf_is_unauthenticated_and_uses_the_proxy() -> None:
    """Reads are unauthenticated, and an HTTPS proxy with credentials is passed on."""
    assert gcs_spark_conf({}) == {"spark.hadoop.fs.gs.auth.type": "UNAUTHENTICATED"}
    conf = gcs_spark_conf({"HTTPS_PROXY": "http://u%40x:p@127.0.0.1:8080"})
    assert conf["spark.hadoop.fs.gs.proxy.address"] == "127.0.0.1:8080"
    assert conf["spark.hadoop.fs.gs.proxy.username"] == "u@x"
    assert conf["spark.hadoop.fs.gs.proxy.password"] == "p"
    assert not any("keyfile" in k or "project" in k for k in conf)


def test_init_hail_keeps_spark_local(monkeypatch, tmp_path) -> None:
    """The session has no Spark web UI and its driver listens on loopback only."""
    calls = []
    monkeypatch.setattr(session, "_INITIALIZED", False)
    monkeypatch.setattr(session, "check_runtime", lambda: None)
    monkeypatch.setattr(session.hl, "init", lambda **kw: calls.append(kw))
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    monkeypatch.delenv("HTTPS_PROXY", raising=False)
    monkeypatch.delenv("https_proxy", raising=False)
    session.init_hail()
    conf = calls[0]["spark_conf"]
    assert conf["spark.ui.enabled"] == "false"
    assert conf["spark.driver.bindAddress"] == conf["spark.driver.host"] == "127.0.0.1"
    assert conf["spark.hadoop.fs.gs.auth.type"] == "UNAUTHENTICATED"
    assert conf["spark.driver.memory"] == session.driver_memory({})


@pytest.mark.parametrize(
    "gib,environ,heap",
    [
        (16, {}, "4g"),
        (6, {}, "3g"),
        (2, {}, "1g"),
        (1, {}, "1g"),
        (16, {"GNOMAD_TOOLBOX_DRIVER_MEMORY": "8g"}, "8g"),
    ],
)
def test_driver_memory(monkeypatch, gib, environ, heap) -> None:
    """The heap is half the memory, from 1 to 4 GB, unless the environment sets it."""
    pages = {"SC_PAGE_SIZE": 4096, "SC_PHYS_PAGES": gib * 2**30 // 4096}
    monkeypatch.setattr(session.os, "sysconf", pages.__getitem__)
    assert session.driver_memory(environ) == heap


def test_check_code_accepts_toolbox_code() -> None:
    """Ordinary toolbox code that assigns result passes the guard."""
    check_code(OK_CODE)


def test_check_code_accepts_underscore_fields() -> None:
    """Fields the code names with a leading underscore can be read back."""
    check_code(
        "ht = hl.utils.range_table(3)\n"
        "ht = ht.annotate(_c=ht.idx * 2)\n"
        "ht = ht.annotate(**{'_d': ht._c})\n"
        "result = ht.aggregate(hl.agg.sum(ht._c + ht._d))"
    )


@pytest.mark.parametrize(
    "code,reason",
    [
        ("import os\nresult = 1", "import of 'os'"),
        ("import subprocess\nresult = 1", "import of 'subprocess'"),
        ("result = open('x').read()", "open()"),
        ("result = eval('1')", "eval()"),
        ("ht = hl.read_table('x')\nht.write('y')\nresult = 1", ".write"),
        ("ht = hl.read_table('x')\nht.export('y.tsv')\nresult = 1", ".export"),
        ("hl.stop()\nresult = 1", ".stop"),
        ("hl.init()\nresult = 1", ".init"),
        ("result = (1).__class__", ".__class__"),
        ("hl.hadoop_copy('a', 'b')\nresult = 1", ".hadoop_copy"),
        ("import matplotlib\nresult = 1", "import of 'matplotlib'"),
        ("from matplotlib import pyplot\nresult = 1", "import of 'matplotlib'"),
        ("figure = 1\nfigure.savefig('x.png')\nresult = 1", ".savefig"),
        ("figure = 1\nfigure.canvas.print_png('x')\nresult = 1", ".print_png"),
        (
            "from gnomad_toolbox.assistant.runner import os\nresult = os.getcwd()",
            "import of 'gnomad_toolbox.assistant.runner.os'",
        ),
        (
            "import gnomad_toolbox.assistant.runner as r\nresult = r.os.getcwd()",
            "import of 'gnomad_toolbox.assistant.runner'",
        ),
        (
            "from gnomad_toolbox import assistant\nresult = 1",
            "import of 'gnomad_toolbox.assistant'",
        ),
        ("import gnomad_toolbox.load_data as ld\nresult = ld.os.getcwd()", ".os"),
        (
            "from gnomad_toolbox.load_data import _GENCODE_ROWS\nresult = 1",
            "import of 'gnomad_toolbox.load_data._GENCODE_ROWS'",
        ),
        (
            "from gnomad_toolbox.assistant.runner import run_code\nresult = 1",
            "import of 'gnomad_toolbox.assistant.runner.run_code'",
        ),
        (
            "from gnomad_toolbox import cli\nresult = cli.run_code",
            "import of 'gnomad_toolbox.cli'",
        ),
        (
            "import gnomad_toolbox\n"
            "gnomad_toolbox.assistant.runner.ALLOWED_IMPORTS.add('os')\nresult = 1",
            ".assistant",
        ),
        ("import gnomad_toolbox\nresult = gnomad_toolbox.mcp_server", ".mcp_server"),
        (
            "import gnomad_toolbox.load_data as ld\nresult = ld._GENCODE_ROWS",
            "._GENCODE_ROWS",
        ),
        (
            "from gnomad_toolbox import load_data\n"
            "x = hl.struct(_GENCODE_ROWS=1)\nresult = load_data._GENCODE_ROWS",
            "._GENCODE_ROWS",
        ),
        ("result = hl.Table._from_java", "._from_java"),
        (
            "from gnomad_toolbox import load_data\n"
            "load_data.get_gnomad_release = None\nresult = 1",
            "setting .get_gnomad_release",
        ),
        ("del hl.read_table\nresult = 1", "setting .read_table"),
        ("result = getattr(hl.Table, 'wri' + 'te')", "getattr()"),
        (
            "from hail.methods import export_vcf\nresult = 1",
            "import of 'hail.methods.export_vcf'",
        ),
        ("from hail import *\nresult = 1", "import of 'hail.*'"),
        ("result = hl.current_backend().fs", ".fs"),
        ("result = hl.current_backend()", ".current_backend"),
        ("result = hl.spark_context()._gateway", "._gateway"),
        ("result = hl.spark_context()", ".spark_context"),
        ("from hail.utils.java import Env\nresult = Env.jvm()", "import of"),
        ("x = 1", "assign its answer"),
        ("result = (", "syntax error"),
    ],
)
def test_check_code_rejects(code, reason) -> None:
    """Imports outside the toolbox stack, writes, and session changes are refused."""
    with pytest.raises(CodeRejected, match=re.escape(reason)):
        check_code(code)


@pytest.mark.parametrize(
    "code,reason,at",
    [
        (
            "x = 1\nresult = (",
            "syntax error on line 2: '(' was never closed",
            {"line": 2, "col": 9, "end_col": 10},
        ),
        (
            "import os\nresult = 1",
            "import of 'os'",
            {"line": 1, "col": 0, "end_col": 9},
        ),
        # Columns count characters, not UTF-8 bytes.
        (
            "é = 'é'; result = hl.export_vcf",
            ".export_vcf",
            {"line": 1, "col": 18, "end_col": 31},
        ),
        ("x = 1", "assign its answer", {}),
    ],
)
def test_rejections_say_where(code, reason, at) -> None:
    """A refusal about one place in the code names its line and columns."""
    with pytest.raises(CodeRejected, match=re.escape(reason)) as e:
        check_code(code)
    assert e.value.at == at
    out = run_code(code, use_cache=False)
    assert {k: out[k] for k in ("line", "col", "end_col") if k in out} == at


def _run_offline(monkeypatch, tmp_path) -> None:
    """Run code with no Hail session; `result` is returned as it is."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(runner, "spark_context", lambda: _FakeSpark())
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    monkeypatch.setattr(runner, "collect", lambda value, limit, label="": value)


IMPORT_SV = "from gnomad_toolbox.filtering.variant import get_single_variant"


@pytest.mark.parametrize(
    "code,at,hint",
    [
        (
            'x = 1\nht = get_single_variant("1-55051215-G-GA")\nresult = ht',
            {"line": 2, "col": 5, "end_col": 23},
            f"get_single_variant is a toolbox function: import it first, with "
            f"`{IMPORT_SV}`.",
        ),
        (
            f"{IMPORT_SV}\nresult = get_single_varient(1)",
            {"line": 2, "col": 9, "end_col": 27},
            "Did you mean `get_single_variant`?",
        ),
        (
            "result = get_single_varient(1)",
            {"line": 1, "col": 9, "end_col": 27},
            "Did you mean `get_single_variant`? It is a toolbox function: import it "
            f"first, with `{IMPORT_SV}`.",
        ),
        (
            "result = hail.literal(1)",
            {"line": 1, "col": 9, "end_col": 13},
            "Did you mean `hl`?",
        ),
        # The innermost line of the code, inside a function it defines.
        (
            "def f():\n    return 1 / 0\n\nresult = f()",
            {"line": 2, "col": 11, "end_col": 16},
            None,
        ),
    ],
)
def test_failed_run_says_where_and_how_to_fix(
    monkeypatch, tmp_path, code, at, hint
) -> None:
    """A failed run names the line that raised, and the import a name needs."""
    _run_offline(monkeypatch, tmp_path)
    out = run_code(code, use_cache=False)
    assert not out["ok"]
    assert {k: out[k] for k in ("line", "col", "end_col") if k in out} == at
    assert out.get("hint") == hint
    assert "during" not in out


def test_error_computing_the_result_says_so(monkeypatch, tmp_path) -> None:
    """An error from Hail's lazy computation of `result` has no line of the code."""
    _run_offline(monkeypatch, tmp_path)

    def fail(value, limit, label=""):
        raise ValueError("bad expression")

    monkeypatch.setattr(runner, "collect", fail)
    out = run_code("x = 1\nresult = x", use_cache=False)
    assert out["error"] == "ValueError: bad expression"
    assert out["during"] == "result" and "line" not in out and "hint" not in out


def test_rejected_code_never_starts_hail() -> None:
    """A rejected run returns the reason and the code without running anything."""
    out = run_code("import os\nresult = os.listdir('.')", use_cache=False)
    assert not out["ok"] and out["error"].startswith("rejected: import of 'os'")
    assert out["code"].startswith("import os")


def test_to_json() -> None:
    """Hail values become plain JSON."""
    init_hail()
    value = hl.Struct(
        locus=hl.Locus("chr1", 5, "GRCh38"),
        alleles=["G", "GA"],
        filters={"b", "a"},
        af=float("nan"),
        nested=hl.Struct(x=1),
    )
    assert to_json(value) == {
        "locus": "chr1:5",
        "alleles": ["G", "GA"],
        "filters": ["a", "b"],
        "af": None,
        "nested": {"x": 1},
    }
    json.dumps(to_json(value))


IDLE = {
    "running": False,
    "waiting": 0,
    "stopping": False,
    "too_long": False,
    "step": "",
    "elapsed_s": None,
    "job": None,
}


def test_runs_take_tickets_in_order() -> None:
    """A cancel covers every ticket issued so far, not later ones."""
    runs = _Runs()
    first, second = runs.ticket(), runs.ticket()
    assert (first, second, runs.waiting) == (1, 2, 2)
    assert runs.start(first) and runs.active == first and runs.waiting == 1
    runs.cancel_upto = runs.issued
    assert runs.cancelled(first) and not runs.start(second)
    runs.finish()
    assert (runs.active, runs.waiting, runs.step) == (0, 0, "")
    third = runs.ticket()
    assert not runs.cancelled(third) and runs.start(third)


def test_nothing_to_cancel_when_idle() -> None:
    """With no run, progress is idle and cancel does nothing."""
    assert progress() == IDLE
    assert cancel() == {"cancelled": False}


def test_capture_stdout_keeps_other_threads_output(capsys) -> None:
    """Only the running thread's prints are captured."""
    captured = io.StringIO()
    with capture_stdout(captured):
        print("mine")
        other = threading.Thread(target=print, args=("theirs",))
        other.start()
        other.join()
    print("after")
    assert captured.getvalue() == "mine\n"
    assert capsys.readouterr().out == "theirs\nafter\n"


def test_collect_names_each_step(monkeypatch) -> None:
    """Progress names the part of the result being computed."""
    init_hail()
    steps = []
    monkeypatch.setattr(runner, "_step", lambda label, what: steps.append((label, what)))
    # The grader's backend has no JVM to evaluate with.
    monkeypatch.setattr(hl, "eval", lambda e: "value")
    out = collect({"exomes": hl.literal(1), "genomes": hl.literal(2), "n": 3}, 5)
    assert out == {"exomes": "value", "genomes": "value", "n": 3}
    assert steps == [
        ("Table 1 of 2 (exomes)", "computing the result"),
        ("Table 2 of 2 (genomes)", "computing the result"),
    ]
    steps.clear()
    collect(hl.literal(1), 5)
    assert steps == [("", "computing the result")]


def test_collect_reads_narrow_tables_in_one_pass(monkeypatch) -> None:
    """Keyed tables of a few fields are counted and read in one aggregation."""
    ht = release_table("exomes")
    narrow = ht.select(AC=ht.freq[0].AC)
    aggregated = []

    def aggregate(self, expr, **kwargs):
        aggregated.append(str(expr._ir))
        return hl.Struct(n=3, rows=[hl.Struct(AC=1), hl.Struct(AC=2)])

    monkeypatch.setattr(hl.Table, "aggregate", aggregate)
    monkeypatch.setattr(hl.Table, "take", lambda self, n: pytest.fail("take"))
    monkeypatch.setattr(hl.Table, "count", lambda self: pytest.fail("count"))
    out = collect(narrow, 2)
    assert out == {"n_rows": 3, "rows": [{"AC": 1}, {"AC": 2}], "truncated": True}
    assert "TakeBy" in aggregated[0]

    # Wide rows (a whole release row) and unkeyed (sorted) rows: take, then count.
    monkeypatch.setattr(hl.Table, "aggregate", lambda *a, **k: pytest.fail("agg"))
    monkeypatch.setattr(hl.Table, "take", lambda self, n: [hl.Struct(AC=1)] * n)
    monkeypatch.setattr(hl.Table, "count", lambda self: 9)
    for table in (ht, narrow.key_by()):
        assert collect(table, 2) == {
            "n_rows": 9,
            "rows": [{"AC": 1}] * 2,
            "truncated": True,
        }


def test_record_reads_reads_each_table_once(monkeypatch) -> None:
    """A table is read once per process; every read is still recorded."""
    reads = []
    monkeypatch.setattr(
        hl, "read_table", lambda path, *a, **k: reads.append(path) or object()
    )
    paths = []
    with runner.record_reads(paths):
        first, again = hl.read_table("x"), hl.read_table("x")
        hl.read_table("x", _intervals=[])
    with runner.record_reads(paths):
        later = hl.read_table("x")
        # A persisted Table read back from Hail's temporary directory.
        hl.read_table("/cache/hail-tmp/persist_TableAbC123")
    assert first is again is later
    assert reads == ["x", "x", "/cache/hail-tmp/persist_TableAbC123"]
    assert paths == ["x"] * 4


class _FakeSpark:
    """Spark context with one running stage; cancelAllJobs stops the fake job."""

    def __init__(self) -> None:
        self.done = 40
        self.stopped = threading.Event()

    def statusTracker(self):  # noqa: N802 (pyspark's name)
        """Report one stage of 100 tasks."""
        info = SimpleNamespace(
            stageId=7, numTasks=100, numCompletedTasks=self.done, numActiveTasks=8
        )
        return SimpleNamespace(
            getActiveStageIds=lambda: [7], getStageInfo=lambda i: info
        )

    def cancelAllJobs(self) -> None:  # noqa: N802 (pyspark's name)
        """Stop the job."""
        self.stopped.set()


def _wait_until(check, timeout=10.0) -> None:
    """Wait for check() to be true."""
    deadline = time.time() + timeout
    while not check():
        assert time.time() < deadline, "timed out"
        time.sleep(0.01)


def test_progress_and_cancel(monkeypatch, tmp_path) -> None:
    """Progress shows the step and the Spark job; cancel stops it and the next run."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    spark = _FakeSpark()
    monkeypatch.setattr(runner, "spark_context", lambda: spark)
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    monkeypatch.setattr(runner, "CANCEL_EVERY_S", 0.01)

    def slow_collect(value, limit, label=""):
        runner._step(label, "counting the rows")
        if spark.stopped.wait(10):
            raise RuntimeError("Job cancelled because SparkContext was shut down")
        return value

    monkeypatch.setattr(runner, "collect", slow_collect)
    outs = {}

    def run(name, code):
        outs[name] = run_code(code, use_cache=False)

    first = threading.Thread(target=run, args=("first", "result = 1"))
    first.start()
    _wait_until(lambda: progress()["running"])
    now = progress()
    assert now["step"] == "Counting the rows" and not now["stopping"]
    job = dict(now["job"] or {})
    assert job == {
        "stages": 1,
        "tasks": 100,
        "done": 40,
        "running": 8,
        "elapsed_s": job.get("elapsed_s"),
        "eta_s": None,
    }
    spark.done = 60
    time.sleep(0.05)
    assert (progress()["job"] or {}).get("eta_s") is not None
    second = threading.Thread(target=run, args=("second", "result = 2"))
    second.start()
    _wait_until(lambda: progress()["waiting"] == 1)
    assert cancel() == {"cancelled": True}
    first.join(10)
    second.join(10)
    for name in ("first", "second"):
        assert outs[name]["cancelled"] and outs[name]["error"] == CANCELLED, name
    assert "runtime_s" in outs["first"] and "runtime_s" not in outs["second"]
    _wait_until(lambda: not runner._RUNS.watching)
    assert progress() == IDLE
    spark.stopped.clear()
    monkeypatch.setattr(runner, "collect", lambda value, limit, label="": value)
    assert run_code("result = 3", use_cache=False)["result"] == 3


@pytest.mark.parametrize(
    "value,seconds",
    [(None, 20 * 60), ("", 20 * 60), ("5", 300), ("0.5", 30), ("0", None), ("-1", None)],
)
def test_max_job_s(monkeypatch, value, seconds) -> None:
    """The limit comes from the environment; 0 or less turns the check off."""
    if value is None:
        monkeypatch.delenv(runner.MAX_MINUTES_VAR, raising=False)
    else:
        monkeypatch.setenv(runner.MAX_MINUTES_VAR, value)
    assert runner.max_job_s() == seconds


def test_max_job_s_rejects_text(monkeypatch) -> None:
    """A limit that is not a number says what it must be."""
    monkeypatch.setenv(runner.MAX_MINUTES_VAR, "an hour")
    with pytest.raises(ValueError, match="must be a number of minutes"):
        runner.max_job_s()


def _job(elapsed_s, eta_s):
    """Progress of a Spark job, as _spark_job reports it."""
    return {
        "stages": 1,
        "tasks": 9588,
        "done": 120,
        "running": 8,
        "elapsed_s": elapsed_s,
        "eta_s": eta_s,
    }


@pytest.mark.parametrize(
    "job,max_s,stop",
    [
        (_job(45, 3600), 1200, True),
        # Too early to trust the rate, or no rate yet.
        (_job(10, 3600), 1200, False),
        (_job(45, None), 1200, False),
        # Quick enough, or no limit, or between jobs.
        (_job(45, 600), 1200, False),
        (_job(45, 3600), None, False),
        (None, 1200, False),
    ],
)
def test_too_long(job, max_s, stop) -> None:
    """A run is stopped only on a trusted estimate over the limit."""
    assert runner.too_long(job, max_s) is stop


def test_run_too_long_for_this_machine(monkeypatch, tmp_path) -> None:
    """A run that would take too long stops with a cluster script; the next one runs."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    # A 1 s limit, checked at once: a task every 0.05 s leaves about 3 s.
    monkeypatch.setenv(runner.MAX_MINUTES_VAR, str(1 / 60))
    spark = _FakeSpark()
    monkeypatch.setattr(runner, "spark_context", lambda: spark)
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    monkeypatch.setattr(runner, "CANCEL_EVERY_S", 0.01)
    monkeypatch.setattr(runner, "CHECK_EVERY_S", 0.01)
    monkeypatch.setattr(runner, "ESTIMATE_AFTER_S", 0.0)

    def slow_collect(value, limit, label=""):
        if value == "big":
            while not spark.stopped.wait(0.05):
                spark.done = min(spark.done + 1, 99)
            raise RuntimeError("Job 3 cancelled")
        return value

    monkeypatch.setattr(runner, "collect", slow_collect)
    outs = {}

    def run(name, code):
        outs[name] = run_code(code, use_cache=False)

    code = "result = 'big'"
    first = threading.Thread(target=run, args=("first", code))
    first.start()
    _wait_until(lambda: progress()["running"])
    second = threading.Thread(target=run, args=("second", "result = 'small'"))
    second.start()
    first.join(10)
    second.join(10)
    out = outs["first"]
    assert not out["ok"] and "cancelled" not in out
    assert out["error"].startswith("Stopped: this code would take about")
    assert "of 100 tasks" in out["error"]
    assert f"{runner.MAX_MINUTES_VAR}=0 turns this check off" in out["error"]
    assert out["at_scale"]["script"] == runner.cluster_script(code)
    assert out["at_scale"]["docs"]["dataproc"].startswith("https://hail.is/docs/")
    # Only the run that was too long is stopped.
    assert outs["second"]["ok"] and outs["second"]["result"] == "small"
    _wait_until(lambda: not runner._RUNS.watching)
    assert progress() == IDLE


def test_run_returns_the_figure(monkeypatch, tmp_path) -> None:
    """A Figure assigned to `figure` comes back as an image, also from the cache."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    spark = _FakeSpark()
    monkeypatch.setattr(runner, "spark_context", lambda: spark)
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    monkeypatch.setattr(runner, "collect", lambda value, limit, label="": value)
    monkeypatch.setattr(plotting, "plot_gene_constraint", lambda ht: Figure())
    code = (
        "from gnomad_toolbox.plotting import plot_gene_constraint\n"
        "figure = plot_gene_constraint(None)\n"
        "result = 1"
    )
    for cache in ("miss", "hit"):
        out = run_code(code, figure_format="svg")
        assert out["ok"] and out["cache"].startswith(cache)
        assert out["figure"]["format"] == "svg"
        assert base64.b64decode(out["figure"]["data"]).startswith(b"<?xml")
    out = run_code("figure = 2\nresult = 1", use_cache=False)
    assert out["ok"] and "figure" not in out
    assert runner.figure_record(None, "png") is None
    with pytest.raises(ValueError, match="figure_format must be one of png, svg, pdf"):
        run_code("result = 1", figure_format="jpg")


def test_redraw_figure(monkeypatch, tmp_path) -> None:
    """A recent run's figure is drawn again at once; otherwise its code runs again."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(runner, "spark_context", lambda: _FakeSpark())
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    monkeypatch.setattr(runner, "collect", lambda value, limit, label="": value)
    monkeypatch.setattr(runner, "_KEPT_FIGURES", OrderedDict())
    monkeypatch.setattr(runner, "MAX_KEPT_FIGURES", 2)
    monkeypatch.setattr(plotting, "plot_gene_constraint", lambda ht: Figure())
    runs = []
    real = runner.run_code
    monkeypatch.setattr(
        runner, "run_code", lambda code, **k: runs.append(k) or real(code, **k)
    )

    def code(n):
        return (
            "from gnomad_toolbox.plotting import plot_gene_constraint\n"
            f"figure = plot_gene_constraint(None)\nresult = {n}"
        )

    assert real(code(1))["ok"]
    out = runner.redraw_figure(code(1), "pdf")
    assert out["ok"] and out["redrawn"] == "kept" and not runs
    assert base64.b64decode(out["figure"]["data"]).startswith(b"%PDF")
    # Two later figures push the first out, so its code runs again, once.
    real(code(2))
    real(code(3))
    out = runner.redraw_figure(code(1), "svg")
    assert out["ok"] and out["redrawn"] == "miss" and out["figure"]["format"] == "svg"
    assert runs == [{"limit": 1, "figure_format": "svg"}]
    assert runner.redraw_figure(code(1), "png")["redrawn"] == "kept"
    out = runner.redraw_figure("result = 1", "svg")
    assert not out["ok"] and "does not assign" in out["error"]
    out = runner.redraw_figure("figure = 1 / 0\nresult = 1", "svg")
    assert not out["ok"] and "division by zero" in out["error"]
    with pytest.raises(ValueError, match="format must be one of png, svg, pdf"):
        runner.redraw_figure(code(1), "jpg")


def test_similar_gene_symbols(monkeypatch) -> None:
    """A symbol not found gets the constraint Table's closest symbols, read once."""
    reads = []

    class _Gene:
        @staticmethod
        def collect():
            reads.append(1)
            return ["PCSK9", "PCSK1", "C1orf112", None, "LDLR"]

    class _Genes:
        gene = _Gene

    monkeypatch.setattr(runner, "_GENE_SYMBOLS", [])
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    monkeypatch.setattr(runner, "get_all_gene_constraint", lambda: _Genes)
    assert runner.similar_gene_symbols("pcsk99") == ["PCSK9"]
    assert runner.similar_gene_symbols("C1ORF11") == ["C1orf112"]
    # The symbol itself is not suggested, and nothing close gives nothing.
    assert runner.similar_gene_symbols("PCSK9") == ["PCSK1"]
    assert runner.similar_gene_symbols("XYZ") == []
    assert reads == [1]

    def broken():
        raise RuntimeError("no session")

    monkeypatch.setattr(runner, "_GENE_SYMBOLS", [])
    monkeypatch.setattr(runner, "get_all_gene_constraint", broken)
    assert runner.similar_gene_symbols("PCSK99") == []


def test_cluster_script_runs_the_code_unchanged() -> None:
    """The cluster script starts the cluster's session, runs the code, and saves."""
    code = OK_CODE.replace('version="4.1.1")', 'version="4.1.1")  # {code}')
    script = runner.cluster_script(code)
    assert code.strip() in script
    calls = [
        ast.unparse(n.func)
        for n in sorted(
            (n for n in ast.walk(ast.parse(script)) if isinstance(n, ast.Call)),
            key=lambda n: (n.lineno, n.col_offset),
        )
    ]
    assert calls.index("hl.init") < calls.index("get_single_variant")
    assert calls[-1] == "save_result"
    assert "from gnomad_toolbox.at_scale.common import save_result" in script


def test_toolbox_calls_in_source_order() -> None:
    """The runner finds the toolbox functions code calls, in order."""
    code = (
        "from gnomad_toolbox.filtering.variant import filter_by_gene_symbol\n"
        "from gnomad_toolbox.filtering.vep import filter_to_high_confidence_loftee\n"
        "ht = filter_by_gene_symbol('PCSK9')\n"
        "ht = filter_to_high_confidence_loftee(gene_symbol='PCSK9', ht=ht)\n"
        "result = ht\n"
    )
    assert toolbox_calls(code) == [
        "filter_by_gene_symbol",
        "filter_to_high_confidence_loftee",
    ]


def test_function_docs_follow_the_calls() -> None:
    """The docs come for each toolbox function the code calls, in call order."""
    code = (
        "from gnomad_toolbox.filtering.variant import filter_by_gene_symbol\n"
        "from gnomad_toolbox.filtering.vep import filter_to_high_confidence_loftee\n"
        "ht = filter_by_gene_symbol('PCSK9')\n"
        "ht = filter_to_high_confidence_loftee(gene_symbol='PCSK9', ht=ht)\n"
        "result = ht\n"
    )
    docs = function_docs(code)
    assert [d["name"] for d in docs] == [
        "filter_by_gene_symbol",
        "filter_to_high_confidence_loftee",
    ]
    assert docs[0]["import"] == (
        "from gnomad_toolbox.filtering.variant import filter_by_gene_symbol"
    )
    assert docs[0]["signature"].startswith("filter_by_gene_symbol(gene: str")
    assert ":param" in docs[0]["docstring"]
    assert function_docs("import hail as hl\nresult = hl.literal(1)") == []
    assert function_docs("result = (") == []


def test_every_public_function_has_notes() -> None:
    """Every public toolbox function is described, with an import line that works."""
    functions = list_toolbox_functions()
    assert {f["name"] for f in functions} == set(FUNCTION_NOTES)
    for f in functions:
        assert f["does"] and f["signature"].startswith(f["name"] + "(")
        exec(f["import"], {})  # noqa: S102


def test_filter_by_max_af_on_stand_in_exomes() -> None:
    """filter_by_max_af keeps AF <= cutoff, and missing AF only when asked."""
    ht = release_table("exomes")
    g = release_globals("exomes")

    def kept(af, **kwargs) -> bool:
        t = filter_by_max_af(0.001, ht=ht, **kwargs)
        row = build_row("exomes", {"freq[*].AF": 0.5, "freq[adj].AF": af})
        return bool(evaluate_table(t._tir, row, g)[0])

    assert kept(0.001) and kept(0.0001) and not kept(0.002)
    assert not kept(None) and kept(None, include_missing=True)
    t = filter_by_max_af(0.01, freq_key="afr_adj", ht=ht)
    row = build_row("exomes", {"freq[*].AF": 0.5, "freq[afr_adj].AF": 0.005})
    assert evaluate_table(t._tir, row, g)[0]


def constraint_stand_in() -> hl.Table:
    """
    Build a stand-in for the v4.1.2 constraint HT from its recorded schema.

    :return: Hail Table whose query plans can be built but not run.
    """
    init_hail()
    path = os.path.join(PUBLIC, "gnomad.v4.1.2.constraint_metrics.metadata.json.gz")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        spec = json.load(f)["table_type"]
    m = re.match(r"^Table\{global:(.*),key:\[(.*?)\],row:(.*)\}$", spec)
    globals_type, key, row_type = m.groups()
    t = hl.ttable(
        hl.dtype(scala_to_python_type(globals_type)),
        hl.dtype(scala_to_python_type(row_type)),
        key.split(","),
    )
    reader = ir.TableNativeReader("constraint.ht", None, False)
    return hl.Table(ir.TableRead(reader, _assert_type=t))


@pytest.mark.parametrize(
    "row,kept,kwargs",
    [
        (("PCSK9", "ENST00000302118", True, True), True, {}),
        (("PCSK9", "NM_174936.4", True, True), False, {}),
        (("PCSK9", "NM_174936.4", True, True), True, {"ensembl_only": False}),
        (("PCSK9", "ENST00000999999", False, False), False, {}),
        (
            ("PCSK9", "ENST00000999999", False, False),
            True,
            {"transcript": "ENST00000999999.2"},
        ),
        (
            ("PCSK9", "ENST00000999999", False, False),
            True,
            {"mane_select_or_canonical_only": False},
        ),
        (("DRD2", "ENST00000362072", True, True), False, {}),
    ],
)
def test_get_gene_constraint_on_stand_in(row, kept, kwargs) -> None:
    """The gene, transcript, MANE/canonical, and Ensembl filters keep the right rows."""
    ht = constraint_stand_in()
    t = get_gene_constraint("PCSK9", constraint_ht=ht, **kwargs)
    gene, transcript, canonical, mane = row
    values = _from_json(
        {
            "gene": gene,
            "transcript": transcript,
            "canonical": canonical,
            "mane_select": mane,
        },
        ht.row.dtype,
    )
    full = {name: values.get(name) for name in ht.row.dtype}
    assert bool(evaluate_table(t._tir, full, {})[0]) == kept


@pytest.mark.parametrize(
    "gene,kept",
    [
        ("PCSK9", True),
        ("LDLR", True),
        ("C1orf112", True),
        ("DRD2", False),
        ("ldlr", False),
    ],
)
def test_get_gene_constraint_takes_a_list(gene, kept) -> None:
    """A list keeps each listed gene's rows, whatever the case of the symbols."""
    ht = constraint_stand_in()
    t = get_gene_constraint(["PCSK9", "ldlr", "C1ORF112"], constraint_ht=ht)
    values = _from_json(
        {"gene": gene, "transcript": "ENST00000302118", "canonical": True,
         "mane_select": True},
        ht.row.dtype,
    )
    full = {name: values.get(name) for name in ht.row.dtype}
    assert bool(evaluate_table(t._tir, full, {})[0]) == kept
    with pytest.raises(ValueError, match="one gene, not a list"):
        get_gene_constraint(["PCSK9"], transcript="ENST00000302118", constraint_ht=ht)


@pytest.mark.parametrize(
    "given,symbol",
    [
        ("pcsk9", "PCSK9"),
        (" Ldlr ", "LDLR"),
        ("C1ORF112", "C1orf112"),
        ("cxorf38", "CXorf38"),
        ("hspb2-c11orf52", "HSPB2-C11orf52"),
        ("LINC00473", "LINC00473"),
    ],
)
def test_gene_symbol_case(given, symbol) -> None:
    """Symbols take the constraint Table's case: upper, with "orf" in lower case."""
    assert _gene_symbol_case(given) == symbol


def test_init_hail_restarts_a_stopped_session(monkeypatch, tmp_path) -> None:
    """A session whose Java process stopped is dropped and started again."""
    calls = []
    monkeypatch.setattr(session, "_INITIALIZED", True)
    monkeypatch.setattr(session, "check_runtime", lambda: None)
    monkeypatch.setattr(session, "session_alive", lambda: False)
    monkeypatch.setattr(session, "_forget_session", lambda: calls.append("forget"))
    monkeypatch.setattr(session.hl, "init", lambda **kw: calls.append("init"))
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    session.init_hail()
    assert calls == ["forget", "init"]


def test_init_hail_keeps_a_live_session(monkeypatch) -> None:
    """A session whose Java process answers is kept."""
    monkeypatch.setattr(session, "_INITIALIZED", True)
    monkeypatch.setattr(session, "session_alive", lambda: True)
    monkeypatch.setattr(session.hl, "init", lambda **kw: pytest.fail("restarted"))
    session.init_hail()


def test_forget_session_clears_a_dead_gateway(monkeypatch) -> None:
    """Hail and pyspark forget a session whose JVM is gone, though hl.stop() fails."""

    def dead(*args, **kwargs):
        raise ConnectionRefusedError(61, "Connection refused")

    class Gateway:
        close = dead

    monkeypatch.setattr(session, "_INITIALIZED", True)
    monkeypatch.setattr(session.hl, "stop", dead)
    monkeypatch.setattr(session.Env, "_hc", object())
    monkeypatch.setattr(session.Env, "_dummy_table", object())
    monkeypatch.setattr(session.SparkContext, "_active_spark_context", object())
    monkeypatch.setattr(session.SparkContext, "_gateway", Gateway())
    monkeypatch.setattr(session.SparkContext, "_jvm", object())
    session._forget_session()
    assert session.Env._hc is None and session.Env._dummy_table is None
    assert session.SparkContext._active_spark_context is None
    assert session.SparkContext._gateway is None and session.SparkContext._jvm is None
    assert not session._INITIALIZED and not session.session_alive()


def _age(path, seconds: float) -> None:
    """Make a file, or a directory and everything in it, last change `seconds` ago."""
    t = time.time() - seconds
    for root, dirs, names in os.walk(path):
        for n in dirs + names:
            os.utime(os.path.join(root, n), (t, t))
    os.utime(path, (t, t))


def test_cache_usage_and_clear(monkeypatch, tmp_path) -> None:
    """Clearing deletes saved answers and old Hail files, and keeps the rest."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    files = [
        "outputs/a.json",
        "outputs/b.json",
        "outputs/c.tmp",  # An output being written.
        "hail-tmp/persist_TableOld/rows/part-0",
        "hail-tmp/persist_TableNew/rows/part-0",
        "hail-tmp/aggregate_intermediates/old",
        "hail-tmp/aggregate_intermediates/new",
        "constraint/4.1.2.genes.ht/metadata.json.gz",
        "hail.log",
    ]
    for name in files:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_bytes(b"x" * 10)
    old = 2 * runner.KEEP_TMP_S
    _age(tmp_path / "hail-tmp" / "persist_TableOld", old)
    _age(tmp_path / "hail-tmp" / "aggregate_intermediates" / "old", old)

    usage = runner.cache_usage()
    assert usage["dir"] == str(tmp_path)
    assert {p: usage[p]["files"] for p in ("answers", "hail_tmp", "kept")} == {
        "answers": 2,
        "hail_tmp": 4,
        "kept": 3,
    }
    assert all(usage[p]["bytes"] >= 20 for p in ("answers", "hail_tmp", "kept"))

    with runner._RUN_LOCK:
        busy = runner.clear_cache()
    assert busy == {
        "ok": False,
        "error": "A question is running. Clear the cache once it has finished.",
    }
    assert runner.cache_usage() == usage

    out = runner.clear_cache()
    assert out["ok"]
    assert out["answers"]["files"] == 2 and out["hail_tmp"]["files"] == 2
    assert out["kept_tmp"]["files"] == 2
    left = sorted(
        p.relative_to(tmp_path).as_posix() for p in tmp_path.rglob("*") if p.is_file()
    )
    assert left == [
        "constraint/4.1.2.genes.ht/metadata.json.gz",
        "hail-tmp/aggregate_intermediates/new",
        "hail-tmp/persist_TableNew/rows/part-0",
        "hail.log",
        "outputs/c.tmp",
    ]


def test_run_after_clearing_the_cache(monkeypatch, tmp_path) -> None:
    """Code whose saved output clear_cache deleted runs again."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(runner, "init_hail", lambda: None)
    first = run_code("result = 1")
    assert first["ok"] and first["cache"] == "miss"
    assert run_code("result = 1")["cache"].startswith("hit")
    assert runner.clear_cache()["answers"]["files"] == 1
    again = run_code("result = 1")
    assert again["ok"] and again["cache"] == "miss" and again["result"] == 1
