"""Offline tests for the assistant's session settings, code runner, and catalogue."""

import gzip
import json
import os
import re

import hail as hl
import pytest
from hail import ir

from evals.hail_grade import (
    _from_json,
    build_row,
    evaluate_table,
    init_hail,
    release_globals,
    release_table,
    scala_to_python_type,
)
from gnomad_toolbox.assistant import session
from gnomad_toolbox.assistant.functions import (
    FUNCTION_NOTES,
    list_toolbox_functions,
    toolbox_calls,
)
from gnomad_toolbox.assistant.runner import CodeRejected, check_code, run_code, to_json
from gnomad_toolbox.assistant.session import gcs_spark_conf
from gnomad_toolbox.filtering.constraint import get_gene_constraint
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


def test_check_code_accepts_toolbox_code() -> None:
    """Ordinary toolbox code that assigns result passes the guard."""
    check_code(OK_CODE)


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
        (
            "from gnomad_toolbox.assistant.runner import os\nresult = os.getcwd()",
            "import of 'os'",
        ),
        (
            "import gnomad_toolbox.assistant.runner as r\nresult = r.os.getcwd()",
            ".os",
        ),
        ("result = getattr(hl.Table, 'wri' + 'te')", "getattr()"),
        ("from hail.methods import export_vcf\nresult = 1", "import of 'export_vcf'"),
        ("from hail import *\nresult = 1", "import of '*'"),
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
    Build a stand-in for the v4.1.1 constraint HT from its recorded schema.

    :return: Hail Table whose query plans can be built but not run.
    """
    init_hail()
    path = os.path.join(PUBLIC, "gnomad.v4.1.1.constraint_metrics.metadata.json.gz")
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
    "gene,kept", [("PCSK9", True), ("LDLR", True), ("DRD2", False), ("ldlr", False)]
)
def test_get_gene_constraint_takes_a_list(gene, kept) -> None:
    """A list keeps each listed gene's rows, matched exactly."""
    ht = constraint_stand_in()
    t = get_gene_constraint(["PCSK9", "LDLR"], constraint_ht=ht)
    values = _from_json(
        {"gene": gene, "transcript": "ENST00000302118", "canonical": True,
         "mane_select": True},
        ht.row.dtype,
    )
    full = {name: values.get(name) for name in ht.row.dtype}
    assert bool(evaluate_table(t._tir, full, {})[0]) == kept
    with pytest.raises(ValueError, match="one gene, not a list"):
        get_gene_constraint(["PCSK9"], transcript="ENST00000302118", constraint_ht=ht)
