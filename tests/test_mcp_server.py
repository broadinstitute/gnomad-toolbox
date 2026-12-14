"""Offline tests of the MCP server's tools (needs the mcp extra; no Java)."""

import asyncio
import base64
import json
import re

import hail as hl
import pytest

pytest.importorskip("mcp")

from mcp.server.mcpserver.exceptions import ToolError  # noqa: E402

from evals.hail_grade import table_type  # noqa: E402
from gnomad_toolbox import mcp_server  # noqa: E402


@pytest.fixture(autouse=True)
def no_hail(monkeypatch):
    """Fail if a test starts Hail; data tools are only called with code_only."""

    def refuse(*args, **kwargs):
        raise AssertionError("Hail was started")

    monkeypatch.setattr("gnomad_toolbox.assistant.runner.init_hail", refuse)


def test_instructions_require_code_and_filters() -> None:
    """The instructions tell clients to show the code and the filters, never the API."""
    text = mcp_server.server.instructions
    assert "exact `code`" in text and "filters NOT" in text
    assert "Nothing here uses\nthe gnomAD browser or its API" in text


def test_instructions_carry_the_core_pitfalls() -> None:
    """Clients that never load the skill still see the core Hail pitfalls."""
    text = " ".join(mcp_server.server.instructions.split())
    for pitfall in (
        "Cannot combine expressions from different source objects",
        "`ht.joint.freq` with `ht.joint_globals.freq_index_dict`",
        "not `afr-XX-adj`",
        "`mane_select` is a string",
        "`ht.fafmax.gnomad.faf95_max`",
        "do not filter on PASS",
        "No row is not AF = 0",
    ):
        assert pitfall in text, pitfall


def _has_path(ttype: hl.ttable, parts: list) -> bool:
    """Whether a field path exists in a table's row or globals."""
    for t in (ttype.row_type, ttype.global_type):
        for part in parts:
            if not isinstance(t, hl.tstruct) or part not in t:
                break
            t = t[part]
        else:
            return True
    return False


def test_instruction_field_paths_exist() -> None:
    """Every `ht.<field>` path in the instructions exists in a release HT."""
    types = [table_type(t) for t in ("exomes", "genomes", "joint")]
    paths = {
        p
        for p in re.findall(r"\bht((?:\.\w+)+)", mcp_server.server.instructions)
        if not hasattr(hl.Table, p.split(".")[1])  # Skip methods such as ht.filter.
    }
    assert len(paths) > 10
    missing = [
        p for p in paths if not any(_has_path(t, p[1:].split(".")) for t in types)
    ]
    assert not missing, missing


def test_tools_are_registered() -> None:
    """The nine tools have descriptions; all but the code runner are read-only."""
    tools = {t.name: t for t in asyncio.run(mcp_server.server.list_tools())}
    assert set(tools) == {
        "lookup_variant",
        "gene_variants",
        "region_variants",
        "gene_constraint",
        "run_toolbox_code",
        "list_toolbox_functions",
        "list_table_columns",
        "explain_field",
        "describe_datasets",
    }
    for name, t in tools.items():
        assert t.annotations.read_only_hint == (name != "run_toolbox_code")
        assert t.description and not t.description.startswith(" ")
    runs_code = tools["run_toolbox_code"]
    assert runs_code.annotations.destructive_hint
    assert not runs_code.annotations.idempotent_hint
    assert "not a sandbox" in runs_code.description
    assert not tools["explain_field"].annotations.open_world_hint
    assert tools["lookup_variant"].annotations.open_world_hint


def test_code_only_returns_code_steps_and_filters() -> None:
    """code_only returns the recipe without running it."""
    out = mcp_server.gene_variants(
        "PCSK9", categories=["plof"], lof_hc=True, max_af=0.001, code_only=True
    )
    assert "filter_to_high_confidence_loftee(" in out["code"]
    assert out["steps"] and out["filters_applied"] and out["filters_not_applied"]
    assert "present_as" in out and "answer" not in out
    out = mcp_server.lookup_variant("1-55051215-G-GA", ["joint"], code_only=True)
    assert 'data_type="joint", version="4.1"' in out["code"]


def test_columns_and_group_by() -> None:
    """Columns are listed offline, and chosen columns or groups reach the code."""
    out = mcp_server.list_table_columns("exomes", search="cadd")
    assert [c["id"] for c in out["columns"]] == [
        "in_silico_predictors.cadd.phred",
        "in_silico_predictors.cadd.raw_score",
    ]
    out = mcp_server.list_table_columns("genomes", groupable_only=True)
    assert out["columns"] and all(c["groupable"] for c in out["columns"])
    chosen = ["freq[adj]", "in_silico_predictors.cadd.phred"]
    out = mcp_server.gene_variants("PCSK9", columns=chosen, code_only=True)
    assert "cadd_phred=ht.in_silico_predictors.cadd.phred" in out["code"]
    out = mcp_server.gene_variants(
        "PCSK9", group_by="vep.most_severe_consequence", code_only=True
    )
    assert "counts = grouped.aggregate(n_variants=hl.agg.count())" in out["code"]
    out = mcp_server.gene_variants(
        "PCSK9",
        group_by=["vep.most_severe_consequence", "filters"],
        aggregates=["sum:freq[adj].AF", "count_true:region_flags.lcr"],
        code_only=True,
    )
    assert "filters=ht.filters" in out["code"]
    assert "    sum_AF=hl.agg.sum(adj.AF)," in out["code"]
    assert out["query"]["aggregates"] == [
        "sum:freq[adj].AF",
        "count_true:region_flags.lcr",
    ]
    out = mcp_server.gene_variants(
        ["PCSK9", "LDLR"], aggregates=["max:freq[adj].AF"], code_only=True
    )
    assert "result = ht.aggregate(totals)" in out["code"]
    with pytest.raises(ToolError, match="sum does not apply"):
        mcp_server.gene_variants(
            "PCSK9", aggregates=["sum:region_flags.lcr"], code_only=True
        )
    columns = mcp_server.list_table_columns("exomes", search="lcr")
    assert columns["columns"][0]["aggregate"][0]["aggregations"] == [
        "count_true",
        "fraction_true",
    ]
    out = mcp_server.gene_constraint("PCSK9", columns=["mis.z_score"], code_only=True)
    assert "result = ht.select(mis_z=ht.mis.z_score)" in out["code"]
    with pytest.raises(ToolError, match="cannot group"):
        mcp_server.gene_variants("PCSK9", group_by="freq[adj]", code_only=True)
    with pytest.raises(ToolError, match="table must be one of"):
        mcp_server.list_table_columns("nope")


def test_bad_input_is_a_tool_error() -> None:
    """Invalid variants and genes become tool errors."""
    with pytest.raises(ToolError, match="not a variant ID"):
        mcp_server.lookup_variant("rs11591147")
    with pytest.raises(ToolError, match="not a gene symbol"):
        mcp_server.gene_constraint("PCSK9; import os")


def test_run_toolbox_code_refuses_without_hail() -> None:
    """Rejected code comes back with the reason, without starting Hail."""
    out = mcp_server.run_toolbox_code("import os\nresult = os.getcwd()")
    assert not out["ok"] and out["error"].startswith("rejected: import of 'os'")


def test_run_toolbox_code_for_cluster(monkeypatch) -> None:
    """for_cluster returns the code as a cluster script without running it."""

    def refuse(*args, **kwargs):
        raise AssertionError("the code ran")

    monkeypatch.setattr(mcp_server, "run_code", refuse)
    code = (
        "from gnomad_toolbox.analysis.general import get_variant_count_by_freq_bin\n"
        "result = get_variant_count_by_freq_bin(data_type='exomes')\n"
    )
    out = mcp_server.run_toolbox_code(code, for_cluster=True)
    assert out["ok"] and not out["ran"] and out["present_as"].startswith("No result")
    assert code.strip() in out["at_scale"]["script"]
    assert out["at_scale"]["docs"]["query_on_batch"].startswith("https://hail.is/")
    out = mcp_server.run_toolbox_code("import os\nresult = 1", for_cluster=True)
    assert not out["ok"] and out["error"].startswith("rejected: import of 'os'")
    # A run stopped as too big is presented the same way.
    monkeypatch.setattr(
        mcp_server,
        "run_code",
        lambda code, limit: {"ok": False, "error": "Stopped", "at_scale": {}},
    )
    assert mcp_server.run_toolbox_code(code)["present_as"].startswith("No result")


def test_run_toolbox_code_trims_printed_output(monkeypatch) -> None:
    """The model gets only the end of long printed output."""
    printed = "schema line\n" * 1000
    monkeypatch.setattr(
        mcp_server, "run_code", lambda code, limit: {"ok": True, "stdout": printed}
    )
    out = mcp_server.run_toolbox_code("result = 1")
    assert out["stdout"] == printed[-mcp_server.MAX_STDOUT :]


def test_plot_code() -> None:
    """With plot, the code has the plot call, for one item or a list."""
    out = mcp_server.gene_constraint("PCSK9", plot=True, code_only=True)
    assert "figure = plot_gene_constraint(ht)" in out["code"]
    out = mcp_server.lookup_variant("1-55051215-G-GA", plot=True, code_only=True)
    assert "figure = plot_frequencies_by_group(" in out["code"]
    out = mcp_server.gene_variants("PCSK9", plot=True, code_only=True)
    assert 'figure = plot_variants(ht, gene="PCSK9"' in out["code"]
    out = mcp_server.region_variants("1-55039447-55045000", plot=True, code_only=True)
    assert 'region="chr1:55039447-55045000"' in out["code"]
    out = mcp_server.gene_constraint(["PCSK9", "LDLR"], plot=True, code_only=True)
    assert "figure = plot_gene_constraint(ht)" in out["code"]
    out = mcp_server.gene_variants(["PCSK9", "LDLR"], plot=True, code_only=True)
    assert 'by="gene_symbols", groups=genes' in out["code"]
    out = mcp_server.region_variants(
        ["1-55039447-55045000", "19-11089462-11133820"], plot=True, code_only=True
    )
    assert 'by="regions", groups=regions' in out["code"]
    out = mcp_server.lookup_variant(
        ["1-55051215-G-GA", "X-31241164-C-T"], plot=True, code_only=True
    )
    assert "figure = plot_variant_frequencies(" in out["code"]
    many = [f"1-{55051215 + i}-G-A" for i in range(41)]
    with pytest.raises(ToolError, match="plot draws up to 40 variants"):
        mcp_server.lookup_variant(many, plot=True, code_only=True)


def test_figure_is_returned_as_an_image(monkeypatch) -> None:
    """A figure comes back as a PNG image after the JSON, which notes it."""
    data = base64.b64encode(b"\x89PNG fake").decode()

    def fake_answer(recipe, limit):
        return {
            **recipe.__dict__,
            "ok": True,
            "answer": {"n_rows": 1},
            "figure": {"format": "png", "data": data},
        }

    monkeypatch.setattr(mcp_server.recipes, "answer", fake_answer)
    result = asyncio.run(
        mcp_server.server.call_tool("gene_constraint", {"gene": "PCSK9", "plot": True})
    )
    text, image = result.content
    out = json.loads(text.text)
    assert out["figure"] == {"format": "png", "shown": "as the image after this JSON"}
    assert out["answer"] == {"n_rows": 1} and "plot_gene_constraint" in out["code"]
    assert image.type == "image" and image.mime_type == "image/png"
    assert image.data == data
    assert result.structured_content == {"result": out}
    monkeypatch.setattr(
        mcp_server,
        "run_code",
        lambda code, limit: {"ok": True, "result": 1, "figure": {"data": data}},
    )
    result = mcp_server.run_toolbox_code("figure = plot_coverage(ht)\nresult = 1")
    assert result.content[1].data == data
    monkeypatch.setattr(mcp_server, "run_code", lambda code, limit: {"ok": True})
    assert mcp_server.run_toolbox_code("result = 1") == {
        "ok": True,
        "present_as": mcp_server.PRESENT,
    }


def test_reference_tools() -> None:
    """Function listing, field docs, and dataset description work offline."""
    (f,) = mcp_server.list_toolbox_functions("filter_by_max_af")
    assert (
        f["import"] == "from gnomad_toolbox.filtering.frequency import filter_by_max_af"
    )
    with pytest.raises(ToolError):
        mcp_server.list_toolbox_functions("nope")
    assert mcp_server.explain_field("LOEUF")["found"]
    assert "4.1.1" in mcp_server.describe_datasets()["toolbox_versions"]["variant"]


def test_tools_take_lists() -> None:
    """A list of variants or genes uses the list recipes."""
    out = mcp_server.lookup_variant(
        ["1-55051215-G-GA", "X-31241164-C-T"], code_only=True
    )
    assert "ht = get_variants(variants, " in out["code"]
    out = mcp_server.gene_variants(
        ["PCSK9", "LDLR"], categories=["plof"], group_by="gene_symbols", code_only=True
    )
    assert "ht = filter_by_gene_symbols(genes, " in out["code"]
    assert 'ht = ht.explode(ht.gene_symbols, name="gene")' in out["code"]
    assert "grouped = ht.group_by(gene=ht.gene)" in out["code"]
    out = mcp_server.region_variants(
        ["1-55039447-55064852", "chr19:11,089,462-11,133,820"],
        categories=["plof"],
        group_by="regions",
        code_only=True,
    )
    assert "ht = filter_by_regions(regions, " in out["code"]
    assert 'ht = ht.explode(ht.regions, name="region")' in out["code"]
    assert out["query"]["regions"] == [
        "chr1:55039447-55064852",
        "chr19:11089462-11133820",
    ]
    out = mcp_server.gene_constraint(["PCSK9", "LDLR"], code_only=True)
    assert 'ht = get_gene_constraint(genes, version="4.1.1")' in out["code"]
    with pytest.raises(ToolError, match="1 of 2 entries are not valid"):
        mcp_server.gene_constraint(["PCSK9", "PCSK9; import os"], code_only=True)


def test_transcripts_and_vep_version() -> None:
    """The variant list tools pass the transcripts and VEP version to the toolbox."""
    out = mcp_server.gene_variants(
        "PCSK9",
        categories=["plof"],
        lof_hc=True,
        mane_select_only=True,
        vep_version="115",
        code_only=True,
    )
    assert 'filter_by_gene_symbol(\n    "PCSK9", use_latest=True' in out["code"]
    assert (
        'gene_symbol="PCSK9", mane_select_only=True, use_latest=True, '
        'version="4.1.1", ht=ht'
    ) in out["code"]
    assert out["query"]["vep_version"] == "115"
    out = mcp_server.region_variants(
        ["1-100-200", "2-100-200"], canonical_only=True, code_only=True
    )
    assert "other=True,\n    canonical_only=True," in out["code"]
    with pytest.raises(ToolError, match="not both"):
        mcp_server.region_variants(
            "1-100-200", mane_select_only=True, canonical_only=True, code_only=True
        )


def test_region_variants() -> None:
    """A region's variants, with filters, columns, groups, and aggregations."""
    out = mcp_server.region_variants(
        "chr1:55,039,447-55,064,852", categories=["plof"], max_af=0.01, code_only=True
    )
    assert out["name"] == "region_variants"
    assert out["query"]["region"] == "chr1:55039447-55064852"
    assert 'filter_by_intervals("chr1:55039447-55064853", ' in out["code"]
    assert "filter_by_consequence_category(plof=True, pass_filters=True" in out["code"]
    assert "ht = filter_by_max_af(0.01, ht=ht)" in out["code"]
    assert out["steps"] and out["filters_applied"] and "present_as" in out
    out = mcp_server.region_variants(
        "1-55039447-55064852",
        data_type="genomes",
        pass_only=False,
        group_by=["vep.most_severe_consequence", "filters"],
        aggregates=["max:freq[adj].AF"],
        code_only=True,
    )
    assert 'data_type="genomes"' in out["code"]
    assert "aggregate(n_variants=hl.agg.count(), max_AF=hl.agg.max(adj.AF))" in (
        out["code"]
    )
    out = mcp_server.region_variants(
        "1-55039447-55064852",
        columns=["in_silico_predictors.cadd.phred"],
        code_only=True,
    )
    assert "result = ht.select(cadd_phred=ht.in_silico_predictors.cadd.phred)" in (
        out["code"]
    )


@pytest.mark.parametrize(
    "kwargs,error",
    [
        ({"region": "PCSK9"}, "not a region"),
        ({"region": "1-1-2000000"}, "limited to 1,000,000 bp"),
        ({"region": ["1-1-2", "nope"]}, "1 of 2 entries are not valid"),
        ({"region": "1-1-2", "data_type": "joint"}, "'exomes' or 'genomes'"),
        ({"region": "1-1-2", "group_by": "gene_symbols"}, "cannot group"),
        ({"region": "1-1-2", "aggregates": ["sum:filters"]}, "cannot be aggregated"),
    ],
)
def test_region_variants_rejects(kwargs, error) -> None:
    """Invalid regions and options become tool errors."""
    with pytest.raises(ToolError, match=error):
        mcp_server.region_variants(**kwargs, code_only=True)


def test_lookup_variant_columns() -> None:
    """lookup_variant adds the chosen columns in each table that has them."""
    chosen = ["in_silico_predictors.cadd.phred", "joint.freq[nfe_adj]"]
    for variant in ("1-55051215-G-GA", ["1-55051215-G-GA", "X-31241164-C-T"]):
        out = mcp_server.lookup_variant(variant, columns=chosen, code_only=True)
        assert "cadd_phred=ht.in_silico_predictors.cadd.phred" in out["code"]
        assert "joint_AC_nfe=joint_nfe.AC" in out["code"]
    out = mcp_server.list_table_columns("joint", search="joint nfe freq")
    assert "joint.freq[nfe_adj]" in [c["id"] for c in out["columns"]]
    with pytest.raises(ToolError, match="shown already"):
        mcp_server.lookup_variant("1-55051215-G-GA", columns=["filters"], code_only=True)
    with pytest.raises(ToolError, match="not a column of the genomes table"):
        mcp_server.lookup_variant(
            "1-55051215-G-GA", ["genomes"], columns=chosen, code_only=True
        )
