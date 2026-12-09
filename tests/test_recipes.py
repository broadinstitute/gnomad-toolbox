"""Offline tests for the recipes: validation, generated code, and field paths."""

import ast
import inspect

import black
import hail as hl
import pytest
from gnomad.resources.resource_utils import GnomadPublicResource

import gnomad_toolbox.filtering.variant as filtering_variant
import gnomad_toolbox.filtering.vep as filtering_vep
from evals.hail_grade import (
    _stand_in_hail,
    build_row,
    evaluate,
    init_hail,
    release_globals,
)
from gnomad_toolbox.assistant.columns import DEFAULT_COLUMNS
from gnomad_toolbox.assistant.functions import public_functions, toolbox_calls
from gnomad_toolbox.assistant.recipes import RECIPES as ALL_RECIPES
from gnomad_toolbox.assistant.recipes import (
    SUMMARIES,
    age_distribution,
    bin_label,
    check_gene,
    constraint_plofs,
    format_number,
    freq_bin_counts,
    gene_constraint,
    gene_or_region,
    gene_variants,
    lookup_variant,
    normalize_region,
    normalize_variant,
    region_allele_number,
    region_coverage,
    region_pext,
    region_variants,
    release_version,
    summarize,
    variant_pext,
)
from gnomad_toolbox.assistant.runner import check_code
from gnomad_toolbox.load_data import _get_dataset
from tests.test_assistant_runner import constraint_stand_in

RECIPES = {
    "variant_all": lambda: lookup_variant("1-55051215-G-GA"),
    "variant_exomes": lambda: lookup_variant(
        "X-31241164-C-T", data_types=["exomes"], transcripts=True
    ),
    "variant_genomes": lambda: lookup_variant(
        "X-31241164-C-T", data_types=["genomes"], transcripts=True
    ),
    "variant_joint": lambda: lookup_variant(
        "X-31241164-C-T", data_types=["joint"], ancestry=True
    ),
    "variant_ancestry": lambda: lookup_variant("1-55051215-G-GA", ancestry=True),
    "gene_plof": lambda: gene_variants("PCSK9", plof=True, lof_hc=True, max_af=0.001),
    "gene_mane": lambda: gene_variants(
        "PCSK9", plof=True, lof_hc=True, mane_select_only=True
    ),
    "gene_genomes": lambda: gene_variants(
        "PCSK9", missense=True, synonymous=True, pass_only=False, data_type="genomes"
    ),
    "gene_all": lambda: gene_variants("PCSK9"),
    "gene_columns": lambda: gene_variants(
        "PCSK9",
        plof=True,
        lof_hc=True,
        columns=[
            "freq[adj]",
            "freq[nfe_adj]",
            "vep.transcript_consequences.hgvsp",
            "vep.transcript_consequences.lof",
            "in_silico_predictors.cadd.phred",
        ],
    ),
    "gene_grouped": lambda: gene_variants(
        "PCSK9", plof=True, group_by="vep.most_severe_consequence"
    ),
    "constraint": lambda: gene_constraint("PCSK9"),
    "constraint_columns": lambda: gene_constraint(
        "PCSK9", columns=["lof.oe_ci.upper", "mis.z_score", "lof.gen_anc_obs.global"]
    ),
    "region": lambda: region_variants("1-55039447-55064852", plof=True, max_af=0.01),
    "region_all": lambda: region_variants(
        "chr1:55,039,447-55,064,852", pass_only=False, data_type="genomes"
    ),
    "region_grouped": lambda: region_variants(
        "1-55039447-55064852", pass_only=False, data_type="genomes", group_by="filters"
    ),
    "constraint_plofs": lambda: constraint_plofs("PCSK9"),
    "age": lambda: age_distribution("1-55051215-G-GA"),
    "age_genomes": lambda: age_distribution("1-55051215-G-GA", data_types=["genomes"]),
    "freq_bins_gene": lambda: freq_bin_counts("PCSK9"),
    "freq_bins_region": lambda: freq_bin_counts(
        "1-55039447-55064852",
        af_cutoffs=[0.01, 0.001],
        singletons=False,
        doubletons=False,
        pass_only=False,
        data_type="genomes",
    ),
    "pext": lambda: variant_pext("1-55039870-G-A"),
    "pext_no_tissues": lambda: variant_pext("1-55039870-G-A", tissues=False),
    "pext_gene": lambda: region_pext("PCSK9"),
    "pext_region": lambda: region_pext("1-55039447-55064852"),
    "coverage": lambda: region_coverage("PCSK9"),
    "coverage_genomes": lambda: region_coverage("1-55051000-55052000", "genomes"),
    "allele_number": lambda: region_allele_number("PCSK9"),
    "allele_number_genomes": lambda: region_allele_number(
        "X-31241100-31241200", data_type="genomes"
    ),
}


@pytest.mark.parametrize(
    "given,expected",
    [
        ("1-55051215-G-GA", "chr1-55051215-G-GA"),
        ("chr1:55051215:g:ga", "chr1-55051215-G-GA"),
        (" X-31241164-C-T ", "chrX-31241164-C-T"),
        ("MT-100-A-G", "chrM-100-A-G"),
        ("chr22_100_A_T", "chr22-100-A-T"),
    ],
)
def test_normalize_variant(given, expected) -> None:
    """Variant IDs are normalized to the chr-prefixed form GRCh38 tables need."""
    assert normalize_variant(given) == expected


@pytest.mark.parametrize(
    "bad",
    [
        "rs527413419",
        "1-55051215-G",
        "1-55051215-G-GA\nimport os",
        '1-55051215-G-GA"); import os; ("',
        "chr1-55051215-G-<DEL>",
        "23-100-A-T",
    ],
)
def test_normalize_variant_rejects(bad) -> None:
    """Anything that is not chrom-pos-ref-alt never reaches the code template."""
    with pytest.raises(ValueError, match="not a variant ID"):
        normalize_variant(bad)


@pytest.mark.parametrize(
    "bad", ['PCSK9")\nimport os', "PCSK9 TP53", "", "x" * 41, "'", "PCSK9\nTP53"]
)
def test_check_gene_rejects(bad) -> None:
    """Gene symbols are a single token of letters, digits, '.', '_' or '-'."""
    with pytest.raises(ValueError, match="not a gene symbol"):
        check_gene(bad)


def test_check_gene_accepts() -> None:
    """Real symbols, including ones with dots and dashes, pass and are stripped."""
    for symbol in ("PCSK9", "C1orf112", "HLA-A", "AC000068.1"):
        assert check_gene(f" {symbol}\n") == symbol


def test_release_versions_come_from_load_data() -> None:
    """Exomes and genomes read v4.1.1; joint reads v4.1 (the newest joint release)."""
    assert [release_version(d) for d in ("exomes", "genomes", "joint")] == [
        "4.1.1",
        "4.1.1",
        "4.1",
    ]


@pytest.mark.parametrize("name", RECIPES)
def test_recipe_code_is_clean_and_allowed(name) -> None:
    """Recipe code passes the runner's guard, is black-formatted, and calls the toolbox."""
    recipe = RECIPES[name]()
    check_code(recipe.code)
    assert black.format_str(recipe.code, mode=black.Mode()) == recipe.code
    assert toolbox_calls(recipe.code)
    assert recipe.steps and recipe.filters_applied and recipe.caveats


@pytest.mark.parametrize("name", RECIPES)
def test_recipe_calls_bind_to_toolbox_signatures(name) -> None:
    """Every toolbox call in recipe code fits the function's signature."""
    funcs = public_functions()
    calls = [
        node
        for node in ast.walk(ast.parse(RECIPES[name]().code))
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id in funcs
    ]
    assert calls
    for call in calls:
        inspect.signature(funcs[call.func.id]).bind(
            *call.args, **{k.arg: k.value for k in call.keywords}
        )


@pytest.mark.parametrize(
    "given,expected",
    [
        ("1-55039447-55064852", ("chr1", 55039447, 55064852)),
        ("chr1:55,039,447-55,064,852", ("chr1", 55039447, 55064852)),
        ("x 100 100", ("chrX", 100, 100)),
        ("MT-1-16569", ("chrM", 1, 16569)),
    ],
)
def test_normalize_region(given, expected) -> None:
    """Regions are parsed with both ends included."""
    assert normalize_region(given) == expected


@pytest.mark.parametrize(
    "bad,error",
    [
        ("PCSK9", "not a region"),
        ("1-55051215-G-GA", "not a region"),
        ("1-200-100", "start"),
        ("1-0-10", "start"),
        ("1-1-1000001", "limited to"),
    ],
)
def test_normalize_region_rejects(bad, error) -> None:
    """Malformed, reversed, and over-long regions are refused."""
    with pytest.raises(ValueError, match=error):
        normalize_region(bad)


def test_gene_or_region() -> None:
    """A gene-or-region field tells the two apart."""
    assert gene_or_region("PCSK9") == ("gene", "PCSK9")
    assert gene_or_region("1-100-200") == ("region", "chr1:100-200")
    with pytest.raises(ValueError, match="gene symbol or a region"):
        gene_or_region("not a gene")


def test_region_interval_includes_the_end() -> None:
    """Hail intervals exclude their end, so the rendered interval ends one past it."""
    recipe = region_variants("1-100-200")
    assert 'filter_by_intervals("chr1:100-201", ' in recipe.code
    assert recipe.query["region"] == "chr1:100-200"
    assert "Region: chr1:100-200 (GRCh38, both ends included)." in (
        recipe.filters_applied
    )


@pytest.mark.parametrize(
    "kwargs",
    [
        {"af_cutoffs": []},
        {"af_cutoffs": [0]},
        {"af_cutoffs": [1.5]},
        {"data_type": "joint"},
    ],
)
def test_freq_bin_counts_rejects(kwargs) -> None:
    """Bin edges must be 1-8 numbers between 0 and 1, on exomes or genomes."""
    with pytest.raises(ValueError):
        freq_bin_counts("PCSK9", **kwargs)


def test_gene_only_steps() -> None:
    """Base-level pext keeps only the gene's rows when asked about a gene."""
    assert 'ht.filter(ht.gene_symbol == "PCSK9")' in region_pext("PCSK9").code
    assert "gene_symbol ==" not in region_pext("1-100-200").code
    exome_flags = region_allele_number("PCSK9").code
    assert "outside_ukb_capture_region" in exome_flags
    assert "outside_" not in region_allele_number("PCSK9", "genomes").code


@pytest.fixture
def stand_in_toolbox(monkeypatch):
    """
    Let toolbox functions build query plans on stand-in tables, offline.

    Actions (count, interval collection) and GENCODE reads are stubbed; everything
    else, including every field path in the recipe code, runs as in a real session.
    """
    init_hail()
    monkeypatch.setattr(GnomadPublicResource, "is_resource_available", lambda s: True)
    monkeypatch.setattr(hl.Table, "count", lambda self: 1)
    monkeypatch.setattr(hl, "filter_intervals", lambda ht, intervals, keep=True: ht)
    monkeypatch.setattr(filtering_vep, "get_gene_intervals", lambda *a, **k: [])
    monkeypatch.setattr(
        filtering_variant,
        "filter_by_gene_symbol",
        lambda gene, exon_padding_bp=75, **kw: _get_dataset(dataset="variant", **kw),
    )


def run_on_stand_in(code: str, table: str) -> dict:
    """
    Execute recipe code against stand-in release tables.

    :param code: Recipe code.
    :param table: Table whose globals hl.eval sees.
    :return: The code's namespace.
    """
    namespace: dict = {}
    with _stand_in_hail(table, []):
        exec(code, namespace)  # noqa: S102
    return namespace


@pytest.mark.parametrize(
    "name", ["variant_exomes", "variant_genomes", "variant_joint", "gene_plof"]
)
def test_recipe_field_paths_exist(stand_in_toolbox, name) -> None:
    """Every field the recipe code reads exists in the real release schema."""
    recipe = RECIPES[name]()
    table = recipe.query.get("data_type") or recipe.query["data_types"][0]
    result = run_on_stand_in(recipe.code, table)["result"]
    tables = result if isinstance(result, dict) else {"result": result}
    for t in tables.values():
        assert isinstance(t, hl.Table)
        assert "AC" in t.row or "afr" in t.row


def test_gene_variants_on_genomes_and_without_filters(stand_in_toolbox) -> None:
    """The genomes and no-category variants of gene_variants also build."""
    for name in ("gene_genomes", "gene_all", "gene_mane"):
        recipe = RECIPES[name]()
        run_on_stand_in(recipe.code, recipe.query["data_type"])


def test_gene_constraint_field_paths(monkeypatch) -> None:
    """The constraint recipe's fields exist in the v4.1.1 constraint schema."""
    stand_in = constraint_stand_in()
    monkeypatch.setattr(GnomadPublicResource, "is_resource_available", lambda s: True)
    monkeypatch.setattr(hl, "read_table", lambda path, *a, **k: stand_in)
    namespace: dict = {}
    exec(gene_constraint("PCSK9").code, namespace)  # noqa: S102
    assert {"loeuf", "pli", "mis_z", "constraint_flags"} <= set(namespace["result"].row)
    exec(RECIPES["constraint_columns"]().code, namespace)  # noqa: S102
    assert list(namespace["result"].row) == [
        *stand_in.key,
        "loeuf",
        "mis_z",
        "lof_gen_anc_obs_global",
    ]


@pytest.mark.parametrize(
    "name,fields",
    [
        ("gene_columns", ["AC", "AN", "AF", "homozygote_count", "AC_nfe"]),
        ("gene_grouped", ["most_severe_consequence", "n_variants"]),
        ("region_grouped", ["filters", "n_variants"]),
    ],
)
def test_chosen_columns_and_groups_build(stand_in_toolbox, name, fields) -> None:
    """Chosen columns and grouped counts build on the real schema."""
    recipe = RECIPES[name]()
    result = run_on_stand_in(recipe.code, recipe.query["data_type"])["result"]
    assert set(fields) <= set(result.row)


def test_default_columns_render_the_default_code() -> None:
    """Choosing exactly the default columns renders the same code as choosing none."""
    for data_type in ("exomes", "genomes"):
        default = gene_variants("PCSK9", data_type=data_type)
        chosen = gene_variants(
            "PCSK9", data_type=data_type, columns=DEFAULT_COLUMNS[data_type]
        )
        assert chosen.code == default.code
    chosen = gene_constraint("PCSK9", columns=DEFAULT_COLUMNS["constraint"])
    assert chosen.code == gene_constraint("PCSK9").code


def test_columns_and_group_by_text() -> None:
    """Steps and caveats describe the chosen columns or the grouping."""
    chosen = RECIPES["gene_columns"]()
    assert 'nfe = ht.freq[ht.freq_index_dict["nfe_adj"]]' in chosen.code
    assert chosen.query["columns"][1] == "freq[nfe_adj]"
    assert any(s.startswith("ht.select keeps the chosen columns") for s in chosen.steps)
    assert any("filter_to_high_confidence_loftee trims" in c for c in chosen.caveats)
    every = gene_variants("PCSK9", columns=["vep.transcript_consequences.lof"])
    assert any("every VEP 105 transcript" in c for c in every.caveats)
    grouped = RECIPES["region_grouped"]()
    assert "grouped = ht.group_by(filters=ht.filters)" in grouped.code
    assert "filters [] (empty) is PASS." in grouped.caveats
    assert grouped.query["group_by"] == "filters"
    assert any(s.startswith("group_by groups the variants") for s in grouped.steps)


@pytest.mark.parametrize(
    "kwargs,error",
    [
        ({"columns": ["filters"], "group_by": "filters"}, "not both"),
        ({"group_by": "freq[adj]"}, "cannot group"),
        ({"columns": ["nope"]}, "not a column of the exomes table"),
        ({"columns": []}, "at least one"),
        ({"columns": ["lof.pLI"]}, "not a column"),
    ],
)
def test_columns_and_group_by_rejects(kwargs, error) -> None:
    """Bad columns or groupings are refused before any code is built."""
    with pytest.raises(ValueError, match=error):
        gene_variants("PCSK9", **kwargs)
    if "columns" in kwargs and "group_by" not in kwargs:
        with pytest.raises(ValueError):
            region_variants("1-100-200", **kwargs)


@pytest.mark.parametrize("table", ["exomes", "genomes", "joint"])
@pytest.mark.parametrize(
    "contig,position,hemi",
    [
        ("chrX", 3_000_000, 3),
        ("chrX", 50_000, 0),
        ("chrY", 3_000_000, 3),
        ("chr1", 5, 0),
    ],
)
def test_hemizygote_count(stand_in_toolbox, table, contig, position, hemi) -> None:
    """hemizygote_count is XY adj AC outside autosomes and PARs, else 0."""
    recipe = lookup_variant(f"{contig}-{position}-A-T", data_types=[table])
    result = run_on_stand_in(recipe.code, table)["result"][table]
    prefix = "joint." if table == "joint" else ""
    row = build_row(
        table,
        {
            f"{prefix}freq[*].AC": 1,
            f"{prefix}freq[adj].AC": 7,
            f"{prefix}freq[XY_adj].AC": 3,
        },
    )
    row["locus"] = hl.Locus(contig, position, "GRCh38")
    out = evaluate(result._tir.new_row, {"row": row, "global": release_globals(table)})
    assert (out["AC"], out["hemizygote_count"]) == (7, hemi)


@pytest.mark.parametrize(
    "kwargs,error",
    [
        ({"data_type": "joint"}, "exomes' or 'genomes"),
        ({"mane_select_only": True}, "applies to lof_hc"),
        ({"max_af": 2}, "between 0 and 1"),
    ],
)
def test_gene_variants_rejects(kwargs, error) -> None:
    """Options the toolbox cannot honour are refused up front."""
    with pytest.raises(ValueError, match=error):
        gene_variants("PCSK9", **kwargs)


def test_gene_variants_filter_text() -> None:
    """Applied and not-applied filters follow the options."""
    strict = gene_variants("PCSK9", plof=True, lof_hc=True, max_af=0.001)
    assert any("PASS" in f for f in strict.filters_applied)
    assert any("<= 0.001" in f for f in strict.filters_applied)
    assert any("LOFTEE: HC" in f for f in strict.filters_applied)
    loose = gene_variants("PCSK9", pass_only=False)
    assert "pass_filters" not in loose.code and "hl.len(ht.filters)" not in loose.code
    assert any("No PASS filter" in f for f in loose.filters_not_applied)
    assert "No frequency filter." in loose.filters_not_applied
    passing = gene_variants("PCSK9")
    assert "ht = ht.filter(hl.len(ht.filters) == 0)" in passing.code


def test_lookup_variant_shows_transcripts_once() -> None:
    """VEP is identical in exomes and genomes, so transcripts are selected once."""
    recipe = lookup_variant("1-55051215-G-GA", transcripts=True)
    assert recipe.code.count("transcript_consequences=") == 1
    assert 'version="4.1"' in recipe.code and 'version="4.1.1"' in recipe.code


def _table(*rows) -> dict:
    """Return a Table result as the runner converts it."""
    return {"n_rows": len(rows), "rows": list(rows), "truncated": False}


@pytest.mark.parametrize(
    "x, expected",
    [
        (None, "missing"),
        (919, "919"),
        (456260, "456,260"),
        (0.0020142024284399247, "0.002014"),
        (0.0006317119393556538, "0.0006317"),
        (7.087e-07, "7.087e-7"),
        (1343103.117366, "1,343,103.1"),
        (47.127855, "47.13"),
        (0.0, "0"),
    ],
)
def test_format_number(x, expected) -> None:
    """Numbers keep every digit before the decimal point and 4 significant digits."""
    assert format_number(x) == expected


def test_every_recipe_has_a_summary() -> None:
    """Each recipe has a summary function."""
    assert set(SUMMARIES) == set(ALL_RECIPES)


def test_lookup_variant_summary() -> None:
    """The joint AF leads, with QC per data type and the grpmax FAF95."""
    recipe = lookup_variant("1-55051215-G-GA")
    common = {"locus": "chr1:55051215", "alleles": ["G", "GA"]}
    result = {
        "exomes": _table({**common, "AC": 192, "AN": 303936, "AF": 0.0006317,
                          "homozygote_count": 2, "filters": []}),
        "genomes": _table({**common, "AC": 727, "AN": 152324, "AF": 0.004773,
                           "homozygote_count": 9, "filters": ["AC0"]}),
        "joint": _table({**common, "AC": 919, "AN": 456260, "AF": 0.0020142,
                         "homozygote_count": 11, "hemizygote_count": 0,
                         "exomes_filters": [], "genomes_filters": ["AC0"],
                         "faf95_grpmax": 0.01552492, "faf95_grpmax_gen_anc": "afr"}),
    }
    s = summarize(recipe, result)
    assert s["label"] == "AF" and s["value"] == "0.002014"
    assert s["text"] == (
        "AF 0.002014 (919 of 456,260 alleles) in joint v4.1; PASS in exomes; fails "
        "QC in genomes (AC0); grpmax FAF95 0.01552 (afr)."
    )
    assert [q["status"] for q in s["qc"]] == ["pass", "fail"]
    assert s["variant"] == "chr1-55051215-G-GA" and s["af"] == 0.0020142


def test_lookup_variant_summary_not_found() -> None:
    """A variant in no table is reported as not found, not as AF = 0."""
    recipe = lookup_variant("1-55051215-G-T", data_types=["exomes"])
    s = summarize(recipe, {"exomes": _table()})
    assert s["value"] == "Not found"
    assert "not in exomes v4.1.1" in s["text"] and "No row is not AF = 0" in s["text"]


def test_lookup_variant_summary_absent_from_one_data_type() -> None:
    """A joint row with no genome filters means the variant is not in genomes."""
    recipe = lookup_variant("1-55051215-G-GA", data_types=["joint"])
    row = {"AC": 1, "AN": 10, "AF": 0.1, "homozygote_count": 0,
           "exomes_filters": [], "genomes_filters": None}
    s = summarize(recipe, {"joint": _table(row)})
    assert "PASS in exomes; not in genomes" in s["text"]


def test_variant_list_summary() -> None:
    """Gene and region lists report the count and the filters in words."""
    gene = summarize(
        gene_variants("PCSK9", plof=True, lof_hc=True, max_af=0.001),
        _table({}, {}),
    )
    assert gene["text"] == (
        "2 variants in PCSK9 (exomes v4.1.1): pLoF; LOFTEE HC; PASS; adj AF ≤ 0.001."
    )
    region = summarize(
        region_variants("1-55039447-55064852", pass_only=False), _table({})
    )
    assert region["label"] == "Variant"
    assert "all consequences; PASS or failing QC" in region["text"]
    assert gene["qc"][0]["status"] == "pass"
    assert region["qc"][0] == {
        "data_type": "exomes v4.1.1",
        "filters": "PASS and failing QC",
        "status": "notapplied",
    }


def test_gene_constraint_summary() -> None:
    """Constraint reports the MANE Select row and flags."""
    row = {"gene": "PCSK9", "transcript": "ENST00000302118", "mane_select": True,
           "loeuf": 1.144135, "pli": 0.0, "mis_z": 1.236046, "lof_obs": 57,
           "lof_exp": 62.116009, "constraint_flags": ["no_exp_lof"]}
    other = {**row, "transcript": "ENST0000000001", "mane_select": False}
    s = summarize(gene_constraint("PCSK9"), _table(other, row))
    assert s["value"] == "1.14" and "ENST00000302118 (MANE Select)" in s["text"]
    assert "pLI 0.00, missense Z 1.24" in s["text"]
    assert "Flagged (no_exp_lof)" in s["text"]
    assert summarize(gene_constraint("PCSK9"), _table())["value"] == "Not found"


def test_grouped_summary() -> None:
    """Grouped answers report the total, the number of values, and the largest."""
    recipe = gene_variants("PCSK9", plof=True, group_by="vep.most_severe_consequence")
    s = summarize(
        recipe,
        _table(
            {"most_severe_consequence": "frameshift_variant", "n_variants": 67},
            {"most_severe_consequence": "stop_gained", "n_variants": 31},
        ),
    )
    assert s["text"] == (
        "98 variants in PCSK9 (exomes v4.1.1): pLoF; PASS. By "
        "vep.most_severe_consequence: 2 values, the largest frameshift_variant (67)."
    )
    assert (s["value"], s["detail"]) == ("98", "2 groups by vep.most_severe_consequence")
    by_filters = region_variants("1-100-200", pass_only=False, group_by="filters")
    cut = {"n_rows": 3, "rows": [{"filters": [], "n_variants": 10}], "truncated": True}
    s = summarize(by_filters, cut)
    assert s["value"] == "≥ 10" and "the largest PASS (10)" in s["text"]
    assert "3 values; the 1 largest hold 10 variants" in s["text"]
    assert summarize(by_filters, _table())["text"].startswith("No variants in")


def test_constraint_summary_without_loeuf() -> None:
    """Chosen constraint columns without LOEUF name the transcript instead."""
    row = {"gene": "PCSK9", "transcript": "ENST00000302118", "mane_select": True,
           "mis_z": 1.236046}
    s = summarize(gene_constraint("PCSK9", columns=["mis.z_score"]), _table(row))
    assert (s["label"], s["value"]) == ("Transcript", "ENST00000302118")
    assert s["text"] == "PCSK9: ENST00000302118 (MANE Select), constraint v4.1.1."


def test_freq_bin_summary_orders_bins() -> None:
    """Bins come back in frequency order with their edges spelled out."""
    result = {"0.01% - 0.1%": 98, "0.1% - 1.0%": 17, ">1.0%": 25, "doubletons": 390,
              "doubletons - 0.01%": 979, "singletons": 1279}
    s = summarize(freq_bin_counts("PCSK9"), result)
    assert [b["bin"] for b in s["bins"]] == [
        "singletons", "doubletons", "doubletons - 0.01%", "0.01% - 0.1%",
        "0.1% - 1.0%", ">1.0%",
    ]
    assert s["value"] == "2,788"
    assert "AC 3 or more and AF below 0.01%: 979" in s["text"]


@pytest.mark.parametrize(
    "name, expected",
    [
        ("AC0", "AC 0 (no high-quality alleles)"),
        ("singletons", "Singletons (AC 1)"),
        ("AC0 - 0.1%", "AC 1 or more and AF below 0.1%"),
        ("singletons - 0.1%", "AC 2 or more and AF below 0.1%"),
        ("doubletons - 0.01%", "AC 3 or more and AF below 0.01%"),
        ("0.01% - 0.1%", "AF 0.01% to below 0.1%"),
        (">1.0%", "AF 1.0% or more"),
    ],
)
def test_bin_label(name, expected) -> None:
    """Bin names from get_variant_count_by_freq_bin are spelled out."""
    assert bin_label(name) == expected


def test_age_and_pext_summaries() -> None:
    """Carrier ages count every carrier; pext reports the mean and the tissues."""
    hist = {"bin_edges": [30.0, 35.0], "bin_freq": [10], "n_smaller": 29, "n_larger": 1}
    row = {"age_distributions": {"age_hist_het": hist, "age_hist_hom": None}}
    age = summarize(age_distribution("1-55051215-G-GA", data_types=["exomes"]),
                    {"exomes": _table(row)})
    assert age["value"] == "40"
    pext_row = {"gene_symbol": "PCSK9", "most_severe_consequence": "stop_gained",
                "lof": "HC", "exp_prop_mean": 0.504409, "Liver": 0.795, "Lung": 0.0}
    pext = summarize(variant_pext("1-55039870-G-A"), _table(pext_row))
    assert pext["value"] == "0.50"
    assert "highest in Liver (0.80)" in pext["detail"] and "0 in 1 of 2" in pext["detail"]


def test_region_summaries() -> None:
    """Coverage, allele number, and base-level pext summarize their aggregates."""
    coverage = summarize(region_coverage("PCSK9"), {"summary": {
        "bases": 3724, "mean_depth": 47.127855, "median_depth": 32,
        "mean_fraction_over_10": 0.9257, "mean_fraction_over_20": 0.90245,
        "mean_fraction_over_30": 0.712722}, "bases": _table()})
    assert coverage["value"] == "47.13x" and "90.2% of samples" in coverage["text"]
    an = summarize(region_allele_number("PCSK9"), {"summary": {
        "bases": 4192, "mean_AN": 1343103.117366, "mean_AN_percent": 91.15458,
        "fraction_AN_percent_20_or_more": 0.939408,
        "fraction_AN_percent_90_or_more": 0.894323}, "bases": _table()})
    assert an["value"] == "1,343,103" and "(91.2% of possible alleles)" in an["text"]
    empty = summarize(region_pext("PCSK9"), {"summary": {"bases": 0}, "bases": _table()})
    assert empty["value"] == "None"


def test_summary_of_an_unexpected_shape_is_none() -> None:
    """A result without the recipe's usual shape gets no summary, not an error."""
    assert summarize(gene_constraint("PCSK9"), "not a table") is None
