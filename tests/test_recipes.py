"""Offline tests for the recipes: validation, generated code, and field paths."""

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
from gnomad_toolbox.assistant.functions import toolbox_calls
from gnomad_toolbox.assistant.recipes import (
    check_gene,
    gene_constraint,
    gene_variants,
    lookup_variant,
    normalize_variant,
    release_version,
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
    "constraint": lambda: gene_constraint("PCSK9"),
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
