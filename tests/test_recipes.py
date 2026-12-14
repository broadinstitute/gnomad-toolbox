"""Offline tests for the recipes: validation, generated code, and field paths."""

import ast
import inspect
import os
import re

import black
import hail as hl
import pytest
from gnomad.resources.resource_utils import GnomadPublicResource
from hail import ir

import gnomad_toolbox.filtering.constraint as filtering_constraint
import gnomad_toolbox.filtering.coverage as filtering_coverage
import gnomad_toolbox.filtering.frequency as filtering_frequency
import gnomad_toolbox.filtering.pext as filtering_pext
import gnomad_toolbox.filtering.variant as filtering_variant
import gnomad_toolbox.filtering.vep as filtering_vep
import gnomad_toolbox.load_data as load_data
import gnomad_toolbox.plotting as plotting
from evals.hail_grade import (
    _from_json,
    _stand_in_hail,
    _to_hail,
    build_row,
    evaluate,
    evaluate_table,
    init_hail,
    release_globals,
    release_table,
)
from gnomad_toolbox.analysis.general import get_variant_count_by_freq_bin
from gnomad_toolbox.assistant.columns import (
    DEFAULT_COLUMNS,
    MAX_COLUMNS,
    describe_variant_columns,
)
from gnomad_toolbox.assistant.functions import public_functions, toolbox_calls
from gnomad_toolbox.assistant.recipes import RECIPES as ALL_RECIPES
from gnomad_toolbox.assistant.recipes import (
    MAX_GENES,
    SUMMARIES,
    _list_lines,
    age_distribution,
    answer,
    bin_label,
    check_gene,
    constraint_plofs,
    format_number,
    freq_bin_counts,
    gene_constraint,
    gene_list_constraint,
    gene_list_variants,
    gene_or_region,
    gene_variants,
    lookup_variant,
    lookup_variants,
    min_rows,
    normalize_region,
    normalize_variant,
    read_list,
    recipe_dict,
    region_allele_number,
    region_coverage,
    region_list_variants,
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
    "gene_mane_any": lambda: gene_variants("PCSK9", mane_select_only=True),
    "gene_vep115": lambda: gene_variants(
        "PCSK9",
        plof=True,
        missense=True,
        lof_hc=True,
        canonical_only=True,
        vep_version="115",
    ),
    "gene_vep115_plot": lambda: gene_variants(
        "PCSK9",
        plof=True,
        missense=True,
        lof_hc=True,
        canonical_only=True,
        vep_version="115",
        plot=True,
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
    "gene_grouped_multi": lambda: gene_variants(
        "PCSK9",
        plof=True,
        lof_hc=True,
        max_af=0.001,
        group_by=["vep.most_severe_consequence", "filters"],
        aggregates=["sum:freq[adj].AF", "mean:in_silico_predictors.cadd.phred"],
    ),
    "gene_totals": lambda: gene_variants(
        "PCSK9",
        plof=True,
        aggregates=[
            "sum:freq[adj].AF",
            "counts:vep.most_severe_consequence",
            "fraction_true:region_flags.lcr",
            "median:freq[adj].AC",
        ],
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
    "region_totals": lambda: region_variants(
        "1-55039447-55064852",
        data_type="genomes",
        aggregates=["stdev:freq[adj].AF", "count_true:region_flags.lcr"],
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
    "variant_list": lambda: lookup_variants(["1-55051215-G-GA", "X-31241164-C-T"]),
    "variant_list_joint": lambda: lookup_variants(
        ["1-55051215-G-GA", "X-31241164-C-T"], data_types=["joint"], ancestry=True
    ),
    "variant_list_long": lambda: lookup_variants(
        [f"1-{55051215 + i}-G-A" for i in range(12)],
        data_types=["exomes"],
        transcripts=True,
    ),
    "variant_columns": lambda: lookup_variant(
        "1-55051215-G-GA",
        columns=[
            "in_silico_predictors.cadd.phred",
            "freq[nfe_adj]",
            "joint.freq[nfe_adj]",
            "vep.transcript_consequences.impact",
        ],
    ),
    "variant_list_columns": lambda: lookup_variants(
        ["1-55051215-G-GA", "X-31241164-C-T"],
        data_types=["genomes", "joint"],
        transcripts=True,
        columns=[
            "vep.transcript_consequences.hgvsp",
            "vep115.transcript_consequences.impact",
            "in_silico_predictors.revel_max",
            "freq_comparison_stats.contingency_table_test.p_value",
        ],
    ),
    "gene_list": lambda: gene_list_variants(
        ["PCSK9", "LDLR", "APOB"], plof=True, lof_hc=True, max_af=0.001
    ),
    "gene_list_mane": lambda: gene_list_variants(
        ["PCSK9", "LDLR"],
        plof=True,
        lof_hc=True,
        mane_select_only=True,
        data_type="genomes",
    ),
    "gene_list_grouped": lambda: gene_list_variants(
        ["PCSK9", "LDLR", "APOB"], plof=True, group_by="gene_symbols"
    ),
    "gene_list_grouped_multi": lambda: gene_list_variants(
        ["PCSK9", "LDLR"],
        plof=True,
        group_by=["gene_symbols", "vep.most_severe_consequence"],
        aggregates=["max:freq[adj].AF"],
    ),
    "gene_list_columns": lambda: gene_list_variants(
        ["PCSK9", "LDLR"],
        missense=True,
        columns=["freq[adj]", "in_silico_predictors.cadd.phred"],
    ),
    "region_list": lambda: region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"], plof=True
    ),
    "region_list_grouped": lambda: region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"],
        pass_only=False,
        data_type="genomes",
        group_by="regions",
    ),
    "region_list_vep115": lambda: region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"],
        canonical_only=True,
        vep_version=115,
    ),
    "region_list_vep115_plot": lambda: region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"],
        canonical_only=True,
        vep_version=115,
        plot=True,
    ),
    "region_vep115": lambda: region_variants(
        "1-55039447-55064852", missense=True, mane_select_only=True, vep_version="115"
    ),
    "gene_list_vep115": lambda: gene_list_variants(
        ["PCSK9", "LDLR"],
        lof_hc=True,
        mane_select_only=True,
        vep_version="115",
        columns=["freq[adj]", "vep115.transcript_consequences.lof"],
    ),
    "region_list_totals": lambda: region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"],
        aggregates=["sum:freq[adj].AC"],
    ),
    "constraint_list": lambda: gene_list_constraint(["PCSK9", "LDLR", "APOB"]),
    "constraint_list_long": lambda: gene_list_constraint(
        [f"GENE{i}" for i in range(30)], columns=["lof.oe_ci.upper", "lof.pLI"]
    ),
    "variant_plot": lambda: lookup_variant("1-55051215-G-GA", plot=True),
    "variant_plot_exomes": lambda: lookup_variant(
        "X-31241164-C-T", data_types=["exomes"], ancestry=True, plot=True
    ),
    "gene_plot": lambda: gene_variants("PCSK9", plof=True, lof_hc=True, plot=True),
    "gene_plot_grouped": lambda: gene_variants(
        "PCSK9", data_type="genomes", group_by="filters", plot=True
    ),
    "constraint_plot": lambda: gene_constraint("PCSK9", plot=True),
    "coverage_plot": lambda: region_coverage("PCSK9", plot=True),
    "coverage_region_plot": lambda: region_coverage(
        "1-55051000-55052000", "genomes", plot=True
    ),
    "region_plot": lambda: region_variants(
        "1-55039447-55045000", missense=True, plot=True
    ),
    "variant_list_plot": lambda: lookup_variants(
        ["1-55051215-G-GA", "X-31241164-C-T"], data_types=["exomes"], plot=True
    ),
    "gene_list_plot": lambda: gene_list_variants(
        ["PCSK9", "LDLR"], plof=True, lof_hc=True, plot=True
    ),
    "region_list_plot": lambda: region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"], plot=True
    ),
    "constraint_list_plot": lambda: gene_list_constraint(
        ["PCSK9", "LDLR", "APOB"], plot=True
    ),
    "age_plot": lambda: age_distribution("1-55051215-G-GA", plot=True),
    "age_genomes_plot": lambda: age_distribution(
        "1-55051215-G-GA", data_types=["genomes"], plot=True
    ),
    "freq_bins_plot": lambda: freq_bin_counts("PCSK9", plot=True),
    "freq_bins_region_plot": lambda: freq_bin_counts(
        "1-55039447-55064852",
        af_cutoffs=[0.01, 0.001],
        singletons=False,
        pass_only=False,
        data_type="genomes",
        plot=True,
    ),
    "pext_plot": lambda: variant_pext("1-55039870-G-A", plot=True),
    "pext_gene_plot": lambda: region_pext("PCSK9", plot=True),
    "pext_region_plot": lambda: region_pext("1-55039447-55045000", plot=True),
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


def test_an_rsid_points_to_the_browser() -> None:
    """An rsID is named as one, with the browser page that finds its variant IDs."""
    with pytest.raises(ValueError) as e:
        normalize_variant(" RS527413419 ")
    assert str(e.value) == (
        "' RS527413419 ' is an rsID, not a variant ID like 1-55051215-G-GA (GRCh38); "
        "the gnomAD browser finds its variant IDs: "
        "https://gnomad.broadinstitute.org/variant/rs527413419?dataset=gnomad_r4"
    )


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


def test_check_gene_writes_the_tables_case() -> None:
    """A symbol in any case is shown and asked for in the tables' case."""
    assert check_gene("pcsk9") == "PCSK9"
    assert check_gene("c1ORF112") == "C1orf112"
    recipe = gene_constraint("pcsk9")
    assert 'get_gene_constraint("PCSK9"' in recipe.code
    assert "Gene symbol equals PCSK9." in recipe.filters_applied


def test_empty_table_caveats_only_when_a_table_is_empty() -> None:
    """Caveats about a table with no rows are kept only when one has none."""
    recipe = lookup_variant("1-55051215-G-GA", data_types=["exomes", "genomes"])
    note = recipe.if_empty[0]
    assert note.startswith("0 rows for a data type") and note not in recipe.caveats
    assert note in recipe_dict(recipe)["caveats"]
    found = {"exomes": {"rows": [{}], "n_rows": 1}, "genomes": {"rows": [{}], "n_rows": 1}}
    assert note not in recipe_dict(recipe, found)["caveats"]
    found["genomes"] = {"rows": [], "n_rows": 0}
    assert note in recipe_dict(recipe, found)["caveats"]
    assert "if_empty" not in recipe_dict(recipe)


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


def test_plot_code() -> None:
    """With plot, the code assigns `figure` from the matching plot function."""
    variant = RECIPES["variant_plot"]()
    assert variant.query["plot"] is True
    assert (
        'figure = plot_frequencies_by_group(\n    {"exomes": exomes_groups, '
        '"genomes": genomes_groups, "joint": joint_groups}\n)' in variant.code
    )
    assert variant.code.count("get_frequencies_by_group(ht=ht)") == 3
    gene = RECIPES["gene_plot"]().code
    plot_line = 'figure = plot_variants(ht, gene="PCSK9", title="PCSK9 (exomes v4.1.1)")'
    # Drawn after the filters, from the variants the answer lists.
    assert gene.index("filter_to_high_confidence_loftee") < gene.index(plot_line)
    assert "figure = plot_gene_constraint(ht)" in RECIPES["constraint_plot"]().code
    coverage = RECIPES["coverage_plot"]().code
    assert coverage.index('ht.persist("MEMORY_ONLY")') < coverage.index(
        'figure = plot_coverage(ht, gene="PCSK9", title="PCSK9 (exomes coverage v4.0)")'
    )
    region = RECIPES["coverage_region_plot"]().code
    assert 'region="chr1:55051000-55052000"' in region and "gene=" not in region
    for name in ("variant_all", "gene_plof", "constraint", "coverage"):
        recipe = RECIPES[name]()
        assert "figure" not in recipe.code and "plot" not in recipe.code
        assert recipe.query["plot"] is False


def test_list_and_region_plot_code() -> None:
    """Regions and lists plot too, after their filters and before the answer."""
    region = RECIPES["region_plot"]()
    assert region.query["plot"] is True
    line = (
        'figure = plot_variants(\n    ht, region="chr1:55039447-55045000", '
        'title="chr1:55039447-55045000 (exomes v4.1.1)"\n)'
    )
    assert region.code.index("filter_by_consequence_category") < region.code.index(
        line
    )
    variants = RECIPES["variant_list_plot"]().code
    assert 'figure = plot_variant_frequencies({"exomes": exomes})' in variants
    assert variants.index("figure =") < variants.index("result =")
    genes = RECIPES["gene_list_plot"]().code
    line = (
        'figure = plot_variant_counts(\n    ht, by="gene_symbols", groups=genes, '
        'title="Variants per gene (exomes v4.1.1)"\n)'
    )
    assert genes.index("filter_to_high_confidence_loftee") < genes.index(line)
    regions = RECIPES["region_list_plot"]()
    assert 'by="regions", groups=regions' in regions.code
    assert any("counts in both bars" in s for s in regions.steps)
    constraint = RECIPES["constraint_list_plot"]()
    assert "figure = plot_gene_constraint(ht)" in constraint.code
    assert any("ranked by LOEUF" in s for s in constraint.steps)
    for name in ("region", "variant_list", "gene_list", "region_list"):
        recipe = RECIPES[name]()
        assert "figure" not in recipe.code and recipe.query["plot"] is False


def test_age_bins_and_pext_plot_code() -> None:
    """Ages, frequency bins, and pext plot from the rows the answer reads."""
    age = RECIPES["age_plot"]()
    assert age.query["plot"] is True
    line = (
        'figure = plot_age_distribution(\n    {"exomes": exomes, "genomes": genomes},\n'
        '    title="Ages of 1-55051215-G-GA carriers (gnomAD v4.1.1)",\n)'
    )
    persist = 'genomes = genomes.persist("MEMORY_ONLY")'
    assert age.code.index(persist) < age.code.index(line) < age.code.index("result =")
    genomes = RECIPES["age_genomes_plot"]().code
    assert '{"genomes": genomes}' in genomes and "exomes =" not in genomes
    bins = RECIPES["freq_bins_plot"]()
    assert bins.query["plot"] is True
    # The plot is given the bins' own cutoffs, so empty bins are drawn as 0.
    assert (
        "figure = plot_variant_count_by_freq_bin(\n    result,\n"
        "    af_cutoffs=[0.0001, 0.001, 0.01],\n    singletons=True,\n"
        "    doubletons=True,\n" in bins.code
    )
    region_bins = RECIPES["freq_bins_region_plot"]().code
    assert "af_cutoffs=[0.001, 0.01],\n    singletons=False,\n" in region_bins
    assert 'title="chr1:55039447-55064852 variants by frequency (genomes v4.1.1)"' in (
        region_bins
    )
    assert "(exomes v4.1.1, PASS)" in bins.code
    pext = RECIPES["pext_plot"]()
    line = 'figure = plot_pext_by_tissue(ht, title="1-55039870-G-A pext by tissue (v10)")'
    assert pext.code.index('ht.persist("MEMORY_ONLY")') < pext.code.index(line)
    assert pext.code.index(line) < pext.code.index("result =")
    assert any("nothing to draw" in c for c in pext.caveats)
    gene = RECIPES["pext_gene_plot"]().code
    line = 'figure = plot_pext(ht, gene="PCSK9", title="PCSK9 (pext v10, '
    assert gene.index('ht.persist("MEMORY_ONLY")') < gene.index(line)
    assert gene.index(line) < gene.index("summary =")
    assert "the figure, summary, and base list read them once" in gene
    region = RECIPES["pext_region_plot"]().code
    assert 'region="chr1:55039447-55045000",' in region and "gene=" not in region
    for name in ("age", "freq_bins_gene", "pext", "pext_gene", "pext_region"):
        recipe = RECIPES[name]()
        assert "figure" not in recipe.code and recipe.query["plot"] is False
    assert "figure, summary" not in RECIPES["pext_gene"]().code


def test_plot_of_too_many_variants() -> None:
    """A variant list over 40 is not plotted (one row per variant)."""
    many = [f"1-{55051215 + i}-G-A" for i in range(41)]
    with pytest.raises(ValueError, match="plot draws up to 40 variants"):
        lookup_variants(many, plot=True)
    assert "figure" not in lookup_variants(many).code


def test_gene_only_steps() -> None:
    """Base-level pext keeps only the gene's rows when asked about a gene."""
    assert 'ht.filter(ht.gene_symbol.upper() == "PCSK9")' in region_pext("pcsk9").code
    assert "gene_symbol.upper() ==" not in region_pext("1-100-200").code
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
        lambda gene, exon_padding_bp=75, use_latest=False, **kw: _get_dataset(
            dataset="variant", **kw
        ),
    )

    def gencode_features(genes, **kw):
        genes = [genes] if isinstance(genes, str) else genes
        return [
            _feature(gene.upper(), feature, "chr1", at + start, at + end)
            for at, gene in zip(range(100_000, 10**8, 100_000), genes)
            for feature, start, end in [("gene", 0, 5000), ("CDS", 1000, 1100)]
        ]

    monkeypatch.setattr(filtering_variant, "get_gencode_features", gencode_features)
    monkeypatch.setattr(filtering_vep, "get_gencode_features", gencode_features)


def _gencode_table(rows: list, monkeypatch) -> hl.Table:
    """
    Return a stand-in GENCODE Table whose collect runs its plan on `rows`.

    :param rows: GENCODE rows (gene, feature, interval); `gene` is the gene_name.
    :param monkeypatch: Patches hl.Table.collect.
    :return: Table with the GENCODE row fields used.
    """
    row_type = hl.tstruct(
        interval=hl.tinterval(hl.tlocus("GRCh38")), gene_name=hl.tstr, feature=hl.tstr
    )
    reader = ir.TableNativeReader("gencode.ht", None, False)
    ht = hl.Table(
        ir.TableRead(
            reader, _assert_type=hl.ttable(hl.tstruct(), row_type, ["interval"])
        )
    )

    def collect(table: hl.Table) -> list:
        return [
            hl.Struct(**out)
            for r in rows
            for out in evaluate_table(
                table._tir,
                {"interval": r.interval, "gene_name": r.gene, "feature": r.feature},
                {},
            )[0]
        ]

    monkeypatch.setattr(hl.Table, "collect", collect)
    return ht


def _feature(gene: str, feature: str, contig: str, start: int, end: int) -> hl.Struct:
    """Return a GENCODE row: a feature of a gene, both ends included."""
    return hl.Struct(
        gene=gene,
        feature=feature,
        interval=hl.Interval(
            hl.Locus(contig, start, "GRCh38"),
            hl.Locus(contig, end, "GRCh38"),
            includes_end=True,
        ),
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
    "name",
    [
        "variant_exomes",
        "variant_genomes",
        "variant_joint",
        "gene_plof",
        "variant_list",
        "variant_list_joint",
        "variant_list_long",
        "variant_columns",
        "variant_list_columns",
        "gene_list",
        "gene_list_mane",
        "region_list",
        "gene_list_vep115",
        "region_list_vep115",
    ],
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
    for name in (
        "gene_genomes",
        "gene_all",
        "gene_mane",
        "gene_mane_any",
        "gene_vep115",
        "region_vep115",
    ):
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
        (
            "gene_grouped_multi",
            [
                "most_severe_consequence",
                "filters",
                "n_variants",
                "sum_AF",
                "mean_cadd_phred",
            ],
        ),
        ("region_grouped", ["filters", "n_variants"]),
        ("gene_list_grouped", ["gene", "n_variants"]),
        ("region_list_grouped", ["region", "n_variants"]),
        (
            "gene_list_grouped_multi",
            ["gene", "most_severe_consequence", "n_variants", "max_AF"],
        ),
        ("gene_list_columns", ["gene_symbols", "AF", "cadd_phred"]),
        ("region_list", ["regions", "AC", "most_severe_consequence"]),
    ],
)
def test_chosen_columns_and_groups_build(stand_in_toolbox, name, fields) -> None:
    """Chosen columns and grouped counts build on the real schema."""
    recipe = RECIPES[name]()
    result = run_on_stand_in(recipe.code, recipe.query["data_type"])["result"]
    assert set(fields) <= set(result.row)


@pytest.mark.parametrize(
    "name,fields",
    [
        (
            "gene_totals",
            [
                "n_variants",
                "sum_AF",
                "counts_most_severe_consequence",
                "fraction_true_region_flags_lcr",
                "median_AC",
            ],
        ),
        ("region_totals", ["n_variants", "stdev_AF", "count_true_region_flags_lcr"]),
        ("region_list_totals", ["n_variants", "sum_AC"]),
    ],
)
def test_totals_build(stand_in_toolbox, monkeypatch, name, fields) -> None:
    """Aggregations over all the variants build on the real schema."""
    aggregate = hl.Table.aggregate
    # A stand-in table has no rows to read: build the expression, do not run it.
    monkeypatch.setattr(
        hl.Table, "aggregate", lambda self, expr: aggregate(self, expr, _localize=False)
    )
    recipe = RECIPES[name]()
    result = run_on_stand_in(recipe.code, recipe.query["data_type"])["result"]
    assert list(result.dtype) == fields


def test_aggregate_text() -> None:
    """Steps and caveats name each aggregation and what it does with missing values."""
    totals = RECIPES["gene_totals"]()
    assert totals.query["group_by"] is None
    assert totals.query["aggregates"][1] == "counts:vep.most_severe_consequence"
    assert "result = ht.aggregate(totals)" in totals.code
    assert totals.steps[-1].startswith(
        "ht.aggregate computes, over all the variants, one row with their number "
        "(n_variants) and sum_AF (sum of freq[adj].AF), counts_most_severe_consequence "
    )
    assert (
        "sum and median skip missing values: a variant with no value in the column is "
        "left out, not counted as 0." in totals.caveats
    )
    assert "median is approximate (hl.agg.approx_median)." in totals.caveats
    assert "fraction_true counts a missing value as false." in totals.caveats
    assert any(c.startswith("A sum of AF is a cumulative") for c in totals.caveats)
    grouped = RECIPES["gene_grouped_multi"]()
    assert grouped.steps[-1] == (
        "group_by groups the variants by vep.most_severe_consequence "
        "(most_severe_consequence) and filters, aggregate counts the variants in each "
        "group (n_variants) and computes sum_AF (sum of freq[adj].AF) and "
        "mean_cadd_phred (mean of in_silico_predictors.cadd.phred), and order_by puts "
        "the largest group first; n_rows is the number of groups."
    )
    assert "filters [] (empty) is PASS." in grouped.caveats
    region = RECIPES["region_totals"]()
    assert "stdev skips missing values" in region.caveats[-2]
    assert region.caveats[-1] == "count_true counts a missing value as false."
    listed = RECIPES["gene_list_grouped_multi"]()
    assert listed.code.index("ht.explode(ht.gene_symbols") < listed.code.index(
        "grouped = ht.group_by("
    )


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
    assert grouped.query["group_by"] == ["filters"]
    assert grouped.query["aggregates"] is None
    assert any(s.startswith("group_by groups the variants") for s in grouped.steps)


@pytest.mark.parametrize(
    "kwargs,error",
    [
        ({"columns": ["filters"], "group_by": "filters"}, "not both"),
        ({"group_by": "freq[adj]"}, "cannot group"),
        ({"columns": ["nope"]}, "not a column of the exomes table"),
        ({"columns": []}, "at least one"),
        ({"columns": ["lof.pLI"]}, "not a column"),
        ({"columns": ["filters"], "aggregates": ["sum:freq[adj].AF"]}, "not both"),
        ({"aggregates": ["sum:filters"]}, "cannot be aggregated"),
        ({"aggregates": ["sum:region_flags.lcr"]}, "sum does not apply"),
        ({"aggregates": ["total:freq[adj].AF"]}, "is not an aggregation"),
        ({"group_by": ["filters", "nope"]}, "'nope' cannot group"),
        ({"group_by": ["gene_symbols"]}, "cannot group"),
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


@pytest.mark.parametrize("table", ["exomes", "genomes", "joint"])
@pytest.mark.parametrize(
    "contig,position,alleles",
    [
        ("chr1", 5, {"adj": 2}),
        ("chrX", 50_000, {"adj": 2}),
        ("chrX", 3_000_000, {"XX_adj": 2, "XY_adj": 1}),
        ("chrY", 3_000_000, {"XY_adj": 1}),
    ],
)
def test_possible_allele_number(
    stand_in_toolbox, table, contig, position, alleles
) -> None:
    """AN_possible is 2 alleles per sample, or 2 per XX and 1 per XY off the PARs."""
    recipe = lookup_variant(f"{contig}-{position}-A-T", data_types=[table])
    result = run_on_stand_in(recipe.code, table)["result"][table]
    row = build_row(table, {})
    row["locus"] = hl.Locus(contig, position, "GRCh38")
    globals_ = release_globals(table)
    meta = globals_["joint_globals"] if table == "joint" else globals_
    samples = {
        k: meta["freq_meta_sample_count"][i] for k, i in meta["freq_index_dict"].items()
    }
    out = evaluate(result._tir.new_row, {"row": row, "global": globals_})
    assert out["AN_possible"] == sum(n * samples[k] for k, n in alleles.items())


@pytest.mark.parametrize(
    "kwargs,error",
    [
        ({"data_type": "joint"}, "exomes' or 'genomes"),
        ({"mane_select_only": True, "canonical_only": True}, "not both"),
        ({"vep_version": "110"}, "'105' .* or '115'"),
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


def test_loftee_caveat_names_what_it_removes() -> None:
    """LOFTEE HC with another category (or none) says which variants it removes."""
    assert not [c for c in gene_variants("PCSK9", plof=True, lof_hc=True).caveats
                if "LOFTEE HC keeps" in c]
    both = gene_variants("PCSK9", plof=True, missense=True, lof_hc=True)
    assert ("LOFTEE HC keeps only high-confidence pLoF variants, so it removes the "
            "missense/inframe variants asked for: ask without lof_hc to keep them."
            ) in both.caveats
    every = gene_list_variants(["PCSK9"], lof_hc=True)
    assert any("removes all non-pLoF variants" in c for c in every.caveats)
    assert not [c for c in gene_variants("PCSK9", missense=True).caveats
                if "LOFTEE HC keeps" in c]


def test_transcripts_and_vep_version_text() -> None:
    """The transcripts and VEP version reach every call that reads VEP, and the text."""
    mane = gene_variants("PCSK9", mane_select_only=True)
    assert "other=True" in mane.code and "mane_select_only=True" in mane.code
    assert "Transcripts: a consequence in PCSK9's MANE Select transcript." in (
        mane.filters_applied
    )
    assert any("can be more severe" in c for c in mane.caveats)
    assert mane.query["mane_select_only"] and mane.query["vep_version"] == "105"
    # With lof_hc and no category, LOFTEE alone takes the transcript.
    hc = gene_variants("PCSK9", lof_hc=True, mane_select_only=True)
    assert "filter_by_consequence_category" not in hc.code
    assert "LOFTEE: HC in an Ensembl transcript of the gene (MANE Select)." in (
        hc.filters_applied
    )
    latest = RECIPES["gene_vep115_plot"]()
    for call in (
        "filter_by_gene_symbol(",
        "filter_by_consequence_category(",
        "filter_to_high_confidence_loftee(",
        "plot_variants(",
    ):
        start = latest.code.index(call)
        assert "use_latest=True" in latest.code[start : latest.code.index(")", start)]
    assert latest.code.count("canonical_only=True") == 3
    assert "most_severe_consequence=ht.vep115.most_severe_consequence" in latest.code
    assert "vep.most_severe_consequence" not in latest.code
    assert any("in GENCODE v49" in f for f in latest.filters_applied)
    assert any("VEP 115 (GENCODE v49) is newer" in c for c in latest.caveats)
    assert latest.query["vep_version"] == "115"
    # Neither option: the calls are as before.
    plain = gene_variants("PCSK9", plof=True, lof_hc=True, plot=True)
    assert "use_latest" not in plain.code and "_only=True" not in plain.code
    region = region_variants("1-100-200")
    assert "filter_by_consequence_category" not in region.code
    listed = RECIPES["gene_list_vep115"]()
    assert "filter_by_gene_symbols(genes, use_latest=True, " in listed.code
    assert any(
        c.startswith("vep115_transcript_consequences keeps only")
        and "MANE Select" in c
        for c in listed.caveats
    )
    regions = RECIPES["region_list_vep115_plot"]()
    assert "groups=regions,\n    canonical_only=True,\n    use_latest=True," in (
        regions.code
    )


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
        (7.087e-07, "7.087\u00a0×\u00a010⁻⁷"),
        (-1.5e-12, "-1.500\u00a0×\u00a010⁻¹²"),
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
    assert s["afs"] == {"exomes": 0.0006317, "genomes": 0.004773}


def test_lookup_variant_summary_low_coverage() -> None:
    """AN below half the possible AN is reported per table and in the text."""
    recipe = lookup_variant("1-55051215-G-GA", data_types=["exomes", "genomes"])
    common = {"locus": "chr1:55051215", "alleles": ["G", "GA"], "filters": []}
    result = {
        "exomes": _table({**common, "AC": 192, "AN": 303936, "AN_possible": 1461894,
                          "AF": 0.0006317, "homozygote_count": 2}),
        "genomes": _table({**common, "AC": 727, "AN": 152324, "AN_possible": 152430,
                           "AF": 0.004773, "homozygote_count": 9}),
    }
    s = summarize(recipe, result)
    assert s["afs"] == {"genomes": 0.004773}
    assert s["text"].endswith("; low coverage in exomes (AN 21% of possible).")
    exomes, genomes = s["qc"]
    assert exomes["low_coverage"] and exomes["an_share"] == 0.2079
    assert not genomes["low_coverage"] and genomes["an_share"] == 0.9993
    assert s["low_coverage"] and s["an_share"] == exomes["an_share"]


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
    mane = summarize(RECIPES["gene_vep115"](), _table({}))
    assert mane["text"].endswith(
        ": pLoF, missense/inframe in canonical; LOFTEE HC in canonical; VEP 115; PASS."
    )
    mane = summarize(gene_variants("PCSK9", mane_select_only=True), _table({}))
    assert "any consequence in MANE Select; PASS." in mane["text"]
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
    assert s["loeuf"] == 1.144135 and s["flagged"]
    assert summarize(gene_constraint("PCSK9"), _table())["value"] == "Not found"


@pytest.mark.parametrize(
    "percentile,rank", [(71, "71st"), (12, "12th"), (2, "2nd"), (93, "93rd"), (0, "0th")]
)
def test_gene_constraint_summary_percentile(percentile, rank) -> None:
    """The LOEUF percentile goes with the LOEUF, in the text and the detail line."""
    row = {"gene": "PCSK9", "transcript": "ENST00000302118", "mane_select": True,
           "loeuf": 1.144135, "loeuf_percentile": percentile, "pli": 0.0,
           "mis_z": 1.236046, "lof_obs": 57, "lof_exp": 62.116009}
    s = summarize(gene_constraint("PCSK9"), _table(row))
    assert s["text"].startswith(f"PCSK9: LOEUF 1.14 ({rank} percentile), pLI 0.00")
    assert s["detail"].startswith(
        f"{rank} percentile of genes (lower is more constrained) · pLoF observed 57"
    )
    assert s["loeuf"] == 1.144135 and not s["flagged"]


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


def test_grouped_summary_with_aggregations() -> None:
    """Several group columns are joined with "/"; the first aggregation is quoted."""
    recipe = RECIPES["gene_grouped_multi"]()
    frameshift = {
        "most_severe_consequence": "frameshift_variant",
        "filters": [],
        "n_variants": 67,
        "sum_AF": 0.00022071,
        "mean_cadd_phred": 26.29,
    }
    stop = {
        "most_severe_consequence": "stop_gained",
        "filters": ["AC0"],
        "n_variants": 31,
        "sum_AF": 0.0001619,
        "mean_cadd_phred": 39.84,
    }
    s = summarize(recipe, _table(frameshift, stop))
    assert s["text"] == (
        "98 variants in PCSK9 (exomes v4.1.1): pLoF; LOFTEE HC; PASS; adj AF ≤ 0.001. "
        "By vep.most_severe_consequence and filters: 2 groups, the largest "
        "frameshift_variant / PASS (67 variants; sum_AF = 0.0002207)."
    )
    assert s["detail"] == "2 groups by vep.most_severe_consequence and filters"
    s = summarize(recipe, _table(frameshift))
    assert s["text"].endswith(
        "1 group, frameshift_variant / PASS (67 variants; sum_AF = 0.0002207)."
    )
    assert s["detail"] == "1 group by vep.most_severe_consequence and filters"


def test_totals_summary() -> None:
    """The first number aggregated is the headline; counters show their top values."""
    recipe = RECIPES["gene_totals"]()
    s = summarize(
        recipe,
        {
            "n_variants": 127,
            "sum_AF": 0.0007126,
            "counts_most_severe_consequence": {
                "frameshift_variant": 67,
                "stop_gained": 31,
                "splice_donor_variant": 17,
                "splice_acceptor_variant": 12,
            },
            "fraction_true_region_flags_lcr": 0.0,
            "median_AC": None,
        },
    )
    assert s["text"] == (
        "127 variants in PCSK9 (exomes v4.1.1): pLoF; PASS. sum_AF = 0.0007126; "
        "counts_most_severe_consequence = frameshift_variant 67, stop_gained 31, "
        "splice_donor_variant 17, ...; fraction_true_region_flags_lcr = 0; "
        "median_AC = missing."
    )
    assert (s["label"], s["value"], s["detail"]) == (
        "sum_AF",
        "0.0007126",
        "over 127 variants",
    )
    counts = gene_variants(
        "PCSK9", aggregates=["counts:vep.most_severe_consequence"]
    )
    s = summarize(
        counts, {"n_variants": 0, "counts_most_severe_consequence": {}}
    )
    assert s["text"].endswith("counts_most_severe_consequence = none.")
    assert (s["label"], s["value"], s["detail"]) == ("Variants", "0", "")


def test_constraint_summary_without_loeuf() -> None:
    """Chosen constraint columns without LOEUF name the transcript instead."""
    row = {"gene": "PCSK9", "transcript": "ENST00000302118", "mane_select": True,
           "mis_z": 1.236046}
    s = summarize(gene_constraint("PCSK9", columns=["mis.z_score"]), _table(row))
    assert (s["label"], s["value"]) == ("Transcript", "ENST00000302118")
    assert s["text"] == "PCSK9: ENST00000302118 (MANE Select), constraint v4.1.2."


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
    assert s["text"] == (
        "2,788 PASS variants in PCSK9 (exomes v4.1.1), binned by adj AC and AF: "
        "1,279 (46%) are singletons and 25 (1%) have AF 1.0% or more."
    )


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
    # One row per gene and annotation: the same stop-gain is HC on some transcripts
    # and LC on others.
    low = {**pext_row, "lof": "LC", "exp_prop_mean": 0.00001}
    pext = summarize(variant_pext("1-55039870-G-A"), _table(pext_row, low))
    assert "(2 rows, one per gene and annotation; the first is shown)" in pext["text"]


@pytest.mark.parametrize("variant", ["1-55051215-G-GA", "chr1:55051215:GA:G"])
def test_variant_pext_refuses_indels(variant) -> None:
    """An indel is refused before anything is read, since pext has SNVs only."""
    with pytest.raises(ValueError, match=f"'{variant}' is an indel") as e:
        variant_pext(variant)
    assert "Try 1-55039870-G-A" in str(e.value)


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
    # A region names its bases with no row; pext counts only bases with a score.
    region = summarize(region_coverage("1-100-1099"), {"summary": {
        "bases_requested": 1000, "bases": 880, "mean_depth": 30.0,
        "median_depth": 30.0, "mean_fraction_over_20": 0.9}, "bases": _table()})
    assert "120 of 1,000 bases have no data" in region["text"]
    assert "bases_requested=1000," in region_coverage("1-100-1099").code
    assert "bases_requested" not in region_coverage("PCSK9").code
    pext = summarize(region_pext("PCSK9"), {"summary": {
        "bases": 10, "bases_without_score": 4, "mean_exp_prop_mean": 0.5,
        "min_exp_prop_mean": 0.1, "max_exp_prop_mean": 0.9}, "bases": _table()})
    assert "over 6 bases of PCSK9 with a score" in pext["text"]
    nan_only = summarize(region_pext("PCSK9"), {"summary": {
        "bases": 3, "bases_without_score": 3, "mean_exp_prop_mean": None},
        "bases": _table()})
    assert nan_only["value"] == "None"


def test_summary_of_an_unexpected_shape_is_none() -> None:
    """A result without the recipe's usual shape gets no summary, not an error."""
    assert summarize(gene_constraint("PCSK9"), "not a table") is None


# --- Lists -------------------------------------------------------------------------


@pytest.mark.parametrize(
    "build,error",
    [
        (lambda: lookup_variants("1-55051215-G-GA"), "variants must be a list"),
        (lambda: lookup_variants([]), "The list has no variants"),
        (
            lambda: lookup_variants(["1-55051215-G-GA", "rs1", "1-2-3"]),
            "2 of 3 entries are not valid: 'rs1' is an rsID, not a variant ID",
        ),
        (lambda: lookup_variants([f"rs{i}" for i in range(5)]), r"\(and 2 more\)"),
        (
            lambda: lookup_variants(["1-55051215-G-GA"], data_types=[]),
            "data_types must include",
        ),
        (
            lambda: gene_list_variants([f"G{i}" for i in range(MAX_GENES + 1)]),
            r"limited to 100 genes here \(101 given\); split the list",
        ),
        (
            lambda: gene_list_variants(["G"] * (10 * MAX_GENES + 1)),
            r"limited to 100 genes here \(1,001 given\)",
        ),
        (
            lambda: gene_list_variants(
                ["PCSK9"], mane_select_only=True, canonical_only=True
            ),
            "not both",
        ),
        (
            lambda: region_list_variants(["1-100-200"], vep_version="VEP 114"),
            "vep_version must be",
        ),
        (
            lambda: gene_list_variants(["PCSK9"], data_type="joint"),
            "exomes' or 'genomes",
        ),
        (
            lambda: gene_list_variants(["PCSK9"], group_by="regions"),
            r"or gene_symbols \(counts per listed gene\)",
        ),
        (
            lambda: region_list_variants(["1-100-200"], group_by="gene_symbols"),
            r"or regions \(counts per listed region\)",
        ),
        (lambda: region_variants("1-100-200", group_by="regions"), "cannot group"),
        (
            lambda: region_list_variants(
                [f"1-{i * 10**6 + 1}-{(i + 1) * 10**6}" for i in range(11)]
            ),
            "The regions span 11,000,000 bp",
        ),
        (
            lambda: gene_list_constraint(["PCSK9", 'TP53")\nimport os']),
            "not a gene symbol",
        ),
    ],
)
def test_lists_reject(build, error) -> None:
    """Lists name their bad entries and are refused when empty or too long."""
    with pytest.raises(ValueError, match=error):
        build()


def test_lists_are_normalized_and_deduplicated() -> None:
    """Entries are normalized, and repeats are dropped in order."""
    recipe = lookup_variants(
        ["1-55051215-G-GA", "chr1:55051215:G:GA", "X-31241164-C-T"]
    )
    assert recipe.query["variants"] == ["chr1-55051215-G-GA", "chrX-31241164-C-T"]
    assert 'variants = ["chr1-55051215-G-GA", "chrX-31241164-C-T"]' in recipe.code
    regions = region_list_variants(
        ["chr1:55,039,447-55,064,852", "1-55039447-55064852"]
    )
    assert regions.query["regions"] == ["chr1:55039447-55064852"]
    assert 'regions = ["chr1:55039447-55064852"]' in regions.code
    assert gene_list_variants([" PCSK9 ", "PCSK9"]).query["genes"] == ["PCSK9"]


def test_list_lines_wrap_as_black_does() -> None:
    """A list that does not fit on one line has one entry per line."""
    assert _list_lines("genes", ["PCSK9", "LDLR"]) == ['genes = ["PCSK9", "LDLR"]']
    lines = _list_lines("genes", [f"GENE{i}" for i in range(20)])
    assert lines[:2] == ["genes = [", '    "GENE0",'] and lines[-1] == "]"
    code = "\n".join(lines) + "\n"
    assert black.format_str(code, mode=black.Mode()) == code


def test_list_recipe_text() -> None:
    """List recipes call the list functions and keep the list column in each row."""
    genes = RECIPES["gene_list"]()
    assert "ht = filter_by_gene_symbols(genes, " in genes.code
    assert "gene_symbol=genes" in genes.code
    assert "gene_symbols=ht.gene_symbols," in genes.code
    assert "3 listed genes" in genes.filters_applied[0]
    grouped = RECIPES["region_list_grouped"]()
    assert 'ht = ht.explode(ht.regions, name="region")' in grouped.code
    assert "grouped = ht.group_by(region=ht.region)" in grouped.code
    assert grouped.steps[-2].startswith("explode gives each variant one row")
    assert grouped.steps[-1].startswith(
        "group_by groups the variants by listed region (region),"
    )
    variants = RECIPES["variant_list_long"]()
    assert variants.code.count("ht = get_variants(variants, ") == 1
    assert "12 listed" in variants.filters_applied[0]
    constraint = RECIPES["constraint_list"]()
    assert 'ht = get_gene_constraint(genes, version="4.1.1")' in constraint.code


@pytest.mark.parametrize("name", ["constraint", "constraint_list", "constraint_plofs"])
def test_constraint_code_explains_the_version(name) -> None:
    """The release passed as version is said to pair with the constraint version."""
    lines = RECIPES[name]().code.split("\n")
    note = "# version is the gnomAD release (4.1.1); its constraint table is v4.1.2."
    assert lines[lines.index(note) + 1].endswith('version="4.1.1")')


@pytest.mark.parametrize(
    "text,kind,filename,items,skipped",
    [
        (
            "1-55051215-G-GA\n\n# note\nX-31241164-C-T, 1-55039870-G-A\n",
            "variant",
            "",
            ["1-55051215-G-GA", "X-31241164-C-T", "1-55039870-G-A"],
            0,
        ),
        ("variant_id\n1-55051215-G-GA\n", "variant", "", ["1-55051215-G-GA"], 1),
        ("chr1-55051215-G-GA\tnote\n", "variant", "x.tsv", ["chr1-55051215-G-GA"], 0),
        (
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n"
            "1\t55051215\trs1\tG\tGA,GT\n1\t100\t.\tA\t*\n",
            "variant",
            "x.vcf",
            ["1-55051215-G-GA", "1-55051215-G-GT"],
            0,
        ),
        (
            "gene_symbol\nPCSK9\nLDLR, APOB;TP53 BRCA1\n",
            "gene",
            "",
            ["PCSK9", "LDLR", "APOB", "TP53", "BRCA1"],
            1,
        ),
        ("PCSK9\tlipids\nLDLR\tlipids\n", "gene", "genes.tsv", ["PCSK9", "LDLR"], 0),
        ('symbol,score\n"PCSK9",1\nLDLR,2\n', "gene", "G.CSV", ["PCSK9", "LDLR"], 1),
        (
            "track name=x\nbrowser position chr1\nchr1\t99\t200\tA\n",
            "region",
            "x.bed",
            ["chr1-100-200"],
            0,
        ),
        (
            "region\n1-55039447-55064852; 19-11089462-11133820\n",
            "region",
            "",
            ["1-55039447-55064852", "19-11089462-11133820"],
            1,
        ),
    ],
)
def test_read_list(text, kind, filename, items, skipped) -> None:
    """Pasted lists, TSV/CSV columns, VCF and BED files give entries in order."""
    assert read_list(text, kind, filename) == {"items": items, "skipped": skipped}


def test_read_list_rejects_an_unknown_kind() -> None:
    """Only variant, gene, and region lists are read."""
    with pytest.raises(ValueError, match="kind must be"):
        read_list("PCSK9", "transcript")


def test_lookup_variants_summary() -> None:
    """The summary counts the listed variants found and names the rest."""
    recipe = lookup_variants(
        ["1-55051215-G-GA", "X-31241164-C-T", "1-55051215-G-T"],
        data_types=["exomes", "joint"],
    )
    exomes = _table(
        {"locus": "chr1:55051215", "alleles": ["G", "GA"], "filters": []},
        {"locus": "chrX:31241164", "alleles": ["C", "T"], "filters": ["AC0"]},
    )
    joint = _table({"locus": "chr1:55051215", "alleles": ["G", "GA"],
                    "exomes_filters": [], "genomes_filters": ["AC0"]})
    s = summarize(recipe, {"exomes": exomes, "joint": joint})
    assert s["text"] == (
        "Found 2 of 3 listed variants: 2 in exomes v4.1.1 and 1 in joint v4.1. Not "
        "in any table read: chr1-55051215-G-T."
    )
    assert (s["label"], s["value"]) == ("Found", "2 of 3")
    assert [q["filters"] for q in s["qc"]] == [
        "2 found · 1 PASS · 1 fail QC", "1 found · 0 PASS · 1 fail QC",
    ]
    assert [q["status"] for q in s["qc"]] == ["mixed", "mixed"]
    assert [(q["n_found"], q["n_pass"], q["n_fail"]) for q in s["qc"]] == [
        (2, 1, 1), (1, 0, 1),
    ]
    assert s["missing"] == {
        "label": "Listed variants not in any table read",
        "items": ["chr1-55051215-G-T"],
    }
    cut = {**exomes, "truncated": True, "n_rows": 5}
    s = summarize(recipe, {"exomes": cut, "joint": joint})
    assert "missing" not in s
    # QC is counted from the rows returned, and says so when the table was cut.
    assert s["qc"][0]["filters"] == "5 found · of the 2 shown, 1 PASS · 1 fail QC"
    assert (s["qc"][0]["n_shown"], s["qc"][0]["n_pass"]) == (2, 1)
    passing = _table({"locus": "chr1:55051215", "alleles": ["G", "GA"], "filters": []})
    none = _table()
    s = summarize(recipe, {"exomes": passing, "joint": none})
    assert [q["status"] for q in s["qc"]] == ["pass", "absent"]


def test_age_distribution_filters() -> None:
    """Carrier ages say they keep failing variants and do not show the filters."""
    (note,) = age_distribution("1-55051215-G-GA").filters_not_applied
    assert note.startswith("No PASS filter:")
    assert "does not show its filters" in note


def test_gene_list_summary() -> None:
    """Listed genes with no variants are named, matching symbols in upper case."""
    recipe = gene_list_variants(["pcsk9", "LDLR", "NOTAGENE"], plof=True)
    rows = _table({"gene_symbols": ["PCSK9"]}, {"gene_symbols": ["LDLR", "PCSK9"]})
    s = summarize(recipe, rows)
    assert s["text"] == (
        "2 variants in 3 listed genes (exomes v4.1.1): pLoF; PASS. No variants for "
        "NOTAGENE."
    )
    assert s["missing"] == {
        "label": "Listed genes with no variants", "items": ["NOTAGENE"],
    }
    cut = {**rows, "truncated": True}
    assert "missing" not in summarize(recipe, cut)
    by_filters = gene_list_variants(
        ["PCSK9", "NOTAGENE"], pass_only=False, group_by="filters"
    )
    s = summarize(by_filters, _table({"filters": [], "n_variants": 3}))
    assert "missing" not in s and "No variants for" not in s["text"]


def test_list_grouped_summaries() -> None:
    """Counts per listed gene or region say how many have variants."""
    recipe = gene_list_variants(
        ["APOB", "LDLR", "PCSK9"], plof=True, group_by="gene_symbols"
    )
    s = summarize(recipe, _table({"gene": "APOB", "n_variants": 334},
                                 {"gene": "LDLR", "n_variants": 209}))
    assert s["text"] == (
        "3 listed genes (exomes v4.1.1): pLoF; PASS. 2 of 3 listed genes have "
        "variants; the most, APOB, has 334. No variants for PCSK9."
    )
    assert (s["value"], s["detail"]) == (
        "543",
        "2 groups by gene; a variant in two listed genes counts for each",
    )
    assert s["missing"]["items"] == ["PCSK9"]
    regions = region_list_variants(["1-100-200", "1-300-400"], group_by="regions")
    s = summarize(regions, _table({"region": "chr1:100-200", "n_variants": 4}))
    assert "1 of 2 listed regions have variants; the most, chr1:100-200, has 4." in (
        s["text"]
    )
    assert s["missing"] == {
        "label": "Listed regions with no variants", "items": ["chr1:300-400"],
    }


def test_gene_list_constraint_summary() -> None:
    """One row per gene (MANE Select first), the lowest LOEUF, flags, and misses."""
    recipe = gene_list_constraint(["PCSK9", "LDLR", "NOTAGENE"])
    s = summarize(recipe, _table(
        {"gene": "PCSK9", "transcript": "ENST0000000001", "mane_select": False,
         "loeuf": 0.2, "constraint_flags": []},
        {"gene": "PCSK9", "transcript": "ENST00000302118", "mane_select": True,
         "loeuf": 1.144135, "constraint_flags": []},
        {"gene": "LDLR", "transcript": "ENST00000558518", "mane_select": True,
         "loeuf": 0.523, "constraint_flags": ["no_exp_lof"]},
    ))
    assert s["text"] == (
        "Constraint for 2 of 3 listed genes (constraint v4.1.2, MANE Select or "
        "canonical). Lowest LOEUF: LDLR 0.52. Flagged, do not interpret: LDLR. No "
        "row for NOTAGENE (check aliases and case)."
    )
    assert (s["value"], s["detail"]) == ("2 of 3", "3 transcript rows")
    assert s["missing"]["items"] == ["NOTAGENE"]


def test_answer_raises_the_row_limit_to_cover_a_list(monkeypatch) -> None:
    """Variant and constraint lists return a row for every listed entry."""
    limits = []

    def run_code(code, limit, use_cache, figure_format):
        limits.append(limit)
        return {"ok": False, "error": "not run"}

    monkeypatch.setattr("gnomad_toolbox.assistant.recipes.run_code", run_code)
    variants = lookup_variants([f"1-{100 + i}-A-T" for i in range(60)])
    constraint = gene_list_constraint([f"G{i}" for i in range(40)])
    genes = gene_list_variants(["PCSK9"])
    assert [min_rows(r) for r in (variants, constraint, genes)] == [60, 80, 0]
    for recipe in (variants, constraint, genes):
        assert answer(recipe, limit=50)["error"] == "not run"
    assert limits == [60, 80, 50]


@pytest.fixture
def stand_in_reads(monkeypatch):
    """Let toolbox functions read stand-in release tables, offline."""
    init_hail()
    monkeypatch.setattr(GnomadPublicResource, "is_resource_available", lambda s: True)


def _plan_rows(ht: hl.Table, locus: str) -> list:
    """
    Run an exomes query plan on one stand-in row.

    :param ht: Table built from the stand-in exomes table.
    :param locus: Locus of the row, e.g. "chr1:100".
    :return: Output rows.
    """
    contig, position = locus.split(":")
    row = build_row("exomes", {})
    row["locus"] = hl.Locus(contig, int(position), "GRCh38")
    row["alleles"] = ["A", "T"]
    return evaluate_table(ht._tir, row, release_globals("exomes"))[0]


@pytest.mark.parametrize(
    "locus,regions",
    [
        ("chr1:99", None),
        ("chr1:100", ["chr1:100-200"]),
        ("chr1:200", ["chr1:100-200", "chr1:150-300"]),
        ("chr1:201", ["chr1:150-300"]),
        ("chr1:301", None),
        ("chr2:150", None),
        ("chr2:5", ["chr2:5-5"]),
    ],
)
def test_filter_by_regions(stand_in_reads, locus, regions) -> None:
    """Both ends of each region are kept, and each variant names its regions."""
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.filter_by_regions(
            ["chr1:100-200", "chr1:150-300", "chr2:5-5"],
            data_type="exomes",
            version="4.1.1",
        )
    rows = _plan_rows(ht, locus)
    assert [r["regions"] for r in rows] == ([regions] if regions else [])


GENCODE = [
    ("GENEA", "gene", 1000, 5000),
    ("GENEA", "UTR", 1000, 1999),
    ("GENEA", "CDS", 2000, 2100),
    ("GENEA", "CDS", 3000, 3100),
    ("GENEB", "gene", 2050, 9000),
    ("GENEB", "exon", 2050, 2300),
]


def _gencode() -> list:
    """Return GENCODE rows of two overlapping genes on chr1."""
    init_hail()
    return [_feature(g, f, "chr1", start, end) for g, f, start, end in GENCODE]


def test_gene_regions() -> None:
    """Each gene's CDS (else UTR, else exons), padded and kept inside the gene."""
    assert filtering_variant._gene_regions(_gencode(), 75) == {
        ("GENEA", "chr1"): [(1925, 2175), (2925, 3175)],
        ("GENEB", "chr1"): [(2050, 2375)],
    }
    open_interval = hl.Interval(
        hl.Locus("chr1", 10, "GRCh38"),
        hl.Locus("chr1", 20, "GRCh38"),
        includes_start=False,
    )
    assert filtering_variant._closed_range(open_interval) == (11, 19)


def test_gencode_features_are_read_once(monkeypatch) -> None:
    """GENCODE is read once for the genes not yet kept, then from memory or disk."""
    rows = _gencode() + [_feature("C1orf112", "gene", "chr1", 20_000, 21_000)]
    scans = []

    def gencode(dataset, version):
        scans.append(version)
        return _gencode_table(rows, monkeypatch)

    monkeypatch.setattr(load_data, "_get_dataset", gencode)

    def features(genes):
        found = load_data.get_gencode_features(genes, version="v39")
        return [(r.gene, r.feature, *load_data._closed_range(r.interval)) for r in found]

    assert features("genea") == [
        (g, f, start, end) for g, f, start, end in GENCODE if g == "GENEA"
    ]
    assert len(scans) == 1
    assert {g for g, *_ in features(["GENEA", "GENEB", "NOPE"])} == {"GENEA", "GENEB"}
    assert features(["NOPE"]) == []
    assert len(scans) == 2
    # Symbols match in any case, and rows give the GENCODE symbol.
    assert features(["c1ORF112"]) == [("C1orf112", "gene", 20_000, 21_000)]
    assert len(scans) == 3
    # A new process finds the rows in the cache file, which holds only rows read
    # from GENCODE, not other changes to the rows kept in memory.
    load_data._GENCODE_ROWS["v39"]["FAKE"] = [["FAKE", "gene", "chr1", 1, 2]]
    assert features(["FAKE"]) == [("FAKE", "gene", 1, 2)]
    monkeypatch.setattr(load_data, "_GENCODE_ROWS", {})
    assert len(features(["GENEB", "C1ORF112"])) == 3
    assert len(scans) == 3
    path = os.path.join(load_data.cache_dir(), "gencode", "v39.json")
    assert "FAKE" not in load_data._read_json(path)
    # Rows from an older cache, without the symbol, are read again.
    load_data._write_json(path, {"GENEA": [["gene", "chr1", 1000, 5000]]})
    monkeypatch.setattr(load_data, "_GENCODE_ROWS", {})
    assert len(features(["GENEA"])) == 4
    assert len(scans) == 4
    with pytest.raises(ValueError, match="GENCODE version v1 is not supported"):
        load_data.get_gencode_features("GENEA", version="v1")


def test_merge_ranges() -> None:
    """Overlapping and touching ranges merge; with a gap, nearby ones do too."""
    ranges = [(300, 400), (100, 200), (201, 250), (30_000, 30_010)]
    assert filtering_variant._merge_ranges(ranges) == [
        (100, 250),
        (300, 400),
        (30_000, 30_010),
    ]
    assert filtering_variant._merge_ranges(ranges, 20_000) == [(100, 400)] + [
        (30_000, 30_010)
    ]


@pytest.mark.parametrize(
    "locus,kept",
    [
        ("chr1:99", False),
        ("chr1:150", True),
        ("chr1:250", False),
        ("chr1:300", True),
        ("chr1:10000", True),
        ("chr1:10001", False),
        ("chr2:5", True),
        ("chr2:6", False),
    ],
)
def test_filter_to_ranges(stand_in_reads, locus, kept) -> None:
    """Nearby ranges are read as one span, and only the ranges' rows are kept."""
    ranges = {"chr1": [(100, 200), (300, 400), (10_000, 10_000)], "chr2": [(5, 5)]}
    with _stand_in_hail("exomes", []):
        ht = filtering_variant._filter_to_ranges(
            _get_dataset(data_type="exomes", version="4.1.1"), ranges
        )
    spans = [
        (str(i.start.locus), str(i.end.locus)) for i in ht._tir.child.intervals
    ]
    assert spans == [("chr1:100", "chr1:10000"), ("chr2:5", "chr2:5")]
    assert len(_plan_rows(ht, locus)) == int(kept)


def test_get_single_variant_reads_once(stand_in_reads, monkeypatch) -> None:
    """get_single_variant runs no Hail job: the caller's read is the only one."""
    monkeypatch.setattr(hl.Table, "count", lambda self: pytest.fail("counted"))
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.get_single_variant(
            "chr1-55051215-G-GA", data_type="exomes", version="4.1.1"
        )
    row = build_row("exomes", {})
    row["locus"] = hl.Locus("chr1", 55051215, "GRCh38")
    for alleles, kept in ((["G", "GA"], True), (["G", "T"], False)):
        row["alleles"] = alleles
        out = evaluate_table(ht._tir, row, release_globals("exomes"))[0]
        assert len(out) == int(kept)


def test_ancestry_callstats_evaluates_once(stand_in_reads) -> None:
    """The frequency metadata is evaluated once, and unknown groups raise."""
    evals = []
    with _stand_in_hail("exomes", []):
        stand_in_eval = hl.eval
        # Set by hand: _stand_in_hail restores hl.eval when the block ends.
        hl.eval = lambda e: evals.append(e) or stand_in_eval(e)
        try:
            ht = filtering_frequency.get_ancestry_callstats(
                ["afr", "NFE"], data_type="exomes", version="4.1.1"
            )
            assert len(evals) == 1
            one = filtering_frequency.get_ancestry_callstats(
                "afr", data_type="exomes", version="4.1.1"
            )
            with pytest.raises(ValueError, match=r"group\(s\) ami"):
                filtering_frequency.get_ancestry_callstats(
                    "ami", data_type="exomes", version="4.1.1"
                )
        finally:
            hl.eval = stand_in_eval
    assert list(ht.row) == ["locus", "alleles", "filters", "afr", "nfe"]
    assert list(ht.sample_count.dtype) == ["afr", "nfe"]
    assert one.sample_count.dtype == hl.tint32


def test_ancestry_callstats_subsets_and_joint(stand_in_reads) -> None:
    """Subsets (hgdp, tgp, non_ukb) have their own groups; joint uses joint.freq."""
    with _stand_in_hail("genomes", []):
        ht = filtering_frequency.get_ancestry_callstats(
            ["yri", "CEU"], subset="tgp", data_type="genomes", version="4.1.1"
        )
        with pytest.raises(ValueError, match="hgdp subset of this Table. Groups: adygei"):
            filtering_frequency.get_ancestry_callstats(
                "afr", subset="hgdp", data_type="genomes", version="4.1.1"
            )
    assert list(ht.row) == ["locus", "alleles", "filters", "yri", "ceu"]
    assert list(ht.sample_count.dtype) == ["yri", "ceu"]
    with _stand_in_hail("joint", []):
        joint = filtering_frequency.get_ancestry_callstats(
            "afr", data_type="joint", version="4.1"
        )
    assert list(joint.row) == [
        "locus", "alleles", "exomes_filters", "genomes_filters", "afr"
    ]
    row = build_row("joint", {"joint.freq": [{"AC": 1}] * 200})
    out = evaluate_table(joint._tir, row, release_globals("joint"))[0]
    assert out[0]["afr"]["AC"] == 1


@pytest.mark.parametrize(
    "locus,genes",
    [
        ("chr1:1500", None),
        ("chr1:1924", None),
        ("chr1:1925", ["GENEA"]),
        ("chr1:2060", ["GENEA", "GENEB"]),
        ("chr1:2176", ["GENEB"]),
        ("chr1:2376", None),
        ("chr1:3175", ["GENEA"]),
        ("chr1:3176", None),
    ],
)
def test_filter_by_gene_symbols(stand_in_reads, monkeypatch, locus, genes) -> None:
    """Variants near each gene's coding exons are kept and name their genes."""
    rows = _gencode()
    monkeypatch.setattr(
        filtering_variant,
        "get_gencode_features",
        lambda genes, **kw: [r for r in rows if r.gene in genes],
    )
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.filter_by_gene_symbols(
            ["GENEB", "GENEA"], data_type="exomes", version="4.1.1"
        )
        one = filtering_variant.filter_by_gene_symbol(
            "GENEA", data_type="exomes", version="4.1.1"
        )
    out = _plan_rows(ht, locus)
    assert [r["gene_symbols"] for r in out] == ([genes] if genes else [])
    # One gene keeps the same variants, without naming the gene.
    one_rows = _plan_rows(one, locus)
    assert len(one_rows) == int(bool(genes) and "GENEA" in genes)
    assert all("gene_symbols" not in r for r in one_rows)


def test_gene_variants_are_read_as_one_span(stand_in_reads, monkeypatch) -> None:
    """A gene's nearby coding exons are read as one span, then filtered exactly."""
    monkeypatch.setattr(
        filtering_variant,
        "get_gencode_features",
        lambda genes, **kw: [r for r in _gencode() if r.gene in genes],
    )
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.filter_by_gene_symbol(
            "GENEA", data_type="exomes", version="4.1.1"
        )
    read = ht._tir.child
    assert type(read).__name__ == "TableFilterIntervals"
    assert [(i.start.locus.position, i.end.locus.position) for i in read.intervals] == [
        (1925, 3175)
    ]
    assert len(_plan_rows(ht, "chr1:2500")) == 0
    assert len(_plan_rows(ht, "chr1:2925")) == 1


@pytest.mark.parametrize(
    "kwargs,path",
    [
        ({"data_type": "joint"}, "release/4.1/ht/joint/gnomad.joint.v4.1.sites.ht"),
        ({"dataset": "coverage"}, "release/4.0/coverage/exomes/"),
        (
            {"dataset": "coverage", "data_type": "genomes"},
            "release/3.0.1/coverage/genomes/",
        ),
        ({"dataset": "coverage", "version": "4.0"}, "release/4.0/coverage/exomes/"),
        ({"dataset": "constraint"}, "release/4.1.2/constraint/"),
        ({"dataset": "constraint", "version": "4.1.1"}, "release/4.1.1/constraint/"),
    ],
)
def test_default_versions(stand_in_reads, monkeypatch, kwargs, path) -> None:
    """Joint, coverage, and constraint load without a version."""
    read = []
    monkeypatch.setattr(hl, "read_table", lambda p, *a, **k: read.append(p))
    load_data.get_gnomad_release(**kwargs)
    assert path in read[0]


def test_pext_for_variant_takes_its_data_type(monkeypatch) -> None:
    """data_type="annotation_level" is accepted; base level is explained."""
    calls = []
    monkeypatch.setattr(
        filtering_pext, "get_single_variant", lambda **kw: calls.append(kw)
    )
    filtering_pext.get_pext_for_variant(
        "chr1-55039870-G-A", data_type="annotation_level", version="v10"
    )
    assert calls[0]["data_type"] == "annotation_level"
    assert calls[0]["version"] == "v10"
    with pytest.raises(ValueError, match="annotation-level pext Table"):
        filtering_pext.get_pext_for_variant("chr1-1-A-G", data_type="base_level")


def test_missing_data_type_is_explained(stand_in_reads) -> None:
    """A dataset whose data types differ from the session's asks for one."""
    with pytest.raises(ValueError, match="pext dataset needs a data_type: one of"):
        load_data.get_gnomad_release("pext")
    with pytest.raises(ValueError, match="coverage is not available for joint"):
        load_data.get_gnomad_release("coverage", data_type="joint")


def test_list_functions_reject(stand_in_reads, monkeypatch) -> None:
    """Empty lists, bad variant IDs, and genes with no GENCODE rows raise."""
    monkeypatch.setattr(filtering_variant, "get_gencode_features", lambda *a, **k: [])
    with _stand_in_hail("exomes", []):
        with pytest.raises(ValueError, match="No intervals match the gene symbols"):
            filtering_variant.filter_by_gene_symbols(["NOPE"])
        with pytest.raises(ValueError, match="No intervals match the gene symbol "):
            filtering_variant.filter_by_gene_symbol("NOPE")
        with pytest.raises(ValueError, match="Invalid variant format"):
            filtering_variant.get_variants(["1-2-3"])
        for f in (
            filtering_variant.filter_by_gene_symbols,
            filtering_variant.filter_by_regions,
            filtering_variant.get_variants,
        ):
            with pytest.raises(ValueError, match="at least one"):
                f([])


def test_get_variants_reads_only_the_listed_loci(stand_in_reads) -> None:
    """get_variants reads one-base intervals at the listed loci, then the alleles."""
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.get_variants(
            ["chr1-55051215-G-GA", "chrX:31241164:C:T"],
            data_type="exomes",
            version="4.1.1",
        )
    intervals = ht._tir.child.intervals
    bounds = [(i.start.locus, i.end.locus, i.includes_end) for i in intervals]
    assert [(str(a), str(b), end) for a, b, end in bounds] == [
        ("chr1:55051215", "chr1:55051215", True),
        ("chrX:31241164", "chrX:31241164", True),
    ]
    assert _plan_rows(ht, "chr1:55051216") == []


def test_loftee_takes_a_gene_list(stand_in_toolbox, monkeypatch) -> None:
    """filter_to_high_confidence_loftee keeps HC in any listed gene, in any case."""
    asked = []

    def gencode_features(genes, **kw):
        asked.append(genes)
        return [_feature(g, "gene", "chr1", 100, 200) for g in ("C1orf112", "LDLR")]

    monkeypatch.setattr(filtering_vep, "get_gencode_features", gencode_features)
    with _stand_in_hail("exomes", []):
        ht = filtering_vep.filter_to_high_confidence_loftee(
            gene_symbol=["c1ORF112", "LDLR"], data_type="exomes", version="4.1.1"
        )
    assert asked == [["C1ORF112", "LDLR"]]
    for gene, kept in (("LDLR", True), ("C1orf112", True), ("APOB", False)):
        csq = {"gene_symbol": gene, "transcript_id": "ENST00000558518",
               "biotype": "protein_coding", "consequence_terms": ["stop_gained"],
               "lof": "HC", "canonical": 1}
        row = build_row("exomes", {"vep.transcript_consequences": [csq]})
        rows = evaluate_table(ht._tir, row, release_globals("exomes"))[0]
        assert len(rows) == int(kept)


@pytest.mark.parametrize(
    "gene,categories,kept",
    [
        (None, {"plof": True}, True),
        (None, {"missense": True}, False),
        ("genea", {"missense": True}, True),
        ("GENEA", {"plof": True}, False),
        ("GENEB", {"plof": True}, True),
        (["GENEA", "GENEB"], {"plof": True}, True),
        ("GENEA", {"other": True}, False),
        ("GENEC", {"other": True}, False),
        ("GENEC", {"plof": True, "other": True}, False),
    ],
)
def test_consequence_category_in_a_gene(
    stand_in_toolbox, gene, categories, kept
) -> None:
    """With a gene, the category is the most severe consequence in its transcripts."""
    with _stand_in_hail("exomes", []):
        ht = filtering_vep.filter_by_consequence_category(
            **categories, gene_symbol=gene, data_type="exomes", version="4.1.1"
        )
    csqs = [
        {"gene_symbol": "GENEA", "consequence_terms": ["missense_variant"]},
        {"gene_symbol": "GENEA", "consequence_terms": ["intron_variant"]},
        {"gene_symbol": "GENEB", "consequence_terms": ["stop_gained"]},
    ]
    row = build_row(
        "exomes",
        {
            "vep.transcript_consequences": csqs,
            "vep.most_severe_consequence": "stop_gained",
        },
    )
    # In GENEA's span (the stand-in GENCODE puts gene i at i x 100 kb).
    row["locus"] = hl.Locus("chr1", 100_500, "GRCh38")
    row["alleles"] = ["A", "T"]
    rows = evaluate_table(ht._tir, row, release_globals("exomes"))[0]
    assert len(rows) == int(kept)


TRANSCRIPTS = [
    {
        "gene_symbol": "GENEA",
        "transcript_id": "ENST00000000001",
        "mane_select": "NM_000001.1",
        "canonical": 1,
        "consequence_terms": ["missense_variant"],
    },
    {
        "gene_symbol": "GENEA",
        "transcript_id": "ENST00000000002",
        "consequence_terms": ["stop_gained"],
    },
    {
        "gene_symbol": "GENEA",
        "transcript_id": "NM_000003.1",
        "canonical": 1,
        "consequence_terms": ["frameshift_variant"],
    },
    {
        "gene_symbol": "GENEB",
        "transcript_id": "ENST00000000004",
        "canonical": 1,
        "consequence_terms": ["synonymous_variant"],
    },
]


def _csq_row(root: str = "vep", other_root: str = "vep115") -> dict:
    """
    Build an exomes row with TRANSCRIPTS in one VEP version and none in the other.

    :param root: VEP field with the transcripts ("vep" or "vep115").
    :param other_root: The other VEP field, with only a stop_gained most severe
        consequence.
    :return: Row in GENEA's stand-in span.
    """
    row = build_row(
        "exomes",
        {
            f"{root}.transcript_consequences": TRANSCRIPTS,
            f"{root}.most_severe_consequence": "stop_gained",
            f"{other_root}.transcript_consequences": [],
            f"{other_root}.most_severe_consequence": "intergenic_variant",
        },
    )
    row["locus"] = hl.Locus("chr1", 100_500, "GRCh38")
    row["alleles"] = ["A", "T"]
    return row


@pytest.mark.parametrize(
    "gene,options,categories,kept",
    [
        (None, {}, {"plof": True}, True),
        (None, {"mane_select_only": True}, {"plof": True}, False),
        (None, {"mane_select_only": True}, {"missense": True}, True),
        # RefSeq canonical transcripts do not count.
        (None, {"canonical_only": True}, {"plof": True}, False),
        (None, {"canonical_only": True}, {"missense": True}, True),
        ("GENEB", {"canonical_only": True}, {"synonymous": True}, True),
        ("GENEB", {"canonical_only": True}, {"missense": True}, False),
        ("GENEA", {}, {"plof": True}, True),
        ("GENEA", {"mane_select_only": True}, {"plof": True}, False),
        ("GENEA", {"mane_select_only": True}, {"other": True}, False),
        # GENEB has no MANE Select transcript: no consequence at all.
        (
            "GENEB",
            {"mane_select_only": True},
            {"plof": True, "missense": True, "synonymous": True, "other": True},
            False,
        ),
    ],
)
@pytest.mark.parametrize("root", ["vep", "vep115"])
def test_consequence_category_transcripts(
    stand_in_toolbox, root, gene, options, categories, kept
) -> None:
    """MANE Select or canonical: only those Ensembl transcripts give the category."""
    latest = root == "vep115"
    with _stand_in_hail("exomes", []):
        ht = filtering_vep.filter_by_consequence_category(
            **categories,
            **options,
            gene_symbol=gene,
            use_latest=latest,
            data_type="exomes",
            version="4.1.1",
        )
    row = _csq_row(root, "vep" if latest else "vep115")
    rows = evaluate_table(ht._tir, row, release_globals("exomes"))[0]
    assert len(rows) == int(kept)


def test_use_latest_reads_vep115_and_gencode_v49(stand_in_toolbox, monkeypatch) -> None:
    """use_latest reads the vep115 field and finds genes in GENCODE v49."""
    versions = []
    features = filtering_vep.get_gencode_features

    def gencode_features(genes, **kw):
        versions.append(kw.get("version"))
        return features(genes, **kw)

    monkeypatch.setattr(filtering_vep, "get_gencode_features", gencode_features)
    monkeypatch.setattr(filtering_variant, "get_gencode_features", gencode_features)
    with _stand_in_hail("exomes", []):
        for latest in (False, True):
            ht = filtering_vep.filter_by_consequence_category(
                plof=True,
                gene_symbol="GENEA",
                use_latest=latest,
                data_type="exomes",
                version="4.1.1",
            )
            # Only the VEP version filtered on has the stop_gained transcript.
            for root, other, kept in (("vep", "vep115", 1), ("vep115", "vep", 0)):
                if latest:
                    kept = 1 - kept
                rows = evaluate_table(
                    ht._tir, _csq_row(root, other), release_globals("exomes")
                )[0]
                assert len(rows) == kept
            filtering_variant.filter_by_gene_symbols(
                ["GENEA"], use_latest=latest, data_type="exomes", version="4.1.1"
            )
    assert versions == ["v39", "v39", "v49", "v49"]


def test_use_latest_needs_vep115(stand_in_toolbox) -> None:
    """A table without vep115 says use_latest needs it."""
    with _stand_in_hail("exomes", []):
        ht = _get_dataset(dataset="variant", data_type="exomes", version="4.1.1")
        for function, args in (
            (filtering_vep.filter_by_consequence_category, {"plof": True}),
            (filtering_vep.filter_to_high_confidence_loftee, {}),
        ):
            with pytest.raises(ValueError, match="use_latest=True reads VEP 115"):
                function(**args, use_latest=True, ht=ht.drop("vep115"))


@pytest.mark.parametrize("latest", [False, True])
def test_loftee_reads_the_chosen_vep(stand_in_toolbox, latest) -> None:
    """filter_to_high_confidence_loftee reads and trims the VEP version chosen."""
    with _stand_in_hail("exomes", []):
        ht = filtering_vep.filter_to_high_confidence_loftee(
            gene_symbol="GENEA",
            mane_select_only=True,
            use_latest=latest,
            data_type="exomes",
            version="4.1.1",
        )
    hc = [
        {**TRANSCRIPTS[0], "lof": "HC", "biotype": "protein_coding"},
        {**TRANSCRIPTS[1], "lof": "HC", "biotype": "protein_coding"},
    ]
    root, other = ("vep115", "vep") if latest else ("vep", "vep115")
    row = build_row(
        "exomes",
        {f"{root}.transcript_consequences": hc, f"{other}.transcript_consequences": []},
    )
    row["locus"] = hl.Locus("chr1", 100_500, "GRCh38")
    row["alleles"] = ["A", "T"]
    rows = evaluate_table(ht._tir, row, release_globals("exomes"))[0]
    assert [c["transcript_id"] for c in rows[0][root]["transcript_consequences"]] == [
        "ENST00000000001"
    ]
    row = build_row(
        "exomes",
        {f"{other}.transcript_consequences": hc, f"{root}.transcript_consequences": []},
    )
    row["locus"] = hl.Locus("chr1", 100_500, "GRCh38")
    row["alleles"] = ["A", "T"]
    assert evaluate_table(ht._tir, row, release_globals("exomes"))[0] == []


@pytest.mark.parametrize(
    "options,category",
    [
        ({}, "plof"),
        ({"use_latest": True}, "other"),
        ({"mane_select_only": True}, "missense"),
        ({"canonical_only": True, "use_latest": True}, "other"),
    ],
)
def test_plots_categorize_as_the_filters_do(
    stand_in_toolbox, monkeypatch, options, category
) -> None:
    """plot_variants and plot_variant_counts take the filters' transcripts and VEP."""
    seen = {}

    def collect(ht, max_rows, what, function):
        seen["rows"] = evaluate_table(ht._tir, row, release_globals("exomes"))[0]
        return []

    def aggregate(ht, expr, **kw):
        seen["aggregate"] = expr
        raise RuntimeError("aggregated")

    monkeypatch.setattr(plotting, "_collect", collect)
    monkeypatch.setattr(hl.Table, "aggregate", aggregate)
    row = _csq_row()
    with _stand_in_hail("exomes", []):
        ht = _get_dataset(dataset="variant", data_type="exomes", version="4.1.1")
        with pytest.raises(ValueError, match="no rows to plot"):
            plotting.plot_variants(ht, region="chr1:100000-101000", **options)
        assert seen["rows"][0]["category"] == category
        with pytest.raises(RuntimeError, match="aggregated"):
            plotting.plot_variant_counts(
                ht.annotate(regions=["chr1:100000-101000"]), by="regions", **options
            )


def test_gene_names_and_ranges(stand_in_reads, monkeypatch) -> None:
    """Genes give their GENCODE symbols and padded spans, kept inside the contig."""
    monkeypatch.setattr(
        filtering_vep,
        "get_gencode_features",
        lambda genes, **kw: [
            _feature("C1orf112", "gene", "chr1", 3000, 248_955_000),
            _feature("C1orf112", "CDS", "chr1", 4000, 5000),
        ],
    )
    with _stand_in_hail("exomes", []):
        ht = _get_dataset(dataset="variant", data_type="exomes", version="4.1.1")
    names, ranges = filtering_vep._gene_names_and_ranges(ht, ["c1orf112"], 5000)
    assert names == ["C1orf112"]
    assert ranges == {"chr1": [(1, 248_956_422)]}


def test_joint_table_errors_are_clear(stand_in_reads) -> None:
    """Functions that need top-level freq, filters, or vep explain the joint table."""
    with _stand_in_hail("joint", []):
        with pytest.raises(ValueError, match="joint, exomes, and genomes structs"):
            filtering_vep.filter_by_consequence_category(
                plof=True, data_type="joint", version="4.1"
            )
        for function in (
            filtering_frequency.filter_by_max_af,
            get_variant_count_by_freq_bin,
        ):
            with pytest.raises(ValueError, match="needs the row field"):
                function(0.01, data_type="joint")
        ages = filtering_variant.get_age_distribution(
            "chr1-55051215-G-GA", data_type="joint"
        )
    assert list(ages.row_value) == [
        "joint_age_distributions",
        "exomes_age_distributions",
        "genomes_age_distributions",
    ]


def _one_row(table: str, ht: hl.Table, locus: str, spec: dict) -> list:
    """
    Run a query plan on one stand-in row of a release table.

    :param table: 'exomes', 'genomes', or 'joint'.
    :param ht: Table built from the stand-in table.
    :param locus: Locus of the row, e.g. "chrX:101398121".
    :param spec: Field values of the row, by path.
    :return: Output rows.
    """
    contig, position = locus.split(":")
    row = build_row(table, spec)
    row["locus"] = hl.Locus(contig, int(position), "GRCh38")
    row["alleles"] = ["G", "A"]
    return evaluate_table(ht._tir, row, release_globals(table))[0]


@pytest.mark.parametrize(
    "variant", ["1-100-G-A", "chr1:100:G:A", "x-100-G-A", "MT-100-G-A"]
)
def test_single_variant_takes_browser_ids(stand_in_reads, variant) -> None:
    """GRCh38 variant IDs without "chr", as the browser writes them, are found."""
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.get_single_variant(
            variant, data_type="exomes", version="4.1.1"
        )
    contig = {"x": "chrX", "MT": "chrM"}.get(variant.split("-")[0], "chr1")
    assert len(_one_row("exomes", ht, f"{contig}:100", {})) == 1
    assert filtering_variant._grch38_contig("12") == "chr12"


def _numbered_freq(table: str, struct: str = "") -> dict:
    """
    Give each freq entry its index as AC, and each faf entry its index / 1000.

    :param table: 'exomes', 'genomes', or 'joint'.
    :param struct: Struct holding freq, e.g. 'joint', or '' for the top level.
    :return: Row spec.
    """
    prefix = f"{struct}." if struct else ""
    meta = release_globals(table)
    meta = meta[f"{struct}_globals"] if struct else meta
    return {
        f"{prefix}freq": [
            {"AC": i, "AN": 1000, "AF": i / 1000, "homozygote_count": 1}
            for i in range(len(meta["freq_meta"]))
        ],
        f"{prefix}faf": [
            {"faf95": i / 1000, "faf99": i / 2000} for i in range(len(meta["faf_meta"]))
        ],
    }


@pytest.mark.parametrize(
    "locus,hemizygous", [("chrX:101398121", True), ("chr1:100", False)]
)
def test_frequencies_by_group(stand_in_reads, locus, hemizygous) -> None:
    """Each group's row has its callstats, FAF, sample count, and hemizygotes."""
    with _stand_in_hail("exomes", []):
        ht = filtering_frequency.get_frequencies_by_group(
            data_type="exomes", version="4.1.1", by_sex=True
        )
    out = _one_row("exomes", ht, locus, _numbered_freq("exomes"))
    meta = release_globals("exomes")
    fi, faf_i = meta["freq_index_dict"], meta["faf_index_dict"]
    groups = [(r["gen_anc"], r["sex"]) for r in out]
    assert groups[:4] == [(None, None), (None, "XX"), (None, "XY"), ("afr", None)]
    assert len(out) == 3 * 9 + 3
    rows = {(r["gen_anc"], r["sex"]): r for r in out}
    for (gen_anc, sex), key in [
        ((None, None), "adj"),
        (("afr", "XX"), "afr_XX_adj"),
        (("asj", None), "asj_adj"),
    ]:
        r = rows[(gen_anc, sex)]
        assert r["AC"] == fi[key]
        assert r["homozygote_count"] == 1
        assert r["n_samples"] == meta["freq_meta_sample_count"][fi[key]]
        assert r["faf95"] == (faf_i[key] / 1000 if key in faf_i else None)
        xy = 0 if sex == "XX" else fi[key.replace("adj", "XY_adj")]
        assert r["hemizygote_count"] == (xy if hemizygous else 0)
    assert list(ht.row)[2:] == [
        "filters",
        "gen_anc",
        "sex",
        "AC",
        "AN",
        "AF",
        "homozygote_count",
        "hemizygote_count",
        "faf95",
        "n_samples",
    ]


def test_frequencies_by_group_subsets_and_joint(stand_in_reads) -> None:
    """Subset groups are named by population; joint reads joint.freq."""
    with _stand_in_hail("genomes", []):
        tgp = filtering_frequency.get_frequencies_by_group(
            subset="tgp", data_type="genomes", version="4.1.1"
        )
    out = _one_row("genomes", tgp, "chr1:100", _numbered_freq("genomes"))
    fi = release_globals("genomes")["freq_index_dict"]
    assert out[0]["AC"] == fi["tgp_adj"]
    assert {"yri", "ceu"} <= {r["gen_anc"] for r in out}
    with _stand_in_hail("joint", []):
        joint = filtering_frequency.get_frequencies_by_group(
            data_type="joint", version="4.1"
        )
        with pytest.raises(ValueError, match="no subset frequencies"):
            filtering_frequency.get_frequencies_by_group(
                subset="tgp", data_type="joint", version="4.1"
            )
    out = _one_row("joint", joint, "chr1:100", _numbered_freq("joint", "joint"))
    jfi = release_globals("joint")["joint_globals"]["freq_index_dict"]
    assert [r["AC"] for r in out[:2]] == [jfi["adj"], jfi["afr_adj"]]
    assert list(joint.row)[2:4] == ["exomes_filters", "genomes_filters"]


@pytest.mark.parametrize(
    "locus,hom,xy_ac,include,kept",
    [
        ("chr1:100", 1, 5, True, True),
        ("chr1:100", 0, 5, True, False),
        ("chrX:101398121", 0, 5, True, True),
        ("chrX:101398121", 0, 5, False, False),
        ("chrX:101398121", 0, 0, True, False),
    ],
)
def test_filter_by_homozygote_count(  # pylint: disable=too-many-arguments
    stand_in_reads, locus, hom, xy_ac, include, kept
) -> None:
    """Homozygotes count; hemizygous XY carriers count outside the PARs."""
    fi = release_globals("exomes")["freq_index_dict"]
    freq = [{"AC": 0, "homozygote_count": 0} for _ in fi]
    freq[fi["adj"]] = {"AC": 10, "homozygote_count": hom}
    freq[fi["XY_adj"]] = {"AC": xy_ac, "homozygote_count": 0}
    with _stand_in_hail("exomes", []):
        ht = filtering_frequency.filter_by_homozygote_count(
            include_hemizygotes=include, data_type="exomes", version="4.1.1"
        )
    assert len(_one_row("exomes", ht, locus, {"freq": freq})) == int(kept)


@pytest.mark.parametrize(
    "table,path,value,kwargs,kept",
    [
        ("exomes", "fafmax.gnomad.faf95_max", 0.06, {"min_faf": 0.05}, True),
        ("exomes", "fafmax.gnomad.faf95_max", None, {"min_faf": 0.05}, False),
        ("exomes", "fafmax.gnomad.faf95_max", None, {"max_faf": 0.001}, True),
        ("exomes", "fafmax.gnomad.faf95_max", 0.002, {"max_faf": 0.001}, False),
        (
            "exomes",
            "fafmax.non_ukb.faf95_max",
            0.002,
            {"max_faf": 0.001, "subset": "non_ukb"},
            False,
        ),
        ("exomes", "fafmax.gnomad.faf99_max", 0.002, {"max_faf": 0.001}, True),
        ("genomes", "fafmax.faf95_max", 0.06, {"min_faf": 0.05}, True),
        ("joint", "joint.fafmax.faf95_max", 0.06, {"min_faf": 0.05}, True),
    ],
)
def test_filter_by_faf(  # pylint: disable=too-many-arguments
    stand_in_reads, table, path, value, kwargs, kept
) -> None:
    """Each table's fafmax struct is read; a missing fafmax counts as 0."""
    version = "4.1" if table == "joint" else "4.1.1"
    with _stand_in_hail(table, []):
        ht = filtering_frequency.filter_by_faf(
            **kwargs, data_type=table, version=version
        )
    spec = {path: value} if value is not None else {}
    assert len(_one_row(table, ht, "chr1:100", spec)) == int(kept)


def test_filter_by_faf_rejects(stand_in_reads) -> None:
    """A cutoff is required; subsets need their own fafmax."""
    with _stand_in_hail("genomes", []):
        with pytest.raises(ValueError, match="Give max_faf, min_faf"):
            filtering_frequency.filter_by_faf(data_type="genomes")
        with pytest.raises(ValueError, match="no fafmax for the hgdp subset"):
            filtering_frequency.filter_by_faf(
                0.01, subset="hgdp", data_type="genomes", version="4.1.1"
            )


@pytest.mark.parametrize(
    "spec,found_in",
    [
        ({"genomes.freq": [{"AC": 2}] * 100}, "genomes"),
        (
            {"genomes.freq": [{"AC": 2}] * 100, "exomes.freq": [{"AC": 1}] * 100},
            "both",
        ),
        ({"exomes.freq": [{"AC": 0}] * 100}, None),
    ],
)
def test_joint_frequencies(stand_in_reads, spec, found_in) -> None:
    """Exome, genome, and joint callstats side by side, with found_in and tests."""
    with _stand_in_hail("joint", []):
        ht = filtering_frequency.get_joint_frequencies("chr1-100-G-A", gen_anc="AFR")
    spec = {
        **spec,
        "joint.freq": [{"AC": 3}] * 100,
        "freq_comparison_stats.stat_union.p_value": 0.5,
        "region_flags.not_called_in_exomes": False,
    }
    out = _one_row("joint", ht, "chr1:100", spec)[0]
    assert out["found_in"] == found_in
    assert out["joint"]["AC"] == 3
    assert out["stat_union_p_value"] == 0.5
    assert out["not_called_in_exomes"] is False
    if "exomes.freq" not in spec:
        assert out["exomes"]["AC"] is None
        assert out["exomes"]["filters"] is None
    assert list(out["exomes"]) == ["AC", "AN", "AF", "homozygote_count", "filters"]


@pytest.mark.parametrize(
    "kwargs,scores,kept",
    [
        ({"min_revel": 0.5}, {"revel_max": 0.7}, True),
        ({"min_revel": 0.5}, {"revel_max": 0.3}, False),
        ({"min_revel": 0.5}, {}, False),
        ({"min_pangolin": 0.2}, {"pangolin_largest_ds": -0.4}, True),
        (
            {"min_revel": 0.5, "min_cadd_phred": 20},
            {"revel_max": 0.7, "cadd.phred": 10.0},
            False,
        ),
        (
            {"min_revel": 0.5, "min_cadd_phred": 20, "require_all": False},
            {"revel_max": 0.7, "cadd.phred": 10.0},
            True,
        ),
        ({"min_spliceai": 0.2, "min_phylop": 2}, {"spliceai_ds_max": 0.5}, False),
    ],
)
def test_filter_by_in_silico_predictors(stand_in_reads, kwargs, scores, kept) -> None:
    """Scores reach their cutoffs; missing scores do not."""
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.filter_by_in_silico_predictors(
            **kwargs, data_type="exomes", version="4.1.1"
        )
    spec = {f"in_silico_predictors.{k}": v for k, v in scores.items()}
    assert len(_one_row("exomes", ht, "chr1:100", spec)) == int(kept)


def test_in_silico_and_qc_reject(stand_in_reads) -> None:
    """No cutoff is an error, and the joint table has neither scores nor metrics."""
    with _stand_in_hail("joint", []):
        with pytest.raises(ValueError, match="at least one cutoff"):
            filtering_variant.filter_by_in_silico_predictors(
                data_type="exomes", version="4.1.1"
            )
        with pytest.raises(ValueError, match="needs the row field"):
            filtering_variant.get_variant_qc(data_type="joint", version="4.1")


@pytest.mark.parametrize(
    "alleles,cutoff", [(["G", "A"], "snv"), (["G", "GA"], "indel")]
)
def test_variant_qc(stand_in_reads, alleles, cutoff) -> None:
    """The VQSLOD cutoff is the SNV or indel one from the filtering model."""
    with _stand_in_hail("exomes", []):
        ht = filtering_variant.get_variant_qc(data_type="exomes", version="4.1.1")
    row = build_row(
        "exomes",
        {"info.AS_VQSLOD": -3.0, "info.AS_QD": 2.5, "filters": ["AS_VQSR"]},
    )
    row["locus"] = hl.Locus("chr1", 100, "GRCh38")
    row["alleles"] = alleles
    out = evaluate_table(ht._tir, row, release_globals("exomes"))[0][0]
    model = release_globals("exomes")["filtering_model"]
    assert out["vqslod_cutoff"] == model[f"{cutoff}_cutoff"]["min_score"]
    assert out["vqslod"] == -3.0
    assert out["filters"] == {"AS_VQSR"}
    assert out["metrics"]["AS_QD"] == 2.5
    assert out["inbreeding_coeff_cutoff"] == -0.3


def test_clinvar_dataset_and_rules(stand_in_reads, monkeypatch) -> None:
    """The ClinVar Table is the public one; P/LP and gold stars follow ClinVar."""
    paths = []
    monkeypatch.setattr(hl, "read_table", lambda path, **kw: paths.append(path))
    _get_dataset(dataset="clinvar")
    assert paths == [
        "gs://gcp-public-data--gnomad/resources/grch38/clinvar/clinvar_20250504.ht"
    ]
    plp = re.compile(filtering_variant.CLINVAR_PLP)
    for significance, expected in [
        ("Pathogenic", True),
        ("Likely_pathogenic,_low_penetrance", True),
        ("Pathogenic/Likely_pathogenic/Pathogenic,_low_penetrance", True),
        ("Conflicting_classifications_of_pathogenicity", False),
        ("Uncertain_significance", False),
        ("Pathogenicity_unknown", False),
    ]:
        assert bool(plp.search(significance)) is expected
    stars = filtering_variant.CLINVAR_GOLD_STARS
    assert stars["criteria_provided,_multiple_submitters,_no_conflicts"] == 2
    assert stars["reviewed_by_expert_panel"] == 3


# Strata of a stand-in all sites allele number table: all samples, then XX and XY.
AN_GLOBALS = {
    "strata_meta": [
        {"group": "adj"},
        {"group": "adj", "sex": "XX"},
        {"group": "adj", "sex": "XY"},
        {"group": "adj", "gen_anc": "afr"},
        {"group": "adj", "gen_anc": "afr", "sex": "XX"},
        {"group": "adj", "gen_anc": "afr", "sex": "XY"},
    ],
    "strata_sample_count": [100, 60, 40, 10, 6, 4],
}


@pytest.fixture
def stand_in_an(stand_in_reads, monkeypatch):
    """Read a stand-in all sites AN (and coverage) table, with AN_GLOBALS."""
    meta_type = hl.tarray(hl.tdict(hl.tstr, hl.tstr))
    globals_type = hl.tstruct(
        strata_meta=meta_type, strata_sample_count=hl.tarray(hl.tint32)
    )
    row_type = hl.tstruct(
        locus=hl.tlocus("GRCh38"),
        AN=hl.tarray(hl.tint64),
        mean=hl.tfloat64,
        median_approx=hl.tint32,
        over_20=hl.tfloat64,
    )
    table_type = hl.ttable(globals_type, row_type, ["locus"])
    monkeypatch.setattr(
        hl,
        "read_table",
        lambda path, **kw: hl.Table(
            ir.TableRead(
                ir.TableNativeReader(path, None, False), _assert_type=table_type
            )
        ),
    )
    monkeypatch.setattr(
        hl,
        "eval",
        lambda expr, *a, **k: _to_hail(
            evaluate(expr._ir, {"global": AN_GLOBALS}), expr.dtype
        ),
    )


def _an_rows(ht: hl.Table, locus: str, an: list) -> list:
    """
    Run a stand-in all sites AN plan on one base.

    :param ht: Table built from the stand-in table.
    :param locus: Locus, e.g. "chrX:101398121".
    :param an: AN array of the base.
    :return: Output rows.
    """
    contig, position = locus.split(":")
    row = {
        "locus": hl.Locus(contig, int(position), "GRCh38"),
        "AN": an,
        "mean": None,
        "median_approx": None,
        "over_20": None,
    }
    return evaluate_table(ht._tir, row, AN_GLOBALS)[0]


@pytest.mark.parametrize(
    "locus,possible",
    [("chr1:100", 200), ("chrX:101398121", 160), ("chrY:2787000", 40)],
)
def test_allele_number_at_sites(stand_in_an, locus, possible) -> None:
    """AN_percent divides by the alleles possible on autosomes, chrX, and chrY."""
    contig, position = locus.split(":")
    ht = filtering_coverage.get_allele_number_at_sites(
        [f"{contig[3:]}-{position}-G-A", "chr2:5"], data_type="exomes"
    )
    (out,) = _an_rows(ht, locus, [150, 90, 60, 10, 6, 4])
    assert (out["AN"], out["AN_XX"], out["AN_XY"]) == (150, 90, 60)
    assert out["possible_AN"] == possible
    assert out["AN_percent"] == int(150 / possible * 100)
    assert _an_rows(ht, "chr1:101", [1] * 6) == []
    afr = filtering_coverage.get_allele_number_at_sites(
        "chr1:100", gen_anc="AFR", data_type="exomes"
    )
    (out,) = _an_rows(afr, "chr1:100", [150, 90, 60, 10, 6, 4])
    assert (out["AN"], out["possible_AN"], out["AN_percent"]) == (10, 20, 50)


def test_allele_number_rejects(stand_in_an) -> None:
    """Unknown groups and unreadable sites are explained."""
    with pytest.raises(ValueError, match="Groups: afr"):
        filtering_coverage.get_allele_number_at_sites(
            "chr1:100", gen_anc="nfe", data_type="exomes"
        )
    with pytest.raises(ValueError, match="Invalid site 'chr1'"):
        filtering_coverage.get_allele_number_at_sites("1", data_type="exomes")


def test_gene_summaries_have_one_row_per_gene(stand_in_an, monkeypatch) -> None:
    """Coverage and AN summaries are keyed by gene, with their fields."""
    rows = _gencode()
    monkeypatch.setattr(
        filtering_variant,
        "get_gencode_features",
        lambda genes, **kw: [r for r in rows if r.gene in genes],
    )
    depth = filtering_coverage.summarize_gene_coverage(
        ["GENEA", "NOTAGENE"], data_type="exomes"
    )
    assert list(depth.key) == ["gene"]
    assert list(depth.row_value) == [
        "bases",
        "bases_with_data",
        "mean_depth",
        "median_depth",
        "mean_over_20",
        "bases_well_covered",
        "fraction_well_covered",
    ]
    an = filtering_coverage.summarize_gene_allele_number("GENEB", data_type="exomes")
    assert list(an.row_value)[-2:] == ["bases_callable", "fraction_callable"]
    with pytest.raises(ValueError, match="depth must be one of"):
        filtering_coverage.summarize_gene_coverage("GENEA", depth=40)


def test_low_coverage_regions(stand_in_an, monkeypatch) -> None:
    """Stretches of low or missing bases are found within each gene's bases."""
    rows = _gencode()
    monkeypatch.setattr(
        filtering_variant,
        "get_gencode_features",
        lambda genes, **kw: [r for r in rows if r.gene in genes],
    )
    # GENEA's coding bases are 2000-2100 and 3000-3100. Bases 2010-2012 are low,
    # 2013 has no row, 3000-3100 are low except 3050.
    values = [("GENEA", p, 50.0) for p in range(2000, 2101) if p not in range(2010, 2014)]
    values += [("GENEA", p, 5.0) for p in (2010, 2011, 2012)]
    values += [("GENEA", p, 10.0 if p != 3050 else 30.0) for p in range(3000, 3101)]
    monkeypatch.setattr(hl.Table, "aggregate", lambda self, expr: values)
    made = []
    monkeypatch.setattr(
        hl.Table, "parallelize", lambda rows, schema, **kw: made.append(rows)
    )
    filtering_coverage.find_low_coverage_regions("GENEA", data_type="exomes")
    found = [(str(r.interval), r.bases, r.bases_without_data, r.mean) for r in made[0]]
    assert found == [
        ("[chr1:2010-2013]", 4, 1, 5.0),
        ("[chr1:3000-3049]", 50, 0, 10.0),
        ("[chr1:3051-3100]", 50, 0, 10.0),
    ]


def test_site_ranges_and_absence_rejects() -> None:
    """Sites take loci or variant IDs; confidence must be a probability."""
    ranges = filtering_coverage._site_ranges(
        ["1-100-G-A", "chr1:200", "X:5"], "GRCh38"
    )
    assert ranges == {"chr1": [(100, 100), (200, 200)], "chrX": [(5, 5)]}
    with pytest.raises(ValueError, match="confidence must be between 0 and 1"):
        filtering_coverage.summarize_variant_absence("1-100-G-A", confidence=95)


def _constraint_row(ht: hl.Table, **values) -> dict:
    """
    Build a stand-in constraint row with the given values; other fields are missing.

    :param ht: Stand-in constraint table.
    :param values: Field values, as JSON (nested structs may list only some fields).
    :return: Row for evaluate_table.
    """

    def full(value, dtype):
        if isinstance(dtype, hl.tstruct):
            return {k: full((value or {}).get(k), dtype[k]) for k in dtype}
        return value

    return full(_from_json(values, ht.row.dtype), ht.row.dtype)


@pytest.mark.parametrize(
    "transcript,canonical,mane,kept",
    [
        ("ENST00000302118", True, True, True),
        ("ENST00000999999", True, False, True),
        ("ENST00000999999", False, False, False),
        ("NM_174936.4", True, True, False),
    ],
)
def test_all_gene_constraint_rows(transcript, canonical, mane, kept) -> None:
    """One row per gene (Ensembl MANE Select or canonical), without downsamplings."""
    ht = constraint_stand_in()
    t = filtering_constraint.get_all_gene_constraint(constraint_ht=ht)
    for metric in ("lof", "mis", "syn", "lof_hc_lc"):
        assert "obs" in t[metric] and "gen_anc_obs" not in t[metric]
        assert "gen_anc_exp" not in t[metric]
    assert list(t.key) == list(ht.key)
    row = _constraint_row(
        ht,
        gene="PCSK9",
        transcript=transcript,
        canonical=canonical,
        mane_select=mane,
        lof={"obs": 57, "oe_ci": {"upper": 1.14}},
    )
    rows, _ = evaluate_table(t._tir, row, {})
    assert len(rows) == kept
    if kept:
        assert rows[0]["lof"]["obs"] == 57
        assert rows[0]["lof"]["oe_ci"]["upper"] == 1.14


def test_read_cached_table(tmp_path, monkeypatch) -> None:
    """The cache is written once, by renaming, and a failed write returns the Table."""
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(hl, "read_table", lambda path: ("read", path))
    monkeypatch.setattr(load_data, "_local_session", lambda: True)
    made = []

    class Written:
        def naive_coalesce(self, n):
            return self

        def write(self, path, overwrite=False):
            os.makedirs(path)
            open(os.path.join(path, "_SUCCESS"), "w").close()

    def make():
        made.append(1)
        return Written()

    path = str(tmp_path / "constraint" / "x.ht")
    for _ in range(2):
        assert load_data._read_cached_table("constraint/x.ht", make) == ("read", path)
    assert len(made) == 1
    assert os.listdir(tmp_path / "constraint") == ["x.ht"]

    class Unwritable(Written):
        def write(self, path, overwrite=False):
            raise OSError("read-only")

    table = Unwritable()
    assert load_data._read_cached_table("constraint/y.ht", lambda: table) is table
    assert os.listdir(tmp_path / "constraint") == ["x.ht"]

    # On a cluster, Hail's writes would not reach this disk, so nothing is cached.
    monkeypatch.setattr(load_data, "_local_session", lambda: False)
    table = Written()
    assert load_data._read_cached_table("constraint/z.ht", lambda: table) is table
    assert os.listdir(tmp_path / "constraint") == ["x.ht"]


@pytest.mark.parametrize(
    "master,local", [("local[*]", True), ("local[4]", True), ("yarn", False)]
)
def test_local_session(monkeypatch, master, local) -> None:
    """Only a local Spark session is local; other backends are not."""
    monkeypatch.setattr(
        hl, "spark_context", lambda: type("Context", (), {"master": master})()
    )
    assert load_data._local_session() is local

    def batch():
        raise NotImplementedError("ServiceBackend doesn't support spark_context")

    monkeypatch.setattr(hl, "spark_context", batch)
    assert load_data._local_session() is False


@pytest.mark.parametrize(
    "kwargs,kept",
    [
        ({}, True),
        ({"loeuf_decile": 0}, True),
        ({"loeuf_decile": [1, 2]}, False),
        ({"max_loeuf": 0.3}, True),
        ({"max_loeuf": 0.2}, False),
        ({"min_pli": 0.9}, True),
        ({"min_pli": 0.99}, False),
        ({"loeuf_decile": 0, "min_pli": 0.99}, False),
        # A gene with no value for a metric with a cutoff is dropped.
        ({"min_mis_z": 3.09}, False),
    ],
)
def test_filter_by_constraint(kwargs, kept) -> None:
    """Genes pass when they reach every cutoff given."""
    ht = constraint_stand_in()
    row = _constraint_row(
        ht,
        gene="GENEA",
        transcript="ENST00000000001",
        constraint_flags=[],
        lof={"pLI": 0.95, "oe_ci": {"upper": 0.25, "upper_bin_decile": 0}},
    )
    t = filtering_constraint.filter_by_constraint(**kwargs, ht=ht)
    assert len(evaluate_table(t._tir, row, {})[0]) == kept


def test_filter_by_constraint_flags_and_rejects() -> None:
    """Flagged genes are dropped by default; deciles and pLI are checked."""
    ht = constraint_stand_in()
    row = _constraint_row(ht, gene="GENEA", constraint_flags=["outlier_syn"])
    for exclude, kept in [(True, 0), (False, 1)]:
        t = filtering_constraint.filter_by_constraint(exclude_flagged=exclude, ht=ht)
        assert len(evaluate_table(t._tir, row, {})[0]) == kept
    for bad in (10, -1, [], [0.5], 0.5, "0"):
        with pytest.raises(ValueError, match="loeuf_decile must be a decile"):
            filtering_constraint.filter_by_constraint(loeuf_decile=bad, ht=ht)
    with pytest.raises(ValueError, match="min_pli must be between 0 and 1"):
        filtering_constraint.filter_by_constraint(min_pli=90, ht=ht)
    with pytest.raises(ValueError, match="at least one gene"):
        filtering_constraint.summarize_gene_list_constraint([], ht=ht)


def _gene_row(gene, gene_id, loeuf, decile, flags=(), lof=(5, 10.0)) -> hl.Struct:
    """Build a collected row for the gene list summary."""
    return hl.Struct(
        gene=gene,
        gene_id=gene_id,
        constraint_flags=set(flags),
        loeuf=loeuf,
        loeuf_decile=decile,
        lof_obs=lof[0],
        lof_exp=lof[1],
        mis_obs=80,
        mis_exp=100.0,
        syn_obs=30,
        syn_exp=30.0,
    )


GENE_ROWS = [
    _gene_row("A", "ENSG1", 0.2, 0),
    _gene_row("B", "ENSG2", 0.3, 0),
    _gene_row("C", "ENSG3", 1.2, 7, flags=["outlier_syn"]),
    _gene_row("D", "ENSG4", 0.9, 5),
    _gene_row("E", "ENSG5", 1.5, 9),
    _gene_row(None, "ENSG6", None, None, lof=(None, None)),
]


def test_gene_list_constraint_stats() -> None:
    """Genes match by symbol or ID; flagged genes and the list leave the background."""
    s = filtering_constraint._gene_list_stats(
        GENE_ROWS, ["a", "ensg2.3", "c", "ENSG6", "ZZZ"], None, True
    )
    assert (s.n_genes, s.genes_not_found, s.flagged_genes) == (3, ["ZZZ"], ["C"])
    assert (s.n_background_genes, s.background_genes_not_found) == (2, [])
    # ENSG6 has no expected pLoFs: it adds to the missense and synonymous sums only.
    assert (s.pooled.lof.obs, s.pooled.lof.exp, s.pooled.lof.oe) == (10, 20.0, 0.5)
    assert (s.pooled.mis.obs, s.pooled.mis.exp) == (240, 300.0)
    loeuf = s.loeuf
    assert (loeuf.n_genes, loeuf.median, loeuf.n_top_decile) == (2, 0.25, 2)
    assert (loeuf.background_n_genes, loeuf.background_median) == (2, 1.2)
    assert loeuf.background_fraction_top_decile == 0
    assert loeuf.top_decile_p == pytest.approx(1 / 3)

    s = filtering_constraint._gene_list_stats(
        GENE_ROWS, ["A", "B"], ["A", "C", "D", "NOPE"], False
    )
    assert (s.n_background_genes, s.background_genes_not_found) == (2, ["NOPE"])
    assert s.loeuf.background_median == pytest.approx(1.05)

    s = filtering_constraint._gene_list_stats(GENE_ROWS, ["ZZZ"], None, True)
    assert s.n_genes == 0 and s.loeuf.median is None and s.loeuf.loeuf_p is None


def test_pooled_oe_matches_loeuf() -> None:
    """The pooled interval for one gene is its release LOEUF (PCSK9, v4.1.2)."""
    oe = filtering_constraint._pooled_oe(57, 62.116009290752274)
    assert oe.oe_ci_upper == pytest.approx(1.1441346736692857, rel=1e-12)
    assert oe.oe_ci_lower == pytest.approx(0.7416265467075939, rel=1e-12)
    assert filtering_constraint._pooled_oe(0, 0.0).oe is None


PEXT_TISSUES = ["Liver", "Brain_Cortex"]


@pytest.fixture
def stand_in_pext(stand_in_reads, monkeypatch):
    """Read stand-in pext tables (two tissues) whose globals hl.eval sees."""
    init_hail()
    tissue = hl.tstruct(
        transcript_expression=hl.tfloat64, expression_proportion=hl.tfloat64
    )
    globals_type = hl.tstruct(
        tissues=hl.tarray(hl.tstr), exp_prop_mean_tissues=hl.tarray(hl.tstr)
    )
    base = dict(
        locus=hl.tlocus("GRCh38"),
        gene_id=hl.tstr,
        gene_symbol=hl.tstr,
        exp_prop_mean=hl.tfloat64,
        **{t: tissue for t in PEXT_TISSUES},
    )
    annotation = dict(
        alleles=hl.tarray(hl.tstr),
        most_severe_consequence=hl.tstr,
        lof=hl.tstr,
        lof_flags=hl.tstr,
        **base,
    )

    def read(path, **kw):
        level = "annotation_level" in path
        t = hl.ttable(
            globals_type,
            hl.tstruct(**(annotation if level else base)),
            ["locus", "alleles"] if level else ["locus"],
        )
        return hl.Table(
            ir.TableRead(ir.TableNativeReader(path, None, False), _assert_type=t)
        )

    pext_globals = {"tissues": PEXT_TISSUES, "exp_prop_mean_tissues": PEXT_TISSUES}
    monkeypatch.setattr(hl, "read_table", read)
    monkeypatch.setattr(
        hl,
        "eval",
        lambda expr, *a, **k: _to_hail(
            evaluate(expr._ir, {"global": pext_globals}), expr.dtype
        ),
    )


def test_pext_tissue_names(stand_in_pext) -> None:
    """Tissues match in any case; "all" gives every tissue; unknown ones fail."""
    ht = _get_dataset(dataset="pext", data_type="base_level", version="v10")
    assert filtering_pext._tissue_names(ht, None) == []
    assert filtering_pext._tissue_names(ht, " liver") == ["Liver"]
    assert filtering_pext._tissue_names(ht, ["BRAIN_cortex", "Liver"]) == [
        "Brain_Cortex",
        "Liver",
    ]
    assert filtering_pext._tissue_names(ht, "All") == PEXT_TISSUES
    with pytest.raises(ValueError, match="Unknown pext tissue.*Tissues: Liver"):
        filtering_pext._tissue_names(ht, ["Liver", "Heart"])


def test_pext_score_is_zero_for_nan() -> None:
    """A NaN (the gene is not expressed) or missing score becomes 0."""
    init_hail()
    for value, expected in [(0.5, 0.5), (float("nan"), 0.0), (None, 0.0)]:
        expr = filtering_pext._score(hl.literal(value, dtype=hl.tfloat64))
        assert evaluate(expr._ir, {}) == expected


def test_pext_regions_merge_equal_bases() -> None:
    """Consecutive bases of a gene with the same scores form one region."""
    init_hail()
    rows = [
        ("GENEA", "ENSG1", "chr1", 100, (0.5, 0.4)),
        ("GENEA", "ENSG1", "chr1", 101, (0.5, 0.4)),
        # A different tissue score starts a new region.
        ("GENEA", "ENSG1", "chr1", 102, (0.5, 0.3)),
        # So does a gap, with the same scores.
        ("GENEA", "ENSG1", "chr1", 200, (0.5, 0.3)),
        # And another gene at the next base.
        ("GENEB", "ENSG2", "chr1", 201, (0.5, 0.3)),
    ]
    regions = filtering_pext._pext_regions(rows, "GRCh38")
    assert [(r.gene_symbol, str(r.interval), r.bases, r.scores) for r in regions] == [
        ("GENEA", "[chr1:100-101]", 2, (0.5, 0.4)),
        ("GENEA", "[chr1:102-102]", 1, (0.5, 0.3)),
        ("GENEA", "[chr1:200-200]", 1, (0.5, 0.3)),
        ("GENEB", "[chr1:201-201]", 1, (0.5, 0.3)),
    ]


def test_get_pext_regions(stand_in_pext, monkeypatch) -> None:
    """Regions name the gene, its bases, the mean, and each requested tissue."""
    rows = _gencode()
    monkeypatch.setattr(
        filtering_variant,
        "get_gencode_features",
        lambda genes, **kw: [r for r in rows if r.gene in {g.upper() for g in genes}],
    )
    values = [("GENEA", "ENSG1", "chr1", p, (0.9, 0.8)) for p in range(2000, 2101)]
    values += [("GENEA", "ENSG1", "chr1", p, (0.1, 0.0)) for p in range(3000, 3101)]
    monkeypatch.setattr(hl.Table, "aggregate", lambda self, expr: values[::-1])
    made = []
    monkeypatch.setattr(
        hl.Table,
        "parallelize",
        lambda rows, schema, **kw: made.append((rows, schema)),
    )
    filtering_pext.get_pext_regions("genea", tissues="liver")
    out, schema = made[0]
    assert list(schema) == [
        "gene_symbol",
        "gene_id",
        "interval",
        "bases",
        "exp_prop_mean",
        "Liver",
    ]
    assert [(str(r.interval), r.bases, r.exp_prop_mean, r.Liver) for r in out] == [
        ("[chr1:2000-2100]", 101, 0.9, 0.8),
        ("[chr1:3000-3100]", 101, 0.1, 0.0),
    ]
    with pytest.raises(ValueError, match="No GENCODE gene matches"):
        filtering_pext.get_pext_regions("NOTAGENE")


def _locus(position: int) -> hl.Locus:
    """Return a chr1 GRCh38 locus."""
    return hl.Locus("chr1", position, "GRCh38")


def test_variant_pext_rows() -> None:
    """Annotation-level rows first, then base-level rows, else one empty row."""
    init_hail()
    variants = [
        hl.Struct(locus=_locus(100), alleles=["A", "G"]),
        hl.Struct(locus=_locus(200), alleles=["A", "AT"]),
        hl.Struct(locus=_locus(300), alleles=["C", "T"]),
        hl.Struct(locus=_locus(100), alleles=["A", "G"]),
    ]
    annotation = dict(gene_symbol="GENEA", gene_id="ENSG1", lof=None, lof_flags=None)
    annotations = [
        hl.Struct(
            locus=_locus(100),
            alleles=["A", "G"],
            most_severe_consequence=csq,
            pext=pext,
            **annotation,
        )
        for csq, pext in [("missense_variant", 0.5), ("start_lost", 0.4)]
    ]
    bases = [
        hl.Struct(locus=_locus(100), gene_symbol="GENEA", gene_id="ENSG1", pext=0.5),
        hl.Struct(locus=_locus(200), gene_symbol="GENEA", gene_id="ENSG1", pext=0.7),
    ]
    rows = filtering_pext._variant_pext_rows(variants, annotations, bases)
    assert [
        (r.locus.position, r.most_severe_consequence, r.pext, r.pext_level)
        for r in rows
    ] == [
        (100, "missense_variant", 0.5, "annotation_level"),
        (100, "start_lost", 0.4, "annotation_level"),
        (200, None, 0.7, "base_level"),
        (300, None, None, None),
    ]
    assert rows[2].gene_symbol == "GENEA" and rows[3].gene_symbol is None


def test_get_pext_for_variants(stand_in_pext, monkeypatch) -> None:
    """Both pext Tables are read at the variants, and the rows are combined."""
    annotations = [
        hl.Struct(
            locus=_locus(55039870),
            alleles=["G", "A"],
            gene_symbol="PCSK9",
            gene_id="ENSG00000169174",
            most_severe_consequence="stop_gained",
            lof="HC",
            lof_flags=None,
            pext=0.5,
        )
    ]
    bases = [
        hl.Struct(
            locus=_locus(55039870),
            gene_symbol="PCSK9",
            gene_id="ENSG00000169174",
            pext=0.5,
        )
    ]
    monkeypatch.setattr(
        hl.Table,
        "collect",
        lambda self: annotations if "alleles" in self.row else bases,
    )
    made = []
    monkeypatch.setattr(
        hl.Table, "parallelize", lambda rows, schema, **kw: made.append((rows, kw))
    )
    filtering_pext.get_pext_for_variants(["1-55039870-G-A", "1-55039871-C-CT"])
    rows, kw = made[0]
    assert kw["key"] == ["locus", "alleles"]
    assert [(r.alleles, r.lof, r.pext_level) for r in rows] == [
        (["G", "A"], "HC", "annotation_level"),
        (["C", "CT"], None, None),
    ]


def test_annotate_pext_plan(stand_in_pext, monkeypatch) -> None:
    """annotate_pext adds a score and its level, and needs the pext build."""
    ht = release_table("exomes")
    monkeypatch.setattr(
        hl.Table, "aggregate", lambda self, expr: {("chr1", 55039870)}
    )
    out = filtering_pext.annotate_pext(ht, "pcsk9")
    assert out.pext.dtype == hl.tfloat64 and out.pext_level.dtype == hl.tstr
    assert list(out.key) == ["locus", "alleles"]


def test_variant_columns_text() -> None:
    """Chosen columns come after the usual fields, in each table that has them."""
    recipe = RECIPES["variant_columns"]()
    assert recipe.query["columns"] == [
        "in_silico_predictors.cadd.phred",
        "freq[nfe_adj]",
        "joint.freq[nfe_adj]",
        "vep.transcript_consequences.impact",
    ]
    exomes, genomes, joint = recipe.code.split("\n# ")[1:]
    assert 'nfe = ht.freq[ht.freq_index_dict["nfe_adj"]]\nexomes = ht.select(' in exomes
    assert (
        "    rsid=ht.rsid,\n    cadd_phred=ht.in_silico_predictors.cadd.phred,\n"
        "    AC_nfe=nfe.AC,"
    ) in exomes
    assert 'tc.select("impact")' in exomes and "transcript_consequences" not in genomes
    assert "AC_nfe=nfe.AC" in genomes and "cadd_phred" not in joint
    assert (
        'joint_nfe = ht.joint.freq[ht.joint_globals.freq_index_dict["nfe_adj"]]'
    ) in joint
    assert "joint_AC_nfe=joint_nfe.AC," in joint
    assert recipe.steps[-1].startswith(
        "ht.select also keeps the chosen columns, after the usual ones, in each table "
        "that has them: from exomes, cadd_phred (in_silico_predictors.cadd.phred); "
    )
    assert recipe.steps[-1].endswith(
        "and from joint, joint_AC_nfe, joint_AN_nfe, joint_AF_nfe, "
        "joint_homozygote_count_nfe (joint.freq[nfe_adj])."
    )
    assert (
        "Each table shows only the chosen columns it has: "
        "in_silico_predictors.cadd.phred, freq[nfe_adj] only in exomes and genomes; "
        "joint.freq[nfe_adj] only in joint."
    ) in recipe.caveats
    assert (
        "Per-transcript VEP fields are shown once, from exomes: exomes and genomes "
        "have the same VEP annotations."
    ) in recipe.caveats
    plain = lookup_variant("1-55051215-G-GA", columns=[])
    assert plain.query["columns"] is None
    assert not any("chosen columns" in s for s in plain.steps + plain.caveats)


def test_variant_list_columns_join_the_transcripts() -> None:
    """Per-transcript columns join the transcripts option's fields, once."""
    recipe = RECIPES["variant_list_columns"]()
    genomes, joint = recipe.code.split("\n# ")[1:]
    assert genomes.count('"hgvsp"') == 1 and '"hgvsp",\n' in genomes
    assert 'lambda vtc: vtc.select("impact")' in genomes
    assert "revel_max=ht.in_silico_predictors.revel_max," in genomes
    assert (
        "freq_comparison_stats_contingency_table_test="
        "ht.freq_comparison_stats.contingency_table_test.map("
    ) in joint
    assert 'fcsctt.select("p_value")' in joint
    assert "revel_max" not in joint and "vep" not in joint


@pytest.mark.parametrize(
    "data_types,columns,error",
    [
        (["exomes"], ["filters"], "'filters' is shown already"),
        (["exomes"], ["joint.freq[nfe_adj]"], "not a column of the exomes table"),
        (["exomes"], "cadd", "list of column IDs"),
    ],
)
def test_variant_columns_rejects(data_types, columns, error) -> None:
    """Both lookups refuse columns they show already or cannot read."""
    for recipe, subject in (
        (lookup_variant, "1-55051215-G-GA"),
        (lookup_variants, ["1-55051215-G-GA"]),
    ):
        with pytest.raises(ValueError, match=error):
            recipe(subject, data_types=data_types, columns=columns)


@pytest.mark.parametrize("table", ["exomes", "genomes", "joint"])
def test_every_variant_column_builds(stand_in_toolbox, table) -> None:
    """Every column a variant lookup can add builds after the usual fields."""
    ids = [c["id"] for c in describe_variant_columns([table])["columns"]]

    def row(columns):
        recipe = lookup_variant("1-55051215-G-GA", data_types=[table], columns=columns)
        return list(run_on_stand_in(recipe.code, table)["result"][table].row)

    usual = row(None)
    for at in range(0, len(ids), MAX_COLUMNS):
        fields = row(ids[at : at + MAX_COLUMNS])
        assert fields[: len(usual)] == usual and len(fields) > len(usual)
