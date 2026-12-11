"""
Live checks: run each recipe on the public gnomAD bucket in a local Hail session.

Skipped by default. Run with ``pytest -m live`` and JAVA_HOME pointing at Java 11+;
the GCS connector must be installed with UNAUTHENTICATED access (see README).
"""

import base64
import threading
import time

import hail as hl
import pytest
from pyspark import SparkContext

from gnomad_toolbox.assistant.recipes import (
    age_distribution,
    answer,
    constraint_plofs,
    freq_bin_counts,
    gene_constraint,
    gene_list_constraint,
    gene_list_variants,
    gene_variants,
    lookup_variant,
    lookup_variants,
    region_allele_number,
    region_coverage,
    region_list_variants,
    region_pext,
    region_variants,
    variant_pext,
)
from gnomad_toolbox.assistant import runner
from gnomad_toolbox.assistant.runner import CANCELLED, cancel, progress, run_code
from gnomad_toolbox.assistant.session import init_hail, session_alive
from gnomad_toolbox.at_scale.common_clinvar_pathogenic import common_clinvar_pathogenic
from gnomad_toolbox.at_scale.knockout_genes import knockout_genes
from gnomad_toolbox.at_scale.plof_frequency_bins import count_plof_by_freq_bin
from gnomad_toolbox.filtering.constraint import (
    annotate_an_percent,
    filter_by_constraint,
    get_all_gene_constraint,
    get_gene_constraint,
    get_observed_plofs_for_gene_constraint,
    summarize_gene_list_constraint,
)
from gnomad_toolbox.filtering.coverage import (
    find_low_coverage_regions,
    get_allele_number_at_sites,
    summarize_gene_allele_number,
    summarize_gene_coverage,
    summarize_variant_absence,
)
from gnomad_toolbox.filtering.frequency import (
    filter_by_faf,
    filter_by_homozygote_count,
    get_frequencies_by_group,
    get_joint_frequencies,
)
from gnomad_toolbox.filtering.pext import (
    annotate_pext,
    get_pext_for_variant,
    get_pext_for_variants,
    get_pext_regions,
)
from gnomad_toolbox.filtering.variant import (
    annotate_clinvar,
    filter_by_gene_symbol,
    filter_by_gene_symbols,
    filter_by_intervals,
    get_age_distribution,
    get_variant_qc,
    get_variants,
)
from gnomad_toolbox.filtering.vep import (
    filter_by_consequence_category,
    filter_to_high_confidence_loftee,
)
from gnomad_toolbox.load_data import get_gnomad_release
from gnomad_toolbox.plotting import (
    figure_bytes,
    plot_age_distribution,
    plot_coverage,
    plot_frequencies_by_group,
    plot_gene_constraint,
    plot_pext,
    plot_pext_by_tissue,
    plot_variant_counts,
    plot_variant_frequencies,
    plot_variants,
)

pytestmark = pytest.mark.live


def test_lookup_variant_live() -> None:
    """Exome, genome, and joint counts for a PCSK9 intronic insertion."""
    out = answer(lookup_variant("1-55051215-G-GA"), use_cache=False)
    assert out["ok"], out.get("error")
    rows = {dt: out["answer"][dt]["rows"][0] for dt in ("exomes", "genomes", "joint")}
    assert (rows["exomes"]["AC"], rows["exomes"]["AN"]) == (192, 303936)
    assert (rows["genomes"]["AC"], rows["genomes"]["AN"]) == (727, 152324)
    assert rows["joint"]["AC"] == rows["exomes"]["AC"] + rows["genomes"]["AC"]
    assert rows["joint"]["AN"] == rows["exomes"]["AN"] + rows["genomes"]["AN"]
    assert rows["exomes"]["filters"] == [] and rows["exomes"]["hemizygote_count"] == 0
    assert len(out["source"]["tables_read"]) == 3


def test_gene_variants_live() -> None:
    """Rare, PASS, HC LOFTEE pLoF variants in PCSK9 exomes."""
    recipe = gene_variants("PCSK9", plof=True, lof_hc=True, max_af=0.001)
    out = answer(recipe, limit=5, use_cache=False)
    assert out["ok"], out.get("error")
    assert out["answer"]["n_rows"] == 127 and out["answer"]["truncated"]
    assert all(r["AF"] <= 0.001 and r["filters"] == [] for r in out["answer"]["rows"])


def test_gene_constraint_live() -> None:
    """PCSK9 constraint for its MANE Select transcript."""
    out = answer(gene_constraint("PCSK9"), use_cache=False)
    assert out["ok"], out.get("error")
    (row,) = out["answer"]["rows"]
    assert row["transcript"] == "ENST00000302118" and row["mane_select"]
    assert row["loeuf"] == pytest.approx(1.1441346736692857)
    assert row["mis_z"] == pytest.approx(1.2360458676592712)


def test_recipe_plots_live() -> None:
    """Each recipe's plot option draws a PNG and leaves the answer as it was."""
    recipes = {
        "variant": lookup_variant("1-55051215-G-GA", plot=True),
        "gene": gene_variants("PCSK9", plof=True, lof_hc=True, max_af=0.001, plot=True),
        "constraint": gene_constraint("PCSK9", plot=True),
        "coverage": region_coverage("PCSK9", plot=True),
        "coverage_region": region_coverage("1-55051000-55052000", "genomes", plot=True),
    }
    outs = {}
    for name, recipe in recipes.items():
        outs[name] = out = answer(recipe, limit=5, use_cache=False)
        assert out["ok"], (name, out.get("error"))
        assert out["figure"]["format"] == "png"
        assert base64.b64decode(out["figure"]["data"]).startswith(b"\x89PNG"), name
    assert outs["gene"]["answer"]["n_rows"] == 127
    assert outs["variant"]["answer"]["exomes"]["rows"][0]["AC"] == 192
    assert outs["coverage"]["answer"]["summary"]["bases"] > 3000


def test_plot_functions_live() -> None:
    """The plot functions on toolbox Tables: lists, regions, and other metrics."""
    fig = plot_gene_constraint(get_gene_constraint(["PCSK9", "LDLR", "APOB"]))
    assert len(fig.get_axes()[0].get_yticklabels()) >= 3
    ht = filter_by_intervals("chr1:55039447-55064853", data_type="genomes")
    ht = filter_by_consequence_category(plof=True, missense=True, ht=ht)
    fig = plot_variants(ht)
    assert fig.get_axes()[0].get_title(loc="left").startswith("chr1:55,0")
    cov = get_gnomad_release(dataset="coverage", data_type="exomes")
    cov = filter_by_gene_symbol("PCSK9", ht=cov)
    fig = plot_coverage(cov, gene="PCSK9", metric="over_20", cutoff=0.9)
    assert "bases below 0.9" in fig.get_axes()[0].texts[0].get_text()
    groups = get_frequencies_by_group("1-55051215-G-GA", data_type="genomes")
    fig = plot_frequencies_by_group(groups)
    assert figure_bytes(fig, "svg").startswith(b"<?xml")
    with pytest.raises(ValueError, match="draws up to 10 variants"):
        plot_variants(filter_by_gene_symbol("PCSK9"), gene="PCSK9", max_rows=10)


def test_region_and_list_plots_live() -> None:
    """Region and list recipes draw a PNG; a long constraint list is ranked."""
    genes = ["PCSK9", "LDLR", "APOB"]
    recipes = {
        "region": region_variants("1-55039447-55045000", plot=True),
        "variants": lookup_variants(["1-55051215-G-GA", "X-31241164-C-T"], plot=True),
        "genes": gene_list_variants(genes, plof=True, plot=True),
        "regions": region_list_variants(
            ["1-55039447-55064852", "19-11089462-11133820"], plot=True
        ),
        "constraint": gene_list_constraint(genes, plot=True),
    }
    for name, recipe in recipes.items():
        out = answer(recipe, limit=5, use_cache=False)
        assert out["ok"], (name, out.get("error"))
        assert base64.b64decode(out["figure"]["data"]).startswith(b"\x89PNG"), name


def test_pext_age_and_bin_plots_live() -> None:
    """pext, carrier ages, and frequency bins draw a PNG and leave the answer as it was."""
    recipes = {
        "pext": variant_pext("1-55039870-G-A", plot=True),
        "pext_gene": region_pext("PCSK9", plot=True),
        "pext_region": region_pext("1-55039447-55045000", plot=True),
        "ages": age_distribution("1-55051215-G-GA", plot=True),
        "bins": freq_bin_counts("1-55039447-55064852", data_type="genomes", plot=True),
    }
    outs = {}
    for name, recipe in recipes.items():
        outs[name] = out = answer(recipe, limit=5, use_cache=False)
        assert out["ok"], (name, out.get("error"))
        assert base64.b64decode(out["figure"]["data"]).startswith(b"\x89PNG"), name
        # Persisted rows read back from Hail's temporary directory are not listed.
        assert all(p.startswith("gs://") for p in out["source"]["tables_read"]), name
    assert outs["bins"]["answer"]["singletons"] == 2819
    assert outs["pext_gene"]["answer"]["summary"]["bases"] == 2076
    out = answer(variant_pext("1-55051215-G-GA", plot=True), use_cache=False)
    assert not out["ok"] and "no rows" in out["error"]


def test_plot_pext_and_ages_live() -> None:
    """The pext and age plot functions on toolbox Tables."""
    ht = get_pext_for_variant("1-55039870-G-A")
    fig = plot_pext_by_tissue(ht)
    ax = fig.get_axes()[0]
    assert len(ax.get_yticklabels()) == 50
    assert ax.get_title(loc="left") == "1-55039870-G-A: pext by GTEx tissue"
    fig = plot_pext(get_pext_regions("PCSK9"), gene="PCSK9")
    assert fig.get_axes()[1].get_yticklabels()[0].get_text() == "PCSK9"
    tables = {
        dt: get_age_distribution("1-55051215-G-GA", data_type=dt)
        for dt in ("exomes", "genomes")
    }
    fig = plot_age_distribution(tables)
    top = fig.get_axes()[0]
    hist = tables["exomes"].age_distributions.age_hist_het.collect()[0]
    het = sum(hist.bin_freq) + hist.n_smaller + hist.n_larger
    assert f"exomes: {het:,} heterozygous" in top.texts[-1].get_text()
    assert len(fig.get_axes()) == 2


def test_plot_variant_counts_matches_group_by_live() -> None:
    """Each bar is the variant count that group_by gene_symbols gives the gene."""
    genes = ["PCSK9", "LDLR", "APOB"]
    grouped = answer(gene_list_variants(genes, plof=True, group_by="gene_symbols"))
    counts = {r["gene"]: r["n_variants"] for r in grouped["answer"]["rows"]}
    ht = filter_by_gene_symbols(genes, data_type="exomes")
    ht = filter_by_consequence_category(plof=True, gene_symbol=genes, ht=ht)
    fig = plot_variant_counts(ht, groups=genes + ["NOTAGENEX"])
    ax = fig.get_axes()[0]
    names = [t.get_text() for t in ax.get_yticklabels()]
    totals = [int(t.get_text().replace(",", "")) for t in ax.texts[: len(names)]]
    assert dict(zip(names, totals)) == {**counts, "NOTAGENEX": 0}
    assert ax.get_xlabel() == "pLoF variants"


def test_plot_variant_frequencies_live() -> None:
    """Listed variants from each release table, one row per variant found."""
    variants = ["1-55051215-G-GA", "X-31241164-C-T"]
    tables = {
        dt: get_variants(variants, data_type=dt) for dt in ("exomes", "genomes")
    }
    fig = plot_variant_frequencies(tables)
    ax = fig.get_axes()[0]
    assert [t.get_text() for t in ax.get_yticklabels()] == variants
    fig = plot_variants(
        filter_by_intervals("chr1:55039447-55040001", data_type="genomes"),
        region="chr1:55039447-55040000",
    )
    assert fig.get_axes()[0].get_title(loc="left") == "chr1:55,039,447-55,040,000"


def test_an_percent_follows_sex_chromosomes() -> None:
    """AN_percent divides by 2 per sample, or by XX and XY counts outside the PARs."""
    init_hail()
    rows = [
        ("chr1", 1000, 19),  # 2 * 10 possible
        ("chrX", 100000, 20),  # PAR1: 2 * 10 possible
        ("chrX", 3000000, 8),  # 2 * 6 XX + 4 XY = 16 possible
        ("chrY", 3000000, 3),  # 4 XY possible
    ]
    ht = hl.Table.parallelize(
        [
            {"locus": hl.Locus(c, p, "GRCh38"), "AN": [an, an + 1, 0, 0]}
            for c, p, an in rows
        ],
        hl.tstruct(locus=hl.tlocus("GRCh38"), AN=hl.tarray(hl.tint32)),
        key="locus",
        globals=hl.Struct(
            strata_meta=[
                {"group": "adj"},
                {"group": "raw"},
                {"group": "adj", "sex": "XX"},
                {"group": "adj", "sex": "XY"},
            ],
            strata_sample_count=[10, 10, 6, 4],
        ),
    )
    assert annotate_an_percent(ht).AN_percent.collect() == [95, 100, 50, 75]


@pytest.mark.parametrize("gene", ["PCSK9", "DMD"])
def test_observed_plofs_match_constraint_live(gene) -> None:
    """The pLoFs rebuilt for v4.1.1 constraint match its observed count (DMD is on X)."""
    init_hail()
    n_plofs = get_observed_plofs_for_gene_constraint(gene, version="4.1.1").count()
    ht = get_gene_constraint(gene, version="4.1.1")
    (obs,) = ht.filter(ht.canonical).lof.obs.collect()
    assert n_plofs == obs


def test_region_variants_and_constraint_plofs_live() -> None:
    """Region pLoFs near PCSK9, and the ones its constraint counts (lof_obs 57)."""
    out = answer(region_variants("1-55039447-55064852", plof=True), limit=5)
    assert out["ok"], out.get("error")
    assert out["answer"]["n_rows"] == 153
    out = answer(constraint_plofs("PCSK9"), limit=100)
    assert out["ok"], out.get("error")
    rows = out["answer"]["rows"]
    assert out["answer"]["n_rows"] == len(rows) == 57
    assert all(r["AF"] <= 0.001 and r["exome_coverage"] >= 20 for r in rows)
    assert {t for r in rows for t in r["transcript_id"]} == {"ENST00000302118"}


def test_age_and_pext_live() -> None:
    """Carrier ages of a PCSK9 insertion, and pext of a PCSK9 stop-gain."""
    out = answer(age_distribution("1-55051215-G-GA", data_types=["exomes"]))
    assert out["ok"], out.get("error")
    het = out["answer"]["exomes"]["rows"][0]["age_distributions"]["age_hist_het"]
    assert (het["bin_edges"][0], het["bin_edges"][-1]) == (30, 80)
    assert het["bin_freq"] == [0, 4, 12, 17, 17, 12, 5, 3, 4, 2]
    out = answer(variant_pext("1-55039870-G-A"))
    assert out["ok"], out.get("error")
    (row,) = out["answer"]["rows"]
    assert (row["gene_symbol"], row["most_severe_consequence"]) == (
        "PCSK9",
        "stop_gained",
    )
    assert row["exp_prop_mean"] == pytest.approx(0.5044090858417758)
    assert len(row) > 40  # One column per GTEx tissue.
    out = answer(region_pext("1-55039838-55039900"), limit=100)
    assert out["ok"], out.get("error")
    assert out["answer"]["summary"]["genes"] == ["PCSK9"]
    assert out["answer"]["summary"]["bases"] == out["answer"]["bases"]["n_rows"] > 0


def test_coverage_allele_number_and_bins_live() -> None:
    """Read depth, allele numbers on chrX, and frequency bins in small regions."""
    out = answer(region_coverage("1-55051000-55052000", "genomes"), limit=1)
    assert out["ok"], out.get("error")
    assert out["answer"]["summary"]["bases"] == 1001
    out = answer(region_allele_number("X-31241100-31241200", "genomes"), limit=1)
    assert out["ok"], out.get("error")
    row = out["answer"]["bases"]["rows"][0]
    assert row["AN"] == row["AN_XX"] + row["AN_XY"] == 112717
    assert row["AN_percent"] == 97
    out = answer(freq_bin_counts("1-55039447-55064852", data_type="genomes"))
    assert out["ok"], out.get("error")
    assert out["answer"] == {
        "0.01% - 0.1%": 364,
        "0.1% - 1.0%": 190,
        ">1.0%": 186,
        "doubletons": 826,
        "doubletons - 0.01%": 1322,
        "singletons": 2819,
    }


def test_group_by_several_columns_and_aggregate_live() -> None:
    """Groups by two columns with aggregations, and totals over all the variants."""
    recipe = gene_variants(
        "PCSK9",
        plof=True,
        lof_hc=True,
        max_af=0.001,
        group_by=["vep.most_severe_consequence", "filters"],
        aggregates=["sum:freq[adj].AF", "mean:in_silico_predictors.cadd.phred"],
    )
    out = answer(recipe, use_cache=False)
    assert out["ok"], out.get("error")
    rows = out["answer"]["rows"]
    assert sum(r["n_variants"] for r in rows) == 127
    assert all(r["filters"] == [] for r in rows)
    top = rows[0]
    assert (top["most_severe_consequence"], top["n_variants"]) == (
        "frameshift_variant",
        67,
    )
    totals = gene_variants(
        "PCSK9",
        plof=True,
        lof_hc=True,
        max_af=0.001,
        aggregates=["sum:freq[adj].AF", "counts:vep.most_severe_consequence"],
    )
    out = answer(totals, use_cache=False)
    assert out["ok"], out.get("error")
    result = out["answer"]
    assert result["n_variants"] == 127
    assert result["sum_AF"] == pytest.approx(sum(r["sum_AF"] for r in rows))
    assert sum(result["counts_most_severe_consequence"].values()) == 127


def test_cancel_stops_a_spark_job_live() -> None:
    """Cancel stops a long local Spark job within seconds."""
    init_hail()
    code = (
        "ht = hl.utils.range_table(2_000_000_000, n_partitions=400)\n"
        "result = ht.aggregate(hl.agg.stats(ht.idx * hl.rand_unif(0, 1)))"
    )
    outs = {}
    run = threading.Thread(target=lambda: outs.update(run_code(code, use_cache=False)))
    run.start()
    deadline = time.time() + 60
    while not (progress()["job"] or {}).get("tasks"):
        assert time.time() < deadline and run.is_alive(), outs
        time.sleep(0.1)
    assert progress()["step"] == "Running the code"
    stopped_at = time.time()
    assert cancel() == {"cancelled": True}
    run.join(60)
    assert outs["cancelled"] and outs["error"] == CANCELLED
    assert time.time() - stopped_at < 15
    assert not progress()["running"]


def test_list_recipes_live() -> None:
    """List answers agree with the single-item answers and name what is missing."""
    absent = "1-55051215-G-GACGTACGT"
    out = answer(
        lookup_variants(["1-55051215-G-GA", absent], data_types=["exomes"]),
        use_cache=False,
    )
    assert out["ok"], out.get("error")
    (row,) = out["answer"]["exomes"]["rows"]
    assert (row["AC"], row["AN"]) == (192, 303936)
    assert out["summary"]["missing"]["items"] == [f"chr{absent}"]
    recipe = gene_list_variants(
        ["PCSK9", "LDLR"], plof=True, lof_hc=True, max_af=0.001, group_by="gene_symbols"
    )
    out = answer(recipe, use_cache=False)
    assert out["ok"], out.get("error")
    counts = {r["gene"]: r["n_variants"] for r in out["answer"]["rows"]}
    assert counts["PCSK9"] == 127 and counts["LDLR"] > 0
    recipe = region_list_variants(
        ["1-55039447-55064852", "19-11089462-11133820"], plof=True, group_by="regions"
    )
    out = answer(recipe, use_cache=False)
    assert out["ok"], out.get("error")
    counts = {r["region"]: r["n_variants"] for r in out["answer"]["rows"]}
    assert counts["chr1:55039447-55064852"] == 153
    out = answer(gene_list_constraint(["PCSK9", "NOTAGENE"]), use_cache=False)
    assert out["ok"], out.get("error")
    (row,) = [r for r in out["answer"]["rows"] if r["mane_select"]]
    assert row["loeuf"] == pytest.approx(1.1441346736692857)
    assert out["summary"]["missing"]["items"] == ["NOTAGENE"]


def test_frequency_functions_live() -> None:
    """Ancestry rows, hemizygotes, joint comparisons, and fafmax on real rows."""
    init_hail()
    groups = get_frequencies_by_group(
        "1-55051215-G-GA", data_type="exomes", version="4.1.1"
    ).collect()
    assert [(g.gen_anc, g.AC) for g in groups[:2]] == [(None, 192), ("afr", 143)]
    assert len(groups) == 10 and groups[0].n_samples == 730947
    overall, xx, xy = get_frequencies_by_group(
        "X-101398121-G-A", data_type="exomes", version="4.1.1", by_sex=True
    ).collect()[:3]
    assert overall.hemizygote_count == xy.AC == 67641
    assert (xx.sex, xx.hemizygote_count, xy.homozygote_count) == ("XX", 0, 0)
    (joint,) = get_joint_frequencies("1-55051215-G-GA").collect()
    assert joint.found_in == "both"
    assert (joint.exomes.AC, joint.genomes.AC, joint.joint.AC) == (192, 727, 919)
    assert joint.cmh_p_value == pytest.approx(0.3199243537262247)
    pcsk9 = filter_by_gene_symbol("PCSK9", data_type="exomes", version="4.1.1")
    assert filter_by_faf(min_faf=0.05, ht=pcsk9).count() == 37
    gla = filter_by_gene_symbol("GLA", data_type="exomes", version="4.1.1")
    plof = filter_by_consequence_category(plof=True, gene_symbol="GLA", ht=gla)
    assert filter_by_homozygote_count(ht=plof).count() == 4
    assert filter_by_homozygote_count(ht=plof, include_hemizygotes=False).count() == 0


def test_qc_and_clinvar_live() -> None:
    """QC filters follow their evidence; ClinVar 20250504 annotates PCSK9."""
    init_hail()
    pcsk9 = filter_by_gene_symbol("PCSK9", data_type="exomes", version="4.1.1")
    qc = get_variant_qc(ht=pcsk9)
    out = qc.aggregate(
        hl.struct(
            vqsr=hl.agg.count_where(qc.filters.contains("AS_VQSR")),
            mismatch=hl.agg.count_where(
                qc.filters.contains("AS_VQSR")
                != hl.or_else(qc.vqslod < qc.vqslod_cutoff, False)
            ),
        )
    )
    assert (out.vqsr, out.mismatch) == (383, 0)
    cv = annotate_clinvar(pcsk9)
    out = cv.aggregate(
        hl.struct(
            n=hl.agg.count_where(hl.is_defined(cv.clinvar)),
            plp=hl.agg.count_where(cv.clinvar.pathogenic_or_likely_pathogenic),
            unrated=hl.agg.count_where(
                hl.is_defined(cv.clinvar) & hl.is_missing(cv.clinvar.gold_stars)
            ),
        )
    )
    assert (out.n, out.plp, out.unrated) == (977, 6, 0)


def test_coverage_functions_live() -> None:
    """Site AN, absence bounds, gene summaries, and low stretches in PCSK9."""
    init_hail()
    sites = get_allele_number_at_sites(
        ["1-55051215-G-GA", "Y-2787000"], data_type="exomes"
    ).collect()
    assert [(s.AN, s.AN_percent) for s in sites] == [(303936, 20), (363454, 99)]
    assert sites[1].possible_AN == sites[1].AN_XY + 170 and sites[1].AN_XX == 0
    absent = summarize_variant_absence(
        ["1-55051215-G-GA", "1-55051215-G-GACGTACGT"], data_type="exomes"
    ).collect()
    assert [(a.in_gnomad, a.AC, a.AN) for a in absent] == [
        (True, 192, 303936),
        (False, None, 303936),
    ]
    assert absent[0].max_af is None
    assert absent[1].max_af == pytest.approx(1 - 0.05 ** (1 / 303936))
    depth = summarize_gene_coverage(["PCSK9", "NOTAGENE"], data_type="exomes")
    rows = {r.gene: r for r in depth.collect()}
    assert (rows["PCSK9"].bases, rows["PCSK9"].bases_with_data) == (2251, 2193)
    assert rows["NOTAGENE"].bases == 0 and rows["NOTAGENE"].fraction_well_covered is None
    (an,) = summarize_gene_allele_number("PCSK9", data_type="exomes").collect()
    assert (an.bases_callable, an.bases) == (2162, 2251)
    (low,) = find_low_coverage_regions("PCSK9", data_type="exomes").collect()
    assert (str(low.interval), low.bases) == ("[chr1:55051343-55051431]", 89)


def test_constraint_functions_live() -> None:
    """One row per gene, constraint filters, and a gene list summary (v4.1.2)."""
    init_hail()
    genes = get_all_gene_constraint()
    assert genes.count() == 20076
    (pcsk9,) = genes.filter(genes.gene == "PCSK9").collect()
    assert (pcsk9.transcript, pcsk9.lof.obs) == ("ENST00000302118", 57)
    assert pcsk9.lof.oe_ci.upper_bin_decile == 7
    assert filter_by_constraint(loeuf_decile=0).count() == 1733
    assert filter_by_constraint(loeuf_decile=0, exclude_flagged=False).count() == 1826
    assert filter_by_constraint(min_pli=0.9).count() == 3537
    s = summarize_gene_list_constraint(["pcsk9", "ENSG00000136531", "NOTAGENE"])
    assert (s.n_genes, s.genes_not_found) == (2, ["NOTAGENE"])
    assert s.n_background_genes == 17839
    one = summarize_gene_list_constraint(["PCSK9"]).pooled.lof
    assert one.oe_ci_upper == pytest.approx(pcsk9.lof.oe_ci.upper, rel=1e-12)


def test_pext_functions_live() -> None:
    """The pext regions match the browser's; variants fall back to base level."""
    init_hail()
    regions = get_pext_regions("pcsk9", tissues="liver").collect()
    assert len(regions) == 13 and sum(r.bases for r in regions) == 2076
    first = regions[0]
    assert str(first.interval) == "[chr1:55039838-55040044]"
    assert round(first.exp_prop_mean, 6) == 0.504409
    assert 0 < first.Liver <= 1
    rows = get_pext_for_variants(
        ["1-55039870-G-A", "1-55044011-A-C", "1-55000000-A-G"]
    ).collect()
    found = sorted((r.locus.position, r.most_severe_consequence, r.pext_level) for r in rows)
    assert found == [
        (55000000, None, None),
        (55039870, "stop_gained", "annotation_level"),
        (55044011, "missense_variant", "annotation_level"),
        (55044011, "start_lost", "annotation_level"),
    ]
    ht = filter_to_high_confidence_loftee(
        gene_symbol="PCSK9", ht=filter_by_gene_symbol("PCSK9", data_type="exomes")
    )
    ht = annotate_pext(ht, "PCSK9")
    levels = ht.aggregate(hl.agg.counter(ht.pext_level))
    assert levels == {"annotation_level": 55, "base_level": 83, None: 43}


def test_run_stopped_as_too_long_live(monkeypatch) -> None:
    """A run estimated to need too long here is stopped with a cluster script."""
    init_hail()
    monkeypatch.setattr(runner, "ESTIMATE_AFTER_S", 3.0)
    monkeypatch.setenv(runner.MAX_MINUTES_VAR, "0.05")
    code = (
        "ht = hl.utils.range_table(2_000_000_000, n_partitions=400)\n"
        "result = ht.aggregate(hl.agg.stats(ht.idx * hl.rand_unif(0, 1)))"
    )
    start = time.time()
    out = run_code(code, use_cache=False)
    assert not out["ok"] and "cancelled" not in out, out
    assert out["error"].startswith("Stopped: this code would take about")
    assert code in out["at_scale"]["script"]
    assert time.time() - start < 30
    assert not progress()["running"]
    assert run_code("result = hl.literal(1)", use_cache=False)["result"] == 1


def test_at_scale_scripts_live() -> None:
    """The cluster scripts' toolbox code runs on a small region (HFE and neighbours)."""
    init_hail()
    ht = get_gnomad_release(dataset="variant", data_type="exomes")
    ht = hl.filter_intervals(
        ht, [hl.parse_locus_interval("chr6:25500000-27000000", "GRCh38")]
    )
    bins = count_plof_by_freq_bin(ht)
    assert bins["singletons"] == 1541 and bins[">1.0%"] == 4
    assert count_plof_by_freq_bin(ht, lof_hc=True)["singletons"] == 1177
    genes = {r.gene_symbol: r for r in knockout_genes(ht).collect()}
    assert len(genes) == 19
    assert genes["CARMIL1"].variants == ["chr6-25594413-A-G"]
    (c282y,) = common_clinvar_pathogenic(ht).collect()
    assert (c282y.locus.position, c282y.alleles) == (26092913, ["G", "A"])
    assert c282y.fafmax.faf95_max_gen_anc == "nfe" and c282y.clinvar.gold_stars == 2


def test_session_restarts_after_java_stops() -> None:
    """When the JVM of the session stops, the next run starts a new session."""
    init_hail()
    SparkContext._gateway.proc.kill()
    SparkContext._gateway.proc.wait(30)
    assert not session_alive()
    out = run_code("result = hl.eval(hl.literal(20) + 1)", use_cache=False)
    assert out["ok"] and out["result"] == 21
    assert session_alive()
