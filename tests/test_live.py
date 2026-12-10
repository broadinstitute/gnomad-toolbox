"""
Live checks: run each recipe on the public gnomAD bucket in a local Hail session.

Skipped by default. Run with ``pytest -m live`` and JAVA_HOME pointing at Java 11+;
the GCS connector must be installed with UNAUTHENTICATED access (see README).
"""

import threading
import time

import hail as hl
import pytest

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
from gnomad_toolbox.assistant.runner import CANCELLED, cancel, progress, run_code
from gnomad_toolbox.assistant.session import init_hail
from gnomad_toolbox.filtering.constraint import (
    annotate_an_percent,
    get_gene_constraint,
    get_observed_plofs_for_gene_constraint,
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
