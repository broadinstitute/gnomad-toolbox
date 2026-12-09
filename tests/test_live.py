"""
Live checks: run each recipe on the public gnomAD bucket in a local Hail session.

Skipped by default. Run with ``pytest -m live`` and JAVA_HOME pointing at Java 11+;
the GCS connector must be installed with UNAUTHENTICATED access (see README).
"""

import hail as hl
import pytest

from gnomad_toolbox.assistant.recipes import (
    answer,
    gene_constraint,
    gene_variants,
    lookup_variant,
)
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
