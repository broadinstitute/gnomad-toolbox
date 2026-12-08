"""
Live checks: run each recipe on the public gnomAD bucket in a local Hail session.

Skipped by default. Run with ``pytest -m live`` and JAVA_HOME pointing at Java 11+;
the GCS connector must be installed with UNAUTHENTICATED access (see README).
"""

import pytest

from gnomad_toolbox.assistant.recipes import (
    answer,
    gene_constraint,
    gene_variants,
    lookup_variant,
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
