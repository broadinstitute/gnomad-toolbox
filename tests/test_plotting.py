"""Offline tests for the plot functions: layout, notes, and image output."""

from collections import namedtuple

import numpy as np
import pandas as pd
import pytest
from gnomad.sample_qc.ancestry import GEN_ANC_NAMES
from hail.utils import Struct
from matplotlib.colors import same_color
from matplotlib.figure import Figure
from matplotlib.patches import StepPatch

import gnomad_toolbox.plotting as plotting
from gnomad_toolbox.assistant.functions import list_toolbox_functions
from gnomad_toolbox.plotting import (
    _collect,
    _decades,
    _draw_constraint,
    _draw_constraint_ranked,
    _draw_counts,
    _draw_ages,
    _draw_coverage,
    _draw_pext,
    _draw_pext_tissues,
    _draw_variants,
    _parse_region,
    _pext_stretches,
    _Track,
    _variant_sort_key,
    figure_bytes,
    plot_frequencies_by_group,
    plot_variant_count_by_freq_bin,
    plot_variant_frequencies,
)

Locus = namedtuple("Locus", "contig position")


class FakeTable:
    """Stand-in for a small Hail Table: row fields, select, and take."""

    def __init__(self, rows, fields=("gen_anc", "AC", "AN", "AF")) -> None:
        """
        Hold the rows.

        :param rows: Rows the table returns.
        :param fields: Row field names.
        """
        self.rows = rows
        self.row = set(fields)

    def select(self, *fields):
        """Return the table itself; the rows already have every field."""
        return self

    def n_partitions(self):
        """Report a big table, so plots read the rows with take."""
        return 10_000

    def take(self, n):
        """Return the first n rows."""
        return self.rows[:n]


def group_rows(position=55051215, afs=None, sex_rows=True):
    """
    Build get_frequencies_by_group rows for one variant.

    :param position: Position of the variant on chr1.
    :param afs: AF by group (None for all samples).
    :param sex_rows: Whether to add XX and XY rows, which the plot leaves out.
    :return: Rows.
    """
    afs = afs or {None: 0.002, "afr": 0.01, "nfe": 0.001, "eas": 0.0}
    rows = [
        Struct(
            locus=Locus("chr1", position),
            alleles=["G", "GA"],
            gen_anc=g,
            sex=None,
            AC=int(af * 100000),
            AN=100000,
            AF=af,
        )
        for g, af in afs.items()
    ]
    if sex_rows:
        rows += [
            Struct(
                locus=Locus("chr1", position),
                alleles=["G", "GA"],
                gen_anc=None,
                sex=s,
                AC=1,
                AN=10,
                AF=0.1,
            )
            for s in ("XX", "XY")
        ]
    return rows


def labels(ticks) -> list:
    """Return the text of tick labels."""
    return [t.get_text() for t in ticks]


def notes(ax) -> str:
    """Return the notes written above an axes."""
    return "\n".join(t.get_text() for t in ax.texts)


def test_decades_labels() -> None:
    """Powers of ten get 10^n labels, except 0.1 and 1."""
    values, names = _decades(2e-5)
    assert values == [1e-4, 1e-3, 1e-2, 1e-1, 1.0]
    assert names == ["$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "0.1", "1"]
    assert _decades(1e-3, 1e-2)[0] == [1e-3, 1e-2]


def test_track_shortens_introns() -> None:
    """Ranges sit side by side with one short gap; positions between them are NaN."""
    track = _Track([(100, 109), (200, 204)])
    assert track.gap == pytest.approx(0.6)
    x = track.x([100, 109, 150, 200, 204])
    assert list(x[[0, 1, 3, 4]]) == pytest.approx([0, 9, 10.6, 14.6])
    assert np.isnan(x[2])
    assert track.width == pytest.approx(15.6)
    ticks, names = track.ticks()
    assert names == ["100", "200"]
    assert ticks == pytest.approx([0, 10.6])


def test_track_one_range_is_to_scale() -> None:
    """One range has no gap and up to 6 round-number ticks inside it."""
    track = _Track([(1000, 3000)])
    assert track.gap == 0
    ticks, names = track.ticks()
    positions = [int(n.replace(",", "")) for n in names]
    assert 2 <= len(positions) <= 6
    assert all(1000 <= p <= 3000 and p % 100 == 0 for p in positions)
    assert ticks == pytest.approx([p - 1000 for p in positions])


def test_collect_refuses_too_many_rows() -> None:
    """A plot reads at most max_rows rows and says how to narrow the Table."""
    table = FakeTable([Struct(x=i) for i in range(5)])
    assert len(_collect(table, 5, "variants", "plot_variants")) == 5
    with pytest.raises(ValueError, match="draws up to 4 variants"):
        _collect(table, 4, "variants", "plot_variants")


def test_frequencies_one_table() -> None:
    """One Table: all samples first, groups by AF, counts in labels, a 0 column."""
    fig = plot_frequencies_by_group(FakeTable(group_rows()))
    ax = fig.get_axes()[0]
    rows = labels(ax.get_yticklabels())
    assert rows[0].startswith("All samples\n200 of 100,000 alleles")
    assert [r.split("\n")[0] for r in rows[1:]] == [
        GEN_ANC_NAMES[g] for g in ("afr", "nfe", "eas")
    ]
    assert labels(ax.get_xticklabels())[0] == "0"
    assert ax.get_title(loc="left") == "1-55051215-G-GA"
    assert ax.get_legend() is None


def test_frequencies_several_tables() -> None:
    """Several Tables share rows, have a legend, and a missing one is noted."""
    fig = plot_frequencies_by_group(
        {
            "exomes": FakeTable(group_rows()),
            "genomes": FakeTable(group_rows(afs={None: 0.003, "afr": 0.02})),
            "joint": FakeTable([]),
        },
        title="PCSK9 variant",
    )
    ax = fig.get_axes()[0]
    assert labels(ax.get_yticklabels())[0] == "All samples"
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["exomes", "genomes"]
    assert notes(ax) == "not in joint"
    assert ax.get_title(loc="left") == "PCSK9 variant"


def test_frequencies_rejects_other_input() -> None:
    """Different variants, no rows, or too many Tables are errors."""
    with pytest.raises(ValueError, match="different variants"):
        plot_frequencies_by_group(
            {"a": FakeTable(group_rows()), "b": FakeTable(group_rows(position=1))}
        )
    with pytest.raises(ValueError, match="no rows"):
        plot_frequencies_by_group(FakeTable([]))
    with pytest.raises(ValueError, match="1 to 3 Tables"):
        plot_frequencies_by_group({str(i): FakeTable([]) for i in range(4)})
    two = FakeTable(group_rows() + group_rows(position=2))
    with pytest.raises(ValueError, match="draws one variant"):
        plot_frequencies_by_group(two)


def variant_rows(variants, an=100000) -> list:
    """
    Build a lookup's selected rows (AC, AN, AF) for some variants.

    :param variants: (contig, position, AC) of each variant.
    :param an: AN of each.
    :return: Rows.
    """
    return [
        Struct(locus=Locus(c, p), alleles=["G", "A"], AC=ac, AN=an, AF=ac / an)
        for c, p, ac in variants
    ]


VARIANT_FIELDS = ("locus", "alleles", "AC", "AN", "AF")


def test_variant_sort_key() -> None:
    """Variant IDs sort by chromosome number, then X, Y, M, then position."""
    ids = ["X-5-A-G", "chr2-1-A-G", "10-3-A-G", "2-9-A-G", "M-1-A-G", "Y-1-A-G"]
    assert sorted(ids, key=_variant_sort_key) == [
        "chr2-1-A-G",
        "2-9-A-G",
        "10-3-A-G",
        "X-5-A-G",
        "Y-1-A-G",
        "M-1-A-G",
    ]


def test_variant_frequencies_one_table() -> None:
    """One Table: a row per variant in genome order, with its counts, and a 0 column."""
    rows = variant_rows([("chrX", 100, 3), ("chr2", 50, 0), ("chr2", 40, 20)])
    fig = plot_variant_frequencies(FakeTable(rows, VARIANT_FIELDS))
    ax = fig.get_axes()[0]
    assert labels(ax.get_yticklabels()) == [
        "2-40-G-A\n20 of 100,000 alleles",
        "2-50-G-A\n0 of 100,000 alleles",
        "X-100-G-A\n3 of 100,000 alleles",
    ]
    assert labels(ax.get_xticklabels())[0] == "0"
    assert ax.get_title(loc="left") == "3 variants"
    assert ax.get_legend() is None


def test_variant_frequencies_several_tables() -> None:
    """Several Tables share rows, have a legend; one without rows is noted."""
    exomes = FakeTable(variant_rows([("chr1", 10, 5), ("chr1", 20, 1)]), VARIANT_FIELDS)
    genomes = FakeTable(variant_rows([("chr1", 20, 2)], an=10000), VARIANT_FIELDS)
    fig = plot_variant_frequencies(
        {"exomes": exomes, "genomes": genomes, "joint": FakeTable([], VARIANT_FIELDS)}
    )
    ax = fig.get_axes()[0]
    assert labels(ax.get_yticklabels()) == ["1-10-G-A", "1-20-G-A"]
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["exomes", "genomes"]
    assert notes(ax) == "none in joint"
    one = plot_variant_frequencies({"genomes": genomes})
    assert one.get_axes()[0].get_title(loc="left") == "1 variant (genomes)"


def test_variant_frequencies_rejects_other_input() -> None:
    """No rows, too many variants, or too many Tables are errors."""
    with pytest.raises(ValueError, match="none of the variants"):
        plot_variant_frequencies(FakeTable([], VARIANT_FIELDS))
    many = FakeTable(variant_rows([("chr1", i, 1) for i in range(5)]), VARIANT_FIELDS)
    with pytest.raises(ValueError, match="draws up to 4 variants"):
        plot_variant_frequencies(many, max_rows=4)
    with pytest.raises(ValueError, match="1 to 3 Tables"):
        plot_variant_frequencies({str(i): many for i in range(4)})


def test_counts_bars_longest_first() -> None:
    """Bars are sorted by total; a listed group without variants is an empty bar."""
    data = pd.DataFrame(
        [
            ("PCSK9", "plof", 2),
            ("PCSK9", "missense", 8),
            ("LDLR", "plof", 30),
            ("LDLR", "other", 1),
        ],
        columns=["group", "category", "n"],
    )
    fig = _draw_counts(data, ["PCSK9", "LDLR", "APOB"], "gene", 40, 1, 0, None)
    ax = fig.get_axes()[0]
    assert labels(ax.get_yticklabels()) == ["LDLR", "PCSK9", "APOB"]
    texts = [t.get_text() for t in ax.texts]
    assert texts == [
        "31",
        "10",
        "0",
        "40 variants\n1 in more than one gene, counted in each",
    ]
    assert [t.get_text() for t in ax.get_legend().get_texts()] == [
        "missense / inframe indel",
        "pLoF",
        "other",
    ]
    assert ax.get_title(loc="left") == "Variants per gene"
    assert ax.get_xlabel() == "variants"


def test_counts_one_category_names_the_axis() -> None:
    """One category has no legend; the axis says what is counted."""
    data = pd.DataFrame([("chr1:1-10", "plof", 3)], columns=["group", "category", "n"])
    fig = _draw_counts(data, ["chr1:1-10"], "region", 3, 0, 2, "x")
    ax = fig.get_axes()[0]
    assert ax.get_legend() is None
    assert ax.get_xlabel() == "pLoF variants"
    assert ax.texts[-1].get_text() == "3 variants\n2 in no region, not drawn"


def ranked_rows(n) -> pd.DataFrame:
    """
    Build n transcripts' constraint values with LOEUF falling as i rises.

    :param n: Number of transcripts.
    :return: Rows; the first is flagged and the second has no LOEUF.
    """
    rows = [
        constraint_row(
            gene=f"G{i}",
            transcript=f"ENST{i:011d}",
            lof_upper=2.0 - i * 1.5 / n,
            lof_oe=1.5 - i * 1.0 / n,
            lof_lower=1.0 - i * 0.5 / n,
            constraint_flags=["no_variants"] if i == 0 else [],
        )
        for i in range(n)
    ]
    rows[1]["lof_upper"] = None
    return pd.DataFrame(rows)


def test_constraint_ranked_names_few_genes() -> None:
    """Up to 60 transcripts: named, ranked by LOEUF; flags and gaps noted."""
    fig = _draw_constraint_ranked(ranked_rows(50), None)
    ax = fig.get_axes()[0]
    names = labels(ax.get_xticklabels())
    assert len(names) == 49 and names[0] == "G49" and names[-1] == "G0"
    assert ax.get_title(loc="left") == "50 genes ranked by LOEUF"
    assert notes(ax).startswith("median LOEUF ")
    assert "1 without LOEUF not drawn" in notes(ax)
    legend = [t.get_text() for t in ax.get_legend().get_texts()]
    assert legend == ["o/e (95% CI)", "constraint flags: do not interpret"]


def test_constraint_ranked_band_for_many() -> None:
    """Past 150 transcripts the CIs are one band, and the axis gives ranks."""
    fig = _draw_constraint_ranked(ranked_rows(300), "Ranked")
    ax = fig.get_axes()[0]
    assert labels(ax.get_xticklabels())[0] == "1"
    assert ax.get_xlabel().startswith("rank by LOEUF")
    legend = [t.get_text() for t in ax.get_legend().get_texts()]
    assert legend[:3] == ["95% CI", "LOEUF", "o/e"]


def constraint_row(gene="PCSK9", transcript="ENST00000302118", **kw) -> dict:
    """
    Build one transcript's constraint values.

    :param gene: Gene symbol.
    :param transcript: Transcript ID.
    :param kw: Values to change.
    :return: Row.
    """
    row = {
        "gene": gene,
        "transcript": transcript,
        "mane_select": True,
        "canonical": True,
        "constraint_flags": [],
    }
    for m, (oe, lower, upper) in {
        "syn": (0.95, 0.87, 1.04),
        "mis": (0.9, 0.85, 0.96),
        "lof": (0.8, 0.6, 1.14),
    }.items():
        row.update(
            {
                f"{m}_oe": oe,
                f"{m}_lower": lower,
                f"{m}_upper": upper,
                f"{m}_obs": 100.0,
                f"{m}_exp": 120.5,
            }
        )
    return {**row, **kw}


def test_constraint_one_transcript() -> None:
    """One transcript: a row per metric with counts, LOEUF beside the pLoF CI."""
    fig = _draw_constraint(pd.DataFrame([constraint_row()]), None)
    ax = fig.get_axes()[0]
    rows = labels(ax.get_yticklabels())
    assert rows == [
        "synonymous\n100 observed, 120.5 expected",
        "missense\n100 observed, 120.5 expected",
        "pLoF\n100 observed, 120.5 expected",
    ]
    assert ax.get_title(loc="left") == "PCSK9  ENST00000302118 (MANE Select)"
    assert "LOEUF 1.14" in notes(ax)
    assert ax.get_legend() is None


def test_constraint_several_transcripts_and_flags() -> None:
    """Several transcripts: one row each, a legend, flags, and clipped CIs noted."""
    data = pd.DataFrame(
        [
            constraint_row(),
            constraint_row(
                gene="LDLR",
                transcript="ENST00000558518",
                mane_select=None,
                canonical=None,
                constraint_flags=["no_exp_lof"],
                lof_upper=4.2,
                lof_oe=None,
            ),
        ]
    )
    fig = _draw_constraint(data, None)
    ax = fig.get_axes()[0]
    rows = labels(ax.get_yticklabels())
    assert rows[0] == "PCSK9\nENST00000302118 (MANE Select)"
    assert rows[1] == "LDLR\nENST00000558518 (transcript)\nflags: no_exp_lof"
    assert ax.get_title(loc="left") == "PCSK9, LDLR"
    assert ax.get_legend() is not None
    assert "CIs past 3.0 end at the edge" in notes(ax)


def test_variants_in_a_region() -> None:
    """A region is drawn to scale; variants with AF 0 are counted, not drawn."""
    data = pd.DataFrame(
        {
            "contig": ["chr1"] * 4,
            "position": [100, 150, 200, 250],
            "AF": [1e-4, 0.0, 0.01, None],
            "category": ["plof", "missense", "other", "synonymous"],
        }
    )
    fig = _draw_variants(data, None, 75, None)
    ax = fig.get_axes()[0]
    assert len(fig.get_axes()) == 1
    assert ax.get_title(loc="left") == "chr1:100-250"
    assert "2 with AF 0 (no adj carrier) not drawn" in notes(ax)
    legend = [t.get_text() for t in ax.get_legend().get_texts()]
    assert legend == [
        "synonymous (1)",
        "missense / inframe indel (1)",
        "pLoF (1)",
        "other (1)",
    ]
    assert sum(len(c.get_offsets()) for c in ax.collections) == 2
    # The axis ends just above the highest AF, not at 1.
    assert ax.get_ylim()[1] == pytest.approx(0.01 * 10**0.4)


def test_variants_across_a_given_region() -> None:
    """A given region sets the axis; rows outside it (or on another contig) count."""
    data = pd.DataFrame(
        {
            "contig": ["chr1", "chr1", "chr1", "chr2"],
            "position": [50, 150, 250, 150],
            "AF": [1e-3, 1e-3, 1e-2, 1e-3],
            "category": ["plof"] * 4,
        }
    )
    fig = _draw_variants(data, None, 75, None, ("chr1", 100, 300))
    ax = fig.get_axes()[0]
    assert ax.get_title(loc="left") == "chr1:100-300"
    assert "2 outside chr1:100-300 not drawn" in notes(ax)
    assert ax.get_xlim()[1] == pytest.approx(201 * 1.01, rel=1e-3)
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["pLoF (2)"]


def test_parse_region(monkeypatch) -> None:
    """Regions are read in browser or Hail style, named as the build names contigs."""
    build = {"name": "GRCh38"}
    ht = Struct(locus=None)
    monkeypatch.setattr(plotting, "get_reference_genome", lambda _: Struct(**build))
    locus = ht.locus
    assert _parse_region("1-55,039,447-55,064,852", locus) == (
        "chr1",
        55039447,
        55064852,
    )
    assert _parse_region("chrX:5-9", locus) == ("chrX", 5, 9)
    assert _parse_region("MT:1-2", locus) == ("chrM", 1, 2)
    build["name"] = "GRCh37"
    assert _parse_region("chr1:5-9", locus) == ("1", 5, 9)
    with pytest.raises(ValueError, match="contig:start-end"):
        _parse_region("PCSK9", locus)
    with pytest.raises(ValueError, match="starts after it ends"):
        _parse_region("1:9-5", locus)


def test_variants_along_a_gene() -> None:
    """With a gene: its exons below, and variants outside them counted."""
    model = (
        "PCSK9",
        {"chr1": [(100, 199), (400, 449)]},
        {"chr1": [("CDS", 110, 190), ("UTR", 400, 420)]},
    )
    data = pd.DataFrame(
        {
            "contig": ["chr1"] * 3,
            "position": [120, 300, 410],
            "AF": [1e-3, 1e-3, 1e-2],
            "category": ["plof"] * 3,
        }
    )
    fig = _draw_variants(data, model, 75, "PCSK9 (exomes v4.1.1)")
    ax, strip = fig.get_axes()[0], fig.get_axes()[1]
    assert ax.get_title(loc="left") == "PCSK9 (exomes v4.1.1)"
    assert "1 more than 75 bp from PCSK9's exons not drawn" in notes(ax)
    assert labels(strip.get_yticklabels()) == ["PCSK9"]
    assert len(strip.patches) == 2
    assert strip.get_xlabel() == "chr1 position (introns shortened to equal gaps)"


def test_coverage_shades_low_bases_and_counts_gaps() -> None:
    """Bases below the cutoff are counted; bases without a row are gaps."""
    data = pd.DataFrame(
        {
            "contig": ["chr1"] * 4,
            "position": [10, 11, 12, 14],
            "value": [30.0, 10.0, 25.0, 5.0],
        }
    )
    fig = _draw_coverage(data, None, "mean", 20, None)
    ax = fig.get_axes()[0]
    assert ax.get_title(loc="left") == "chr1:10-14"
    assert notes(ax) == "2 of 4 bases below 20 (50.0%)\n1 bases without a row (gaps)"
    assert ax.get_ylabel() == "mean depth (reads)"
    fig = _draw_coverage(data, None, "over_20", None, "x")
    assert fig.get_axes()[0].get_ylabel() == "fraction of samples with ≥ 20 reads"
    assert notes(fig.get_axes()[0]) == "1 bases without a row (gaps)"
    # A given region also counts the bases without rows at its ends.
    fig = _draw_coverage(data, None, "mean", None, None, ("chr1", 8, 15))
    ax = fig.get_axes()[0]
    assert ax.get_title(loc="left") == "chr1:8-15"
    assert notes(ax) == "4 bases without a row (gaps)"


def test_pext_stretches_spread_to_bases() -> None:
    """Each stretch becomes one row per base; a missing score becomes NaN."""
    interval = namedtuple("Interval", "start end includes_start includes_end")
    rows = [
        Struct(
            gene_symbol="A",
            interval=interval(Locus("chr1", 10), Locus("chr1", 12), True, True),
            exp_prop_mean=0.5,
        ),
        Struct(
            gene_symbol="A",
            interval=interval(Locus("chr1", 13), Locus("chr1", 15), True, False),
            exp_prop_mean=None,
        ),
    ]
    data = _pext_stretches(rows)
    assert data["position"].tolist() == [10, 11, 12, 13, 14]
    assert data["value"].iloc[:3].tolist() == [0.5] * 3
    assert data["value"].iloc[3:].isna().all()
    assert _pext_stretches([]).columns.tolist() == [
        "contig",
        "position",
        "gene",
        "value",
    ]


def test_pext_region_one_line_per_gene() -> None:
    """Each gene is a line; unexpressed bases are drawn at 0 and counted, as are gaps."""
    data = pd.DataFrame(
        {
            "contig": ["chr1"] * 6,
            "position": [100, 101, 102, 104, 100, 101],
            "gene": ["A", "A", "A", "A", "B", "B"],
            "value": [0.5, np.nan, 1.0, 0.2, 0.9, 0.8],
        }
    )
    fig = _draw_pext(data, None, None)
    ax = fig.get_axes()[0]
    assert ax.get_title(loc="left") == "chr1:100-104"
    assert len(ax.lines) == 2
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["A", "B"]
    assert notes(ax) == (
        "1 bases where the gene is not expressed in GTEx drawn at 0\n"
        "1 bases without a pext row (gaps)"
    )
    assert ax.get_ylim() == (0, 1.05)
    many = pd.DataFrame(
        {"contig": "chr1", "position": range(6), "gene": list("ABCDEF"), "value": 1.0}
    )
    with pytest.raises(ValueError, match="draws up to 5 genes"):
        _draw_pext(many, None, None)


def test_pext_along_a_gene() -> None:
    """With a gene: one filled line along its coding exons, and its exons below."""
    model = (
        "PCSK9",
        {"chr1": [(100, 103), (200, 203)]},
        {"chr1": [("CDS", 100, 103), ("CDS", 200, 203)]},
    )
    data = pd.DataFrame(
        {
            "contig": "chr1",
            "position": [100, 101, 102, 103, 150, 200, 201, 202],
            "gene": "PCSK9",
            "value": 0.5,
        }
    )
    fig = _draw_pext(data, model, None, others=2)
    ax, strip = fig.get_axes()[0], fig.get_axes()[1]
    assert ax.get_title(loc="left") == "PCSK9"
    assert ax.get_legend() is None
    assert len(ax.collections) == 1
    assert notes(ax) == (
        "1 bases without a pext row (gaps)\n"
        "1 bases outside PCSK9's coding exons not drawn\n"
        "2 bases of other genes not drawn"
    )
    assert labels(strip.get_yticklabels()) == ["PCSK9"]


@pytest.mark.parametrize(
    "tissue,name",
    [
        ("Cells_Culturedfibroblasts", "Cells - Cultured fibroblasts"),
        ("Brain_Spinalcord_cervicalc_1", "Brain - Spinal cord (cervical c-1)"),
        ("WholeBlood", "Whole Blood"),
        ("Liver", "Liver"),
        ("Organ_Newpart_x", "Organ - Newpart x"),
    ],
)
def test_tissue_names(tissue, name) -> None:
    """Tissue fields of the pext Table are labelled with GTEx's tissue names."""
    assert plotting._tissue_name(tissue) == name


def test_pext_tissues_highest_first() -> None:
    """Tissues are ordered by the first row's score; those out of the mean are grey."""
    series = [
        ("PCSK9 · stop_gained", 0.5, [0.2, np.nan, 0.9]),
        ("PCSK9 · missense_variant", None, [0.1, 0.3, 0.4]),
    ]
    tissues = ["Liver", "Brain_Cortex", "Lung"]
    fig = _draw_pext_tissues(series, tissues, ["Liver", "Lung"], "x")
    ax = fig.get_axes()[0]
    assert labels(ax.get_yticklabels()) == ["Lung", "Liver", "Brain - Cortex"]
    grey = [same_color(t.get_color(), plotting.MUTED) for t in ax.get_yticklabels()]
    assert grey == [False, False, True]
    assert [t.get_text() for t in ax.get_legend().get_texts()] == [
        "PCSK9 · stop_gained",
        "PCSK9 · missense_variant",
        "means over 2 tissues",
    ]
    assert notes(ax) == "grey: not in the mean (1)\nno expression, drawn at 0: 1 tissue"
    # The first row's markers, in tissue order, with NaN drawn at 0.
    assert ax.collections[0].get_offsets()[:, 0].tolist() == [0.9, 0.2, 0.0]
    fig = _draw_pext_tissues(series[:1], tissues, None, "x")
    ax = fig.get_axes()[0]
    assert [t.get_text() for t in ax.get_legend().get_texts()][-1] == (
        "mean 0.50 over 3 tissues"
    )
    assert notes(ax) == "no expression, drawn at 0: 1 tissue"


def age_hist(freq, smaller=0, larger=0):
    """Build an age histogram with edges 30, 40, 50."""
    return Struct(
        bin_edges=[30.0, 40.0, 50.0], bin_freq=freq, n_smaller=smaller, n_larger=larger
    )


def test_ages_against_all_samples() -> None:
    """Carriers are stacked by genotype; the line spreads them as all samples are."""
    het, hom = age_hist([2, 4], 1, 1), age_hist([0, 2])
    everyone = age_hist([10, 20], 5, 5)
    fig = _draw_ages(
        [("exomes", het, hom, everyone), ("genomes", het, None, None)],
        ["joint"],
        "Ages",
    )
    top, bottom = fig.get_axes()[0], fig.get_axes()[1]
    assert labels(bottom.get_xticklabels()) == ["<30", "30–40", "40–50", ">50"]
    assert top.get_ylabel() == "exomes carriers"
    (line,) = [p for p in top.patches if isinstance(p, StepPatch)]
    assert line.get_data().values.tolist() == [1.25, 2.5, 5.0, 1.25]
    # Without all samples' ages there is no line, and the bars still show.
    assert not [p for p in bottom.patches if isinstance(p, StepPatch)]
    assert not bottom.texts
    assert [t.get_text() for t in top.get_legend().get_texts()] == [
        "heterozygous",
        "homozygous",
        "expected from all samples' ages",
    ]
    assert notes(top) == (
        "carriers with a known age\n"
        "exomes: 8 heterozygous, 2 homozygous\n"
        "genomes: 8 heterozygous, 0 homozygous\n"
        "not in joint"
    )


def test_ages_without_carriers() -> None:
    """A variant without carriers of a known age says so; no homozygote legend."""
    fig = _draw_ages([("", age_hist([0, 0]), None, age_hist([10, 20]))], [], "Ages")
    ax = fig.get_axes()[0]
    assert ax.get_ylabel() == "carriers"
    assert "no carriers with a known age" in notes(ax)
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["heterozygous"]


def test_freq_bins_rarest_first() -> None:
    """Without cutoffs, the bins given are drawn in frequency order."""
    counts = {">1.0%": 25, "singletons": 1279, "0.1% - 1.0%": 17, "Missing": 2}
    fig = plot_variant_count_by_freq_bin(counts)
    ax = fig.get_axes()[0]
    assert labels(ax.get_xticklabels()) == ["AC 1", "AF 0.1–1%", "AF ≥ 1%", "no AC"]
    assert [p.get_height() for p in ax.patches] == [1279, 17, 25, 2]
    assert ax.get_title(loc="left") == "Variants by frequency bin"
    assert notes(ax).endswith("1,323 variants")


def test_freq_bins_with_cutoffs_draw_empty_bins() -> None:
    """With the cutoffs, bins without variants are drawn as 0."""
    counts = {">1.0%": 25, "singletons": 1279, "doubletons - 0.01%": 979}
    fig = plot_variant_count_by_freq_bin(
        counts, af_cutoffs=[0.01, 0.0001, 0.001], singletons=True, doubletons=True
    )
    ax = fig.get_axes()[0]
    assert labels(ax.get_xticklabels()) == [
        "AC 0",
        "AC 1",
        "AC 2",
        "AC ≥ 3,\nAF < 0.01%",
        "AF 0.01–0.1%",
        "AF 0.1–1%",
        "AF ≥ 1%",
    ]
    assert [p.get_height() for p in ax.patches] == [0, 1279, 0, 979, 0, 0, 25]
    fig = plot_variant_count_by_freq_bin({"AC0 - 0.1%": 3}, af_cutoffs=[0.001])
    assert labels(fig.get_axes()[0].get_xticklabels()) == [
        "AC 0",
        "AC ≥ 1,\nAF < 0.1%",
        "AF ≥ 0.1%",
    ]
    with pytest.raises(ValueError, match="bins these cutoffs do not make"):
        plot_variant_count_by_freq_bin(
            {"AC0 - 0.1%": 3}, af_cutoffs=[0.001], singletons=True
        )
    with pytest.raises(ValueError, match="counts are empty"):
        plot_variant_count_by_freq_bin({})


@pytest.mark.parametrize(
    "fmt,start", [("png", b"\x89PNG"), ("svg", b"<?xml"), ("pdf", b"%PDF")]
)
def test_figure_bytes(fmt, start) -> None:
    """A figure renders to an image in memory in each format."""
    fig = _draw_constraint(pd.DataFrame([constraint_row()]), None)
    assert figure_bytes(fig, fmt).startswith(start)


def test_figure_bytes_rejects_other_formats() -> None:
    """Only png, svg, and pdf are offered."""
    with pytest.raises(ValueError, match="fmt must be"):
        figure_bytes(Figure(), "jpg")


def test_plot_functions_are_listed() -> None:
    """The plot functions are in the toolbox catalogue."""
    names = {f["name"] for f in list_toolbox_functions()}
    assert {
        "plot_frequencies_by_group",
        "plot_variant_frequencies",
        "plot_gene_constraint",
        "plot_variants",
        "plot_variant_counts",
        "plot_coverage",
        "plot_pext",
        "plot_pext_by_tissue",
        "plot_age_distribution",
        "plot_variant_count_by_freq_bin",
        "figure_bytes",
    } <= names
