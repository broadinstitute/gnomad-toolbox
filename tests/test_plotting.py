"""Offline tests for the plot functions: layout, notes, and image output."""

from collections import namedtuple

import numpy as np
import pandas as pd
import pytest
from gnomad.sample_qc.ancestry import GEN_ANC_NAMES
from hail.utils import Struct
from matplotlib.figure import Figure

from gnomad_toolbox.assistant.functions import list_toolbox_functions
from gnomad_toolbox.plotting import (
    _collect,
    _decades,
    _draw_constraint,
    _draw_coverage,
    _draw_variants,
    _Track,
    figure_bytes,
    plot_frequencies_by_group,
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
        "plot_gene_constraint",
        "plot_variants",
        "plot_coverage",
        "figure_bytes",
    } <= names
