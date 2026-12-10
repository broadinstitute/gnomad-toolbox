"""
Plots of toolbox results, drawn with matplotlib.

Each function takes a Table that a toolbox function returns, reads only the fields it
draws (one Hail job per Table), and returns a matplotlib Figure. It raises an error
rather than collect more than `max_rows` rows, so a plot never reads a whole release
table. Nothing is written: a notebook shows the figure inline; save it with
``fig.savefig("plot.png")``, or get its bytes with :func:`figure_bytes`.

Every figure has one look: large type, left and bottom axes only, a hairline grid
behind the marks, frameless legends, and a fixed colour and marker for each series
(synonymous blue circles, missense orange triangles, pLoF aqua diamonds). The three
colours stay apart under colour-vision deficiency, and their markers differ too.
"""

import io
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import hail as hl
import numpy as np
import pandas as pd
from gnomad.sample_qc.ancestry import GEN_ANC_NAMES
from gnomad.utils.reference_genome import get_reference_genome
from gnomad.utils.vep import get_most_severe_consequence_expr
from matplotlib import rc_context
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, MaxNLocator

from gnomad_toolbox.filtering.frequency import _frequency_fields
from gnomad_toolbox.filtering.variant import _gene_regions
from gnomad_toolbox.filtering.vep import (
    MISSENSE_CSQS,
    PLOF_CSQS,
    SYNONYMOUS_CSQS,
    _gene_names_and_ranges,
)
from gnomad_toolbox.load_data import (
    RESOURCES_BY_BUILD,
    _require_fields,
    get_gencode_features,
)

INK, SECONDARY, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS, SURFACE = "#e1e0d9", "#c3c2b7", "#ffffff"
BLUE, ORANGE, AQUA, RED = "#2a78d6", "#eb6834", "#1baf7a", "#e34948"
# Body text size in points.
BASE_SIZE = 14
# Consequence categories in legend order: colour, marker, and label. "other" is
# drawn first, under the rest.
CATEGORIES = {
    "synonymous": (BLUE, "o", "synonymous"),
    "missense": (ORANGE, "^", "missense / inframe indel"),
    "plof": (AQUA, "D", "pLoF"),
    "other": (MUTED, "o", "other"),
}
# Constraint metrics, in the same colours and markers as the categories.
CONSTRAINT_METRICS = {
    "syn": (BLUE, "o", "synonymous"),
    "mis": (ORANGE, "^", "missense"),
    "lof": (AQUA, "D", "pLoF"),
}
# Colour and marker of each series of plot_frequencies_by_group, in order; the
# release data types always take the same one.
SERIES = [(BLUE, "o"), (ORANGE, "D"), (INK, "s")]
DATA_TYPE_SERIES = {"exomes": SERIES[0], "genomes": SERIES[1], "joint": SERIES[2]}
# Rows a get_frequencies_by_group Table has for one variant, with room to spare.
MAX_GROUP_ROWS = 200
# Labels of coverage Table fields.
METRIC_LABELS = {
    "mean": "mean depth (reads)",
    "median_approx": "median depth (reads)",
    "median": "median depth (reads)",
}


def _style() -> Dict[str, Any]:
    """
    Return the matplotlib settings of the toolbox's figures.

    :return: rcParams.
    """
    return {
        "font.family": "sans-serif",
        "font.size": BASE_SIZE,
        "axes.titlesize": BASE_SIZE + 1,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelsize": BASE_SIZE,
        "axes.labelcolor": INK,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 1.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.facecolor": SURFACE,
        "xtick.labelsize": BASE_SIZE - 2,
        "ytick.labelsize": BASE_SIZE - 2,
        "xtick.color": AXIS,
        "ytick.color": AXIS,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "legend.fontsize": BASE_SIZE - 2,
        "legend.frameon": False,
        "text.color": INK,
        "grid.color": GRID,
        "grid.linewidth": 1.0,
        "lines.linewidth": 2.0,
        "lines.markersize": 8,
        "figure.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
    }


def _finish(ax: Axes, grid: Optional[str] = "y") -> None:
    """
    Give an axes the toolbox look: hairline grid behind the marks, no box.

    The tick settings are set on the axes, not only in the style, because matplotlib
    makes ticks again whenever it draws.

    :param ax: Axes.
    :param grid: Axis of the grid lines ("x", "y", or "both"), or None for none.
    :return: None.
    """
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=1.0)
        ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(
        length=4,
        width=1,
        color=AXIS,
        labelcolor=INK,
        labelsize=BASE_SIZE - 2,
    )


def _title(ax: Axes, title: str, pad: float = 10) -> None:
    """
    Set a bold, left-aligned title.

    :param ax: Axes.
    :param title: Title.
    :param pad: Space below the title, in points.
    :return: None.
    """
    ax.set_title(title, loc="left", fontsize=BASE_SIZE + 1, fontweight="bold", pad=pad)


def _note(ax: Axes, text: str, pad: float = 10) -> None:
    """
    Write small secondary text (counts, what is left out) right of the title.

    Above the axes, so it never covers the marks.

    :param ax: Axes.
    :param text: Text.
    :param pad: Height of its last line above the axes, in points (the title's pad).
    :return: None.
    """
    ax.annotate(
        text,
        xy=(1, 1),
        xycoords="axes fraction",
        xytext=(0, pad),
        textcoords="offset points",
        ha="right",
        va="bottom",
        fontsize=BASE_SIZE - 3,
        color=SECONDARY,
    )


def _legend(ax: Axes, handles: List[Line2D], ncol: int) -> None:
    """
    Put a frameless legend in one row above the axes.

    :param ax: Axes.
    :param handles: Legend entries.
    :param ncol: Number of columns.
    :return: None.
    """
    ax.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0, 1.0),
        ncol=ncol,
        frameon=False,
        borderaxespad=0.3,
        handletextpad=0.3,
        columnspacing=1.4,
        fontsize=BASE_SIZE - 2,
    )


def _marker(color: str, marker: str, label: str, line: bool = False) -> Line2D:
    """
    Make a legend entry: a marker, optionally on a line.

    :param color: Colour.
    :param marker: Matplotlib marker.
    :param label: Label.
    :param line: Whether to draw a line through the marker (for CIs).
    :return: Legend handle.
    """
    return Line2D(
        [],
        [],
        color=color,
        marker=marker,
        markersize=8,
        markeredgecolor=SURFACE,
        markeredgewidth=1,
        linestyle="-" if line else "",
        linewidth=1.5,
        label=label,
    )


def _decades(low: float, high: float = 1.0) -> Tuple[List[float], List[str]]:
    """
    List the powers of ten from `low` to `high` with their labels (10^n, 0.1, 1).

    :param low: Smallest value; the first power of ten is at or above it.
    :param high: Largest value. Default is 1.
    :return: The powers of ten and their labels.
    """
    exponents = range(
        math.ceil(math.log10(low) - 1e-9), math.floor(math.log10(high)) + 1
    )
    labels = {0: "1", -1: "0.1"}
    return [10.0**e for e in exponents], [
        labels.get(e, f"$10^{{{e}}}$") for e in exponents
    ]


def _collect(ht: hl.Table, max_rows: int, what: str, function: str) -> list:
    """
    Read at most `max_rows` rows, or raise an error if the Table has more.

    :param ht: Table, already narrowed to the fields to draw.
    :param max_rows: Most rows to read.
    :param what: What a row is, e.g. "variants".
    :param function: Name of the plot function, for the error.
    :return: Rows.
    """
    rows = ht.take(max_rows + 1)
    if len(rows) > max_rows:
        raise ValueError(
            f"{function} draws up to {max_rows:,} {what}, and this Table has more. "
            f"Narrow it first (e.g. to a gene, a consequence category, or a "
            f"frequency range), or raise max_rows."
        )
    return rows


def figure_bytes(fig: Figure, fmt: str = "png", dpi: int = 200) -> bytes:
    """
    Render a figure to an image in memory, e.g. to save it or send it on.

    :param fig: Figure from a plot function of this module.
    :param fmt: Image format: 'png' (default), 'svg', or 'pdf'.
    :param dpi: Resolution of a PNG, in dots per inch. Default is 200.
    :return: The image file's bytes.
    """
    if fmt not in ("png", "svg", "pdf"):
        raise ValueError(f"fmt must be 'png', 'svg', or 'pdf', not {fmt!r}.")
    buffer = io.BytesIO()
    with rc_context(_style()):
        fig.savefig(
            buffer,
            format=fmt,
            dpi=dpi,
            bbox_inches="tight",
            pad_inches=0.15,
            facecolor=SURFACE,
        )
    return buffer.getvalue()


def _variant_id(locus: hl.genetics.Locus, alleles: Sequence[str]) -> str:
    """
    Format a variant as the browser does, e.g. "1-55051215-G-GA".

    :param locus: Locus.
    :param alleles: Reference and alternate alleles.
    :return: Variant ID.
    """
    return "-".join([locus.contig.replace("chr", ""), str(locus.position), *alleles])


def _group_rows(ht: hl.Table, label: str) -> Tuple[pd.DataFrame, Optional[str]]:
    """
    Read one variant's rows of a get_frequencies_by_group Table.

    :param ht: Table from get_frequencies_by_group.
    :param label: Name of the series, e.g. "exomes".
    :return: One row per genetic ancestry group (gen_anc None for all samples), and
        the variant's ID (None if the Table has no rows).
    """
    function = "plot_frequencies_by_group"
    _require_fields(ht, function, ["gen_anc", "AC", "AN", "AF"])
    fields = [f for f in ("gen_anc", "sex", "AC", "AN", "AF") if f in ht.row]
    rows = _collect(ht.select(*fields), MAX_GROUP_ROWS, "rows", function)
    variants = {(r.locus, tuple(r.alleles)) for r in rows}
    if len(variants) > 1:
        raise ValueError(
            f"{function} draws one variant, and the {label} Table has "
            f"{len(variants)}; pass `variant` to get_frequencies_by_group."
        )
    data = pd.DataFrame(
        [
            {
                "series": label,
                "gen_anc": r.gen_anc,
                "AC": r.AC,
                "AN": r.AN,
                "AF": r.AF,
            }
            for r in rows
            if r.get("sex") is None
        ],
        columns=["series", "gen_anc", "AC", "AN", "AF"],
    )
    variant = _variant_id(*next(iter(variants))) if variants else None
    return data, variant


def plot_frequencies_by_group(
    ht: Union[hl.Table, Dict[str, hl.Table]], title: Optional[str] = None
) -> Figure:
    """
    Plot a variant's allele frequency in each genetic ancestry group.

    Takes the Table that get_frequencies_by_group returns for one variant, or a dict
    of up to three of them by name, e.g. {"exomes": ..., "genomes": ..., "joint":
    ...}. Each group is a row: its adj AF on a log scale, one marker per Table (the
    top row is all samples). Groups with AF 0 sit in the "0" column on the left.
    Rows of XX and XY samples (`by_sex`) are left out. A Table without rows (the
    variant is not in that release table) is named in a note.

    Example::

        ht = get_frequencies_by_group("1-55051215-G-GA", data_type="exomes")
        fig = plot_frequencies_by_group(ht)

    :param ht: Table from get_frequencies_by_group for one variant, or a dict of
        them by name.
    :param title: Optional title. Default is the variant ID.
    :return: Figure.
    """
    tables = ht if isinstance(ht, dict) else {"": ht}
    if not 1 <= len(tables) <= len(SERIES):
        raise ValueError(
            f"plot_frequencies_by_group draws 1 to {len(SERIES)} Tables, not "
            f"{len(tables)}."
        )
    parts, variants, absent = [], set(), []
    for label, table in tables.items():
        data, variant = _group_rows(table, label)
        if variant is None:
            absent.append(label)
            continue
        parts.append(data)
        variants.add(variant)
    if len(variants) > 1:
        raise ValueError(
            "The Tables are of different variants: " + ", ".join(sorted(variants))
        )
    if not parts:
        raise ValueError(
            "The Table has no rows: the variant is not in this release table."
        )
    data = pd.concat(parts, ignore_index=True)
    series = [label for label in tables if label not in absent]
    styles = {
        label: DATA_TYPE_SERIES.get(label, SERIES[i]) for i, label in enumerate(tables)
    }
    note = f"not in {', '.join(absent)}" if absent and absent != [""] else ""
    return _draw_frequencies(data, series, styles, title or next(iter(variants)), note)


def _draw_frequencies(
    data: pd.DataFrame,
    series: List[str],
    styles: Dict[str, Tuple[str, str]],
    title: str,
    note: str = "",
) -> Figure:
    """
    Draw the allele frequency of each genetic ancestry group.

    :param data: Rows with series, gen_anc (None for all samples), AC, AN, and AF.
    :param series: Names of the series, in legend order ("" for a single Table).
    :param styles: Colour and marker of each series.
    :param title: Title.
    :param note: Optional note for the top right.
    :return: Figure.
    """
    data = data.copy()
    data["key"] = data["gen_anc"].fillna("")
    shown = data[data["AF"].notna()]
    positive = shown.loc[shown["AF"] > 0, "AF"]
    low = 10 ** math.floor(math.log10(positive.min())) if len(positive) else 1e-4
    high = 10 ** math.ceil(math.log10(positive.max())) if len(positive) else 1e-3
    high = min(max(high, low * 10), 1.0)
    zero = low / 10**0.9

    # All samples first, then the groups from the highest AF to the lowest.
    order = shown.groupby("key")["AF"].max().reset_index()
    order["all"] = order["key"] == ""
    order = order.sort_values(["all", "AF", "key"], ascending=[False, False, True])
    keys = list(order["key"])
    one = len(series) == 1

    def row_label(key: str) -> str:
        name = "All samples" if key == "" else GEN_ANC_NAMES.get(key, key)
        if not one:
            return name
        row = shown[shown["key"] == key].iloc[0]
        return f"{name}\n{int(row.AC):,} of {int(row.AN):,} alleles"

    row_height = 0.62 if one else 0.5
    with rc_context(_style()):
        fig = Figure(
            figsize=(9, 1.5 + row_height * len(keys) + (0 if one else 0.3)),
            layout="constrained",
        )
        ax = fig.add_subplot()
        offsets = [0.0] if one else np.linspace(-0.2, 0.2, len(series))
        for offset, name in zip(offsets, series):
            color, marker = styles[name]
            rows = shown[shown["series"] == name]
            y = [keys.index(k) + offset for k in rows["key"]]
            x = [af if af > 0 else zero for af in rows["AF"]]
            ax.plot(
                x,
                y,
                linestyle="",
                marker=marker,
                markersize=9,
                color=color,
                markeredgecolor=SURFACE,
                markeredgewidth=1.2,
                zorder=3,
            )
        overall = shown[shown["key"] == ""]
        if one and len(overall) and overall["AF"].iloc[0] > 0:
            ax.axvline(overall["AF"].iloc[0], color=AXIS, linewidth=1, zorder=1)
        ax.set_xscale("log")
        ax.set_xlim(zero / 10**0.45, high * 10**0.25)
        decades, labels = _decades(low, high)
        ax.set_xticks([zero, *decades], ["0", *labels])
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.set_yticks(range(len(keys)), [row_label(k) for k in keys])
        ax.set_ylim(len(keys) - 0.5, -0.5)
        ax.set_xlabel("allele frequency (adj, log scale)")
        _finish(ax, grid="x")
        ax.tick_params(axis="y", length=0)
        pad = 10 if one else 34
        if not one:
            _legend(ax, [_marker(*styles[s], s) for s in series], len(series))
        _title(ax, title, pad=pad)
        if note:
            _note(ax, note, pad=pad)
    return fig


def plot_gene_constraint(
    ht: hl.Table, title: Optional[str] = None, max_rows: int = 40
) -> Figure:
    """
    Plot genes' observed / expected ratios with their 95% confidence intervals.

    Takes the Table that get_gene_constraint returns (one gene or a list). Each
    transcript has three marks, synonymous, missense, and pLoF o/e, each with its
    95% CI; the line at 1 is as many variants as expected. The pLoF CI's upper end
    is LOEUF, written beside it. One transcript is drawn as three rows with the
    observed and expected counts; several as one row each. Transcripts with
    constraint flags say so (do not interpret their constraint).

    Example::

        fig = plot_gene_constraint(get_gene_constraint("PCSK9"))

    :param ht: Table from get_gene_constraint.
    :param title: Optional title. Default is the gene (and, for one transcript, the
        transcript).
    :param max_rows: Most transcripts to draw. Default is 40.
    :return: Figure.
    """
    function = "plot_gene_constraint"
    _require_fields(ht, function, ["lof", "mis", "syn"])

    def metric(name: str) -> hl.StructExpression:
        return hl.struct(
            oe=ht[name].oe,
            lower=ht[name].oe_ci.lower,
            upper=ht[name].oe_ci.upper,
            obs=hl.float64(ht[name].obs),
            exp=ht[name].exp,
        )

    flags = (
        ht.constraint_flags if "constraint_flags" in ht.row else hl.empty_set(hl.tstr)
    )
    rows = _collect(
        ht.select(syn=metric("syn"), mis=metric("mis"), lof=metric("lof"), flags=flags),
        max_rows,
        "transcripts",
        function,
    )
    if not rows:
        raise ValueError(
            "The Table has no rows: the gene symbol is not in the constraint table "
            "(check the symbol and its case)."
        )
    data = pd.DataFrame(
        [
            {
                "gene": r.gene,
                "transcript": r.transcript,
                "mane_select": r.mane_select,
                "canonical": r.canonical,
                "constraint_flags": sorted(r.flags or []),
                **{
                    f"{m}_{k}": r[m][k]
                    for m in CONSTRAINT_METRICS
                    for k in ("oe", "lower", "upper", "obs", "exp")
                },
            }
            for r in rows
        ]
    )
    return _draw_constraint(data, title)


def _transcript_kind(row: pd.Series) -> str:
    """
    Say which transcript a constraint row is.

    :param row: Row with mane_select and canonical.
    :return: "MANE Select", "canonical", or "transcript".
    """
    if row["mane_select"]:
        return "MANE Select"
    return "canonical" if row["canonical"] else "transcript"


def _missing(value: Any) -> bool:
    """
    Return whether a number is missing (None or NaN).

    :param value: Number or None.
    :return: True if missing.
    """
    return value is None or (isinstance(value, float) and math.isnan(value))


def _draw_constraint(data: pd.DataFrame, title: Optional[str]) -> Figure:
    """
    Draw each transcript's synonymous, missense, and pLoF o/e with 95% CIs.

    One transcript is three rows, one per metric, labelled with the observed and
    expected counts; several transcripts are one row each, with the three metrics
    stacked in it and a legend.

    :param data: One row per transcript: gene, transcript, mane_select, canonical,
        constraint_flags, and {syn,mis,lof}_{oe,lower,upper,obs,exp}.
    :param title: Optional title.
    :return: Figure.
    """
    uppers = data[[f"{m}_upper" for m in CONSTRAINT_METRICS]].to_numpy(dtype=float)
    finite = uppers[np.isfinite(uppers)]
    right = min(max(1.5, (finite.max() if finite.size else 1.0) * 1.08), 3.0)
    clipped = bool(finite.size and finite.max() > right)
    one = len(data) == 1
    first = data.iloc[0]
    genes = list(dict.fromkeys(data["gene"]))
    if title is None:
        if one:
            title = (
                f"{first['gene']}  {first['transcript']} ({_transcript_kind(first)})"
            )
        else:
            title = ", ".join(genes) if len(genes) <= 3 else f"{len(genes)} genes"

    def row_label(row: pd.Series) -> str:
        label = f"{row['gene']}\n{row['transcript']} ({_transcript_kind(row)})"
        if row["constraint_flags"]:
            label += f"\nflags: {', '.join(row['constraint_flags'])}"
        return label

    def metric_label(m: str) -> str:
        obs, exp = first[f"{m}_obs"], first[f"{m}_exp"]
        counts = (
            ""
            if _missing(obs) or _missing(exp)
            else f"\n{int(obs):,} observed, {exp:,.1f} expected"
        )
        return f"{CONSTRAINT_METRICS[m][2]}{counts}"

    if one:
        # (row, y) of each metric's mark.
        places = [(0, y, m) for y, m in enumerate(CONSTRAINT_METRICS)]
        labels = [metric_label(m) for m in CONSTRAINT_METRICS]
        n_rows = 3
    else:
        places = [
            (i, i + offset, m)
            for i in range(len(data))
            for offset, m in zip((-0.24, 0.0, 0.24), CONSTRAINT_METRICS)
        ]
        labels = [row_label(r) for _, r in data.iterrows()]
        n_rows = len(data)

    with rc_context(_style()):
        fig = Figure(
            figsize=(10, 1.6 + (0.75 if one else 0.95) * n_rows),
            layout="constrained",
        )
        ax = fig.add_subplot()
        ax.axvline(1, color=AXIS, linewidth=1, zorder=1)
        for i, y, m in places:
            color, marker, _ = CONSTRAINT_METRICS[m]
            oe, lower, upper = (
                data.iloc[i][f"{m}_{k}"] for k in ("oe", "lower", "upper")
            )
            if not _missing(lower) and not _missing(upper):
                ax.plot(
                    [lower, min(upper, right)],
                    [y, y],
                    color=color,
                    linewidth=2,
                    solid_capstyle="round",
                    zorder=2,
                )
            if not _missing(oe):
                ax.plot(
                    [min(oe, right)],
                    [y],
                    marker=marker,
                    markersize=10 if one else 9,
                    color=color,
                    markeredgecolor=SURFACE,
                    markeredgewidth=1.2,
                    linestyle="",
                    zorder=3,
                )
            if m == "lof" and not _missing(upper):
                ax.text(
                    min(upper, right) + right * 0.015,
                    y,
                    f"LOEUF {upper:.2f}",
                    va="center",
                    ha="left",
                    fontsize=BASE_SIZE - 3,
                    color=SECONDARY,
                )
        ax.set_xlim(0, right * 1.16)
        ax.set_yticks(range(n_rows), labels)
        ax.set_ylim(n_rows - 0.5, -0.5)
        ax.set_xlabel("observed / expected (95% CI)")
        _finish(ax, grid="x")
        ax.tick_params(axis="y", length=0)
        pad = 10 if one else 34
        if not one:
            handles = [
                _marker(c, mk, lab, line=True)
                for c, mk, lab in CONSTRAINT_METRICS.values()
            ]
            _legend(ax, handles, 3)
        _title(ax, title, pad=pad)
        notes = []
        if one and first["constraint_flags"]:
            notes.append(f"flags: {', '.join(first['constraint_flags'])}")
        if clipped:
            notes.append(f"CIs past {right:.1f} end at the edge")
        if notes:
            _note(ax, "\n".join(notes), pad=pad)
    return fig


def _consequence_category(ht: hl.Table, gene: Optional[str]) -> hl.StringExpression:
    """
    Give each variant the consequence category of filter_by_consequence_category.

    :param ht: Variant Table with VEP annotations.
    :param gene: Optional gene symbol: use the most severe consequence in its
        transcripts, as the browser gene page does. Default is None (the most severe
        consequence in any transcript).
    :return: "plof", "missense", "synonymous", or "other".
    """
    if gene is None:
        most_severe = ht.vep.most_severe_consequence
    else:
        names, _ = _gene_names_and_ranges(ht, [gene])
        in_gene = hl.literal(set(names), dtype=hl.tset(hl.tstr))
        most_severe = get_most_severe_consequence_expr(
            ht.vep.transcript_consequences.filter(
                lambda c: in_gene.contains(c.gene_symbol)
            ).flatmap(lambda c: c.consequence_terms)
        )
    category = {
        **{c: "plof" for c in PLOF_CSQS},
        **{c: "missense" for c in MISSENSE_CSQS},
        **{c: "synonymous" for c in SYNONYMOUS_CSQS},
    }
    return hl.or_else(
        hl.literal(category, dtype=hl.tdict(hl.tstr, hl.tstr)).get(most_severe),
        "other",
    )


class _Track:
    """Map genomic positions to a horizontal axis on which introns are short gaps."""

    def __init__(self, segments: List[Tuple[int, int]]) -> None:
        """
        Lay out position ranges side by side.

        :param segments: Sorted, non-overlapping closed position ranges, e.g. a
            gene's padded exons. One range is drawn to scale; between several, each
            gap is the same short width.
        :return: None.
        """
        self.starts = np.array([a for a, _ in segments], dtype=np.int64)
        self.ends = np.array([b for _, b in segments], dtype=np.int64)
        lengths = self.ends - self.starts + 1
        total = float(lengths.sum())
        n = len(segments)
        self.gap = 0.0 if n == 1 else min(0.15 * total / (n - 1), 0.04 * total)
        self.offsets = np.concatenate([[0.0], np.cumsum(lengths + self.gap)[:-1]])
        self.width = float(self.offsets[-1] + lengths[-1])

    def segment(self, positions: np.ndarray) -> np.ndarray:
        """
        Find the range each position is in.

        :param positions: Positions.
        :return: Index of each position's range, or -1 outside them all.
        """
        i = np.searchsorted(self.starts, positions, side="right") - 1
        inside = (i >= 0) & (positions <= self.ends[np.clip(i, 0, None)])
        return np.where(inside, i, -1)

    def x(self, positions: Sequence[int]) -> np.ndarray:
        """
        Map positions to the axis.

        :param positions: Positions.
        :return: Their places on the axis (NaN outside the ranges).
        """
        positions = np.asarray(positions, dtype=np.int64)
        i = self.segment(positions)
        j = np.clip(i, 0, None)
        return np.where(i >= 0, self.offsets[j] + positions - self.starts[j], np.nan)

    def ticks(self) -> Tuple[List[float], List[str]]:
        """
        Choose up to 6 labelled positions: range starts, or round numbers in one range.

        :return: Places on the axis, and their positions as labels.
        """
        if len(self.starts) == 1:
            start, end = int(self.starts[0]), int(self.ends[0])
            values = [
                int(v)
                for v in MaxNLocator(5, integer=True).tick_values(start, end)
                if start <= v <= end
            ]
        else:
            idx = np.unique(np.linspace(0, len(self.starts) - 1, 6).round().astype(int))
            values = [int(self.starts[i]) for i in idx]
        return list(self.x(values)), [f"{v:,}" for v in values]


def _gene_model(
    ht: hl.Table, gene: str, exon_padding_bp: int
) -> Tuple[
    str, Dict[str, List[Tuple[int, int]]], Dict[str, List[Tuple[str, int, int]]]
]:
    """
    Get a gene's padded coding ranges and its CDS and UTR boxes, by contig.

    The ranges are those filter_by_gene_symbol keeps (CDS, else UTR, else exons,
    padded and kept inside the gene), from GENCODE rows that are kept in a local
    cache after the first read.

    :param ht: Table keyed by locus; its reference genome picks the GENCODE version.
    :param gene: Gene symbol, in any case.
    :param exon_padding_bp: Number of base pairs to pad the features.
    :return: The gene's GENCODE symbol, its ranges by contig, and its boxes by contig
        (feature, first, last).
    """
    build = get_reference_genome(ht.locus).name
    version = RESOURCES_BY_BUILD[build].reference_data.gencode.default_version
    features = get_gencode_features(gene, version=version)
    regions = _gene_regions(features, exon_padding_bp)
    if not regions:
        raise ValueError(f"No GENCODE rows match the gene symbol {gene}.")
    symbol = next(iter(regions))[0]
    ranges = {contig: spans for (_, contig), spans in regions.items()}
    kinds = {f.feature for f in features}
    shown = (
        ["CDS", "UTR"] if "CDS" in kinds else ["UTR"] if "UTR" in kinds else ["exon"]
    )
    boxes: Dict[str, List[Tuple[str, int, int]]] = {}
    for f in features:
        if f.feature in shown:
            boxes.setdefault(f.interval.start.contig, []).append(
                (f.feature, f.interval.start.position, f.interval.end.position)
            )
    return symbol, ranges, boxes


def _track_for(
    contigs: pd.Series,
    positions: pd.Series,
    model: Optional[Tuple[str, Dict[str, list], Dict[str, list]]],
) -> Tuple[str, _Track, list]:
    """
    Choose the contig to draw and lay out its axis.

    :param contigs: Contig of each row.
    :param positions: Position of each row.
    :param model: Gene model from _gene_model, or None for the rows' own span.
    :return: The contig, its track, and the gene's boxes on it.
    """
    if model is None:
        if contigs.nunique() > 1:
            raise ValueError("The rows are on several contigs; plot one region.")
        contig = contigs.iloc[0]
        return contig, _Track([(int(positions.min()), int(positions.max()))]), []
    _, ranges, boxes = model
    # A gene in both pseudoautosomal regions has ranges on chrX and chrY: draw the
    # one with the most rows.
    counts = contigs.value_counts()
    contig = max(ranges, key=lambda c: (counts.get(c, 0), c == sorted(ranges)[0]))
    return contig, _Track(ranges[contig]), boxes.get(contig, [])


def _draw_gene_model(ax: Axes, track: _Track, boxes: list, gene: str) -> None:
    """
    Draw a gene under a plot: a line for the (shortened) introns, boxes for exons.

    :param ax: Axes for the gene, below the plot and sharing its x axis.
    :param track: Track of the plot.
    :param boxes: (feature, first, last) of the gene's CDS (tall) and UTR or exon
        (short) boxes.
    :param gene: Gene symbol, written on the left.
    :return: None.
    """
    ax.axhline(0.5, color=AXIS, linewidth=1)
    for feature, first, last in boxes:
        x0 = track.x([first])[0]
        if np.isnan(x0):
            continue
        height = 0.7 if feature == "CDS" else 0.34
        ax.add_patch(
            Rectangle(
                (x0 - 0.5, 0.5 - height / 2),
                last - first + 1,
                height,
                facecolor=SECONDARY,
                linewidth=0,
            )
        )
    ax.set_ylim(0, 1)
    ax.set_yticks([0.5], [gene])
    for side in ("left", "top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(axis="y", length=0, labelsize=BASE_SIZE - 2, labelcolor=SECONDARY)
    ax.tick_params(
        axis="x", length=4, width=1, color=AXIS, labelcolor=INK, labelsize=BASE_SIZE - 3
    )


def _gene_figure(gene: Optional[str]) -> Tuple[Figure, Axes, Optional[Axes]]:
    """
    Make a wide figure with a plot and, for a gene, a strip for its exons below.

    :param gene: Gene symbol, or None for no strip.
    :return: Figure, the plot's axes, and the strip's axes (or None).
    """
    fig = Figure(figsize=(12, 5.6 if gene else 5.0), layout="constrained")
    if gene is None:
        return fig, fig.add_subplot(), None
    ax, strip = fig.subplots(
        2, 1, sharex=True, gridspec_kw={"height_ratios": [1, 0.07], "hspace": 0.02}
    )
    ax.tick_params(axis="x", labelbottom=False)
    return fig, ax, strip


def _x_axis(ax: Axes, track: _Track, contig: str, gene: Optional[str]) -> None:
    """
    Label the shared x axis with genomic positions.

    :param ax: The bottom axes.
    :param track: Track of the plot.
    :param contig: Contig.
    :param gene: Gene symbol, or None for a region drawn to scale.
    :return: None.
    """
    ticks, labels = track.ticks()
    ax.set_xticks(ticks, labels)
    pad = track.width * 0.01
    ax.set_xlim(-pad, track.width + pad)
    ax.set_xlabel(
        f"{contig} position"
        + (
            " (introns shortened to equal gaps)"
            if gene and len(track.starts) > 1
            else ""
        )
    )


def plot_variants(
    ht: hl.Table,
    gene: Optional[str] = None,
    exon_padding_bp: int = 75,
    title: Optional[str] = None,
    max_rows: int = 100_000,
) -> Figure:
    """
    Plot variants along a gene or region by allele frequency and consequence.

    Takes a variant Table already narrowed to a gene (e.g. from filter_by_gene_symbol)
    or a region, with any other filters. Each variant is a mark: its position across,
    its adj AF up (log scale), and its consequence category in colour and shape.
    With `gene`, the axis is the gene's exons padded by `exon_padding_bp`, with each
    intron shortened to one short gap, the category is the most severe consequence in
    the gene's transcripts (as on the browser gene page), and the gene's exons are
    drawn below. Variants with AF 0 (no high-quality carrier) are counted in a note,
    not drawn.

    Example::

        ht = filter_by_gene_symbol("PCSK9", data_type="exomes")
        fig = plot_variants(ht, gene="PCSK9")

    :param ht: Exomes or genomes variant Table (the joint Table has no VEP).
    :param gene: Optional gene symbol whose exons to draw. Default is None (the rows'
        own span, to scale).
    :param exon_padding_bp: Base pairs around each exon to draw, as in
        filter_by_gene_symbol. Default is 75.
    :param title: Optional title. Default is the gene or region.
    :param max_rows: Most variants to draw. Default is 100,000.
    :return: Figure.
    """
    function = "plot_variants"
    _require_fields(ht, function, ["vep"])
    root, meta, _ = _frequency_fields(ht, function)
    rows = _collect(
        ht.select(
            AF=root.freq[meta.freq_index_dict["adj"]].AF,
            category=_consequence_category(ht, gene),
        ),
        max_rows,
        "variants",
        function,
    )
    if not rows:
        raise ValueError("The Table has no rows to plot.")
    data = pd.DataFrame(
        {
            "contig": [r.locus.contig for r in rows],
            "position": [r.locus.position for r in rows],
            "AF": [r.AF for r in rows],
            "category": [r.category for r in rows],
        }
    )
    model = _gene_model(ht, gene, exon_padding_bp) if gene else None
    return _draw_variants(data, model, exon_padding_bp, title)


def _draw_variants(
    data: pd.DataFrame,
    model: Optional[Tuple[str, Dict[str, list], Dict[str, list]]],
    exon_padding_bp: int,
    title: Optional[str],
) -> Figure:
    """
    Draw variants by position and allele frequency, coloured by consequence.

    :param data: One row per variant: contig, position, AF, category.
    :param model: Gene model from _gene_model, or None for the rows' own span.
    :param exon_padding_bp: Padding of the gene's exons, for the note.
    :param title: Optional title.
    :return: Figure.
    """
    gene = model[0] if model else None
    contig, track, boxes = _track_for(data["contig"], data["position"], model)
    data = data[data["contig"] == contig].assign(x=lambda d: track.x(d["position"]))
    outside = int(data["x"].isna().sum())
    zero = int((data["AF"].fillna(0) <= 0).sum())
    shown = data[data["x"].notna() & (data["AF"] > 0)]
    if title is None:
        title = (
            gene or f"{contig}:{data['position'].min():,}-{data['position'].max():,}"
        )

    with rc_context(_style()):
        fig, ax, strip = _gene_figure(gene)
        handles = []
        for category in ["other", "synonymous", "missense", "plof"]:
            color, marker, _ = CATEGORIES[category]
            rows = shown[shown["category"] == category]
            other = category == "other"
            ax.scatter(
                rows["x"],
                rows["AF"],
                s=14 if other else 26,
                marker=marker,
                color=color,
                alpha=0.55 if other else 0.9,
                edgecolors=SURFACE,
                linewidths=0 if other else 0.5,
                zorder=2 if other else 3,
            )
        for category, (color, marker, label) in CATEGORIES.items():
            n = int((data["category"] == category).sum())
            if n:
                handles.append(_marker(color, marker, f"{label} ({n:,})"))
        ax.set_yscale("log")
        bottom = (shown["AF"].min() if len(shown) else 1e-6) / 10**0.25
        # Up to just above the highest AF, so rare variants fill the plot, with at
        # least two decades shown.
        highest = shown["AF"].max() if len(shown) else 1.0
        top = min(1.6, max(highest * 10**0.4, bottom * 100))
        ax.set_ylim(bottom, top)
        ax.set_yticks(*_decades(bottom, top))
        ax.yaxis.set_minor_locator(FixedLocator([]))
        ax.set_ylabel("allele frequency (adj)")
        _finish(ax, grid="y")
        _legend(ax, handles, len(handles))
        _title(ax, title, pad=34)
        notes = []
        if zero:
            notes.append(f"{zero:,} with AF 0 (no adj carrier) not drawn")
        if outside:
            notes.append(
                f"{outside:,} more than {exon_padding_bp} bp from {gene}'s exons not "
                "drawn"
            )
        if notes:
            _note(ax, "\n".join(notes), pad=34)
        if strip is not None:
            _draw_gene_model(strip, track, boxes, gene)
        _x_axis(strip if strip is not None else ax, track, contig, gene)
    return fig


def plot_coverage(
    ht: hl.Table,
    gene: Optional[str] = None,
    metric: str = "mean",
    cutoff: Optional[float] = 20,
    exon_padding_bp: int = 75,
    title: Optional[str] = None,
    max_rows: int = 500_000,
) -> Figure:
    """
    Plot read depth along a gene or region, shading the bases below a cutoff.

    Takes a coverage Table (get_gnomad_release(dataset="coverage")) already narrowed
    to a gene (e.g. filter_by_gene_symbol(gene, ht=ht)) or a region: one row per
    base. The line is `metric` at each base; bases below `cutoff` are shaded, and a
    note counts them. With `gene`, the axis is the gene's exons padded by
    `exon_padding_bp`, each intron shortened to one short gap, with the exons drawn
    below; bases there without a row (outside the regions with coverage data) are
    gaps, counted in the note.

    Example::

        ht = get_gnomad_release(dataset="coverage", data_type="exomes")
        ht = filter_by_gene_symbol("PCSK9", ht=ht)
        fig = plot_coverage(ht, gene="PCSK9")

    :param ht: Coverage Table, one row per base.
    :param gene: Optional gene symbol whose exons to draw. Default is None (the rows'
        own span, to scale).
    :param metric: Field to draw: "mean" (mean depth, the default), "median_approx",
        or "over_N" (the fraction of samples with at least N reads, e.g. "over_20").
    :param cutoff: Bases with `metric` below this are shaded, in the metric's units
        (e.g. 20 reads of mean depth, or 0.9 for over_20). None shades nothing.
        Default is 20.
    :param exon_padding_bp: Base pairs around each exon to draw, as in
        filter_by_gene_symbol. Default is 75.
    :param title: Optional title. Default is the gene or region.
    :param max_rows: Most bases to draw. Default is 500,000.
    :return: Figure.
    """
    function = "plot_coverage"
    _require_fields(ht, function, [metric])
    rows = _collect(
        ht.select(value=hl.float64(ht[metric])), max_rows, "bases", function
    )
    if not rows:
        raise ValueError("The Table has no rows to plot.")
    data = pd.DataFrame(
        {
            "contig": [r.locus.contig for r in rows],
            "position": [r.locus.position for r in rows],
            "value": [r.value for r in rows],
        }
    )
    model = _gene_model(ht, gene, exon_padding_bp) if gene else None
    return _draw_coverage(data, model, metric, cutoff, title)


def _metric_label(metric: str) -> str:
    """
    Name a coverage Table field for an axis.

    :param metric: Field, e.g. "mean" or "over_20".
    :return: Axis label.
    """
    if metric.startswith("over_"):
        return f"fraction of samples with ≥ {metric[5:]} reads"
    return METRIC_LABELS.get(metric, metric)


def _draw_coverage(
    data: pd.DataFrame,
    model: Optional[Tuple[str, Dict[str, list], Dict[str, list]]],
    metric: str,
    cutoff: Optional[float],
    title: Optional[str],
) -> Figure:
    """
    Draw a coverage metric along the bases, shading those below a cutoff.

    :param data: One row per base: contig, position, value.
    :param model: Gene model from _gene_model, or None for the rows' own span.
    :param metric: Name of the metric, for the axis label.
    :param cutoff: Shade bases below this; None for no shading.
    :param title: Optional title.
    :return: Figure.
    """
    gene = model[0] if model else None
    contig, track, boxes = _track_for(data["contig"], data["position"], model)
    on_contig = data[data["contig"] == contig]
    values = dict(zip(on_contig["position"], on_contig["value"]))
    xs, ys = [], []
    for start, end in zip(track.starts, track.ends):
        positions = np.arange(start, end + 1)
        xs += [track.x(positions), [np.nan]]
        ys += [[values.get(int(p), np.nan) for p in positions], [np.nan]]
    x, y = np.concatenate(xs), np.concatenate(ys).astype(float)
    bases = int(np.isfinite(y).sum())
    missing = int(np.isfinite(x).sum()) - bases
    if title is None:
        title = gene or f"{contig}:{int(track.starts[0]):,}-{int(track.ends[-1]):,}"

    with rc_context(_style()):
        fig, ax, strip = _gene_figure(gene)
        ax.fill_between(x, 0, y, color=BLUE, alpha=0.12, linewidth=0, step="mid")
        ax.plot(x, y, color=BLUE, linewidth=1.5, drawstyle="steps-mid")
        top = np.nanmax(y) if bases else 1.0
        notes = []
        if cutoff is not None:
            low = np.isfinite(y) & (y < cutoff)
            ax.fill_between(
                x,
                0,
                1,
                where=low,
                transform=ax.get_xaxis_transform(),
                color=RED,
                alpha=0.14,
                linewidth=0,
                step="mid",
            )
            ax.axhline(cutoff, color=RED, linewidth=1)
            n_low = int(low.sum())
            notes.append(
                f"{n_low:,} of {bases:,} bases below {cutoff:g} "
                f"({100 * n_low / max(bases, 1):.1f}%)"
            )
            top = max(top, cutoff)
        if missing:
            notes.append(f"{missing:,} bases without a row (gaps)")
        if notes:
            _note(ax, "\n".join(notes))
        ax.set_ylim(0, top * 1.12 if top > 0 else 1)
        ax.set_ylabel(_metric_label(metric))
        _finish(ax, grid="y")
        _title(ax, title)
        if strip is not None:
            _draw_gene_model(strip, track, boxes, gene)
        _x_axis(strip if strip is not None else ax, track, contig, gene)
    return fig
