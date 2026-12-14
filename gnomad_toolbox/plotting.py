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
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import hail as hl
import numpy as np
import pandas as pd
from gnomad.sample_qc.ancestry import GEN_ANC_NAMES
from gnomad.utils.reference_genome import get_reference_genome
from matplotlib import rc_context
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, MaxNLocator, StrMethodFormatter

from gnomad_toolbox.analysis.general import AC_BINS, _freq_bin_names, _freq_bin_sort_key
from gnomad_toolbox.filtering.frequency import _frequency_fields
from gnomad_toolbox.filtering.variant import _gene_regions
from gnomad_toolbox.filtering.vep import (
    MISSENSE_CSQS,
    PLOF_CSQS,
    SYNONYMOUS_CSQS,
    _gencode_version,
    _gene_names_and_ranges,
    _in_genes,
    _most_severe_consequence,
    _vep_root,
)
from gnomad_toolbox.load_data import (
    RESOURCES_BY_BUILD,
    _require_fields,
    get_gencode_features,
)

INK, SECONDARY, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS, SURFACE = "#e1e0d9", "#c3c2b7", "#ffffff"
BLUE, ORANGE, AQUA, RED = "#2a78d6", "#eb6834", "#1baf7a", "#e34948"
VIOLET = "#4a3aa7"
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
# Variants plot_variant_frequencies draws, one row each.
MAX_VARIANT_ROWS = 40
# Genes or regions plot_variant_counts draws, one bar each.
MAX_GROUPS = 100
# Transcripts plot_gene_constraint draws one row each; more are ranked by LOEUF.
MAX_FOREST_ROWS = 40
# Tables with at most this many partitions (e.g. narrowed to genes or regions) are
# read in one pass; bigger ones with take(), which stops after max_rows + 1 rows.
MAX_ONE_PASS_PARTITIONS = 200
# What one value of each list field names, e.g. a gene of "gene_symbols".
GROUP_NOUNS = {"gene_symbols": "gene", "regions": "region"}
# Colours of the genes plot_pext draws, in order.
GENE_COLORS = [BLUE, ORANGE, AQUA, RED, VIOLET]
# GTEx's names of the pext Table's tissue fields (GTEx tissue IDs without their
# punctuation), for figure labels.
GTEX_TISSUE_NAMES = {
    "Adipose_Subcutaneous": "Adipose - Subcutaneous",
    "Adipose_Visceral_Omentum": "Adipose - Visceral (Omentum)",
    "AdrenalGland": "Adrenal Gland",
    "Artery_Aorta": "Artery - Aorta",
    "Artery_Coronary": "Artery - Coronary",
    "Artery_Tibial": "Artery - Tibial",
    "Bladder": "Bladder",
    "Brain_Amygdala": "Brain - Amygdala",
    "Brain_Anteriorcingulatecortex_BA24": "Brain - Anterior cingulate cortex (BA24)",
    "Brain_Caudate_basalganglia": "Brain - Caudate (basal ganglia)",
    "Brain_CerebellarHemisphere": "Brain - Cerebellar Hemisphere",
    "Brain_Cerebellum": "Brain - Cerebellum",
    "Brain_Cortex": "Brain - Cortex",
    "Brain_FrontalCortex_BA9": "Brain - Frontal Cortex (BA9)",
    "Brain_Hippocampus": "Brain - Hippocampus",
    "Brain_Hypothalamus": "Brain - Hypothalamus",
    "Brain_Nucleusaccumbens_basalganglia": "Brain - Nucleus accumbens (basal ganglia)",
    "Brain_Putamen_basalganglia": "Brain - Putamen (basal ganglia)",
    "Brain_Spinalcord_cervicalc_1": "Brain - Spinal cord (cervical c-1)",
    "Brain_Substantianigra": "Brain - Substantia nigra",
    "Breast_MammaryTissue": "Breast - Mammary Tissue",
    "Cells_Culturedfibroblasts": "Cells - Cultured fibroblasts",
    "Cells_EBV_transformedlymphocytes": "Cells - EBV-transformed lymphocytes",
    "Cervix_Ectocervix": "Cervix - Ectocervix",
    "Cervix_Endocervix": "Cervix - Endocervix",
    "Colon_Sigmoid": "Colon - Sigmoid",
    "Colon_Transverse": "Colon - Transverse",
    "Esophagus_GastroesophagealJunction": "Esophagus - Gastroesophageal Junction",
    "Esophagus_Mucosa": "Esophagus - Mucosa",
    "Esophagus_Muscularis": "Esophagus - Muscularis",
    "FallopianTube": "Fallopian Tube",
    "Heart_AtrialAppendage": "Heart - Atrial Appendage",
    "Heart_LeftVentricle": "Heart - Left Ventricle",
    "Kidney_Cortex": "Kidney - Cortex",
    "Kidney_Medulla": "Kidney - Medulla",
    "Liver": "Liver",
    "Lung": "Lung",
    "MinorSalivaryGland": "Minor Salivary Gland",
    "Muscle_Skeletal": "Muscle - Skeletal",
    "Nerve_Tibial": "Nerve - Tibial",
    "Ovary": "Ovary",
    "Pancreas": "Pancreas",
    "Pituitary": "Pituitary",
    "Prostate": "Prostate",
    "Skin_NotSunExposed_Suprapubic": "Skin - Not Sun Exposed (Suprapubic)",
    "Skin_SunExposed_Lowerleg": "Skin - Sun Exposed (Lower leg)",
    "SmallIntestine_TerminalIleum": "Small Intestine - Terminal Ileum",
    "Spleen": "Spleen",
    "Stomach": "Stomach",
    "Testis": "Testis",
    "Thyroid": "Thyroid",
    "Uterus": "Uterus",
    "Vagina": "Vagina",
    "WholeBlood": "Whole Blood",
}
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


def _legend(ax: Axes, handles: List[Union[Line2D, Rectangle]], ncol: int) -> None:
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
    if ht.n_partitions() <= MAX_ONE_PASS_PARTITIONS:
        # One pass counts and keeps the rows: much faster than take() on a filtered
        # Table, whose rounds over more and more partitions each read them again.
        out = ht.aggregate(
            hl.struct(n=hl.agg.count(), rows=hl.agg.take(ht.row, max_rows))
        )
        n, rows = out.n, out.rows
    else:
        # A big Table is read only as far as max_rows + 1 rows.
        rows = ht.take(max_rows + 1)
        n = len(rows)
    if n > max_rows:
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
    data["key"] = data["gen_anc"].fillna("")
    series = [label for label in tables if label not in absent]
    styles = {
        label: DATA_TYPE_SERIES.get(label, SERIES[i]) for i, label in enumerate(tables)
    }
    note = f"not in {', '.join(absent)}" if absent and absent != [""] else ""
    return _draw_frequencies(
        data, series, styles, title or _named(next(iter(variants)), series), note
    )


def _named(title: str, series: List[str]) -> str:
    """
    Add the name of a figure's only series (e.g. its data type) to its title.

    :param title: Title.
    :param series: Names of the series drawn.
    :return: Title, e.g. "1-55051215-G-GA (exomes)".
    """
    return f"{title} ({series[0]})" if len(series) == 1 and series[0] else title


def _variant_sort_key(variant: str) -> Tuple[int, int, str]:
    """
    Order variant IDs along the genome: chromosomes 1-22, X, Y, M, then positions.

    :param variant: Variant ID, e.g. "1-55051215-G-GA".
    :return: Sort key.
    """
    contig, position, rest = variant.split("-", 2)
    contig = contig[3:] if contig.lower().startswith("chr") else contig
    rank = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    number = int(contig) if contig.isdigit() else rank.get(contig.upper(), 26)
    return number, int(position), rest


def _variant_rows(ht: hl.Table, label: str, max_rows: int) -> pd.DataFrame:
    """
    Read each variant's adj AC, AN, and AF from a variant Table.

    :param ht: Table keyed by locus and alleles: with AC, AN, and AF fields (e.g. a
        lookup's selected rows), or a release Table (its adj freq entry).
    :param label: Name of the series, e.g. "exomes".
    :param max_rows: Most variants to read.
    :return: One row per variant: series, key (the variant ID), AC, AN, AF.
    """
    function = "plot_variant_frequencies"
    _require_fields(ht, function, ["locus", "alleles"])
    if all(f in ht.row for f in ("AC", "AN", "AF")):
        fields = ht.select("AC", "AN", "AF")
    else:
        root, meta, _ = _frequency_fields(ht, function)
        adj = root.freq[meta.freq_index_dict["adj"]]
        fields = ht.select(AC=adj.AC, AN=adj.AN, AF=adj.AF)
    rows = _collect(fields, max_rows, "variants", function)
    return pd.DataFrame(
        [
            {
                "series": label,
                "key": _variant_id(r.locus, r.alleles),
                "AC": r.AC,
                "AN": r.AN,
                "AF": r.AF,
            }
            for r in rows
        ],
        columns=["series", "key", "AC", "AN", "AF"],
    )


def plot_variant_frequencies(
    ht: Union[hl.Table, Dict[str, hl.Table]],
    title: Optional[str] = None,
    max_rows: int = MAX_VARIANT_ROWS,
) -> Figure:
    """
    Plot the allele frequency of each of a few variants.

    Takes a variant Table of up to `max_rows` variants (e.g. from get_variants), or a
    dict of up to three by name, e.g. {"exomes": ..., "genomes": ..., "joint": ...}.
    Each variant is a row, in genome order: its adj AF on a log scale, one marker per
    Table. Variants with AF 0 sit in the "0" column on the left; a variant missing
    from a Table has no marker for it. A Table's AC, AN, and AF fields are drawn if
    it has them (e.g. a lookup's selected rows), else the adj entry of its freq.

    Example::

        ht = get_variants(["1-55051215-G-GA", "1-55039870-G-A"], data_type="exomes")
        fig = plot_variant_frequencies(ht)

    :param ht: Variant Table, or a dict of them by name.
    :param title: Optional title. Default is the number of variants.
    :param max_rows: Most variants to draw. Default is 40.
    :return: Figure.
    """
    tables = ht if isinstance(ht, dict) else {"": ht}
    if not 1 <= len(tables) <= len(SERIES):
        raise ValueError(
            f"plot_variant_frequencies draws 1 to {len(SERIES)} Tables, not "
            f"{len(tables)}."
        )
    parts = [_variant_rows(table, label, max_rows) for label, table in tables.items()]
    parts = [part for part in parts if len(part)]
    if not parts:
        raise ValueError("The Tables have no rows: none of the variants are in them.")
    data = pd.concat(parts, ignore_index=True)
    order = sorted(set(data["key"]), key=_variant_sort_key)
    if len(order) > max_rows:
        raise ValueError(
            f"plot_variant_frequencies draws up to {max_rows:,} variants, and the "
            f"Tables have {len(order):,}; plot fewer, or raise max_rows."
        )
    found = set(data["series"])
    series = [label for label in tables if label in found]
    absent = [label for label in tables if label not in found]
    styles = {
        label: DATA_TYPE_SERIES.get(label, SERIES[i]) for i, label in enumerate(tables)
    }
    noun = "variant" if len(order) == 1 else "variants"
    return _draw_frequencies(
        data,
        series,
        styles,
        title or _named(f"{len(order):,} {noun}", series),
        f"none in {', '.join(absent)}" if absent else "",
        order=order,
    )


def _draw_frequencies(
    data: pd.DataFrame,
    series: List[str],
    styles: Dict[str, Tuple[str, str]],
    title: str,
    note: str = "",
    order: Optional[List[str]] = None,
) -> Figure:
    """
    Draw allele frequencies, one row per genetic ancestry group or per variant.

    :param data: Rows with series, key, AC, AN, and AF. The key is a genetic ancestry
        group ("" for all samples) or, with `order`, a variant ID.
    :param series: Names of the series, in legend order ("" for a single Table).
    :param styles: Colour and marker of each series.
    :param title: Title.
    :param note: Optional note for the top right.
    :param order: Variant IDs in row order; None for genetic ancestry groups (all
        samples first, then from the highest AF to the lowest).
    :return: Figure.
    """
    shown = data[data["AF"].notna()]
    positive = shown.loc[shown["AF"] > 0, "AF"]
    low = 10 ** math.floor(math.log10(positive.min())) if len(positive) else 1e-4
    high = 10 ** math.ceil(math.log10(positive.max())) if len(positive) else 1e-3
    high = min(max(high, low * 10), 1.0)
    zero = low / 10**0.9

    if order is None:
        # All samples first, then the groups from the highest AF to the lowest.
        groups = shown.groupby("key")["AF"].max().reset_index()
        groups["all"] = groups["key"] == ""
        groups = groups.sort_values(
            ["all", "AF", "key"], ascending=[False, False, True]
        )
        keys = list(groups["key"])
    else:
        present = set(shown["key"])
        keys = [k for k in order if k in present]
    one = len(series) == 1
    # One Table's rows also give their counts, while there are few rows.
    detail = one and len(keys) <= 20

    def row_label(key: str) -> str:
        if order is None:
            name = "All samples" if key == "" else GEN_ANC_NAMES.get(key, key)
        else:
            name = key if len(key) <= 30 else f"{key[:27]}..."
        if not detail:
            return name
        row = shown[shown["key"] == key].iloc[0]
        return f"{name}\n{int(row.AC):,} of {int(row.AN):,} alleles"

    row_height = 0.62 if detail else 0.36 if one else 0.5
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
        if one and order is None and len(overall) and overall["AF"].iloc[0] > 0:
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
    ht: hl.Table, title: Optional[str] = None, max_rows: int = 2000
) -> Figure:
    """
    Plot genes' observed / expected ratios with their 95% confidence intervals.

    Takes the Table that get_gene_constraint returns (one gene or a list). Up to 40
    transcripts: each has three marks, synonymous, missense, and pLoF o/e, each with
    its 95% CI; the line at 1 is as many variants as expected. The pLoF CI's upper
    end is LOEUF, written beside it. One transcript is drawn as three rows with the
    observed and expected counts; several as one row each. More than 40: each
    transcript's pLoF o/e and CI is a vertical line, ranked by LOEUF (the top of
    the line) from most to least constrained, named below while there are 60 or
    fewer. Transcripts with constraint flags say so (do not interpret their
    constraint).

    Example::

        fig = plot_gene_constraint(get_gene_constraint("PCSK9"))

    :param ht: Table from get_gene_constraint.
    :param title: Optional title. Default is the gene (and, for one transcript, the
        transcript).
    :param max_rows: Most transcripts to draw. Default is 2,000.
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
    if len(data) > MAX_FOREST_ROWS:
        return _draw_constraint_ranked(data, title)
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


def _draw_constraint_ranked(data: pd.DataFrame, title: Optional[str]) -> Figure:
    """
    Draw many transcripts' pLoF o/e and 95% CI, ranked by LOEUF.

    Up to 150 transcripts, each CI is a vertical line with o/e on it; more, the CIs
    are one band, its top edge the LOEUF curve, with o/e as dots.

    :param data: One row per transcript, as for _draw_constraint.
    :param title: Optional title.
    :return: Figure.
    """
    data = data.assign(flagged=data["constraint_flags"].map(bool))
    shown = data[data["lof_upper"].notna()].sort_values(
        ["lof_upper", "gene"], kind="stable"
    )
    n = len(shown)
    if not n:
        raise ValueError("No transcript has a LOEUF (pLoF o/e CI) to rank.")
    right = min(max(1.5, shown["lof_upper"].max() * 1.05), 3.0)
    clipped = int((shown["lof_upper"] > right).sum())
    genes = list(dict.fromkeys(data["gene"]))
    title = title or f"{len(genes):,} genes ranked by LOEUF"
    x = np.arange(n)
    flagged = shown["flagged"].to_numpy()
    lower = shown["lof_lower"].to_numpy(dtype=float)
    upper = shown["lof_upper"].clip(upper=right).to_numpy(dtype=float)
    oe = shown["lof_oe"].clip(upper=right).to_numpy(dtype=float)
    band = n > 150

    with rc_context(_style()):
        fig = Figure(figsize=(12, 5.6), layout="constrained")
        ax = fig.add_subplot()
        ax.axhline(1, color=AXIS, linewidth=1, zorder=1)
        if band:
            ax.fill_between(
                x, lower, upper, color=AQUA, alpha=0.2, linewidth=0, step="mid"
            )
            ax.plot(x, upper, color=AQUA, linewidth=1.5, drawstyle="steps-mid")
        for keep, color in ((~flagged, AQUA), (flagged, MUTED)):
            if not keep.any():
                continue
            if not band:
                ax.vlines(
                    x[keep],
                    lower[keep],
                    upper[keep],
                    color=color,
                    linewidth=2.0 if n <= 80 else 1.2,
                    zorder=2,
                )
            ax.scatter(
                x[keep],
                oe[keep],
                s=30 if n <= 80 else 12 if not band else 6,
                marker="D" if not band else "o",
                color=color,
                edgecolors=SURFACE,
                linewidths=0.5 if not band else 0,
                zorder=3,
            )
        ax.set_ylim(0, right * 1.04)
        pad = n * 0.01 + 0.6
        ax.set_xlim(-pad, n - 1 + pad)
        ax.set_ylabel("pLoF observed / expected")
        if n <= 60:
            duplicated = shown["gene"].duplicated(keep=False)
            labels = [
                f"{g} {t}" if d else g
                for g, t, d in zip(shown["gene"], shown["transcript"], duplicated)
            ]
            ax.set_xticks(x, labels, rotation=90, fontsize=BASE_SIZE - 4)
            ax.set_xlabel("ranked by LOEUF, the top of each CI (most constrained left)")
        else:
            ranks = [
                max(int(v), 1)
                for v in MaxNLocator(6, integer=True).tick_values(1, n)
                if 0 <= v <= n
            ]
            ranks = sorted(set(ranks))
            ax.set_xticks([r - 1 for r in ranks], [f"{r:,}" for r in ranks])
            ax.set_xlabel("rank by LOEUF, the top of each CI (most constrained left)")
        _finish(ax, grid="y")
        if band:
            handles = [
                Rectangle(
                    (0, 0), 1, 1, facecolor=AQUA, alpha=0.2, linewidth=0, label="95% CI"
                ),
                _marker(AQUA, "", "LOEUF", line=True),
                _marker(AQUA, "o", "o/e"),
            ]
        else:
            handles = [_marker(AQUA, "D", "o/e (95% CI)", line=True)]
        if flagged.any():
            handles.append(
                _marker(
                    MUTED, "o" if band else "D", "constraint flags: do not interpret"
                )
            )
        _legend(ax, handles, len(handles))
        _title(ax, title, pad=34)
        notes = [f"median LOEUF {shown['lof_upper'].median():.2f}"]
        if len(data) > n:
            notes.append(f"{len(data) - n:,} without LOEUF not drawn")
        if clipped:
            notes.append(
                f"{clipped:,} CI{'s' if clipped > 1 else ''} past {right:.1f} "
                f"end{'' if clipped > 1 else 's'} at the edge"
            )
        _note(ax, "\n".join(notes), pad=34)
    return fig


def _category_of(most_severe: hl.StringExpression) -> hl.StringExpression:
    """
    Map a most severe consequence to its filter_by_consequence_category category.

    :param most_severe: VEP consequence term (missing gives "other").
    :return: "plof", "missense", "synonymous", or "other".
    """
    category = {
        **{c: "plof" for c in PLOF_CSQS},
        **{c: "missense" for c in MISSENSE_CSQS},
        **{c: "synonymous" for c in SYNONYMOUS_CSQS},
    }
    return hl.or_else(
        hl.literal(category, dtype=hl.tdict(hl.tstr, hl.tstr)).get(most_severe),
        "other",
    )


def _consequence_category(
    ht: hl.Table,
    gene: Optional[str],
    root: str = "vep",
    mane_select_only: bool = False,
    canonical_only: bool = False,
) -> hl.StringExpression:
    """
    Give each variant the consequence category of filter_by_consequence_category.

    :param ht: Variant Table with VEP annotations.
    :param gene: Optional gene symbol: use the most severe consequence in its
        transcripts, as the browser gene page does. Default is None (the most severe
        consequence in any transcript).
    :param root: VEP annotations to read: "vep" (VEP 105) or "vep115" (VEP 115).
    :param mane_select_only: Whether only Ensembl MANE Select transcripts count.
    :param canonical_only: Whether only Ensembl canonical transcripts count.
    :return: "plof", "missense", "synonymous", or "other".
    """
    in_gene = None
    if gene is not None:
        names, _ = _gene_names_and_ranges(
            ht, [gene], gencode_version=_gencode_version(ht, root == "vep115")
        )
        in_gene = _in_genes(names)

    return _category_of(
        _most_severe_consequence(ht[root], in_gene, mane_select_only, canonical_only)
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
    locus: hl.Expression,
    gene: str,
    exon_padding_bp: int,
    gencode_version: Optional[str] = None,
) -> Tuple[
    str, Dict[str, List[Tuple[int, int]]], Dict[str, List[Tuple[str, int, int]]]
]:
    """
    Get a gene's padded coding ranges and its CDS and UTR boxes, by contig.

    The ranges are those filter_by_gene_symbol keeps (CDS, else UTR, else exons,
    padded and kept inside the gene), from GENCODE rows that are kept in a local
    cache after the first read.

    :param locus: Locus or interval field of the Table drawn; its reference genome
        picks the default GENCODE version.
    :param gene: Gene symbol, in any case.
    :param exon_padding_bp: Number of base pairs to pad the features.
    :param gencode_version: Optional GENCODE version, e.g. "v49" (paired with VEP
        115). Default is the build's default.
    :return: The gene's GENCODE symbol, its ranges by contig, and its boxes by contig
        (feature, first, last).
    """
    build = get_reference_genome(locus).name
    version = (
        gencode_version
        or RESOURCES_BY_BUILD[build].reference_data.gencode.default_version
    )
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


def _parse_region(region: str, locus: hl.Expression) -> Tuple[str, int, int]:
    """
    Read a region, naming its contig as the Table's reference genome does.

    :param region: Region, both ends included, e.g. "chr1:55039447-55064852",
        "1:55039447-55064852", or "1-55039447-55064852" (commas allowed).
    :param locus: Locus or interval field of the Table drawn.
    :return: Contig (e.g. "chr1" for GRCh38), first and last position.
    """
    match = re.fullmatch(
        r"(?:chr)?(\d{1,2}|X|Y|MT?)[:-]([\d,]+)-([\d,]+)",
        region.strip().replace(" ", ""),
        flags=re.IGNORECASE,
    )
    if not match:
        raise ValueError(
            f"Give the region as contig:start-end, e.g. chr1:55039447-55064852, not "
            f"{region!r}."
        )
    name, start, end = match.groups()
    start, end = int(start.replace(",", "")), int(end.replace(",", ""))
    if start > end:
        raise ValueError(f"The region {region!r} starts after it ends.")
    name = name.upper()
    if get_reference_genome(locus).name == "GRCh38":
        contig = "chrM" if name.startswith("M") else f"chr{name}"
    else:
        contig = "MT" if name.startswith("M") else name
    return contig, start, end


def _track_for(
    contigs: pd.Series,
    positions: pd.Series,
    model: Optional[Tuple[str, Dict[str, list], Dict[str, list]]],
    span: Optional[Tuple[str, int, int]] = None,
) -> Tuple[str, _Track, list]:
    """
    Choose the contig to draw and lay out its axis.

    :param contigs: Contig of each row.
    :param positions: Position of each row.
    :param model: Gene model from _gene_model, or None for the region or the rows'
        own span.
    :param span: Region to draw (contig, first, last), or None.
    :return: The contig, its track, and the gene's boxes on it.
    """
    if span is not None:
        contig, start, end = span
        return contig, _Track([(start, end)]), []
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
    region: Optional[str] = None,
    exon_padding_bp: int = 75,
    title: Optional[str] = None,
    max_rows: int = 100_000,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    use_latest: bool = False,
) -> Figure:
    """
    Plot variants along a gene or region by allele frequency and consequence.

    Takes a variant Table already narrowed to a gene (e.g. from filter_by_gene_symbol)
    or a region (e.g. from filter_by_intervals), with any other filters. Each variant
    is a mark: its position across, its adj AF up (log scale), and its consequence
    category in colour and shape. With `gene`, the axis is the gene's exons padded
    by `exon_padding_bp`, with each intron shortened to one short gap, the category
    is the most severe consequence in the gene's transcripts (as on the browser gene
    page), and the gene's exons are drawn below. With `region`, the axis is the
    region to scale, and the category is the most severe consequence in any
    transcript. Variants with AF 0 (no high-quality carrier) are counted in a note,
    not drawn. Give the same `mane_select_only`, `canonical_only`, and `use_latest`
    as filter_by_consequence_category, so the categories drawn are those filtered.

    Example::

        ht = filter_by_gene_symbol("PCSK9", data_type="exomes")
        fig = plot_variants(ht, gene="PCSK9")

        ht = filter_by_intervals("chr1:55039000-55040001", data_type="exomes")
        fig = plot_variants(ht, region="chr1:55039000-55040000")

    :param ht: Exomes or genomes variant Table (the joint Table has no VEP).
    :param gene: Optional gene symbol whose exons to draw. Default is None.
    :param region: Optional region to draw, both ends included, e.g.
        "chr1:55039000-55040000"; not with `gene`. Default is None (without `gene`,
        the rows' own span, to scale).
    :param exon_padding_bp: Base pairs around each exon to draw, as in
        filter_by_gene_symbol. Default is 75.
    :param title: Optional title. Default is the gene or region.
    :param max_rows: Most variants to draw. Default is 100,000.
    :param mane_select_only: Whether only Ensembl MANE Select transcripts give the
        category. Default is False.
    :param canonical_only: Whether only Ensembl canonical transcripts give the
        category. Default is False.
    :param use_latest: If True, read VEP 115 (`vep115`) and draw the gene from
        GENCODE v49, instead of VEP 105 (`vep`) and GENCODE v39. Default is False.
    :return: Figure.
    """
    function = "plot_variants"
    if gene and region:
        raise ValueError("Give plot_variants a gene or a region, not both.")
    vep_root = _vep_root(ht, function, use_latest)
    span = _parse_region(region, ht.locus) if region else None
    root, meta, _ = _frequency_fields(ht, function)
    rows = _collect(
        ht.select(
            AF=root.freq[meta.freq_index_dict["adj"]].AF,
            category=_consequence_category(
                ht, gene, vep_root, mane_select_only, canonical_only
            ),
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
    model = (
        _gene_model(ht.locus, gene, exon_padding_bp, _gencode_version(ht, use_latest))
        if gene
        else None
    )
    return _draw_variants(data, model, exon_padding_bp, title, span)


def _draw_variants(
    data: pd.DataFrame,
    model: Optional[Tuple[str, Dict[str, list], Dict[str, list]]],
    exon_padding_bp: int,
    title: Optional[str],
    span: Optional[Tuple[str, int, int]] = None,
) -> Figure:
    """
    Draw variants by position and allele frequency, coloured by consequence.

    :param data: One row per variant: contig, position, AF, category.
    :param model: Gene model from _gene_model, or None for the region or the rows'
        own span.
    :param exon_padding_bp: Padding of the gene's exons, for the note.
    :param title: Optional title.
    :param span: Region to draw (contig, first, last), or None.
    :return: Figure.
    """
    gene = model[0] if model else None
    contig, track, boxes = _track_for(data["contig"], data["position"], model, span)
    # Rows on another contig are outside a region (a gene's other contig is its
    # second pseudoautosomal copy, not drawn).
    elsewhere = int((data["contig"] != contig).sum()) if span else 0
    data = data[data["contig"] == contig].assign(x=lambda d: track.x(d["position"]))
    outside = int(data["x"].isna().sum()) + elsewhere
    zero = int((data.loc[data["x"].notna(), "AF"].fillna(0) <= 0).sum())
    shown = data[data["x"].notna() & (data["AF"] > 0)]
    if span:
        where = f"{contig}:{span[1]:,}-{span[2]:,}"
    else:
        where = f"{contig}:{data['position'].min():,}-{data['position'].max():,}"
    if title is None:
        title = gene or where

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
        drawn = data[data["x"].notna()]
        for category, (color, marker, label) in CATEGORIES.items():
            n = int((drawn["category"] == category).sum())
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
        if outside and span:
            notes.append(f"{outside:,} outside {where} not drawn")
        elif outside:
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


def plot_variant_counts(
    ht: hl.Table,
    by: str = "gene_symbols",
    groups: Optional[Sequence[str]] = None,
    title: Optional[str] = None,
    max_groups: int = MAX_GROUPS,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    use_latest: bool = False,
) -> Figure:
    """
    Plot how many variants each of several genes or regions has, by consequence.

    Takes a variant Table of several genes (from filter_by_gene_symbols) or regions
    (from filter_by_regions), with any other filters, and counts its variants in one
    pass, without collecting them. Each gene or region is a bar split by consequence
    category, longest first: for genes, the most severe consequence in that gene's
    transcripts (as on the browser gene page); otherwise in any transcript. A
    variant in two of them counts in both bars, and a note says how many do. Give
    the same `mane_select_only`, `canonical_only`, and `use_latest` as
    filter_by_consequence_category, so the categories counted are those filtered.

    Example::

        genes = ["PCSK9", "LDLR", "APOB"]
        ht = filter_by_gene_symbols(genes, data_type="exomes")
        fig = plot_variant_counts(ht, by="gene_symbols", groups=genes)

    :param ht: Exomes or genomes variant Table (the joint Table has no VEP).
    :param by: Field naming each variant's genes or regions: "gene_symbols" (the
        default, from filter_by_gene_symbols), "regions" (from filter_by_regions), or
        another field of strings, or of arrays or sets of strings.
    :param groups: Optional genes or regions to draw, matched in any case; those with
        no variants get an empty bar. Default is None (those the variants are in).
    :param title: Optional title. Default is "Variants per gene" (or region).
    :param max_groups: Most bars to draw. Default is 100.
    :param mane_select_only: Whether only Ensembl MANE Select transcripts give the
        category. Default is False.
    :param canonical_only: Whether only Ensembl canonical transcripts give the
        category. Default is False.
    :param use_latest: If True, read VEP 115 (`vep115`) instead of VEP 105 (`vep`).
        Default is False.
    :return: Figure.
    """
    function = "plot_variant_counts"
    root = _vep_root(ht, function, use_latest, [by])
    field = ht[by]
    if field.dtype == hl.tstr:
        values = hl.or_else(hl.array([field]), hl.empty_array(hl.tstr))
    elif field.dtype in (hl.tarray(hl.tstr), hl.tset(hl.tstr)):
        values = hl.or_else(hl.array(field), hl.empty_array(hl.tstr))
    else:
        raise ValueError(
            f"{function} counts by a field of strings, or of arrays or sets of "
            f"strings; {by} is {field.dtype}."
        )
    values = values.filter(hl.is_defined)

    def category(group: hl.StringExpression) -> hl.StringExpression:
        in_gene = (lambda c: c.gene_symbol == group) if by == "gene_symbols" else None
        return _category_of(
            _most_severe_consequence(
                ht[root], in_gene, mane_select_only, canonical_only
            )
        )

    counts = ht.aggregate(
        hl.struct(
            variants=hl.agg.count(),
            several=hl.agg.count_where(hl.len(values) > 1),
            none=hl.agg.count_where(hl.len(values) == 0),
            by_group=hl.agg.explode(
                lambda g: hl.agg.counter(hl.tuple([g, category(g)])), values
            ),
        )
    )
    data = pd.DataFrame(
        [(g, c, n) for (g, c), n in counts.by_group.items()],
        columns=["group", "category", "n"],
    )
    found = sorted(set(data["group"]))
    if groups is not None:
        # Draw the listed groups, named as the Table names them where it has them.
        by_lower = {g.lower(): g for g in found}
        names = list(dict.fromkeys(by_lower.get(g.lower(), g) for g in groups))
    else:
        names = found
    if len(names) > max_groups:
        raise ValueError(
            f"{function} draws up to {max_groups:,} bars, and there are "
            f"{len(names):,}; list fewer, or raise max_groups."
        )
    if not names:
        raise ValueError("The Table has no rows to count.")
    return _draw_counts(
        data[data["group"].isin(names)],
        names,
        GROUP_NOUNS.get(by, by),
        counts.variants,
        counts.several,
        counts.none,
        title,
    )


def _draw_counts(
    data: pd.DataFrame,
    names: List[str],
    noun: str,
    variants: int,
    several: int,
    none: int,
    title: Optional[str],
) -> Figure:
    """
    Draw each group's variant count as a horizontal bar split by consequence.

    :param data: Rows with group, category, and n (variants).
    :param names: Groups to draw, including those without variants.
    :param noun: What a group is, e.g. "gene".
    :param variants: Number of variants in the Table.
    :param several: Number of variants in more than one group.
    :param none: Number of variants in no group.
    :param title: Optional title.
    :return: Figure.
    """
    table = pd.DataFrame(0, index=names, columns=list(CATEGORIES))
    for row in data.itertuples():
        table.loc[row.group, row.category] += row.n
    table["total"] = table.sum(axis=1)
    # Longest bar on top; ties keep the listed order.
    table["listed"] = range(len(table))
    table = table.sort_values(["total", "listed"], ascending=[False, True])
    present = [c for c in CATEGORIES if table[c].sum() > 0]
    n = len(table)
    longest = max(int(table["total"].max()), 1)
    title = title or f"Variants per {noun}"
    notes = [f"{variants:,} variants"]
    if several:
        notes.append(f"{several:,} in more than one {noun}, counted in each")
    if none:
        notes.append(f"{none:,} in no {noun}, not drawn")
    # Wide enough for the title and the note side by side above the bars, beside
    # long labels (e.g. regions): about 0.13, 0.085, and 0.095 inches a character.
    width = max(
        10.0,
        0.13 * len(title)
        + 0.085 * max(len(line) for line in notes)
        + 0.095 * max(len(str(name)) for name in names)
        + 1.4,
    )

    with rc_context(_style()):
        fig = Figure(
            figsize=(width, 1.7 + 0.36 * n + (0.3 if len(present) > 1 else 0)),
            layout="constrained",
        )
        ax = fig.add_subplot()
        y = np.arange(n)
        left = np.zeros(n)
        for category in present:
            color, _, _ = CATEGORIES[category]
            width = table[category].to_numpy(dtype=float)
            ax.barh(
                y,
                width,
                left=left,
                height=0.66,
                color=color,
                edgecolor=SURFACE,
                linewidth=1,
                zorder=2,
            )
            left += width
        for i, total in enumerate(table["total"]):
            ax.text(
                total + longest * 0.01,
                i,
                f"{int(total):,}",
                va="center",
                ha="left",
                fontsize=BASE_SIZE - 3,
                color=SECONDARY,
            )
        ax.set_xlim(0, longest * 1.1)
        ax.set_yticks(y, list(table.index))
        ax.set_ylim(n - 0.5, -0.5)
        # One category is named on the axis instead of in a legend.
        what = CATEGORIES[present[0]][2] + " " if len(present) == 1 else ""
        ax.set_xlabel(f"{what}variants")
        ax.xaxis.set_major_locator(MaxNLocator(6, integer=True))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        _finish(ax, grid="x")
        ax.tick_params(axis="y", length=0)
        pad = 10
        if len(present) > 1:
            handles = [
                Rectangle(
                    (0, 0),
                    1,
                    1,
                    facecolor=CATEGORIES[c][0],
                    linewidth=0,
                    label=CATEGORIES[c][2],
                )
                for c in present
            ]
            _legend(ax, handles, len(handles))
            pad = 34
        _title(ax, title, pad=pad)
        _note(ax, "\n".join(notes), pad=pad)
    return fig


def plot_coverage(
    ht: hl.Table,
    gene: Optional[str] = None,
    region: Optional[str] = None,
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
    below; with `region`, the axis is the region to scale. Bases there without a row
    (outside the regions with coverage data) are gaps, counted in the note.

    Example::

        ht = get_gnomad_release(dataset="coverage", data_type="exomes")
        ht = filter_by_gene_symbol("PCSK9", ht=ht)
        fig = plot_coverage(ht, gene="PCSK9")

    :param ht: Coverage Table, one row per base.
    :param gene: Optional gene symbol whose exons to draw. Default is None.
    :param region: Optional region to draw, both ends included, e.g.
        "chr1:55039000-55040000"; not with `gene`. Default is None (without `gene`,
        the rows' own span, to scale).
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
    if gene and region:
        raise ValueError("Give plot_coverage a gene or a region, not both.")
    _require_fields(ht, function, [metric])
    span = _parse_region(region, ht.locus) if region else None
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
    model = _gene_model(ht.locus, gene, exon_padding_bp) if gene else None
    return _draw_coverage(data, model, metric, cutoff, title, span)


def _along(
    track: _Track, positions: pd.Series, values: pd.Series
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Lay out per-base values along a track, as a line broken between ranges.

    :param track: Track.
    :param positions: Position of each value.
    :param values: Values.
    :return: Places on the axis and values, with NaN at bases without a value and
        between ranges (so a line has a gap there).
    """
    by_position = pd.Series(
        np.asarray(values, dtype=float), index=np.asarray(positions, dtype=np.int64)
    )
    by_position = by_position[~by_position.index.duplicated()]
    xs, ys = [], []
    for start, end in zip(track.starts, track.ends):
        bases = np.arange(start, end + 1)
        xs += [track.x(bases), [np.nan]]
        ys += [by_position.reindex(bases).to_numpy(), [np.nan]]
    return np.concatenate(xs), np.concatenate(ys).astype(float)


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
    span: Optional[Tuple[str, int, int]] = None,
) -> Figure:
    """
    Draw a coverage metric along the bases, shading those below a cutoff.

    :param data: One row per base: contig, position, value.
    :param model: Gene model from _gene_model, or None for the region or the rows'
        own span.
    :param metric: Name of the metric, for the axis label.
    :param cutoff: Shade bases below this; None for no shading.
    :param title: Optional title.
    :param span: Region to draw (contig, first, last), or None.
    :return: Figure.
    """
    gene = model[0] if model else None
    contig, track, boxes = _track_for(data["contig"], data["position"], model, span)
    on_contig = data[data["contig"] == contig]
    x, y = _along(track, on_contig["position"], on_contig["value"])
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


def plot_pext(
    ht: hl.Table,
    gene: Optional[str] = None,
    region: Optional[str] = None,
    title: Optional[str] = None,
    max_rows: int = 500_000,
) -> Figure:
    """
    Plot pext along a gene's coding bases or across a region, one line per gene.

    pext (proportion expressed across transcripts) is the share of a gene's
    expression in GTEx from the transcripts that include a base, from 0 (not
    expressed) to 1; the line is `exp_prop_mean`, the mean over GTEx tissues. Takes
    the base-level pext Table narrowed to a gene or region (one row per base and
    gene), or the Table get_pext_regions returns (one row per stretch of bases with
    the same score). With `gene`, only its rows are drawn, along its coding exons
    with each intron shortened to one short gap, and its exons are drawn below; with
    `region`, the region is drawn to scale. pext covers coding bases only, so other
    bases are gaps. Where the gene is not expressed in GTEx (NaN or missing), the
    score is drawn as 0, as on the browser, and counted in a note.

    Example::

        ht = get_gnomad_release(dataset="pext", data_type="base_level")
        ht = filter_by_gene_symbol("PCSK9", ht=ht)
        fig = plot_pext(ht, gene="PCSK9")

        fig = plot_pext(get_pext_regions("PCSK9"), gene="PCSK9")

    :param ht: Base-level pext Table narrowed to a gene or region, or a Table from
        get_pext_regions.
    :param gene: Optional gene symbol whose coding exons to draw. Default is None.
    :param region: Optional region to draw, both ends included, e.g.
        "chr1:55039000-55040000"; not with `gene`. Default is None (without `gene`,
        the rows' own span, to scale).
    :param title: Optional title. Default is the gene or region.
    :param max_rows: Most rows to read. Default is 500,000.
    :return: Figure.
    """
    function = "plot_pext"
    if gene and region:
        raise ValueError("Give plot_pext a gene or a region, not both.")
    stretches = "interval" in ht.row
    _require_fields(
        ht,
        function,
        ["gene_symbol", "exp_prop_mean", "interval" if stretches else "locus"],
    )
    locus = ht.interval.start if stretches else ht.locus
    span = _parse_region(region, locus) if region else None
    if stretches:
        rows = _collect(
            ht.select("gene_symbol", "interval", "exp_prop_mean"),
            max_rows,
            "rows",
            function,
        )
        data = _pext_stretches(rows)
    else:
        rows = _collect(
            ht.select("gene_symbol", "exp_prop_mean"), max_rows, "bases", function
        )
        data = pd.DataFrame(
            {
                "contig": [r.locus.contig for r in rows],
                "position": [r.locus.position for r in rows],
                "gene": [r.gene_symbol for r in rows],
                "value": np.array([r.exp_prop_mean for r in rows], dtype=float),
            }
        )
    if data.empty:
        raise ValueError("The Table has no rows to plot.")
    model = None
    others = 0
    if gene:
        model = _gene_model(locus, gene, 0)
        same = data["gene"].fillna("").str.upper() == model[0].upper()
        others = int((~same).sum())
        data = data[same]
        if data.empty:
            raise ValueError(f"The Table has no rows of {model[0]}.")
    return _draw_pext(data, model, title, span, others)


def _pext_stretches(rows: list) -> pd.DataFrame:
    """
    Spread get_pext_regions rows (stretches of equal score) out to one row per base.

    :param rows: Rows with gene_symbol, interval, and exp_prop_mean.
    :return: One row per base: contig, position, gene, value.
    """
    parts = []
    for r in rows:
        interval = r.interval
        first = interval.start.position + (0 if interval.includes_start else 1)
        last = interval.end.position - (0 if interval.includes_end else 1)
        value = np.nan if r.exp_prop_mean is None else float(r.exp_prop_mean)
        parts.append(
            pd.DataFrame(
                {
                    "contig": interval.start.contig,
                    "position": np.arange(first, last + 1),
                    "gene": r.gene_symbol,
                    "value": value,
                }
            )
        )
    if not parts:
        return pd.DataFrame(columns=["contig", "position", "gene", "value"])
    return pd.concat(parts, ignore_index=True)


def _draw_pext(
    data: pd.DataFrame,
    model: Optional[Tuple[str, Dict[str, list], Dict[str, list]]],
    title: Optional[str],
    span: Optional[Tuple[str, int, int]] = None,
    others: int = 0,
) -> Figure:
    """
    Draw pext at each base, one line per gene.

    :param data: One row per base and gene: contig, position, gene, value (NaN where
        the gene is not expressed).
    :param model: Gene model from _gene_model, or None for the region or the rows'
        own span.
    :param title: Optional title.
    :param span: Region to draw (contig, first, last), or None.
    :param others: Number of rows of other genes left out, for the note.
    :return: Figure.
    """
    gene = model[0] if model else None
    contig, track, boxes = _track_for(data["contig"], data["position"], model, span)
    elsewhere = int((data["contig"] != contig).sum()) if span else 0
    data = data[data["contig"] == contig].assign(x=lambda d: track.x(d["position"]))
    outside = int(data["x"].isna().sum()) + elsewhere
    inside = data[data["x"].notna()].assign(gene=lambda d: d["gene"].fillna(""))
    genes = list(dict.fromkeys(inside.sort_values("position")["gene"]))
    if len(genes) > len(GENE_COLORS):
        raise ValueError(
            f"plot_pext draws up to {len(GENE_COLORS)} genes, and these rows have "
            f"{len(genes)}; plot one gene or a smaller region."
        )
    not_expressed = int(inside["value"].isna().sum())
    gaps = int((track.ends - track.starts + 1).sum()) - inside["position"].nunique()
    where = f"{contig}:{int(track.starts[0]):,}-{int(track.ends[-1]):,}"
    if title is None:
        title = gene or where

    with rc_context(_style()):
        fig, ax, strip = _gene_figure(gene)
        handles = []
        for color, name in zip(GENE_COLORS, genes):
            rows = inside[inside["gene"] == name]
            x, y = _along(track, rows["position"], rows["value"].fillna(0.0))
            if len(genes) == 1:
                ax.fill_between(
                    x, 0, y, color=color, alpha=0.12, linewidth=0, step="mid"
                )
            ax.plot(x, y, color=color, linewidth=1.5, drawstyle="steps-mid", zorder=3)
            handles.append(Line2D([], [], color=color, linewidth=2, label=name))
        ax.set_ylim(0, 1.05)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"])
        ax.set_ylabel("pext (mean over GTEx tissues)")
        _finish(ax, grid="y")
        pad = 10
        if len(genes) > 1:
            _legend(ax, handles, len(handles))
            pad = 34
        _title(ax, title, pad=pad)
        notes = []
        if not_expressed:
            notes.append(
                f"{not_expressed:,} bases where the gene is not expressed in GTEx "
                "drawn at 0"
            )
        if gaps:
            notes.append(f"{gaps:,} bases without a pext row (gaps)")
        if outside:
            notes.append(
                f"{outside:,} bases outside "
                + (where if span else f"{gene}'s coding exons")
                + " not drawn"
            )
        if others:
            notes.append(f"{others:,} bases of other genes not drawn")
        if notes:
            _note(ax, "\n".join(notes), pad=pad)
        if strip is not None:
            _draw_gene_model(strip, track, boxes, gene)
        _x_axis(strip if strip is not None else ax, track, contig, gene)
    return fig


def plot_pext_by_tissue(ht: hl.Table, title: Optional[str] = None) -> Figure:
    """
    Plot a variant's pext score in each GTEx tissue, highest first.

    pext (proportion expressed across transcripts) is the share of a gene's
    expression in a tissue from the transcripts on which the variant has its
    consequence, from 0 to 1. Takes the Table get_pext_for_variant returns (the
    variant's annotation-level rows: one per gene and consequence, up to three), or
    base-level pext rows at one position. Each tissue is a row, with one marker per
    Table row. The dashed line is that row's exp_prop_mean, the mean over the tissues
    in the Table's exp_prop_mean_tissues global; tissues left out of that mean are
    named in grey. Where the gene is not expressed in a tissue (NaN), the score is
    drawn as 0, as on the browser.

    Example::

        ht = get_pext_for_variant("1-55039870-G-A")
        fig = plot_pext_by_tissue(ht)

    :param ht: Table from get_pext_for_variant, before any select (each tissue is a
        field with an expression_proportion).
    :param title: Optional title. Default is "<variant>: pext by GTEx tissue".
    :return: Figure.
    """
    function = "plot_pext_by_tissue"
    _require_fields(ht, function, ["gene_symbol", "exp_prop_mean"])
    tissues = [
        name
        for name, dtype in ht.row.dtype.items()
        if isinstance(dtype, hl.tstruct) and "expression_proportion" in dtype
    ]
    if not tissues:
        raise ValueError(
            f"{function} needs the tissue fields of a pext Table (each with an "
            "expression_proportion); pass the Table get_pext_for_variant returns, "
            "before any select."
        )
    consequence = (
        {"consequence": ht.most_severe_consequence}
        if "most_severe_consequence" in ht.row
        else {}
    )
    mean_tissues = (
        ht.exp_prop_mean_tissues
        if "exp_prop_mean_tissues" in ht.globals
        else hl.missing(hl.tarray(hl.tstr))
    )
    rows = _collect(
        ht.select(
            "gene_symbol",
            "exp_prop_mean",
            **consequence,
            scores=hl.array([hl.float64(ht[t].expression_proportion) for t in tissues]),
            mean_tissues=mean_tissues,
        ),
        len(SERIES),
        "rows (genes and consequences)",
        function,
    )
    if not rows:
        raise ValueError(
            "The Table has no rows: annotation-level pext has single-nucleotide "
            "variants in coding bases only, so indels and non-coding variants have "
            "none."
        )
    variants = {(r.locus, tuple(r.get("alleles") or ())) for r in rows}
    if len(variants) > 1:
        raise ValueError(
            f"{function} draws one variant, and the Table has {len(variants)}; pass "
            "one to get_pext_for_variant."
        )
    locus, alleles = next(iter(variants))
    variant = (
        _variant_id(locus, alleles) if alleles else f"{locus.contig}:{locus.position:,}"
    )
    series = [
        (
            " · ".join(str(v) for v in (r.gene_symbol, r.get("consequence")) if v),
            r.exp_prop_mean,
            r.scores,
        )
        for r in rows
    ]
    return _draw_pext_tissues(
        series,
        tissues,
        rows[0].mean_tissues,
        title or f"{variant}: pext by GTEx tissue",
    )


def _tissue_name(tissue: str) -> str:
    """
    Name a pext tissue field as GTEx names the tissue.

    :param tissue: Field of the pext Table, e.g. "Cells_Culturedfibroblasts".
    :return: GTEx name, e.g. "Cells - Cultured fibroblasts"; a field GTEX_TISSUE_NAMES
        does not have is named from its parts, e.g. "Cells - Culturedfibroblasts".
    """
    if tissue in GTEX_TISSUE_NAMES:
        return GTEX_TISSUE_NAMES[tissue]
    first, _, rest = tissue.partition("_")
    return f"{first} - {rest.replace('_', ' ')}" if rest else first


def _draw_pext_tissues(
    series: List[Tuple[str, Optional[float], Sequence[Optional[float]]]],
    tissues: List[str],
    mean_tissues: Optional[Sequence[str]],
    title: str,
) -> Figure:
    """
    Draw pext scores by tissue, one row per tissue and one marker per series.

    :param series: (label, exp_prop_mean, score in each tissue) of each row of the
        Table; NaN or None is no expression.
    :param tissues: Tissue names, in the order of the scores.
    :param mean_tissues: Tissues exp_prop_mean averages over, or None if unknown.
    :param title: Title.
    :return: Figure.
    """
    raw = [np.array(scores, dtype=float) for _, _, scores in series]
    scores = [np.nan_to_num(r, nan=0.0) for r in raw]
    unexpressed = int(np.any(np.isnan(np.vstack(raw)), axis=0).sum())
    order = sorted(range(len(tissues)), key=lambda i: (-scores[0][i], tissues[i]))
    in_mean = set(mean_tissues) if mean_tissues else set(tissues)
    left_out = [t for t in tissues if t not in in_mean]
    means = [
        0.0 if mean is None or math.isnan(mean) else float(mean)
        for _, mean, _ in series
    ]
    n = len(tissues)
    averaged = n - len(left_out)

    with rc_context(_style()):
        fig = Figure(figsize=(11, 2.2 + 0.24 * n), layout="constrained")
        ax = fig.add_subplot()
        y = np.arange(n)
        handles: List[Line2D] = []
        for (label, _, _), values, mean, (color, marker) in zip(
            series, scores, means, SERIES
        ):
            ax.axvline(mean, color=color, linestyle="--", linewidth=1.2, zorder=2)
            ax.scatter(
                values[order],
                y,
                s=42,
                marker=marker,
                color=color,
                edgecolors=SURFACE,
                linewidths=0.6,
                zorder=3,
            )
            handles.append(_marker(color, marker, label))
        # The dashed line is named in the legend: with one series, by its value.
        mean_label = (
            f"mean {means[0]:.2f} over {averaged} tissues"
            if len(series) == 1
            else f"means over {averaged} tissues"
        )
        handles.append(
            Line2D(
                [],
                [],
                color=SERIES[0][0] if len(series) == 1 else SECONDARY,
                linestyle="--",
                linewidth=1.2,
                label=mean_label,
            )
        )
        ax.set_yticks(y, [_tissue_name(tissues[i]) for i in order])
        ax.set_ylim(n - 0.5, -0.5)
        ax.set_xlim(-0.03, 1.03)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"])
        ax.set_xlabel("pext: share of the gene's expression")
        _finish(ax, grid="x")
        ax.tick_params(axis="y", length=0)
        for tick, i in zip(ax.get_yticklabels(), order):
            if tissues[i] not in in_mean:
                tick.set_color(MUTED)
        ncol = 2 if len(handles) <= 2 else 2 + (len(handles) % 2 == 1)
        _legend(ax, handles, ncol)
        pad = 10 + 24 * math.ceil(len(handles) / ncol)
        notes = []
        if left_out:
            notes.append(f"grey: not in the mean ({len(left_out)})")
        if unexpressed:
            notes.append(
                f"no expression, drawn at 0: {unexpressed} "
                + ("tissue" if unexpressed == 1 else "tissues")
            )
        _title(ax, title, pad=pad)
        if notes:
            _note(ax, "\n".join(notes), pad=pad)
    return fig


def plot_age_distribution(
    ht: Union[hl.Table, Dict[str, hl.Table]], title: Optional[str] = None
) -> Figure:
    """
    Plot the ages of a variant's carriers against those expected from all samples.

    Takes the Table get_age_distribution returns for one variant from exomes or
    genomes, or a dict of them by name, e.g. {"exomes": ..., "genomes": ...}: one
    panel each. The bars are the variant's heterozygous (and homozygous) carriers in
    each age bin, with those younger than the first bin and older than the last at
    the ends. The line is how many carriers each bin would have if their ages were
    spread as all samples' ages are (the Table's age_distribution global), so
    carriers older or younger than the rest stand out. Only samples whose age is
    known are counted. A Table without rows (the variant is not in that release
    table) is named in a note.

    Example::

        ht = get_age_distribution("1-55051215-G-GA", data_type="exomes")
        fig = plot_age_distribution(ht)

    :param ht: Table from get_age_distribution for one variant, or a dict of up to
        three of them by name.
    :param title: Optional title. Default is "Ages of <variant> carriers".
    :return: Figure.
    """
    function = "plot_age_distribution"
    tables = ht if isinstance(ht, dict) else {"": ht}
    if not 1 <= len(tables) <= len(SERIES):
        raise ValueError(
            f"{function} draws 1 to {len(SERIES)} Tables, not {len(tables)}."
        )
    panels, absent, variants = [], [], set()
    for name, table in tables.items():
        if "age_distributions" not in table.row:
            raise ValueError(
                f"{function} draws the Table get_age_distribution returns for exomes "
                "or genomes (with age_distributions); for joint data, pass the "
                "exomes and genomes Tables."
            )
        everyone = (
            table.age_distribution
            if "age_distribution" in table.globals
            else hl.missing(table.age_distributions.age_hist_het.dtype)
        )
        rows = _collect(
            table.select(hists=table.age_distributions, everyone=everyone),
            MAX_GROUP_ROWS,
            "rows",
            function,
        )
        if not rows:
            absent.append(name)
            continue
        variants |= {(r.locus, tuple(r.alleles)) for r in rows}
        hists = rows[0].hists
        panels.append((name, hists.age_hist_het, hists.age_hist_hom, rows[0].everyone))
    if len(variants) > 1:
        raise ValueError(
            f"{function} draws one variant; pass `variant` to get_age_distribution."
        )
    if not panels:
        raise ValueError(
            "The Table has no rows: the variant is not in this release table."
        )
    variant = _variant_id(*next(iter(variants)))
    return _draw_ages(panels, absent, title or f"Ages of {variant} carriers")


def _age_counts(hist: Optional[Any], bins: int) -> np.ndarray:
    """
    Read an age histogram as counts: younger than the first bin, each bin, older.

    :param hist: Histogram with bin_freq, n_smaller, and n_larger, or None.
    :param bins: Number of bins between its edges.
    :return: Counts; zeros for a missing histogram.
    """
    if hist is None:
        return np.zeros(bins + 2)
    return np.array(
        [hist.n_smaller or 0, *[f or 0 for f in hist.bin_freq], hist.n_larger or 0],
        dtype=float,
    )


def _draw_ages(
    panels: List[Tuple[str, Any, Any, Any]], absent: List[str], title: str
) -> Figure:
    """
    Draw each Table's carriers by age bin, against those expected from all samples.

    :param panels: (name, heterozygous, homozygous, all samples) age histograms of
        each Table with the variant; any may be None.
    :param absent: Names of the Tables without the variant.
    :param title: Title.
    :return: Figure.
    """
    hists = [h for p in panels for h in p[1:] if h is not None]
    edges = list(hists[0].bin_edges) if hists else list(range(30, 85, 5))
    bins = len(edges) - 1
    labels = [f"<{edges[0]:g}"]
    labels += [f"{a:g}–{b:g}" for a, b in zip(edges[:-1], edges[1:])]
    labels += [f">{edges[-1]:g}"]
    data = []
    for name, het, hom, everyone in panels:
        het_n, hom_n = _age_counts(het, bins), _age_counts(hom, bins)
        carriers = het_n.sum() + hom_n.sum()
        all_n = _age_counts(everyone, bins)
        expected = all_n / all_n.sum() * carriers if all_n.sum() and carriers else None
        data.append((name, het_n, hom_n, expected))
    any_hom = any(hom_n.sum() > 0 for _, _, hom_n, _ in data)
    x = np.arange(len(labels))

    with rc_context(_style()):
        fig = Figure(figsize=(11, 1.6 + 2.8 * len(data)), layout="constrained")
        axes = fig.subplots(len(data), 1, sharex=True, squeeze=False)[:, 0]
        notes = ["carriers with a known age"]
        for ax, (name, het_n, hom_n, expected) in zip(axes, data):
            ax.bar(x, het_n, width=0.7, color=BLUE, edgecolor=SURFACE, zorder=2)
            if any_hom:
                ax.bar(
                    x,
                    hom_n,
                    bottom=het_n,
                    width=0.7,
                    color=ORANGE,
                    edgecolor=SURFACE,
                    zorder=2,
                )
            top = float((het_n + hom_n).max())
            if expected is not None:
                ax.stairs(
                    expected,
                    np.arange(len(labels) + 1) - 0.5,
                    baseline=None,
                    color=INK,
                    zorder=3,
                )
                top = max(top, float(expected.max()))
            elif not top:
                ax.text(
                    0.5,
                    0.5,
                    "no carriers with a known age",
                    transform=ax.transAxes,
                    ha="center",
                    va="center",
                    color=SECONDARY,
                    fontsize=BASE_SIZE - 2,
                )
            ax.set_ylim(0, top * 1.15 if top > 0 else 1)
            ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            ax.set_ylabel(f"{name} carriers" if name else "carriers")
            _finish(ax, grid="y")
            ax.tick_params(axis="x", length=0)
            counts = (
                f"{int(het_n.sum()):,} heterozygous, {int(hom_n.sum()):,} homozygous"
            )
            notes.append(f"{name}: {counts}" if name else counts)
        axes[-1].set_xticks(x, labels)
        axes[-1].set_xlabel("age (years)")
        handles: List[Union[Line2D, Rectangle]] = [
            Rectangle((0, 0), 1, 1, facecolor=BLUE, linewidth=0, label="heterozygous")
        ]
        if any_hom:
            handles.append(
                Rectangle(
                    (0, 0), 1, 1, facecolor=ORANGE, linewidth=0, label="homozygous"
                )
            )
        if any(expected is not None for *_, expected in data):
            handles.append(
                Line2D(
                    [],
                    [],
                    color=INK,
                    linewidth=2,
                    label="expected from all samples' ages",
                )
            )
        _legend(axes[0], handles, len(handles))
        _title(axes[0], title, pad=34)
        if absent:
            notes.append(f"not in {', '.join(absent)}")
        _note(axes[0], "\n".join(notes), pad=34)
    return fig


def plot_variant_count_by_freq_bin(
    counts: Dict[str, int],
    af_cutoffs: Optional[Sequence[float]] = None,
    singletons: bool = False,
    doubletons: bool = False,
    title: Optional[str] = None,
) -> Figure:
    """
    Plot how many variants are in each frequency bin, rarest first.

    Takes the counts get_variant_count_by_freq_bin returns, so nothing more is read.
    Each bin is a bar: AC 0 (no allele in a high-quality genotype), then singletons
    and doubletons if they were counted apart, then the allele frequency bins. The
    counts have only the bins with variants; to draw the others as 0, pass the
    af_cutoffs, singletons, and doubletons given to get_variant_count_by_freq_bin.

    Example::

        ht = filter_by_gene_symbol("PCSK9", data_type="exomes")
        cutoffs = [0.0001, 0.001, 0.01]
        counts = get_variant_count_by_freq_bin(
            af_cutoffs=cutoffs, singletons=True, doubletons=True, ht=ht
        )
        fig = plot_variant_count_by_freq_bin(
            counts, af_cutoffs=cutoffs, singletons=True, doubletons=True
        )

    :param counts: Number of variants in each bin, from get_variant_count_by_freq_bin.
    :param af_cutoffs: Optional AF cutoffs given to get_variant_count_by_freq_bin, to
        draw its bins without variants as 0. Default is None (the bins in `counts`).
    :param singletons: With `af_cutoffs`, whether singletons were counted in their own
        bin. Default is False, as in get_variant_count_by_freq_bin.
    :param doubletons: With `af_cutoffs`, whether doubletons were counted in their own
        bin. Default is False, as in get_variant_count_by_freq_bin.
    :param title: Optional title. Default is "Variants by frequency bin".
    :return: Figure.
    """
    if af_cutoffs is None:
        names = sorted(counts, key=_freq_bin_sort_key)
    else:
        names = _freq_bin_names(list(af_cutoffs), singletons, doubletons)
        extra = [n for n in counts if n not in names and n != "Missing"]
        if extra:
            raise ValueError(
                f"The counts have bins these cutoffs do not make ({', '.join(extra)}); "
                "pass the af_cutoffs, singletons, and doubletons given to "
                "get_variant_count_by_freq_bin."
            )
        names += [n for n in counts if n == "Missing"]
    if not names:
        raise ValueError("The counts are empty: there are no variants to plot.")
    return _draw_freq_bins([(n, int(counts.get(n, 0))) for n in names], title)


def _freq_bin_tick(name: str) -> str:
    """
    Label a bin of get_variant_count_by_freq_bin on an axis.

    :param name: Bin name, e.g. "AC0", "doubletons - 0.01%", or ">1.0%".
    :return: Label, e.g. "AC 0", "AF 0.01–0.1%", or "AF ≥ 1%"; an AC bin that runs
        into an AF bin takes two lines.
    """

    def percent(text: str) -> str:
        return f"{float(text.lstrip('<>').rstrip('%')):g}"

    if name in AC_BINS:
        return f"AC {AC_BINS[name]}"
    if name == "Missing":
        return "no AC"
    if name.startswith(">"):
        return f"AF ≥ {percent(name)}%"
    if name.startswith("<"):
        return f"AF < {percent(name)}%"
    low, high = name.split(" - ")
    if low in AC_BINS:
        return f"AC ≥ {AC_BINS[low] + 1},\nAF < {percent(high)}%"
    return f"AF {percent(low)}–{percent(high)}%"


def _draw_freq_bins(bins: List[Tuple[str, int]], title: Optional[str]) -> Figure:
    """
    Draw the number of variants in each frequency bin as a bar.

    :param bins: (name, number of variants) of each bin, rarest first.
    :param title: Optional title.
    :return: Figure.
    """
    values = np.array([n for _, n in bins], dtype=float)
    top = max(float(values.max()), 1.0)
    x = np.arange(len(bins))

    with rc_context(_style()):
        fig = Figure(
            figsize=(max(8.0, 1.2 * len(bins) + 2.0), 5.0), layout="constrained"
        )
        ax = fig.add_subplot()
        ax.bar(x, values, width=0.7, color=BLUE, edgecolor=SURFACE, zorder=2)
        for xi, value in zip(x, values):
            ax.text(
                xi,
                value + top * 0.015,
                f"{int(value):,}",
                ha="center",
                va="bottom",
                fontsize=BASE_SIZE - 3,
                color=SECONDARY,
            )
        ax.set_xticks(x, [_freq_bin_tick(name) for name, _ in bins])
        ax.set_xlim(-0.6, len(bins) - 0.4)
        ax.set_ylim(0, top * 1.12)
        ax.yaxis.set_major_locator(MaxNLocator(6, integer=True))
        ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.set_xlabel("bin by adj allele count (AC), then allele frequency (AF)")
        ax.set_ylabel("variants")
        _finish(ax, grid="y")
        ax.tick_params(axis="x", length=0)
        _title(ax, title or "Variants by frequency bin")
        _note(ax, f"{int(values.sum()):,} variants")
    return fig
