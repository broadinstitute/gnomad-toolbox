"""Functions to filter the gnomAD pext HTs."""

from typing import Dict, List, Optional, Tuple, Union

import hail as hl
from gnomad.utils.parse import parse_variant
from gnomad.utils.reference_genome import get_reference_genome

from gnomad_toolbox.filtering.variant import (
    _by_contig,
    _filter_to_ranges,
    _gene_ranges,
    _grch38_contig,
    get_single_variant,
    get_variants,
)
from gnomad_toolbox.load_data import _get_dataset, _require_fields

# Fields of the annotation-level pext Table kept for each variant annotation.
ANNOTATION_FIELDS = ["gene_symbol", "gene_id", "most_severe_consequence", "lof"]


def get_pext_for_variant(
    variant: Optional[str] = None,
    contig: Optional[str] = None,
    position: Optional[int] = None,
    ref: Optional[str] = None,
    alt: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Get annotation-level pext score for a single variant from the gnomAD HT.

    .. note::

        The annotation-level pext score only sums the expression of transcripts on which a variant has a given annotation.
        For more information, please see https://gnomad.broadinstitute.org/help/pext.

    :param variant: Variant string in the format "chr12-235245-A-C" or
        "chr12:235245:A:C". If provided, `contig`, `position`, `ref`, and `alt` are
        ignored.
    :param contig: Chromosome of the variant. Required if `variant` is not provided.
    :param position: Variant position. Required if `variant` is not provided.
    :param ref: Reference allele. Required if `variant` is not provided.
    :param alt: Alternate allele. Required if `variant` is not provided.
    :param kwargs: Additional arguments to pass to `_get_dataset`. `data_type` can
        only be "annotation_level": the base-level Table has no alleles.
    :return: Table with the variant's rows (one per gene and annotation).
    """
    data_type = kwargs.pop("data_type", "annotation_level")
    if data_type != "annotation_level":
        raise ValueError(
            "get_pext_for_variant reads the annotation-level pext Table. For "
            'base-level pext, filter get_gnomad_release("pext", data_type='
            '"base_level") by locus.'
        )
    return get_single_variant(
        variant=variant,
        contig=contig,
        position=position,
        ref=ref,
        alt=alt,
        dataset="pext",
        data_type=data_type,
        **kwargs,
    )


def _score(value: hl.Float64Expression) -> hl.Float64Expression:
    """
    Return a pext score, with 0 where the release has NaN or no value.

    The release has NaN where the gene is not expressed in the tissues (0 / 0); the
    gnomAD browser shows 0 there, and so does the toolbox.

    :param value: `exp_prop_mean` or a tissue's `expression_proportion`.
    :return: The score, from 0 to 1.
    """
    return hl.coalesce(hl.or_missing(~hl.is_nan(value), value), 0.0)


def _tissue_names(ht: hl.Table, tissues: Optional[Union[str, List[str]]]) -> List[str]:
    """
    Match tissue names to the pext Table's GTEx tissues, in any case.

    :param ht: pext Table, with a `tissues` global.
    :param tissues: None, "all", a tissue name, or a list of them, e.g. "liver" or
        ["Brain_Cortex", "Heart_LeftVentricle"].
    :return: The Table's names of the tissues.
    """
    if tissues is None:
        return []
    names = hl.eval(ht.tissues)
    if isinstance(tissues, str) and tissues.lower() == "all":
        return list(names)
    by_lower = {n.lower(): n for n in names}
    wanted = [tissues] if isinstance(tissues, str) else list(tissues)
    unknown = [t for t in wanted if t.strip().lower() not in by_lower]
    if unknown:
        raise ValueError(
            f"Unknown pext tissue(s): {', '.join(unknown)}. Tissues: "
            f"{', '.join(names)}."
        )
    return [by_lower[t.strip().lower()] for t in wanted]


def _pext_regions(
    rows: List[Tuple[str, str, str, int, Tuple[float, ...]]], build: str
) -> List[hl.Struct]:
    """
    Merge consecutive bases of a gene that have the same scores into regions.

    :param rows: (gene_symbol, gene_id, contig, position, scores) for each base,
        sorted; scores are the mean and then each tissue's.
    :param build: Reference genome.
    :return: One Struct per region: gene_symbol, gene_id, contig, first, last, bases,
        and scores.
    """
    regions: List[list] = []
    for gene, gene_id, contig, position, scores in rows:
        if (
            regions
            and regions[-1][:3] == [gene, gene_id, contig]
            and position == regions[-1][4] + 1
            and scores == regions[-1][5]
        ):
            regions[-1][4] = position
        else:
            regions.append([gene, gene_id, contig, position, position, scores])

    return [
        hl.Struct(
            gene_symbol=gene,
            gene_id=gene_id,
            interval=hl.Interval(
                hl.Locus(contig, first, build),
                hl.Locus(contig, last, build),
                includes_end=True,
            ),
            bases=last - first + 1,
            scores=scores,
        )
        for gene, gene_id, contig, first, last, scores in regions
    ]


def get_pext_regions(
    genes: Union[str, List[str]],
    tissues: Optional[Union[str, List[str]]] = None,
    version: Optional[str] = None,
) -> hl.Table:
    """
    Get the pext score along genes' coding bases, as regions of equal score.

    pext (proportion expressed across transcripts) is the expression of the
    transcripts that include a base, as a proportion of the gene's expression in
    GTEx (from 0, not expressed, to 1). Coding bases in exons that few transcripts
    use have low scores. Each row is one stretch of consecutive coding bases of a
    gene with the same scores, as drawn on the gnomAD browser's gene page (PCSK9 has
    13): `gene_symbol`, `gene_id`, `interval` (both ends included), `bases`,
    `exp_prop_mean` (the mean over the GTEx tissues in the `exp_prop_mean_tissues`
    global), and one field per requested tissue with its score.

    Scores are 0 where the release has NaN, i.e. the gene is not expressed in the
    tissues, as on the browser. The genes' bases are read in one Hail job (TTN, the
    largest, has 114,586 coding bases and takes a few seconds), and the regions are
    formed in Python.

    :param genes: Gene symbol or symbols, in any case.
    :param tissues: Optional GTEx tissue or tissues to add, in any case (e.g.
        "liver" or ["Brain_Cortex", "Heart_LeftVentricle"]), or "all" for all 50.
    :param version: Optional pext version, e.g. "v10". Default is the one that goes
        with the session's gnomAD version.
    :return: Table with one row per region.
    """
    ht = _get_dataset(dataset="pext", data_type="base_level", version=version)
    _require_fields(ht, "get_pext_regions", ["gene_symbol", "exp_prop_mean"])
    names = _tissue_names(ht, tissues)
    build = get_reference_genome(ht.locus).name
    regions = _gene_ranges(ht, [genes] if isinstance(genes, str) else genes, 0)
    if not regions:
        raise ValueError(f"No GENCODE gene matches: {genes}")
    symbols = hl.literal({gene.upper() for gene, _ in regions})
    ht = _filter_to_ranges(ht, _by_contig(regions))
    ht = ht.filter(symbols.contains(ht.gene_symbol.upper()))
    rows = ht.aggregate(
        hl.agg.collect(
            hl.tuple(
                [
                    ht.gene_symbol,
                    ht.gene_id,
                    ht.locus.contig,
                    ht.locus.position,
                    hl.tuple(
                        [_score(ht.exp_prop_mean)]
                        + [_score(ht[t].expression_proportion) for t in names]
                    ),
                ]
            )
        )
    )
    out = [
        hl.Struct(
            **r.drop("scores"),
            **dict(zip(["exp_prop_mean"] + names, r.scores)),
        )
        for r in _pext_regions(
            sorted(rows, key=lambda r: (r[0], r[1], r[2], r[3])), build
        )
    ]

    return hl.Table.parallelize(
        out,
        hl.tstruct(
            gene_symbol=hl.tstr,
            gene_id=hl.tstr,
            interval=hl.tinterval(hl.tlocus(build)),
            bases=hl.tint32,
            exp_prop_mean=hl.tfloat64,
            **{t: hl.tfloat64 for t in names},
        ),
    )


def _variant_pext_rows(
    variants: List[hl.Struct],
    annotations: List[hl.Struct],
    bases: List[hl.Struct],
) -> List[hl.Struct]:
    """
    Give each variant its annotation-level pext rows, else its base-level rows.

    :param variants: Requested variants, with locus and alleles.
    :param annotations: Annotation-level rows, with locus, alleles, ANNOTATION_FIELDS,
        lof_flags, and pext.
    :param bases: Base-level rows, with locus, gene_symbol, gene_id, and pext.
    :return: Rows with locus, alleles, ANNOTATION_FIELDS, lof_flags, pext, and
        pext_level ("annotation_level", "base_level", or None if neither Table has a
        row).
    """
    by_variant: Dict[tuple, List[hl.Struct]] = {}
    for r in annotations:
        by_variant.setdefault((r.locus, tuple(r.alleles)), []).append(r)
    by_locus: Dict[hl.Locus, List[hl.Struct]] = {}
    for r in bases:
        by_locus.setdefault(r.locus, []).append(r)

    empty = {f: None for f in ANNOTATION_FIELDS + ["lof_flags"]}
    out = []
    seen = set()
    for v in variants:
        key = (v.locus, tuple(v.alleles))
        if key in seen:
            continue
        seen.add(key)
        variant = {"locus": v.locus, "alleles": list(v.alleles)}
        if key in by_variant:
            out += [
                hl.Struct(
                    **variant,
                    **{f: r[f] for f in empty},
                    pext=r.pext,
                    pext_level="annotation_level",
                )
                for r in by_variant[key]
            ]
        elif v.locus in by_locus:
            out += [
                hl.Struct(
                    **variant,
                    **{
                        **empty,
                        "gene_symbol": r.gene_symbol,
                        "gene_id": r.gene_id,
                    },
                    pext=r.pext,
                    pext_level="base_level",
                )
                for r in by_locus[v.locus]
            ]
        else:
            out.append(hl.Struct(**variant, **empty, pext=None, pext_level=None))
    return out


def get_pext_for_variants(
    variants: Union[str, List[str]], version: Optional[str] = None
) -> hl.Table:
    """
    Get the pext score of variants, for each gene they are in.

    The annotation-level score of a variant is the expression of the transcripts on
    which it has its consequence, as a proportion of the gene's expression (see
    :func:`get_pext_regions`). That Table has the possible single-nucleotide
    variants in coding bases; a variant with two consequences in a gene (e.g.
    missense in some transcripts and start lost in others) has a row for each.
    Variants it lacks, such as indels, get the base-level score of their position
    instead, which is the most the annotation-level score could be.

    Returns one row per variant and gene annotation: `locus`, `alleles`,
    `gene_symbol`, `gene_id`, `most_severe_consequence`, `lof` (LOFTEE),
    `lof_flags`, `pext` (the mean over GTEx tissues; 0 where the gene is not
    expressed), and `pext_level` ("annotation_level" or "base_level"). A variant
    in neither Table, e.g. outside coding bases, has one row with these missing.

    :param variants: Variant ID or IDs, e.g. "1-55039870-G-A" or
        "chr1:55039870:G:A".
    :param version: Optional pext version, e.g. "v10". Default is the one that goes
        with the session's gnomAD version.
    :return: Table keyed by locus and alleles.
    """
    variants = [variants] if isinstance(variants, str) else list(variants)
    annotations = get_variants(
        variants, dataset="pext", data_type="annotation_level", version=version
    )
    _require_fields(annotations, "get_pext_for_variants", ANNOTATION_FIELDS)
    build = get_reference_genome(annotations.locus).name
    if build == "GRCh38":
        variants = [_grch38_contig(v) for v in variants]
    parsed = hl.eval(hl.array([parse_variant(v, build=build) for v in variants]))
    positions: Dict[str, List[Tuple[int, int]]] = {}
    for v in parsed:
        positions.setdefault(v.locus.contig, []).append((v.locus.position,) * 2)
    bases = _get_dataset(dataset="pext", data_type="base_level", version=version)
    bases = _filter_to_ranges(bases, positions)
    rows = _variant_pext_rows(
        parsed,
        annotations.select(
            *ANNOTATION_FIELDS, "lof_flags", pext=_score(annotations.exp_prop_mean)
        ).collect(),
        bases.select(
            "gene_symbol", "gene_id", pext=_score(bases.exp_prop_mean)
        ).collect(),
    )

    return hl.Table.parallelize(
        rows,
        hl.tstruct(
            locus=hl.tlocus(build),
            alleles=hl.tarray(hl.tstr),
            **{f: hl.tstr for f in ANNOTATION_FIELDS + ["lof_flags"]},
            pext=hl.tfloat64,
            pext_level=hl.tstr,
        ),
        key=["locus", "alleles"],
    )


def annotate_pext(
    ht: hl.Table,
    gene_symbol: Optional[str] = None,
    version: Optional[str] = None,
) -> hl.Table:
    """
    Add each variant's pext score: `pext` and `pext_level`.

    `pext` is the variant's annotation-level score (see
    :func:`get_pext_for_variants`), or, for variants the annotation-level Table
    lacks (such as indels), the base-level score of its position; `pext_level` says
    which ("annotation_level" or "base_level"). Both are missing outside coding
    bases. With `gene_symbol`, the scores are those in that gene; without it, and
    when a variant has several annotations in the gene, the highest score is used.
    Scores are 0 where the gene is not expressed in GTEx, as on the browser.

    Only the pext rows at the Table's variants are read: their positions are
    collected first (one Hail job), so use it on a Table narrowed to genes, regions,
    or variants, e.g. ``ht = annotate_pext(ht, "PCSK9")`` and then
    ``ht.filter(ht.pext >= 0.2)``.

    :param ht: Table keyed by locus and alleles.
    :param gene_symbol: Optional gene symbol, in any case, whose scores to use.
    :param version: Optional pext version, e.g. "v10". Default is the one that goes
        with the session's gnomAD version.
    :return: Table with `pext` and `pext_level`.
    """
    annotations = _get_dataset(
        dataset="pext", data_type="annotation_level", version=version
    )
    bases = _get_dataset(dataset="pext", data_type="base_level", version=version)
    build = get_reference_genome(bases.locus).name
    if get_reference_genome(ht.locus).name != build:
        raise ValueError(f"annotate_pext needs a {build} Table for this pext version.")
    positions = ht.aggregate(
        hl.agg.collect_as_set(hl.tuple([ht.locus.contig, ht.locus.position]))
    )
    ranges: Dict[str, List[Tuple[int, int]]] = {}
    for contig, position in positions:
        ranges.setdefault(contig, []).append((position, position))

    scores = []
    for t in (annotations, bases):
        t = _filter_to_ranges(t, ranges) if ranges else t.head(0)
        if gene_symbol:
            t = t.filter(t.gene_symbol.upper() == gene_symbol.strip().upper())
        t = t.group_by(*t.key).aggregate(pext=hl.agg.max(_score(t.exp_prop_mean)))
        scores.append(t)
    annotation_score = scores[0][ht.key].pext
    base_score = scores[1][ht.locus].pext

    return ht.annotate(
        pext=hl.coalesce(annotation_score, base_score),
        pext_level=(
            hl.case()
            .when(hl.is_defined(annotation_score), "annotation_level")
            .when(hl.is_defined(base_score), "base_level")
            .or_missing()
        ),
    )
