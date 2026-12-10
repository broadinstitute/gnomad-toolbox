"""Functions to filter the gnomAD sites HT to a specific set of variants."""

from typing import Dict, List, Optional, Tuple, Union

import hail as hl
from gnomad.utils.filtering import filter_by_intervals as interval_filter
from gnomad.utils.parse import parse_variant
from gnomad.utils.reference_genome import get_reference_genome

from gnomad_toolbox.load_data import (
    RESOURCES_BY_BUILD,
    _closed_range,
    _get_dataset,
    get_gencode_features,
)

# Ranges closer together than this are read as one span. hl.filter_intervals looks
# up each interval in the table's index separately (about 3 requests to the bucket,
# most of a second); reading the rows of 20 kb of genome between two ranges takes
# about as long.
MAX_GAP_BP = 20_000


def _merge_ranges(
    ranges: List[Tuple[int, int]], max_gap_bp: int = 0
) -> List[Tuple[int, int]]:
    """
    Merge closed position ranges that overlap, touch, or are up to `max_gap_bp` apart.

    :param ranges: Closed position ranges (first, last).
    :param max_gap_bp: Largest number of positions between two ranges that are merged.
        Default is 0 (merge only ranges that overlap or touch).
    :return: Sorted, merged ranges.
    """
    merged: List[Tuple[int, int]] = []
    for first, last in sorted(ranges):
        if merged and first <= merged[-1][1] + max_gap_bp + 1:
            merged[-1] = (merged[-1][0], max(last, merged[-1][1]))
        else:
            merged.append((first, last))
    return merged


def _interval_ranges(
    intervals: List[hl.Interval],
) -> Dict[str, List[Tuple[int, int]]]:
    """
    Convert intervals of loci to closed position ranges by contig.

    :param intervals: Intervals of loci.
    :return: Closed position ranges (first, last) by contig.
    """
    ranges: Dict[str, List[Tuple[int, int]]] = {}
    for interval in intervals:
        ranges.setdefault(interval.start.contig, []).append(_closed_range(interval))
    return ranges


def _filter_to_ranges(
    ht: hl.Table,
    ranges: Dict[str, List[Tuple[int, int]]],
    exact: bool = True,
    max_gap_bp: int = MAX_GAP_BP,
) -> hl.Table:
    """
    Keep the rows at closed position ranges, reading as little of the table as possible.

    hl.filter_intervals reads only the partitions that the intervals overlap, but
    looks up each interval in the index separately. Ranges less than `max_gap_bp`
    apart are therefore read as one span, and the rows between them are then dropped
    by a binary search of the range starts, which Hail cannot turn back into one
    lookup per range.

    :param ht: Table keyed by locus (and alleles).
    :param ranges: Closed position ranges (first, last) by contig.
    :param exact: Whether to drop the rows between ranges that are read as one span.
        False when the caller keeps only exact keys itself. Default is True.
    :param max_gap_bp: Largest gap between ranges that are read as one span. Default
        is MAX_GAP_BP.
    :return: Table with the rows in the ranges.
    """
    build = get_reference_genome(ht.locus).name
    wanted = {c: _merge_ranges(r) for c, r in ranges.items() if r}
    spans = {c: _merge_ranges(r, max_gap_bp) for c, r in wanted.items()}
    ht = hl.filter_intervals(
        ht,
        [
            hl.Interval(
                hl.Locus(contig, first, build),
                hl.Locus(contig, last, build),
                includes_end=True,
            )
            for contig, contig_spans in spans.items()
            for first, last in contig_spans
        ],
    )
    if not exact or spans == wanted:
        return ht

    bounds = hl.literal(
        {c: ([a for a, _ in r], [b for _, b in r]) for c, r in wanted.items()},
        dtype=hl.tdict(hl.tstr, hl.ttuple(hl.tarray(hl.tint32), hl.tarray(hl.tint32))),
    ).get(ht.locus.contig)
    # The last range that starts at or before the position.
    i = hl.binary_search(bounds[0], ht.locus.position + 1) - 1
    return ht.filter(hl.if_else(i >= 0, ht.locus.position <= bounds[1][i], False))


def _gene_ranges(
    ht: hl.Table, genes: List[str], exon_padding_bp: int
) -> Dict[Tuple[str, str], List[Tuple[int, int]]]:
    """
    Work out where the variants of genes lie, from GENCODE rows read once.

    The GENCODE version is the default one for the table's reference genome.

    :param ht: Table the genes' variants are taken from.
    :param genes: Gencode gene symbols.
    :param exon_padding_bp: Number of base pairs to pad the features.
    :return: Merged, sorted closed position ranges for each gene and contig.
    """
    build = get_reference_genome(ht.locus).name
    version = RESOURCES_BY_BUILD[build].reference_data.gencode.default_version
    return _gene_regions(get_gencode_features(genes, version=version), exon_padding_bp)


def _by_contig(
    regions: Dict[Tuple[str, str], List[Tuple[int, int]]],
) -> Dict[str, List[Tuple[int, int]]]:
    """
    Pool the position ranges of several genes by contig.

    :param regions: Closed position ranges for each gene and contig.
    :return: Closed position ranges by contig.
    """
    ranges: Dict[str, List[Tuple[int, int]]] = {}
    for (_, contig), spans in regions.items():
        ranges.setdefault(contig, []).extend(spans)
    return ranges


def get_single_variant(
    variant: Optional[str] = None,
    contig: Optional[str] = None,
    position: Optional[int] = None,
    ref: Optional[str] = None,
    alt: Optional[str] = None,
    dataset: Optional[str] = "variant",
    **kwargs,
) -> hl.Table:
    """
    Get a single variant from the gnomAD HT.

    .. note::

        One of `variant` or all of `contig`, `position`, `ref`, and `alt` must be
        provided. If `variant` is provided, `contig`, `position`, `ref`, and `alt` are
        ignored.

    If the variant is not in the Table, the returned Table has no rows.

    :param variant: Variant string in the format "chr12-235245-A-C" or
        "chr12:235245:A:C". If provided, `contig`, `position`, `ref`, and `alt` are
        ignored.
    :param contig: Chromosome of the variant. Required if `variant` is not provided.
    :param position: Variant position. Required if `variant` is not provided.
    :param ref: Reference allele. Required if `variant` is not provided.
    :param alt: Alternate allele. Required if `variant` is not provided.
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with the single variant.
    """
    if not variant and not all([contig, position, ref, alt]):
        raise ValueError(
            "Either `variant` must be provided or all of `contig`, `position`, `ref`, "
            "and `alt`."
        )

    # Load the Hail Table if not provided
    ht = _get_dataset(dataset=dataset, **kwargs)

    # Determine the reference genome build for the ht.
    build = get_reference_genome(ht.locus).name

    # Filter to the Locus of the variant of interest.
    variant = parse_variant(variant, contig, position, ref, alt, build)
    ht = hl.filter_intervals(
        ht, [hl.interval(variant.locus, variant.locus, includes_end=True)]
    )

    # Filter to the variant of interest. Nothing is counted here: a count would read
    # the variant's partition once more before the caller reads it.
    return ht.filter(ht.alleles == variant.alleles)


def filter_by_intervals(
    intervals: Union[str, list[str]],
    padding_bp: int = 0,
    **kwargs,
) -> hl.Table:
    """
    Filter variants by interval(s).

    :param intervals: Interval string or list of interval strings. The interval string
        format has to be "contig:start-end", e.g.,"1:1000-2000" (GRCh37) or
        "chr1:1000-2000" (GRCh38).
    :param padding_bp: Number of base pairs to pad the intervals. Default is 0bp.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with variants in the interval(s).
    """
    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)

    return interval_filter(
        ht,
        intervals,
        padding_bp=padding_bp,
        reference_genome=get_reference_genome(ht.locus).name,
    )


def filter_by_regions(regions: List[str], **kwargs) -> hl.Table:
    """
    Filter variants to several regions, naming the regions each variant is in.

    Unlike filter_by_intervals, both ends of each region are included, as the gnomAD
    browser writes regions. The result has a `regions` field: the requested regions
    that contain the row, as given.

    :param regions: Region strings in the format "contig:start-end", e.g.
        "chr1:55039447-55064852" (GRCh38) or "1:1000-2000" (GRCh37).
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with the variants in the regions and a `regions` field.
    """
    if not regions:
        raise ValueError("`regions` must list at least one region.")

    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)
    build = get_reference_genome(ht.locus).name

    # Brackets make Hail include both ends.
    intervals = hl.eval(
        hl.array([hl.parse_locus_interval(f"[{r}]", build) for r in regions])
    )
    ht = _filter_to_ranges(ht, _interval_ranges(intervals))
    listed = hl.literal(
        list(zip(regions, intervals)),
        dtype=hl.tarray(hl.ttuple(hl.tstr, hl.tinterval(hl.tlocus(build)))),
    )

    return ht.annotate(
        regions=listed.filter(lambda r: r[1].contains(ht.locus)).map(lambda r: r[0])
    )


def filter_by_gene_symbol(gene: str, exon_padding_bp: int = 75, **kwargs) -> hl.Table:
    """
    Filter variants by gene symbol.

    .. note::

           This function is to match the number of variants that you will get in the
           gnomAD browser when you search for a gene symbol. The gnomAD browser
           filters to only variants located in or within 75 base pairs of CDS or
           non-coding exons of a gene.

    The gene's GENCODE rows are read once and then kept in a local cache (see
    `get_gencode_features`).

    :param gene: Gencode gene symbol.
    :param exon_padding_bp: Number of base pairs to pad the intervals. Default is 75bp.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with variants in the specified gene.
    """
    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)

    # The gnomAD browser will display variants in CDS regions if present, otherwise UTR,
    # and finally exons, padded but kept within the gene's interval.
    regions = _gene_ranges(ht, [gene], exon_padding_bp)
    if not regions:
        raise ValueError(f"No intervals match the gene symbol {gene}")

    return _filter_to_ranges(ht, _by_contig(regions))


def get_variants(
    variants: List[str], dataset: Optional[str] = "variant", **kwargs
) -> hl.Table:
    """
    Get several variants from the gnomAD HT.

    Variants that are not in the Table are left out, so compare the result with the
    input to find them.

    :param variants: Variant strings in the format "chr12-235245-A-C" or
        "chr12:235245:A:C".
    :param dataset: Dataset to read. Default is "variant".
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with the variants found.
    """
    if not variants:
        raise ValueError("`variants` must list at least one variant.")

    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset=dataset, **kwargs)
    build = get_reference_genome(ht.locus).name

    # Parse every variant in one evaluation.
    parsed = hl.eval(hl.array([parse_variant(v, build=build) for v in variants]))

    # Read only the variants' loci (nearby loci as one span), then keep the variants.
    loci: Dict[str, List[Tuple[int, int]]] = {}
    for v in parsed:
        loci.setdefault(v.locus.contig, []).append((v.locus.position,) * 2)
    ht = _filter_to_ranges(ht, loci, exact=False)
    keys = hl.literal(parsed, dtype=hl.tarray(ht.key.dtype))

    return ht.filter(hl.set(keys).contains(ht.key))


def _gene_regions(
    features: List[hl.Struct], exon_padding_bp: int
) -> Dict[Tuple[str, str], List[Tuple[int, int]]]:
    """
    Work out where each gene's variants lie, as filter_by_gene_symbol does for one gene.

    A gene's variants lie in its GENCODE gene interval and in or within
    `exon_padding_bp` of its CDS, else UTR, else exons.

    :param features: GENCODE rows with 'gene', 'feature', and 'interval'.
    :param exon_padding_bp: Number of base pairs to pad the features.
    :return: Merged, sorted closed position ranges for each gene and contig.
    """
    by_gene: Dict[str, List[hl.Struct]] = {}
    for f in features:
        by_gene.setdefault(f.gene, []).append(f)

    regions: Dict[Tuple[str, str], List[Tuple[int, int]]] = {}
    for gene, rows in by_gene.items():
        genes = [
            (*_closed_range(r.interval), r.interval.start.contig)
            for r in rows
            if r.feature == "gene"
        ]
        chosen = []
        for feature in ["CDS", "UTR", "exon"]:
            chosen = [r.interval for r in rows if r.feature == feature]
            if chosen:
                break
        ranges: Dict[str, List[Tuple[int, int]]] = {}
        for interval in chosen:
            first, last = _closed_range(interval)
            first, last = first - exon_padding_bp, last + exon_padding_bp
            contig = interval.start.contig
            for gene_first, gene_last, gene_contig in genes:
                lo, hi = max(first, gene_first), min(last, gene_last)
                if gene_contig == contig and lo <= hi:
                    ranges.setdefault(contig, []).append((lo, hi))
        for contig, spans in ranges.items():
            merged: List[Tuple[int, int]] = []
            for lo, hi in sorted(spans):
                if merged and lo <= merged[-1][1] + 1:
                    merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
                else:
                    merged.append((lo, hi))
            regions[(gene, contig)] = merged

    return regions


def filter_by_gene_symbols(
    genes: List[str], exon_padding_bp: int = 75, **kwargs
) -> hl.Table:
    """
    Filter variants to several genes, as filter_by_gene_symbol does for one.

    Each gene keeps the variants in its GENCODE gene interval that lie in or within
    `exon_padding_bp` of its CDS, else UTR, else exons, matching the gnomAD browser's
    gene pages. The result has a `gene_symbols` field: the GENCODE symbols of the
    requested genes whose variants include the row (usually one).

    Gene symbols are matched in any case ("c1orf112" finds C1orf112), and
    `gene_symbols` gives them as GENCODE writes them.

    :param genes: Gencode gene symbols.
    :param exon_padding_bp: Number of base pairs to pad the features. Default is 75bp.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with the variants in the genes and a `gene_symbols` field.
    """
    if not genes:
        raise ValueError("`genes` must list at least one gene symbol.")

    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)
    build = get_reference_genome(ht.locus).name

    regions = _gene_ranges(ht, genes, exon_padding_bp)
    if not regions:
        raise ValueError(f"No intervals match the gene symbols {', '.join(genes)}")

    def interval(contig: str, first: int, last: int) -> hl.Interval:
        return hl.Interval(
            hl.Locus(contig, first, build),
            hl.Locus(contig, last, build),
            includes_end=True,
        )

    ht = _filter_to_ranges(ht, _by_contig(regions))

    # Name the genes of each variant: first by each gene's span, then its regions.
    interval_type = hl.tinterval(hl.tlocus(build))
    by_gene = hl.literal(
        [
            hl.Struct(
                gene=gene,
                span=interval(contig, spans[0][0], spans[-1][1]),
                parts=[interval(contig, first, last) for first, last in spans],
            )
            for (gene, contig), spans in regions.items()
        ],
        dtype=hl.tarray(
            hl.tstruct(gene=hl.tstr, span=interval_type, parts=hl.tarray(interval_type))
        ),
    )
    in_gene = by_gene.filter(lambda g: g.span.contains(ht.locus)).filter(
        lambda g: g.parts.any(lambda p: p.contains(ht.locus))
    )

    return ht.annotate(gene_symbols=hl.sorted(hl.set(in_gene.map(lambda g: g.gene))))


def get_age_distribution(
    variant: Optional[str] = None,
    contig: Optional[str] = None,
    position: Optional[int] = None,
    ref: Optional[str] = None,
    alt: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Get the age distribution of a variant.

    The ages of all samples, to compare with, stay in the Table's globals
    (`age_distribution`; on the joint Table, in `joint_globals`, `exomes_globals`,
    and `genomes_globals`).

    :param variant: Variant string in the format "chr12-235245-A-C" or
        "chr12:235245:A:C". If provided, `contig`, `position`, `ref`, and `alt` are
        ignored.
    :param contig: Chromosome of the variant. Required if `variant` is not provided.
    :param position: Variant position. Required if `variant` is not provided.
    :param ref: Reference allele. Required if `variant` is not provided.
    :param alt: Alternate allele. Required if `variant` is not provided.
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with the age distribution of the variant's carriers (on the joint
        Table, for joint, exomes, and genomes).
    """
    # Load the Hail Table if not provided.
    ht = get_single_variant(variant, contig, position, ref, alt, **kwargs)

    # Age distribution is stored in different structure in different releases.
    # Check to see if 'histograms' annotation exists (structure for v4).
    if "histograms" in ht.row:
        ht = ht.select(age_distributions=ht.histograms.age_hists)
    elif "exomes" in ht.row and "genomes" in ht.row:
        # If 'histograms' annotation does not exist, check `data_type`.
        joint = (
            {"joint_age_distributions": ht.joint.histograms.age_hists}
            if "joint" in ht.row
            else {}
        )
        ht = ht.select(
            **joint,
            exomes_age_distributions=ht.exomes.histograms.age_hists,
            genomes_age_distributions=ht.genomes.histograms.age_hists,
        )
    else:
        raise ValueError(
            "The age distribution is not available for this dataset. Please check the "
            "selected dataset and try again."
        )

    return ht
