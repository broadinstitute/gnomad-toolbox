"""Functions to filter the gnomAD sites HT to a specific set of variants."""

from typing import Dict, List, Optional, Tuple, Union

import hail as hl
from gnomad.utils.filtering import filter_by_intervals as interval_filter
from gnomad.utils.filtering import filter_gencode_ht
from gnomad.utils.parse import parse_variant
from gnomad.utils.reference_genome import get_reference_genome

from gnomad_toolbox.load_data import _get_dataset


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

    # Filter to the variant of interest.
    ht = ht.filter(ht.alleles == variant.alleles)

    # Check if the variant exists.
    if ht.count() == 0:
        hl.utils.warning(
            f"No variant found at {hl.eval(variant.locus)} with alleles "
            f"{hl.eval(variant.alleles)}"
        )

    return ht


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
    ht = hl.filter_intervals(ht, intervals)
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

    :param gene: Gencode gene symbol.
    :param exon_padding_bp: Number of base pairs to pad the intervals. Default is 75bp.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with variants in the specified gene.
    """
    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)

    # The gnomAD browser will display variants in CDS regions if present, otherwise UTR,
    # and finally exons.
    feature_order = ["CDS", "UTR", "exon"]
    gencode_ht = filter_gencode_ht(
        reference_genome=get_reference_genome(ht.locus).name,
        feature=feature_order + ["gene"],
        genes=gene,
    )

    # The 75bp padding only applies to variants in the specified gene interval
    # (without padding), so we need to filter the gencode HT to only include the gene
    # of interest first.
    ht = filter_by_intervals(
        gencode_ht.filter(gencode_ht.feature == "gene").interval, ht=ht
    )

    for f in feature_order:
        filtered_gencode_ht = gencode_ht.filter(gencode_ht.feature == f)
        filter_count = filtered_gencode_ht.count()
        if filter_count > 0:
            break

    if filter_count == 0:
        raise ValueError(f"No intervals match the gene symbol {gene}")

    ht = filter_by_intervals(
        filtered_gencode_ht.interval, ht=ht, padding_bp=exon_padding_bp
    )

    return ht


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

    # Read only the variants' loci, then keep the matching alleles.
    ht = hl.filter_intervals(
        ht, [hl.Interval(v.locus, v.locus, includes_end=True) for v in parsed]
    )
    keys = hl.literal(parsed, dtype=hl.tarray(ht.key.dtype))

    return ht.filter(hl.set(keys).contains(ht.key))


def _closed_range(interval: hl.Interval) -> Tuple[int, int]:
    """
    Return the first and last position an interval of loci contains.

    :param interval: Interval of loci.
    :return: First and last position.
    """
    first = interval.start.position + (0 if interval.includes_start else 1)
    last = interval.end.position - (0 if interval.includes_end else 1)
    return first, last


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

    .. note::

        Gene symbols are matched in upper case (as filter_by_gene_symbol matches
        them), so symbols with lower-case letters in GENCODE, such as C1orf112, are
        not found.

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

    gencode_ht = filter_gencode_ht(
        reference_genome=build, feature=["CDS", "UTR", "exon", "gene"], genes=genes
    )
    features = gencode_ht.select(
        gene=gencode_ht.gene_name, feature=gencode_ht.feature
    ).collect()
    regions = _gene_regions(features, exon_padding_bp)
    if not regions:
        raise ValueError(f"No intervals match the gene symbols {', '.join(genes)}")

    def interval(contig: str, first: int, last: int) -> hl.Interval:
        return hl.Interval(
            hl.Locus(contig, first, build),
            hl.Locus(contig, last, build),
            includes_end=True,
        )

    ht = hl.filter_intervals(
        ht,
        [
            interval(contig, first, last)
            for (_, contig), spans in regions.items()
            for first, last in spans
        ],
    )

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

    :param variant: Variant string in the format "chr12-235245-A-C" or
        "chr12:235245:A:C". If provided, `contig`, `position`, `ref`, and `alt` are
        ignored.
    :param contig: Chromosome of the variant. Required if `variant` is not provided.
    :param position: Variant position. Required if `variant` is not provided.
    :param ref: Reference allele. Required if `variant` is not provided.
    :param alt: Alternate allele. Required if `variant` is not provided.
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with the age distribution of the variant.
    """
    # Load the Hail Table if not provided.
    ht = get_single_variant(variant, contig, position, ref, alt, **kwargs)

    # Age distribution is stored in different structure in different releases.
    # Check to see if 'histograms' annotation exists (structure for v4).
    if "histograms" in ht.row:
        ht = ht.select(age_distributions=ht.histograms.age_hists)
    elif "exomes" in ht.row and "genomes" in ht.row:
        # If 'histograms' annotation does not exist, check `data_type`.
        ht = ht.select(
            exomes_age_distributions=ht.exomes.histograms.age_hists,
            genomes_age_distributions=ht.genomes.histograms.age_hists,
        )
    else:
        raise ValueError(
            "The age distribution is not available for this dataset. Please check the "
            "selected dataset and try again."
        )

    return ht
