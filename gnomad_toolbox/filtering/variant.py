"""Functions to filter the gnomAD sites HT to a specific set of variants."""

import re
from typing import Dict, List, Optional, Tuple, Union

import hail as hl
from gnomad.utils.filtering import filter_by_intervals as interval_filter
from gnomad.utils.parse import parse_variant
from gnomad.utils.reference_genome import get_reference_genome

from gnomad_toolbox.load_data import (
    RESOURCES_BY_BUILD,
    _closed_range,
    _get_dataset,
    _require_fields,
    get_compatible_dataset_versions,
    get_gencode_features,
)

# Ranges closer together than this are read as one span. hl.filter_intervals looks
# up each interval in the table's index separately (about 3 requests to the bucket,
# most of a second); reading the rows of 20 kb of genome between two ranges takes
# about as long.
MAX_GAP_BP = 20_000
# Allele-specific site metrics behind the VQSR filter (see get_variant_qc).
QC_METRICS = [
    "AS_QD",
    "AS_FS",
    "AS_SOR",
    "AS_MQ",
    "AS_MQRankSum",
    "AS_ReadPosRankSum",
    "AS_pab_max",
]
# ClinVar review status, as written in the ClinVar VCF, to the review's gold stars.
CLINVAR_GOLD_STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
    "no_assertion_criteria_provided": 0,
    "no_assertion_provided": 0,
    "no_classification_provided": 0,
    "no_classification_for_the_single_variant": 0,
    "no_classifications_from_unflagged_records": 0,
    "no_interpretation_for_the_single_variant": 0,
}
# ClinVar classifications that start with pathogenic or likely pathogenic, e.g.
# "Pathogenic/Likely_pathogenic" or "Likely_pathogenic,_low_penetrance".
CLINVAR_PLP = "^(Pathogenic|Likely_pathogenic)([,/]|$)"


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
    ht: hl.Table,
    genes: List[str],
    exon_padding_bp: int,
    use_latest: bool = False,
    version: Optional[str] = None,
) -> Dict[Tuple[str, str], List[Tuple[int, int]]]:
    """
    Work out where the variants of genes lie, from GENCODE rows read once.

    The GENCODE version is the default one for the table's reference genome, or
    with `use_latest` the latest one paired with the gnomAD version.

    :param ht: Table the genes' variants are taken from.
    :param genes: Gencode gene symbols.
    :param exon_padding_bp: Number of base pairs to pad the features.
    :param use_latest: Whether to use the latest GENCODE version (v49 for v4.1.1).
    :param version: gnomAD version of the table, for use_latest. Default is the
        session version.
    :return: Merged, sorted closed position ranges for each gene and contig.
    """
    if use_latest:
        gencode = get_compatible_dataset_versions("gencode", version, use_latest=True)
    else:
        build = get_reference_genome(ht.locus).name
        gencode = RESOURCES_BY_BUILD[build].reference_data.gencode.default_version
    return _gene_regions(get_gencode_features(genes, version=gencode), exon_padding_bp)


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


def _grch38_contig(text: str) -> str:
    """
    Add the "chr" prefix of GRCh38 contigs to a contig or variant ID without it.

    The browser writes GRCh38 variants without it, e.g. "1-55051215-G-GA".

    :param text: Contig, or variant ID that starts with its contig.
    :return: The text with a GRCh38 contig name, e.g. "chr1-55051215-G-GA".
    """
    if text.lower().startswith("chr"):
        return text
    parts = re.split("([-:])", text, maxsplit=1)
    contig = parts[0].upper()
    return "chr" + ("M" if contig == "MT" else contig) + "".join(parts[1:])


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

    If the variant is not in the Table, the returned Table has no rows. On GRCh38
    Tables, contigs without "chr", as the browser writes them (e.g.
    "1-55051215-G-GA"), are read as GRCh38 contigs ("chr1").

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
    if build == "GRCh38":
        variant = variant and _grch38_contig(variant)
        contig = contig and _grch38_contig(str(contig))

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


def filter_by_gene_symbol(
    gene: str, exon_padding_bp: int = 75, use_latest: bool = False, **kwargs
) -> hl.Table:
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
    :param use_latest: If True, find the gene in GENCODE v49 (paired with VEP 115)
        instead of v39 (paired with VEP 105). Only supported from gnomAD v4.1.1.
        Default is False.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with variants in the specified gene.
    """
    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)

    # The gnomAD browser will display variants in CDS regions if present, otherwise UTR,
    # and finally exons, padded but kept within the gene's interval.
    regions = _gene_ranges(
        ht, [gene], exon_padding_bp, use_latest, kwargs.get("version")
    )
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
        "chr12:235245:A:C" ("chr" can be left out on GRCh38, as in get_single_variant).
    :param dataset: Dataset to read. Default is "variant".
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with the variants found.
    """
    if not variants:
        raise ValueError("`variants` must list at least one variant.")

    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset=dataset, **kwargs)
    build = get_reference_genome(ht.locus).name

    if build == "GRCh38":
        variants = [_grch38_contig(v) for v in variants]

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
    genes: List[str], exon_padding_bp: int = 75, use_latest: bool = False, **kwargs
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
    :param use_latest: If True, find the genes in GENCODE v49 (paired with VEP 115)
        instead of v39 (paired with VEP 105). Only supported from gnomAD v4.1.1.
        Default is False.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with the variants in the genes and a `gene_symbols` field.
    """
    if not genes:
        raise ValueError("`genes` must list at least one gene symbol.")

    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", **kwargs)
    build = get_reference_genome(ht.locus).name

    regions = _gene_ranges(
        ht, genes, exon_padding_bp, use_latest, kwargs.get("version")
    )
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


def filter_by_in_silico_predictors(
    min_revel: Optional[float] = None,
    min_cadd_phred: Optional[float] = None,
    min_spliceai: Optional[float] = None,
    min_pangolin: Optional[float] = None,
    min_phylop: Optional[float] = None,
    require_all: bool = True,
    **kwargs,
) -> hl.Table:
    """
    Keep variants whose in silico predictor scores reach the given cutoffs.

    The scores are in the Table's `in_silico_predictors` struct: REVEL (`revel_max`,
    the highest over transcripts; missense variants only), CADD (`cadd.phred`),
    SpliceAI (`spliceai_ds_max`, the highest delta score), Pangolin
    (`pangolin_largest_ds`, negative for a splice site loss, so its absolute value is
    compared), and phyloP (`phylop`). A variant without a score (e.g. no REVEL score
    for a variant that is not missense) does not reach that cutoff.

    For cutoffs calibrated for ACMG PP3 and BP4, see Pejaver et al. 2022 (REVEL, CADD,
    phyloP) and Walker et al. 2023 (SpliceAI).

    .. note::

        The joint Table has no in silico scores; use the exomes or genomes Table.

    :param min_revel: Optional smallest REVEL score to keep (inclusive).
    :param min_cadd_phred: Optional smallest CADD phred score to keep (inclusive).
    :param min_spliceai: Optional smallest SpliceAI delta score to keep (inclusive).
    :param min_pangolin: Optional smallest absolute Pangolin score to keep
        (inclusive).
    :param min_phylop: Optional smallest phyloP score to keep (inclusive).
    :param require_all: Whether a variant must reach every given cutoff (True, the
        default) or at least one (False).
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with the variants that reach the cutoffs.
    """
    ht = _get_dataset(dataset="variant", **kwargs)
    _require_fields(ht, "filter_by_in_silico_predictors", ["in_silico_predictors"])
    scores = ht.in_silico_predictors
    tests = [
        hl.or_else(score >= cutoff, False)
        for score, cutoff in [
            (scores.revel_max, min_revel),
            (scores.cadd.phred, min_cadd_phred),
            (scores.spliceai_ds_max, min_spliceai),
            (hl.abs(scores.pangolin_largest_ds), min_pangolin),
            (scores.phylop, min_phylop),
        ]
        if cutoff is not None
    ]
    if not tests:
        raise ValueError("Give at least one cutoff, e.g. min_revel=0.5.")
    keep = tests[0]
    for test in tests[1:]:
        keep = (keep & test) if require_all else (keep | test)

    return ht.filter(keep)


def get_variant_qc(variant: Optional[str] = None, **kwargs) -> hl.Table:
    """
    Get the evidence behind variants' QC filters.

    gnomAD v4 has three filters: AS_VQSR (the allele-specific VQSR score is below
    the cutoff for the variant's type), InbreedingCoeff (the inbreeding coefficient is
    below the cutoff: too many heterozygous carriers), and AC0 (no high-quality
    genotype carries the allele). Each row has the filters and the numbers behind
    them: `vqslod` with `vqslod_cutoff` (the SNV or indel cutoff of the Table's
    `filtering_model` global), `inbreeding_coeff` with `inbreeding_coeff_cutoff`, and
    `adj_AC`; the allele-specific site metrics that VQSR uses (`metrics`: QD, FS, SOR,
    MQ, MQRankSum, ReadPosRankSum, and pab_max, the highest p-value of an allele
    balance test in heterozygous carriers); `region_flags` (e.g. lcr, segdup); and the
    carriers' allele balance, genotype quality, and depth histograms (`ab_hist_alt`,
    `gq_hist_alt`, `dp_hist_alt`).

    .. note::

        For gnomAD v4 exomes and genomes. The joint Table has no site metrics; use
        the exomes or genomes Table.

    :param variant: Optional variant, e.g. "1-55051215-G-GA"; only its row is read,
        as with get_single_variant. Default is None (the rows of `ht`).
    :param kwargs: Arguments to pass to get_single_variant (with `variant`) or
        `_get_dataset`.
    :return: Table with the filters and the evidence behind them.
    """
    if variant:
        ht = get_single_variant(variant, **kwargs)
    else:
        ht = _get_dataset(dataset="variant", **kwargs)
    _require_fields(ht, "get_variant_qc", ["info", "filters", "freq"])
    # The cutoffs are globals; kept under other names so that rows can have them.
    ht = ht.annotate_globals(
        qc_cutoffs=hl.struct(
            snv=ht.filtering_model.snv_cutoff.min_score,
            indel=ht.filtering_model.indel_cutoff.min_score,
            inbreeding_coeff=ht.inbreeding_coeff_cutoff,
        )
    ).drop("inbreeding_coeff_cutoff")
    cutoffs = ht.qc_cutoffs
    snv = (hl.len(ht.alleles[0]) == 1) & (hl.len(ht.alleles[1]) == 1)
    hists = ht.histograms.qual_hists
    ht = ht.select(
        "filters",
        vqslod=ht.info.AS_VQSLOD,
        vqslod_cutoff=hl.if_else(snv, cutoffs.snv, cutoffs.indel),
        inbreeding_coeff=ht.info.inbreeding_coeff,
        inbreeding_coeff_cutoff=cutoffs.inbreeding_coeff,
        adj_AC=ht.freq[ht.freq_index_dict["adj"]].AC,
        metrics=ht.info.select(*QC_METRICS),
        region_flags=ht.region_flags,
        ab_hist_alt=hists.ab_hist_alt,
        gq_hist_alt=hists.gq_hist_alt,
        dp_hist_alt=hists.dp_hist_alt,
    )

    return ht.select_globals()


def annotate_clinvar(ht: hl.Table, version: Optional[str] = None) -> hl.Table:
    """
    Add each variant's ClinVar classification, from the ClinVar Table gnomAD hosts.

    Adds a `clinvar` struct, missing for variants not in ClinVar, with
    `variation_id`, `clinical_significance` (e.g. "Pathogenic/Likely_pathogenic"),
    `pathogenic_or_likely_pathogenic` (the classification starts with pathogenic or
    likely pathogenic; conflicting classifications are not), `review_status`,
    `gold_stars` (0 to 4, from the review status), and `conditions` (separated by
    "|").

    Only the ClinVar rows at the Table's variants are read: their positions are
    collected first (one Hail job), so use it on a Table narrowed to genes, regions,
    or variants, not on a whole release Table.

    :param ht: Table keyed by locus and alleles (GRCh38).
    :param version: ClinVar release, e.g. "20250504". Default is the one that goes
        with the session's gnomAD version.
    :return: Table with a `clinvar` field.
    """
    if get_reference_genome(ht.locus).name != "GRCh38":
        raise ValueError("annotate_clinvar needs a GRCh38 Table.")
    positions = ht.aggregate(
        hl.agg.collect_as_set(hl.tuple([ht.locus.contig, ht.locus.position]))
    )
    ranges: Dict[str, List[Tuple[int, int]]] = {}
    for contig, position in positions:
        ranges.setdefault(contig, []).append((position, position))
    clinvar = _get_dataset(dataset="clinvar", version=version)
    clinvar = _filter_to_ranges(clinvar, ranges) if ranges else clinvar.head(0)
    significance = hl.delimit(clinvar.info.CLNSIG, ",")
    review = hl.delimit(clinvar.info.CLNREVSTAT, ",")
    clinvar = clinvar.select(
        variation_id=clinvar.rsid,
        clinical_significance=significance,
        pathogenic_or_likely_pathogenic=significance.matches(CLINVAR_PLP),
        review_status=review,
        gold_stars=hl.literal(CLINVAR_GOLD_STARS).get(review),
        conditions=hl.delimit(clinvar.info.CLNDN, ","),
    )

    return ht.annotate(clinvar=clinvar.select_globals()[ht.key])
