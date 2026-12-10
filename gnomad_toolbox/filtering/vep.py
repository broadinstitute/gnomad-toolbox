"""Functions to filter gnomAD sites HT by VEP annotations."""

from typing import Dict, List, Optional, Tuple, Union

import hail as hl
from gnomad.utils.reference_genome import get_reference_genome
from gnomad.utils.vep import (
    LOF_CSQ_SET,
    filter_vep_transcript_csqs,
    filter_vep_transcript_csqs_expr,
    get_most_severe_consequence_expr,
)

from gnomad_toolbox.filtering.variant import _filter_to_ranges, _interval_ranges
from gnomad_toolbox.load_data import (
    RESOURCES_BY_BUILD,
    _get_dataset,
    _require_fields,
    get_compatible_dataset_versions,
    get_gencode_features,
)

# VEP gives a transcript's upstream and downstream consequences to variants up to
# this far from it.
VEP_DISTANCE_BP = 5000
# VEP consequences of the browser's consequence categories (see
# filter_by_consequence_category); any other consequence is "other".
PLOF_CSQS = sorted(LOF_CSQ_SET) + ["transcript_ablation"]
MISSENSE_CSQS = [
    "missense_variant",
    "inframe_insertion",
    "inframe_deletion",
    "stop_lost",
    "start_lost",
]
SYNONYMOUS_CSQS = ["synonymous_variant"]


def _gene_names_and_ranges(
    ht: hl.Table, genes: List[str], padding_bp: int = 0
) -> Tuple[List[str], Dict[str, List[Tuple[int, int]]]]:
    """
    Look up genes in the GENCODE version of a table's VEP annotations.

    :param ht: Table keyed by locus, annotated with VEP.
    :param genes: Gene symbols, in any case.
    :param padding_bp: Number of base pairs to add on each side of the genes.
    :return: The genes' GENCODE symbols (as VEP names them, e.g. "C1orf112"), and
        their padded closed position ranges by contig.
    """
    rg = get_reference_genome(ht.locus)
    version = RESOURCES_BY_BUILD[rg.name].reference_data.gencode.default_version
    features = [
        f for f in get_gencode_features(genes, version=version) if f.feature == "gene"
    ]
    ranges: Dict[str, List[Tuple[int, int]]] = {}
    for contig, spans in _interval_ranges([f.interval for f in features]).items():
        ranges[contig] = [
            (max(1, first - padding_bp), min(rg.lengths[contig], last + padding_bp))
            for first, last in spans
        ]
    return sorted({f.gene for f in features}), ranges


def filter_by_consequence_category(
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    pass_filters: bool = True,
    gene_symbol: Optional[Union[str, List[str]]] = None,
    **kwargs,
) -> hl.Table:
    """
    Filter gnomAD variants based on VEP consequence.

    https://gnomad.broadinstitute.org/help/consequence-category-filter

    The [VEP](https://useast.ensembl.org/info/docs/tools/vep/index.html) consequences included in each category are:

        pLoF:

            - transcript_ablation
            - splice_acceptor_variant
            - splice_donor_variant
            - stop_gained
            - frameshift_variant

        Missense / Inframe indel:

            - stop_lost
            - start_lost
            - inframe_insertion
            - inframe_deletion
            - missense_variant

        Synonymous:

            - synonymous_variant

        Other:

            - All other consequences not included in the above categories.

    A variant's category is that of its most severe consequence. Without
    `gene_symbol`, that is the most severe consequence in any transcript of any gene
    (`vep.most_severe_consequence`, which can also be regulatory or intergenic). With
    `gene_symbol`, it is the most severe consequence in the transcripts of the
    gene(s), as on the gnomAD browser's gene pages, and only variants up to 5 kb from
    the gene(s) are read (VEP's distance for upstream and downstream consequences).

    :param plof: Whether to include pLoF variants.
    :param missense: Whether to include missense variants.
    :param synonymous: Whether to include synonymous variants.
    :param other: Whether to include other variants.
    :param pass_filters: Boolean if the variants pass the filters.
    :param gene_symbol: Optional gene symbol (any case), or list of them, whose
        transcripts give each variant's category. Default is None (all transcripts).
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with variants with the specified consequences.
    """
    if not any([plof, missense, synonymous, other]):
        raise ValueError(
            "At least one of plof, missense, synonymous, or other must be True."
        )

    # Load the Hail Table if not provided
    ht = _get_dataset(dataset="variant", **kwargs)
    _require_fields(ht, "filter_by_consequence_category", ["vep", "filters"])

    lof_csqs = PLOF_CSQS
    missense_csqs = MISSENSE_CSQS
    synonymous_csqs = SYNONYMOUS_CSQS
    other_csqs = lof_csqs + missense_csqs + synonymous_csqs

    csqs = (
        (lof_csqs if plof else [])
        + (missense_csqs if missense else [])
        + (synonymous_csqs if synonymous else [])
    )

    filter_expr = None

    if gene_symbol is not None:
        genes = [gene_symbol] if isinstance(gene_symbol, str) else list(gene_symbol)
        names, ranges = _gene_names_and_ranges(ht, genes, VEP_DISTANCE_BP)
        ht = _filter_to_ranges(ht, ranges)
        in_genes = hl.literal(set(names), dtype=hl.tset(hl.tstr))
        most_severe = get_most_severe_consequence_expr(
            ht.vep.transcript_consequences.filter(
                lambda c: in_genes.contains(c.gene_symbol)
            ).flatmap(lambda c: c.consequence_terms)
        )
        if csqs:
            filter_expr = hl.literal(set(csqs)).contains(most_severe)
        if other:
            other_expr = hl.is_defined(most_severe) & ~hl.literal(
                set(other_csqs)
            ).contains(most_severe)
            filter_expr = (
                other_expr if filter_expr is None else (filter_expr | other_expr)
            )
        # A variant with no consequence in the genes is in no category.
        filter_expr = hl.coalesce(filter_expr, False)
    else:
        if csqs:
            filter_expr = filter_vep_transcript_csqs_expr(ht.vep, csqs=csqs)

        if other:
            other_expr = filter_vep_transcript_csqs_expr(
                ht.vep, csqs=other_csqs, keep_csqs=False
            )
            filter_expr = (
                other_expr if filter_expr is None else (filter_expr | other_expr)
            )

    if pass_filters:
        pass_expr = hl.len(ht.filters) == 0
        filter_expr = pass_expr if filter_expr is None else (filter_expr & pass_expr)

    return ht.filter(filter_expr)


def get_gene_intervals(
    gene_symbol: Union[str, List[str]],
    gencode_version: Optional[str] = None,
    use_latest: bool = False,
) -> List[hl.utils.Interval]:
    """
    Get the GENCODE genomic intervals for a given gene symbol.

    :param gene_symbol: Gene symbol, or a list of gene symbols.
    :param gencode_version: Optional GENCODE version. If not provided, uses the gencode
        version associated with the gnomAD session.
    :param use_latest: If True, use the latest GENCODE version when multiple versions
        are available (e.g., v49 instead of v39 for gnomAD v4.1.1). Only supported for
        versions starting at v4.1.1. Default is False.
    :return: List of GENCODE intervals for the specified gene.
    """
    if isinstance(gene_symbol, str):
        gene_symbol = gene_symbol.upper()
    else:
        gene_symbol = [g.upper() for g in gene_symbol]

    # GENCODE is read once per gene, then kept in a local cache.
    features = get_gencode_features(
        gene_symbol, version=gencode_version, use_latest=use_latest
    )
    intervals = [f.interval for f in features if f.feature == "gene"]

    if not intervals:
        raise ValueError(f"No interval found for gene: {gene_symbol}")

    return intervals


def filter_to_high_confidence_loftee(
    gene_symbol: Optional[Union[str, List[str]]] = None,
    no_lof_flags: bool = False,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    version: Optional[str] = None,
    use_latest: bool = False,
    **kwargs,
) -> hl.Table:
    """
    Filter gnomAD variants to high-confidence LOFTEE variants for a gene.

    :param gene_symbol: Optional gene symbol (any case), or list of gene symbols, to
        filter by.
    :param no_lof_flags: Whether to exclude variants with LOFTEE flags. Default is
        False.
    :param mane_select_only: Whether to include only MANE Select transcripts. Default
        is False.
    :param canonical_only: Whether to include only canonical transcripts. Default is
        False.
    :param version: Optional version of the dataset to use.
    :param use_latest: If True, use the latest GENCODE version when multiple versions
        are available (e.g., v49 instead of v39 for gnomAD v4.1.1). Only supported for
        versions starting at v4.1.1. Default is False.
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with high-confidence LOFTEE variants.
    """
    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", version=version, **kwargs)
    if isinstance(gene_symbol, str):
        gene_symbol = [gene_symbol]
    genes = [g.upper() for g in gene_symbol] if gene_symbol else None

    if genes:
        gencode_version = get_compatible_dataset_versions(
            "gencode", version, use_latest=use_latest
        )
        features = [
            f
            for f in get_gencode_features(genes, version=gencode_version)
            if f.feature == "gene"
        ]
        ht = _filter_to_ranges(ht, _interval_ranges([f.interval for f in features]))
        # VEP names genes as GENCODE does (e.g. "C1orf112"), whatever case was given.
        genes = sorted({f.gene for f in features}) or genes

    return filter_vep_transcript_csqs(
        ht,
        synonymous=False,
        canonical=canonical_only,
        mane_select=mane_select_only,
        genes=genes,
        match_by_gene_symbol=True,
        loftee_labels=["HC"],
        no_lof_flags=no_lof_flags,
    )
