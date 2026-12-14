"""Functions to filter gnomAD sites HT by VEP annotations."""

from typing import Callable, Dict, List, Optional, Sequence, Tuple, Union

import hail as hl
from gnomad.utils.reference_genome import get_reference_genome
from gnomad.utils.vep import (
    LOF_CSQ_SET,
    filter_vep_transcript_csqs,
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


def _vep_root(
    ht: hl.Table, function: str, use_latest: bool = False, also: Sequence[str] = ()
) -> str:
    """
    Name the VEP annotations a function reads, checking the table has them.

    :param ht: Variant Table.
    :param function: Name of the function, for the message.
    :param use_latest: Whether to read VEP 115 (vep115) instead of VEP 105 (vep).
    :param also: Other row fields the function reads, checked at the same time.
    :return: "vep115" or "vep".
    :raises ValueError: If the table lacks a field.
    """
    root = "vep115" if use_latest else "vep"
    if use_latest and root not in ht.row and "joint" not in ht.row:
        raise ValueError(
            f"{function}: use_latest=True reads VEP 115 (the vep115 field), which "
            "only the gnomAD v4.1.1 exomes and genomes tables have."
        )
    _require_fields(ht, function, [root, *also])
    return root


def _gencode_version(
    ht: hl.Table, use_latest: bool = False, version: Optional[str] = None
) -> str:
    """
    Name the GENCODE version of a table's VEP annotations.

    :param ht: Variant Table.
    :param use_latest: Whether the VEP annotations are VEP 115 (GENCODE v49) rather
        than the default (VEP 105, GENCODE v39, on GRCh38).
    :param version: gnomAD version of the table, for use_latest. Default is the
        session version.
    :return: e.g. "v39".
    """
    if use_latest:
        return get_compatible_dataset_versions("gencode", version, use_latest=True)
    rg = get_reference_genome(ht.locus)
    return RESOURCES_BY_BUILD[rg.name].reference_data.gencode.default_version


def _in_genes(
    names: Sequence[str],
) -> Callable[[hl.StructExpression], hl.BooleanExpression]:
    """
    Test whether a transcript consequence is in one of some genes.

    :param names: Gene symbols, as VEP names them.
    :return: Function of a transcript consequence, true when its gene_symbol is one
        of the names.
    """
    genes = hl.literal(set(names), dtype=hl.tset(hl.tstr))
    return lambda c: genes.contains(c.gene_symbol)


def _most_severe_consequence(
    vep: hl.StructExpression,
    in_gene: Optional[Callable[[hl.StructExpression], hl.BooleanExpression]] = None,
    mane_select_only: bool = False,
    canonical_only: bool = False,
) -> hl.StringExpression:
    """
    Get each variant's most severe consequence over some of its transcripts.

    :param vep: VEP annotations of the rows (ht.vep or ht.vep115).
    :param in_gene: Optional test of a transcript's gene: only transcripts it keeps
        count.
    :param mane_select_only: Whether only Ensembl MANE Select transcripts count.
    :param canonical_only: Whether only Ensembl canonical transcripts count.
    :return: The consequence term, missing when no transcript counts. With no
        options it is vep.most_severe_consequence: any transcript of any gene, or a
        regulatory or intergenic consequence.
    """
    if in_gene is None and not mane_select_only and not canonical_only:
        return vep.most_severe_consequence

    def counts(c: hl.StructExpression) -> hl.BooleanExpression:
        keep = hl.bool(True) if in_gene is None else in_gene(c)
        if mane_select_only or canonical_only:
            keep &= c.transcript_id.startswith("ENST")
        if mane_select_only:
            keep &= hl.is_defined(c.mane_select)
        if canonical_only:
            keep &= c.canonical == 1
        return keep

    return get_most_severe_consequence_expr(
        vep.transcript_consequences.filter(counts).flatmap(
            lambda c: c.consequence_terms
        )
    )


def _gene_names_and_ranges(
    ht: hl.Table,
    genes: List[str],
    padding_bp: int = 0,
    gencode_version: Optional[str] = None,
) -> Tuple[List[str], Dict[str, List[Tuple[int, int]]]]:
    """
    Look up genes in the GENCODE version of a table's VEP annotations.

    :param ht: Table keyed by locus, annotated with VEP.
    :param genes: Gene symbols, in any case.
    :param padding_bp: Number of base pairs to add on each side of the genes.
    :param gencode_version: GENCODE version, e.g. "v49" for VEP 115. Default is the
        version of the default VEP annotations (v39 on GRCh38).
    :return: The genes' GENCODE symbols (as VEP names them, e.g. "C1orf112"), and
        their padded closed position ranges by contig.
    """
    rg = get_reference_genome(ht.locus)
    version = gencode_version or _gencode_version(ht)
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
    mane_select_only: bool = False,
    canonical_only: bool = False,
    use_latest: bool = False,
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

    With `mane_select_only` or `canonical_only`, only the Ensembl MANE Select or
    canonical transcripts count (those of the gene(s), with `gene_symbol`), so a
    variant with no consequence in them is in no category.

    :param plof: Whether to include pLoF variants.
    :param missense: Whether to include missense variants.
    :param synonymous: Whether to include synonymous variants.
    :param other: Whether to include other variants.
    :param pass_filters: Boolean if the variants pass the filters.
    :param gene_symbol: Optional gene symbol (any case), or list of them, whose
        transcripts give each variant's category. Default is None (all transcripts).
    :param mane_select_only: Whether only Ensembl MANE Select transcripts give the
        category. Default is False.
    :param canonical_only: Whether only Ensembl canonical transcripts give the
        category. Default is False.
    :param use_latest: If True, read VEP 115 (`vep115`) and find the gene(s) in
        GENCODE v49, instead of VEP 105 (`vep`) and GENCODE v39. Only the v4.1.1
        exomes and genomes tables have VEP 115. Default is False.
    :param kwargs: Arguments to pass to `_get_dataset`.
    :return: Table with variants with the specified consequences.
    """
    if not any([plof, missense, synonymous, other]):
        raise ValueError(
            "At least one of plof, missense, synonymous, or other must be True."
        )

    # Load the Hail Table if not provided
    ht = _get_dataset(dataset="variant", **kwargs)
    root = _vep_root(ht, "filter_by_consequence_category", use_latest, ["filters"])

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
    in_gene = None
    if gene_symbol is not None:
        genes = [gene_symbol] if isinstance(gene_symbol, str) else list(gene_symbol)
        names, ranges = _gene_names_and_ranges(
            ht,
            genes,
            VEP_DISTANCE_BP,
            _gencode_version(ht, use_latest, kwargs.get("version")),
        )
        ht = _filter_to_ranges(ht, ranges)
        in_gene = _in_genes(names)

    most_severe = _most_severe_consequence(
        ht[root], in_gene, mane_select_only, canonical_only
    )
    if csqs:
        filter_expr = hl.literal(set(csqs)).contains(most_severe)
    if other:
        other_expr = hl.is_defined(most_severe) & ~hl.literal(set(other_csqs)).contains(
            most_severe
        )
        filter_expr = other_expr if filter_expr is None else (filter_expr | other_expr)
    # A variant with no consequence in the transcripts that count is in no category.
    filter_expr = hl.coalesce(filter_expr, False)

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
    :param use_latest: If True, read VEP 115 (`vep115`) and find the gene(s) in
        GENCODE v49, instead of VEP 105 (`vep`) and GENCODE v39. Only the v4.1.1
        exomes and genomes tables have VEP 115. Default is False.
    :param kwargs: Additional arguments to pass to `_get_dataset`.
    :return: Table with high-confidence LOFTEE variants.
    """
    # Load the Hail Table if not provided.
    ht = _get_dataset(dataset="variant", version=version, **kwargs)
    root = _vep_root(ht, "filter_to_high_confidence_loftee", use_latest)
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
        vep_root=root,
        synonymous=False,
        canonical=canonical_only,
        mane_select=mane_select_only,
        genes=genes,
        match_by_gene_symbol=True,
        loftee_labels=["HC"],
        no_lof_flags=no_lof_flags,
    )
