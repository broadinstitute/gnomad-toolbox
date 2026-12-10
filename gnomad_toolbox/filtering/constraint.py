"""Functions to filter gnomAD sites HT by constraint metrics."""

import re
from typing import List, Optional, Union

import hail as hl

from gnomad_toolbox.filtering.variant import _filter_to_ranges, _interval_ranges
from gnomad_toolbox.filtering.vep import (
    filter_to_high_confidence_loftee,
    get_gene_intervals,
)
from gnomad_toolbox.load_data import (
    CONSTRAINT_DATA,
    _get_dataset,
    get_compatible_dataset_versions,
)


def get_observed_plofs_for_gene_constraint(
    gene_symbol: str,
    version: str = None,
    variant_ht: hl.Table = None,
    coverage_ht: hl.Table = None,
) -> hl.Table:
    """
    Filter to observed pLoF variants used for gene constraint metrics.

    The pLOF variant count displayed on the browser meets the following requirements:

        - PASS variant QC
        - SNV
        - Allele frequency ≤ 0.1%
        - High-confidence LOFTEE in the MANE Select or Canonical transcript
        - ≥ a specified exome coverage threshold (depends on the version). From
          v4.1.1, coverage is the percent of possible alleles called (AN_percent),
          computed from the all sites allele number Table.

    .. note::
        This function uses the default GENCODE version for versions starting with gnomAD v4.1.1,
        as constraint metrics were only calculated using the default GENCODE version.

    :param gene_symbol: Gene symbol.
    :param version: Optional gnomAD dataset version. If not provided, uses the gnomAD
        session version.
    :param variant_ht: Optional Hail Table with variants. If not provided, uses the
        exome variant Table for the gnomAD session version.
    :param coverage_ht: Optional Hail Table with exome coverage data: the all sites
        allele number Table for versions that use AN_percent (v4.1.1), else the
        coverage Table. If not provided, uses the one compatible with the version.
    :return: Table with pLoF variants.
    """
    if variant_ht is not None and coverage_ht is None:
        raise ValueError("Variant Hail Table provided without coverage Hail Table.")

    if coverage_ht is not None and variant_ht is None:
        raise ValueError("Coverage Hail Table provided without variant Hail Table.")

    # Load the variant exomes Hail Table if not provided.
    variant_ht = _get_dataset(
        dataset="variant",
        ht=variant_ht,
        data_type="exomes",
        version=version,
    )

    # Determine constraint filters.
    constraint_version = get_compatible_dataset_versions("constraint", version)
    constraint_info = CONSTRAINT_DATA[constraint_version]
    cov_field = constraint_info["exome_coverage_field"]
    cov_cutoff = constraint_info["exome_coverage_cutoff"]
    af_cutoff = constraint_info["af_cutoff"]

    # AN_percent comes from the all sites allele number Table; other coverage fields
    # are in the coverage Table. Load the one compatible with the variant version if
    # not provided.
    cov_dataset = "all_sites_an" if cov_field == "AN_percent" else "coverage"
    coverage_ht = _get_dataset(
        dataset=cov_dataset,
        ht=coverage_ht,
        data_type="exomes",
        version=get_compatible_dataset_versions(cov_dataset, version, "exomes"),
    )

    # Get gene intervals and filter tables.
    # Always use the default GENCODE version for constraint analysis.
    gencode_version = get_compatible_dataset_versions("gencode", version)
    ranges = _interval_ranges(
        get_gene_intervals(gene_symbol, gencode_version=gencode_version)
    )
    variant_ht = _filter_to_ranges(variant_ht, ranges)
    coverage_ht = _filter_to_ranges(coverage_ht, ranges)
    if cov_field == "AN_percent":
        coverage_ht = annotate_an_percent(coverage_ht)

    # Annotate the exome coverage.
    variant_ht = variant_ht.annotate(
        exome_coverage=coverage_ht[variant_ht.locus][cov_field]
    )

    # Apply constraint filters.
    variant_ht = variant_ht.filter(
        (hl.len(variant_ht.filters) == 0)
        & (hl.is_snp(variant_ht.alleles[0], variant_ht.alleles[1]))
        & (variant_ht.freq[0].AF <= af_cutoff)
        & (variant_ht.exome_coverage >= cov_cutoff)
    )

    # Filter to high-confidence LOFTEE variants.
    variant_ht = filter_to_high_confidence_loftee(
        gene_symbol=gene_symbol,
        ht=variant_ht,
        canonical_only=True,
        version=version,
    )

    return variant_ht


def annotate_an_percent(ht: hl.Table) -> hl.Table:
    """
    Annotate the percent of possible alleles called (AN_percent) at each site.

    This is the exome coverage metric of gnomAD constraint v4.1.1 and v4.1.2: the adj
    allele number divided by the number of alleles possible at the site, times 100 and
    truncated to an integer. The possible alleles are 2 per sample, except outside the
    pseudoautosomal regions: 2 per XX and 1 per XY sample on chrX, and 1 per XY sample
    on chrY.

    :param ht: All sites allele number Table, with an ``AN`` array indexed like the
        ``strata_meta`` global and the ``strata_sample_count`` global.
    :return: Table with ``AN_percent`` added.
    """
    # One evaluation for both globals.
    meta, sample_count = hl.eval(hl.tuple([ht.strata_meta, ht.strata_sample_count]))
    adj_idx = meta.index({"group": "adj"})
    n_xx = sample_count[meta.index({"group": "adj", "sex": "XX"})]
    n_xy = sample_count[meta.index({"group": "adj", "sex": "XY"})]
    possible_an = (
        hl.case()
        .when(ht.locus.in_x_nonpar(), 2 * n_xx + n_xy)
        .when(ht.locus.in_y_nonpar(), n_xy)
        .default(2 * sample_count[adj_idx])
    )

    return ht.annotate(AN_percent=hl.int(ht.AN[adj_idx] / possible_an * 100))


def _gene_symbol_case(symbol: str) -> str:
    """
    Write a gene symbol in the case of the constraint Table's `gene` field.

    Symbols are upper case, except "orf" in the names of open reading frames (e.g.
    C1orf112, HSPB2-C11orf52). This gives the case of every gene in constraint v4.1.2.

    :param symbol: Gene symbol in any case, e.g. "pcsk9" or "C1ORF112".
    :return: Symbol, e.g. "PCSK9" or "C1orf112".
    """
    return re.sub(r"(C\d+|CX|CY)ORF(\d+)", r"\1orf\2", symbol.strip().upper())


def get_gene_constraint(
    gene_symbol: Union[str, List[str]],
    transcript: Optional[str] = None,
    mane_select_or_canonical_only: bool = True,
    ensembl_only: bool = True,
    version: Optional[str] = None,
    constraint_ht: Optional[hl.Table] = None,
) -> hl.Table:
    """
    Get the gene constraint metrics (pLI, LOEUF, missense Z, obs/exp) for gene(s).

    The constraint Table has one row per gene and transcript, for both Ensembl and
    RefSeq transcripts. By default this keeps the Ensembl MANE Select and canonical
    transcripts, which are the transcripts the gnomAD browser shows constraint for
    (MANE Select first, then canonical).

    Key metrics in the returned rows:

        - LOEUF: `lof.oe_ci.upper` (percentile in `lof.oe_ci.upper_bin_percentile`)
        - pLI: `lof.pLI`
        - Missense Z: `mis.z_score`
        - Observed / expected: `{lof,mis,syn}.obs`, `.exp`, `.oe`
        - Flags: `constraint_flags` (do not interpret flagged transcripts)

    :param gene_symbol: Gene symbol in any case (e.g. "PCSK9" or "pcsk9"), or a list
        of them.
    :param transcript: Optional Ensembl transcript ID (without version) to keep
        instead of the MANE Select and canonical transcripts; one gene only.
    :param mane_select_or_canonical_only: Whether to keep only the MANE Select and
        canonical transcripts when `transcript` is not given. Default is True.
    :param ensembl_only: Whether to keep only Ensembl (ENST) transcripts, dropping the
        RefSeq rows. Default is True.
    :param version: Optional gnomAD dataset version. If not provided, uses the gnomAD
        session version. The constraint version compatible with it is loaded.
    :param constraint_ht: Optional constraint Hail Table. If not provided, the
        constraint Table compatible with `version` is loaded.
    :return: Constraint Table filtered to the gene(s).
    """
    if not isinstance(gene_symbol, str) and transcript:
        raise ValueError("`transcript` applies to one gene, not a list.")
    constraint_version = get_compatible_dataset_versions("constraint", version)
    ht = _get_dataset(
        dataset="constraint", ht=constraint_ht, version=constraint_version
    )
    # The exact symbol lets Hail read only the gene's rows (the table is keyed by
    # gene first).
    if isinstance(gene_symbol, str):
        ht = ht.filter(ht.gene == _gene_symbol_case(gene_symbol))
    else:
        symbols = {_gene_symbol_case(g) for g in gene_symbol}
        ht = ht.filter(hl.literal(symbols).contains(ht.gene))
    if transcript:
        ht = ht.filter(ht.transcript == transcript.split(".")[0])
    elif mane_select_or_canonical_only:
        ht = ht.filter(ht.mane_select | ht.canonical)
    if ensembl_only:
        ht = ht.filter(ht.transcript.startswith("ENST"))

    return ht


# noqa: D104, D100
