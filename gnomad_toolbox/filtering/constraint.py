"""Functions to filter gnomAD sites HT by constraint metrics."""

import os
import re
from statistics import median
from typing import Dict, List, Optional, Union

import hail as hl
from scipy.stats import fisher_exact, gamma, mannwhitneyu

from gnomad_toolbox.filtering.coverage import _allele_number_fields
from gnomad_toolbox.filtering.variant import _filter_to_ranges, _interval_ranges
from gnomad_toolbox.filtering.vep import (
    filter_to_high_confidence_loftee,
    get_gene_intervals,
)
from gnomad_toolbox.load_data import (
    CONSTRAINT_DATA,
    _get_dataset,
    _read_cached_table,
    _require_fields,
    get_compatible_dataset_versions,
)

# Metrics with observed and expected counts: pLoF, missense, and synonymous.
CONSTRAINT_METRICS = ("lof", "mis", "syn")
# Observed and expected counts by genetic ancestry group at each downsampling, left
# out of the one-row-per-gene Table (they are most of the constraint Table's size).
DOWNSAMPLING_FIELDS = ("gen_anc_obs", "gen_anc_exp")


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
    return ht.annotate(AN_percent=_allele_number_fields(ht)["AN_percent"])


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


def _one_row_per_gene(ht: hl.Table) -> hl.Table:
    """
    Keep each gene's Ensembl MANE Select transcript, else its canonical transcript.

    Each gene ID has exactly one such row in constraint v4.1 and v4.1.2.

    :param ht: Constraint Table.
    :return: Table with one row per gene, without the downsampling counts.
    """
    _require_fields(
        ht, "get_all_gene_constraint", ["transcript", "canonical", "mane_select"]
    )
    ht = ht.filter(ht.transcript.startswith("ENST") & (ht.mane_select | ht.canonical))
    metrics = [
        name
        for name, dtype in ht.row_value.dtype.items()
        if isinstance(dtype, hl.tstruct) and set(DOWNSAMPLING_FIELDS) <= set(dtype)
    ]

    return ht.annotate(**{m: ht[m].drop(*DOWNSAMPLING_FIELDS) for m in metrics})


def get_all_gene_constraint(
    version: Optional[str] = None,
    constraint_ht: Optional[hl.Table] = None,
) -> hl.Table:
    """
    Get the constraint metrics of every gene, one row per gene.

    Each gene's row is its Ensembl MANE Select transcript, else its canonical
    transcript, as on the gnomAD browser: 20,076 genes in constraint v4.1.2 (560 with
    no gene symbol), 18,256 of them with a LOEUF. The fields are those of
    :func:`get_gene_constraint`, without the observed and expected counts by genetic
    ancestry group at each downsampling (`gen_anc_obs`, `gen_anc_exp`), which are most
    of the Table's size.

    The first call reads the constraint Table (about 30 seconds) and keeps the rows in
    ``constraint/<version>.genes.ht`` under :func:`gnomad_toolbox.load_data.cache_dir`;
    later calls read that local copy in about a second. On a cluster, where Hail's
    writes do not reach this machine's disk, every call reads the constraint Table.

    :param version: Optional gnomAD dataset version. If not provided, uses the gnomAD
        session version. The constraint version compatible with it is loaded.
    :param constraint_ht: Optional constraint Hail Table to take the rows from, instead
        of the cached release rows.
    :return: Table with one row per gene, keyed like the constraint Table.
    """
    if constraint_ht is not None:
        return _one_row_per_gene(constraint_ht)
    constraint_version = get_compatible_dataset_versions("constraint", version)

    return _read_cached_table(
        os.path.join("constraint", f"{constraint_version}.genes.ht"),
        lambda: _one_row_per_gene(
            _get_dataset(dataset="constraint", version=constraint_version)
        ),
    )


def filter_by_constraint(
    max_loeuf: Optional[float] = None,
    loeuf_decile: Optional[Union[int, List[int]]] = None,
    min_pli: Optional[float] = None,
    min_mis_z: Optional[float] = None,
    exclude_flagged: bool = True,
    version: Optional[str] = None,
    ht: Optional[hl.Table] = None,
) -> hl.Table:
    """
    Filter genes by their constraint metrics (LOEUF, pLI, missense Z).

    Keeps the genes that reach every cutoff given. A gene with no value for a metric
    that has a cutoff is dropped. Common cutoffs:

        - The most constrained 10% of genes: ``loeuf_decile=0`` (LOEUF up to 0.36 in
          constraint v4.1.2). Deciles run from 0 (most constrained) to 9.
        - Intolerant of loss of function by pLI: ``min_pli=0.9``.
        - Constrained for missense variants: ``min_mis_z=3.09``.

    Use the decile, not the release's ``loeuf_percentile_thresholds`` global: in
    v4.1.2 its decile cutoffs put 869 genes one decile off.

    :param max_loeuf: Keep genes with a LOEUF (`lof.oe_ci.upper`) of at most this.
    :param loeuf_decile: Keep genes in this LOEUF decile, or in these deciles
        (`lof.oe_ci.upper_bin_decile`; 0 is the most constrained 10%).
    :param min_pli: Keep genes with a pLI (`lof.pLI`) of at least this.
    :param min_mis_z: Keep genes with a missense Z score (`mis.z_score`) of at least
        this.
    :param exclude_flagged: Whether to drop genes with `constraint_flags` (too few
        expected variants, or outlier counts), whose metrics should not be
        interpreted. Default is True.
    :param version: Optional gnomAD dataset version. If not provided, uses the gnomAD
        session version. The constraint version compatible with it is used.
    :param ht: Optional Table to filter, e.g. from :func:`get_gene_constraint`. If not
        provided, uses :func:`get_all_gene_constraint` (one row per gene).
    :return: Table with the genes that pass.
    """
    deciles = [loeuf_decile] if isinstance(loeuf_decile, int) else loeuf_decile
    if deciles is not None and (
        not isinstance(deciles, (list, tuple, set))
        or not deciles
        or any(not isinstance(d, int) or not 0 <= d <= 9 for d in deciles)
    ):
        raise ValueError(
            "loeuf_decile must be a decile from 0 (most constrained) to 9, or a list "
            "of them."
        )
    if min_pli is not None and not 0 <= min_pli <= 1:
        raise ValueError("min_pli must be between 0 and 1.")
    if ht is None:
        ht = get_all_gene_constraint(version)

    tests = []
    if max_loeuf is not None:
        tests.append(ht.lof.oe_ci.upper <= max_loeuf)
    if deciles is not None:
        tests.append(hl.literal(set(deciles)).contains(ht.lof.oe_ci.upper_bin_decile))
    if min_pli is not None:
        tests.append(ht.lof.pLI >= min_pli)
    if min_mis_z is not None:
        tests.append(ht.mis.z_score >= min_mis_z)
    if exclude_flagged:
        tests.append(hl.len(ht.constraint_flags) == 0)
    if not tests:
        return ht
    keep = tests[0]
    for test in tests[1:]:
        keep = keep & test

    return ht.filter(keep)


def _gene_keys(genes: Union[str, List[str]]) -> Dict[str, str]:
    """
    Map each gene to the constraint Table value it matches: symbol or gene ID.

    :param genes: Gene symbols in any case, or Ensembl gene IDs (with or without
        version).
    :return: Dict from each gene as given to its symbol or ID, e.g. {"pcsk9": "PCSK9",
        "ENSG00000169174.10": "ENSG00000169174"}.
    """
    genes = [genes] if isinstance(genes, str) else list(genes)
    return {
        g: (
            g.strip().split(".")[0].upper()
            if g.strip().upper().startswith("ENSG")
            else _gene_symbol_case(g)
        )
        for g in genes
    }


def _pooled_oe(obs: int, exp: float) -> hl.Struct:
    """
    Compute an observed / expected ratio and its 90% confidence interval.

    The interval is the 5th and 95th percentiles of a gamma distribution with shape
    obs + 1 and rate exp (the Poisson likelihood of the ratio); for one gene's
    pLoFs, the 95th percentile is the gene's LOEUF in the release.

    :param obs: Observed count.
    :param exp: Expected count.
    :return: Struct with obs, exp, oe, oe_ci_lower, and oe_ci_upper (missing if
        nothing is expected).
    """
    if exp <= 0:
        return hl.Struct(obs=obs, exp=exp, oe=None, oe_ci_lower=None, oe_ci_upper=None)
    return hl.Struct(
        obs=obs,
        exp=exp,
        oe=obs / exp,
        oe_ci_lower=float(gamma.ppf(0.05, obs + 1, scale=1 / exp)),
        oe_ci_upper=float(gamma.ppf(0.95, obs + 1, scale=1 / exp)),
    )


def _gene_list_stats(
    rows: List[hl.Struct],
    genes: Union[str, List[str]],
    background: Optional[List[str]],
    exclude_flagged: bool,
) -> hl.Struct:
    """
    Summarize the constraint of a list of genes against a background (see below).

    :param rows: One row per gene, with gene, gene_id, constraint_flags, loeuf,
        loeuf_decile, and {lof,mis,syn}_{obs,exp}.
    :param genes: Gene symbols or Ensembl gene IDs.
    :param background: Background genes, or None for all genes not in `genes`.
    :param exclude_flagged: Whether to leave out genes with constraint flags.
    :return: The summary of :func:`summarize_gene_list_constraint`.
    """
    wanted = _gene_keys(genes)
    keys = set(wanted.values())
    listed = [r for r in rows if r.gene in keys or r.gene_id in keys]
    others = [r for r in rows if not (r.gene in keys or r.gene_id in keys)]
    found = {r.gene for r in listed} | {r.gene_id for r in listed}
    background_not_found = []
    if background is not None:
        given = _gene_keys(background)
        keep = set(given.values())
        others = [r for r in others if r.gene in keep or r.gene_id in keep]
        in_table = {r.gene for r in others} | {r.gene_id for r in others} | found
        background_not_found = [g for g, k in given.items() if k not in in_table]
    flagged = sorted(r.gene or r.gene_id for r in listed if r.constraint_flags)
    if exclude_flagged:
        listed = [r for r in listed if not r.constraint_flags]
        others = [r for r in others if not r.constraint_flags]

    pooled = {
        m: _pooled_oe(
            sum(r[f"{m}_obs"] or 0 for r in listed if r[f"{m}_exp"] is not None),
            sum(r[f"{m}_exp"] or 0 for r in listed),
        )
        for m in CONSTRAINT_METRICS
    }
    a = [r for r in listed if r.loeuf is not None]
    b = [r for r in others if r.loeuf is not None]
    top_a = sum(r.loeuf_decile == 0 for r in a)
    top_b = sum(r.loeuf_decile == 0 for r in b)
    tests = hl.Struct(top_decile_odds_ratio=None, top_decile_p=None, loeuf_p=None)
    if a and b:
        fisher = fisher_exact([[top_a, len(a) - top_a], [top_b, len(b) - top_b]])
        tests = hl.Struct(
            top_decile_odds_ratio=float(fisher.statistic),
            top_decile_p=float(fisher.pvalue),
            loeuf_p=float(
                mannwhitneyu([r.loeuf for r in a], [r.loeuf for r in b]).pvalue
            ),
        )

    return hl.Struct(
        n_genes=len(listed),
        genes_not_found=[g for g, k in wanted.items() if k not in found],
        flagged_genes=flagged,
        flagged_genes_excluded=exclude_flagged,
        n_background_genes=len(others),
        background_genes_not_found=background_not_found,
        pooled=hl.Struct(**pooled),
        loeuf=hl.Struct(
            n_genes=len(a),
            median=median(r.loeuf for r in a) if a else None,
            n_top_decile=top_a,
            fraction_top_decile=top_a / len(a) if a else None,
            background_n_genes=len(b),
            background_median=median(r.loeuf for r in b) if b else None,
            background_fraction_top_decile=top_b / len(b) if b else None,
            **tests,
        ),
    )


def summarize_gene_list_constraint(
    genes: Union[str, List[str]],
    background: Optional[List[str]] = None,
    exclude_flagged: bool = True,
    version: Optional[str] = None,
    ht: Optional[hl.Table] = None,
) -> hl.Struct:
    """
    Summarize how constrained a list of genes is, compared with other genes.

    Uses each gene's row from :func:`get_all_gene_constraint` (MANE Select, else
    canonical transcript). Genes are matched by symbol (any case) or Ensembl gene ID.
    Returns a Struct with:

        - `n_genes`, `genes_not_found`, `flagged_genes` (genes with
          `constraint_flags`, left out when `exclude_flagged`),
          `n_background_genes`, and `background_genes_not_found`.
        - `pooled`: for pLoF (`lof`), missense (`mis`), and synonymous (`syn`)
          variants, the observed and expected counts summed over the genes, their
          ratio (`oe`), and its 90% confidence interval (`oe_ci_lower`,
          `oe_ci_upper`), computed as the release computes one gene's (so
          `pooled.lof.oe_ci_upper` is the LOEUF of the genes taken together).
        - `loeuf`: the median LOEUF and the number and fraction of genes in the most
          constrained LOEUF decile (decile 0), for the genes and for the background;
          the odds ratio and two-sided p-value of Fisher's exact test for decile 0
          (`top_decile_odds_ratio`, `top_decile_p`; the odds ratio is infinite, or
          null in JSON, when every gene is in decile 0 or no background gene is);
          and the two-sided p-value of the Mann-Whitney U test comparing the genes'
          LOEUF with the background's (`loeuf_p`). Genes without a LOEUF are left
          out of these.

    The data are read into Python once (about 20,000 rows, a second from the local
    copy), and the statistics are computed with scipy.

    :param genes: Gene symbols in any case, or Ensembl gene IDs.
    :param background: Optional genes to compare with. If not provided, all other
        genes are the background. Genes in `genes` are never in the background.
    :param exclude_flagged: Whether to leave out genes with `constraint_flags`, whose
        metrics should not be interpreted, from the genes and the background. Default
        is True.
    :param version: Optional gnomAD dataset version. If not provided, uses the gnomAD
        session version. The constraint version compatible with it is used.
    :param ht: Optional Table with one row per gene, such as from
        :func:`get_all_gene_constraint`. If not provided, that Table is used.
    :return: Struct with the summary.
    """
    if not genes:
        raise ValueError("genes must list at least one gene.")
    if ht is None:
        ht = get_all_gene_constraint(version)
    if background is not None:
        # Read only the rows needed.
        keys = set(_gene_keys(genes).values()) | set(_gene_keys(background).values())
        ht = ht.filter(
            hl.literal(keys).contains(ht.gene) | hl.literal(keys).contains(ht.gene_id)
        )
    ht = ht.select(
        "constraint_flags",
        loeuf=ht.lof.oe_ci.upper,
        loeuf_decile=ht.lof.oe_ci.upper_bin_decile,
        **{f"{m}_{f}": ht[m][f] for m in CONSTRAINT_METRICS for f in ("obs", "exp")},
    )

    return _gene_list_stats(ht.collect(), genes, background, exclude_flagged)


# noqa: D104, D100
