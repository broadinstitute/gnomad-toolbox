"""Functions for the gnomAD coverage and all sites allele number Tables."""

import re
from typing import Dict, List, Optional, Tuple, Union

import hail as hl
from gnomad.utils.reference_genome import get_reference_genome

from gnomad_toolbox.filtering.variant import (
    _filter_to_ranges,
    _gene_ranges,
    _grch38_contig,
    filter_by_gene_symbols,
    get_variants,
)
from gnomad_toolbox.load_data import _get_dataset, _require_fields

# Exome capture and calling region flags of the exomes all sites allele number Table.
EXOME_REGION_FLAGS = [
    "outside_broad_capture_region",
    "outside_ukb_capture_region",
    "outside_broad_calling_region",
    "outside_ukb_calling_region",
]
# Depths N of the coverage Tables' over_N fields (fraction of samples with depth >= N).
COVERAGE_DEPTHS = [1, 5, 10, 15, 20, 25, 30, 50, 100]


def _allele_number_fields(
    ht: hl.Table, gen_anc: Optional[str] = None
) -> Dict[str, hl.Expression]:
    """
    Get the adj allele numbers at each base and the percent of possible alleles called.

    The possible alleles are 2 per sample, except outside the pseudoautosomal regions:
    2 per XX and 1 per XY sample on chrX, and 1 per XY sample on chrY.

    :param ht: All sites allele number Table, with an ``AN`` array indexed like the
        ``strata_meta`` global and the ``strata_sample_count`` global.
    :param gen_anc: Optional genetic ancestry group, e.g. 'afr'. Default is None (all
        samples).
    :return: AN, AN_XX, AN_XY, possible_AN, and AN_percent (truncated to an integer).
    """
    # One evaluation for both globals.
    meta, counts = hl.eval(hl.tuple([ht.strata_meta, ht.strata_sample_count]))
    group = {"group": "adj", **({"gen_anc": gen_anc.lower()} if gen_anc else {})}

    def index(sex: Optional[str] = None) -> int:
        wanted = {**group, **({"sex": sex} if sex else {})}
        if wanted not in meta:
            groups = sorted({m["gen_anc"] for m in meta if "gen_anc" in m})
            raise ValueError(
                f"No allele numbers for the genetic ancestry group {gen_anc}. Groups: "
                f"{', '.join(groups)}."
            )
        return meta.index(wanted)

    i, xx, xy = index(), index("XX"), index("XY")
    possible = (
        hl.case()
        .when(ht.locus.in_x_nonpar(), 2 * counts[xx] + counts[xy])
        .when(ht.locus.in_y_nonpar(), counts[xy])
        .default(2 * counts[i])
    )
    return {
        "AN": ht.AN[i],
        "AN_XX": ht.AN[xx],
        "AN_XY": ht.AN[xy],
        "possible_AN": possible,
        "AN_percent": hl.int(ht.AN[i] / possible * 100),
    }


def _site_ranges(sites: List[str], build: str) -> Dict[str, List[Tuple[int, int]]]:
    """
    Find the positions of sites written as loci or variant IDs.

    :param sites: Loci or variant IDs, e.g. "chr1:55051215" or "1-55051215-G-GA".
    :param build: Reference genome of the Table.
    :return: One-base closed ranges by contig.
    """
    ranges: Dict[str, List[Tuple[int, int]]] = {}
    for site in sites:
        site = site.strip()
        if build == "GRCh38":
            site = _grch38_contig(site)
        parts = re.split("[-:]", site)
        if len(parts) < 2 or not parts[1].isdigit():
            raise ValueError(
                f"Invalid site {site!r}: give a locus (e.g. chr1:55051215) or a "
                "variant ID (e.g. 1-55051215-G-GA)."
            )
        ranges.setdefault(parts[0], []).append((int(parts[1]), int(parts[1])))
    return ranges


def _gene_bases(
    ht: hl.Table, genes: Union[str, List[str]], padding_bp: int
) -> Tuple[hl.Table, Dict[Tuple[str, str], List[Tuple[int, int]]], List[str]]:
    """
    Narrow a per-base Table to genes' coding bases, one row per base and gene.

    The bases are each gene's CDS (else UTR, else exons), padded by `padding_bp` and
    kept inside the gene, as in filter_by_gene_symbols.

    :param ht: Table keyed by locus, one row per base.
    :param genes: Gene symbols, in any case.
    :param padding_bp: Number of bases to pad the features.
    :return: The Table, with a `gene` field (GENCODE symbol); the requested position
        ranges for each gene and contig; and the requested genes as a list.
    """
    genes = [genes] if isinstance(genes, str) else list(genes)
    regions = _gene_ranges(ht, genes, padding_bp)
    ht = filter_by_gene_symbols(genes, exon_padding_bp=padding_bp, ht=ht)
    ht = ht.explode("gene_symbols").rename({"gene_symbols": "gene"})
    return ht, regions, genes


def _per_gene(
    ht: hl.Table,
    regions: Dict[Tuple[str, str], List[Tuple[int, int]]],
    genes: List[str],
    **aggregations: hl.Expression,
) -> hl.Table:
    """
    Aggregate a gene's bases, with one row for every requested gene.

    :param ht: Table with a `gene` field, from _gene_bases.
    :param regions: Requested position ranges for each gene and contig.
    :param genes: The requested gene symbols. Those without GENCODE rows get a row
        with 0 bases.
    :param aggregations: Aggregations over each gene's bases.
    :return: Table keyed by gene, with `bases` (requested bases), `bases_with_data`
        (bases with a row), and the aggregations (missing for a gene without data).
    """
    requested: Dict[str, int] = {}
    for (gene, _), spans in regions.items():
        requested[gene] = requested.get(gene, 0) + sum(b - a + 1 for a, b in spans)
    found = {g.upper() for g in requested}
    for gene in genes:
        if gene.strip().upper() not in found:
            requested[gene] = 0
    summary = ht.group_by("gene").aggregate(
        bases_with_data=hl.agg.count(), **aggregations
    )
    out = hl.Table.parallelize(
        [hl.Struct(gene=g, bases=n) for g, n in sorted(requested.items())],
        hl.tstruct(gene=hl.tstr, bases=hl.tint64),
        key="gene",
    )
    out = out.annotate(**summary[out.gene])

    return out.annotate(bases_with_data=hl.or_else(out.bases_with_data, 0))


def get_allele_number_at_sites(
    sites: Optional[Union[str, List[str]]] = None,
    gen_anc: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Get the allele number at sites, whether or not gnomAD has a variant there.

    Reads the all sites allele number Table: the number of alleles called with
    high-quality (adj) genotypes at every base. Each row has AN, AN_XX, AN_XY,
    possible_AN (2 per sample; on chrX and chrY outside the pseudoautosomal regions,
    2 per XX and 1 per XY sample, or 1 per XY sample), AN_percent (AN as a percent of
    possible_AN, truncated: the coverage metric of gnomAD constraint v4.1.1 and
    later), and, in exomes, the capture and calling region flags.

    A variant missing from gnomAD at a site with a low AN was not looked for in many
    samples, so its absence says little (see summarize_variant_absence).

    :param sites: Optional loci or variant IDs, e.g. "chr1:55051215" or
        "1-55051215-G-GA" (only the position is used). Default is None (the rows of
        `ht`, e.g. a Table narrowed with filter_by_gene_symbol).
    :param gen_anc: Optional genetic ancestry group, e.g. 'afr', whose allele numbers
        to use. Default is None (all samples).
    :param kwargs: Keyword arguments to pass to `_get_dataset`, e.g. `data_type`
        ('exomes' or 'genomes') or `ht`.
    :return: Table with the allele numbers at the sites.
    """
    ht = _get_dataset(dataset="all_sites_an", **kwargs)
    _require_fields(ht, "get_allele_number_at_sites", ["AN"])
    if sites:
        sites = [sites] if isinstance(sites, str) else sites
        build = get_reference_genome(ht.locus).name
        ht = _filter_to_ranges(ht, _site_ranges(sites, build))
    flags = {f: ht[f] for f in EXOME_REGION_FLAGS if f in ht.row}

    return ht.select(**_allele_number_fields(ht, gen_anc), **flags).select_globals()


def summarize_variant_absence(
    variants: Union[str, List[str]],
    confidence: float = 0.95,
    **kwargs,
) -> hl.Table:
    """
    Say how common variants could still be, given how often gnomAD saw them.

    For each variant: whether the variant Table has it (`in_gnomad`), its adj AC,
    AN, and filters, the site's AN_percent (from the all sites allele number Table),
    and `max_af`: for a variant with no alternate allele (AC 0 or not in gnomAD), the
    highest allele frequency still consistent with seeing none in AN alleles, at
    `confidence`: 1 - (1 - confidence) ** (1 / AN). With 100,000 alleles that is
    3.0e-5 at 95% confidence. Without a variant row, AN is the site's all sites
    allele number.

    Compare `max_af` with a disease's maximum credible allele frequency: absence
    rules out frequencies above `max_af` only.

    :param variants: Variant IDs, e.g. "1-55051215-G-GA" or "chr1:55051215:G:GA".
    :param confidence: Confidence of `max_af`. Default is 0.95.
    :param kwargs: Keyword arguments to pass to `_get_dataset`: `data_type`
        ('exomes' or 'genomes'; it picks both Tables) and `version` (of the variant
        Table).
    :return: Table with one row per variant, keyed by locus and alleles.
    """
    variants = [variants] if isinstance(variants, str) else list(variants)
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1, e.g. 0.95.")
    found = get_variants(variants, **kwargs)
    _require_fields(found, "summarize_variant_absence", ["freq", "filters"])
    build = get_reference_genome(found.locus).name
    adj = found.freq[found.freq_index_dict["adj"]]
    found = found.select(AC=adj.AC, AN=hl.int64(adj.AN), filters=found.filters)
    sites = get_allele_number_at_sites(variants, data_type=kwargs.get("data_type"))

    rows = []
    for variant in variants:
        parts = re.split(
            "[-:]", _grch38_contig(variant) if build == "GRCh38" else variant
        )
        locus = hl.Locus(parts[0], int(parts[1]), build)
        rows.append(hl.Struct(locus=locus, alleles=parts[2:], variant=variant))
    ht = hl.Table.parallelize(
        rows,
        hl.tstruct(locus=hl.tlocus(build), alleles=hl.tarray(hl.tstr), variant=hl.tstr),
        key=["locus", "alleles"],
    )
    row, site = found[ht.key], sites[ht.locus]
    an = hl.or_else(row.AN, site.AN)
    ht = ht.annotate(
        in_gnomad=hl.is_defined(row),
        AC=row.AC,
        AN=an,
        filters=row.filters,
        AN_percent=site.AN_percent,
    )

    return ht.annotate(
        max_af=hl.or_missing(
            (hl.or_else(ht.AC, 0) == 0) & (ht.AN > 0),
            1 - (1 - confidence) ** (1 / ht.AN),
        )
    )


def summarize_gene_coverage(
    genes: Union[str, List[str]],
    depth: int = 20,
    min_sample_fraction: float = 0.9,
    padding_bp: int = 0,
    **kwargs,
) -> hl.Table:
    """
    Summarize the read depth over genes' coding bases, one row per gene.

    Reads the coverage Table (per base: mean and approximate median depth over
    samples, and over_N, the fraction of samples with a depth of at least N). Each
    row has `bases` (the gene's coding bases), `bases_with_data` (bases with a
    coverage row), `mean_depth`, `median_depth` (median of the bases' median depth),
    `mean_over_{depth}`, `bases_well_covered` (bases where at least
    `min_sample_fraction` of samples have at least `depth` reads), and
    `fraction_well_covered` (of `bases`, so bases without data count as not covered).
    A gene without GENCODE rows has a row with 0 bases.

    On chrX outside the pseudoautosomal regions, XY samples have one copy, so their
    depth is about half. The coverage Tables are v4.0 (exomes) and v3.0.1 (genomes,
    71,702 genomes). For the coverage metric of gnomAD constraint, use
    summarize_gene_allele_number.

    :param genes: Gene symbol or symbols, in any case.
    :param depth: Depth N of the over_N field to use: 1, 5, 10, 15, 20 (default), 25,
        30, 50, or 100.
    :param min_sample_fraction: Smallest fraction of samples with `depth` reads for
        a base to count as well covered. Default is 0.9.
    :param padding_bp: Number of bases to pad each CDS (else UTR, else exon). Default
        is 0 (the coding bases only).
    :param kwargs: Keyword arguments to pass to `_get_dataset`, e.g. `data_type`
        ('exomes' or 'genomes') or `ht`.
    :return: Table keyed by gene.
    """
    if depth not in COVERAGE_DEPTHS:
        raise ValueError(
            f"depth must be one of {', '.join(map(str, COVERAGE_DEPTHS))}, not {depth}."
        )
    ht = _get_dataset(dataset="coverage", **kwargs)
    _require_fields(ht, "summarize_gene_coverage", ["mean", f"over_{depth}"])
    ht, regions, genes = _gene_bases(ht, genes, padding_bp)
    over = ht[f"over_{depth}"]
    median = ht.median_approx if "median_approx" in ht.row else ht.median
    out = _per_gene(
        ht,
        regions,
        genes,
        mean_depth=hl.agg.mean(ht.mean),
        median_depth=hl.median(hl.agg.collect(median)),
        **{f"mean_over_{depth}": hl.agg.mean(over)},
        bases_well_covered=hl.agg.count_where(over >= min_sample_fraction),
    )
    out = out.annotate(bases_well_covered=hl.or_else(out.bases_well_covered, 0))

    return out.annotate(
        fraction_well_covered=hl.or_missing(
            out.bases > 0, out.bases_well_covered / out.bases
        )
    )


def summarize_gene_allele_number(
    genes: Union[str, List[str]],
    min_an_percent: int = 20,
    padding_bp: int = 0,
    **kwargs,
) -> hl.Table:
    """
    Summarize how well genes' coding bases were called, one row per gene.

    Reads the all sites allele number Table and uses AN_percent, the adj allele
    number as a percent of the alleles possible at the base (see
    get_allele_number_at_sites), the coverage metric of gnomAD constraint v4.1.1 and
    later. Each row has `bases` (the gene's coding bases), `bases_with_data`,
    `mean_AN`, `mean_AN_percent`, `median_AN_percent`, `bases_callable` (bases with
    AN_percent of at least `min_an_percent`), and `fraction_callable` (of `bases`, so
    bases without data count as not callable). A gene without GENCODE rows has a row
    with 0 bases.

    :param genes: Gene symbol or symbols, in any case.
    :param min_an_percent: Smallest AN_percent for a base to count as callable.
        Default is 20, the cutoff of gnomAD constraint v4.1.1 and later.
    :param padding_bp: Number of bases to pad each CDS (else UTR, else exon). Default
        is 0 (the coding bases only).
    :param kwargs: Keyword arguments to pass to `_get_dataset`, e.g. `data_type`
        ('exomes' or 'genomes') or `ht`.
    :return: Table keyed by gene.
    """
    ht = _get_dataset(dataset="all_sites_an", **kwargs)
    _require_fields(ht, "summarize_gene_allele_number", ["AN"])
    ht, regions, genes = _gene_bases(ht, genes, padding_bp)
    fields = _allele_number_fields(ht)
    ht = ht.select("gene", adj_AN=fields["AN"], AN_percent=fields["AN_percent"])
    out = _per_gene(
        ht,
        regions,
        genes,
        mean_AN=hl.agg.mean(ht.adj_AN),
        mean_AN_percent=hl.agg.mean(ht.AN_percent),
        median_AN_percent=hl.median(hl.agg.collect(ht.AN_percent)),
        bases_callable=hl.agg.count_where(ht.AN_percent >= min_an_percent),
    )
    out = out.annotate(bases_callable=hl.or_else(out.bases_callable, 0))

    return out.annotate(
        fraction_callable=hl.or_missing(out.bases > 0, out.bases_callable / out.bases)
    )


def find_low_coverage_regions(
    genes: Union[str, List[str]],
    metric: str = "AN_percent",
    cutoff: float = 20,
    padding_bp: int = 0,
    **kwargs,
) -> hl.Table:
    """
    Find the stretches of genes' coding bases with low coverage.

    A base is low when its `metric` is below `cutoff`, or when the Table has no row
    for it (no sample was called there). Each row is one stretch of consecutive low
    bases: `gene`, `interval` (both ends included), `bases`, `bases_without_data`,
    and `mean` (the metric's mean over the stretch's bases with data).

    The genes' bases are collected in one Hail job (TTN, the largest, has about
    115,000 coding bases), and the stretches are found in Python. Genes without
    GENCODE rows give no rows.

    :param genes: Gene symbol or symbols, in any case.
    :param metric: "AN_percent" (all sites allele number Table, the default; see
        get_allele_number_at_sites) or a coverage Table field: "mean",
        "median_approx", or "over_N" (e.g. "over_20", the fraction of samples with a
        depth of at least 20).
    :param cutoff: Bases with a metric below this are low. Default is 20 (AN_percent
        below 20 is excluded from gnomAD constraint v4.1.1 and later).
    :param padding_bp: Number of bases to pad each CDS (else UTR, else exon). Default
        is 0 (the coding bases only).
    :param kwargs: Keyword arguments to pass to `_get_dataset`, e.g. `data_type`
        ('exomes' or 'genomes').
    :return: Table with one row per stretch of low bases.
    """
    an = metric == "AN_percent"
    ht = _get_dataset(dataset="all_sites_an" if an else "coverage", **kwargs)
    _require_fields(ht, "find_low_coverage_regions", ["AN" if an else metric])
    build = get_reference_genome(ht.locus).name
    ht, regions, _ = _gene_bases(ht, genes, padding_bp)
    value = _allele_number_fields(ht)["AN_percent"] if an else ht[metric]
    values = {
        (gene, position): v
        for gene, position, v in ht.aggregate(
            hl.agg.collect(hl.tuple([ht.gene, ht.locus.position, hl.float64(value)]))
        )
    }

    rows = []
    for (gene, contig), spans in sorted(regions.items()):
        for first, last in spans:
            run: List[Tuple[int, Optional[float]]] = []
            for position in range(first, last + 2):
                v = values.get((gene, position))
                if position <= last and (v is None or v < cutoff):
                    run.append((position, v))
                    continue
                if run:
                    known = [x for _, x in run if x is not None]
                    rows.append(
                        hl.Struct(
                            gene=gene,
                            interval=hl.Interval(
                                hl.Locus(contig, run[0][0], build),
                                hl.Locus(contig, run[-1][0], build),
                                includes_end=True,
                            ),
                            bases=len(run),
                            bases_without_data=len(run) - len(known),
                            mean=sum(known) / len(known) if known else None,
                        )
                    )
                    run = []

    return hl.Table.parallelize(
        rows,
        hl.tstruct(
            gene=hl.tstr,
            interval=hl.tinterval(hl.tlocus(build)),
            bases=hl.tint32,
            bases_without_data=hl.tint32,
            mean=hl.tfloat64,
        ),
    )
