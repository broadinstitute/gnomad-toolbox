"""Functions for filtering the gnomAD sites HT frequency data."""

from typing import Dict, List, Optional, Tuple, Union

import hail as hl

from gnomad_toolbox.filtering.variant import get_single_variant
from gnomad_toolbox.load_data import _get_dataset, _require_fields

# Callstats fields of each frequency group.
CALLSTATS = ["AC", "AN", "AF", "homozygote_count"]
# Region flags of the joint Table that say why a data type has no call at a variant.
JOINT_REGION_FLAGS = [
    "not_called_in_exomes",
    "not_called_in_genomes",
    "outside_broad_capture_region",
    "outside_ukb_capture_region",
]


def _frequency_fields(
    ht: hl.Table, function: str, subset: Optional[str] = None
) -> Tuple[hl.StructExpression, hl.StructExpression, Dict[str, hl.Expression]]:
    """
    Find the frequency fields of an exomes, genomes, or joint Table.

    The joint Table keeps its (exome + genome) frequencies in its joint struct, their
    metadata in joint_globals, and has filters for each data type.

    :param ht: Variant Table.
    :param function: Name of the calling function, for error messages.
    :param subset: Optional sample subset ('non_ukb', 'hgdp', or 'tgp').
    :return: The struct with freq, faf, and fafmax; the struct with their metadata
        (freq_meta, freq_index_dict, faf_meta, ...); and the filters fields by name.
    """
    if "freq" not in ht.row and "joint" in ht.row:
        if subset:
            raise ValueError(
                "The joint Table has no subset frequencies; use the exomes or genomes "
                "Table (data_type='exomes' or 'genomes')."
            )
        filters = {
            "exomes_filters": ht.exomes.filters,
            "genomes_filters": ht.genomes.filters,
        }
        return ht.joint, ht.joint_globals, filters
    _require_fields(ht, function, ["freq", "filters"])
    return ht.row, ht.globals, {"filters": ht.filters}


def _fafmax(
    ht: hl.Table, function: str, subset: Optional[str] = None
) -> hl.StructExpression:
    """
    Find the fafmax struct (highest FAF across genetic ancestry groups) of a Table.

    Exomes keep one struct per sample set (`gnomad`, `non_ukb`); genomes and joint
    keep one for all samples.

    :param ht: Variant Table.
    :param function: Name of the calling function, for error messages.
    :param subset: Optional sample subset ('non_ukb' in exomes).
    :return: Struct with faf95_max, faf95_max_gen_anc, faf99_max, faf99_max_gen_anc.
    """
    root, _, _ = _frequency_fields(ht, function, subset)
    if "fafmax" not in root:
        _require_fields(ht, function, ["fafmax"])
    fafmax = root.fafmax
    if "gnomad" in fafmax:
        if (subset or "gnomad") not in fafmax:
            raise ValueError(
                f"This Table has no fafmax for the {subset} subset. Subsets: "
                f"{', '.join(f for f in fafmax if f != 'gnomad')}."
            )
        return fafmax[subset or "gnomad"]
    if subset:
        raise ValueError(f"This Table has no fafmax for the {subset} subset.")
    return fafmax


def _hemizygote_count(
    ht: hl.Table,
    freq: hl.ArrayExpression,
    freq_index_dict: hl.DictExpression,
    freq_key: str,
) -> hl.Int32Expression:
    """
    Count the hemizygous carriers of a frequency group.

    On chrX and chrY outside the pseudoautosomal regions, XY carriers are hemizygous,
    and gnomAD does not count them in homozygote_count: their number is the AC of the
    group's XY counterpart (e.g. 'afr_XY_adj' for 'afr_adj'). Elsewhere, and for XX
    groups, it is 0.

    :param ht: Variant Table.
    :param freq: The Table's freq array.
    :param freq_index_dict: The index of freq.
    :param freq_key: Key of freq_index_dict, e.g. 'adj' or 'afr_adj'.
    :return: Number of hemizygous carriers.
    """
    if freq_key.endswith("XX_adj") or not freq_key.endswith("adj"):
        return hl.int32(0)
    xy_key = freq_key if freq_key.endswith("XY_adj") else freq_key[:-3] + "XY_adj"
    xy_ac = hl.or_else(freq[freq_index_dict.get(xy_key)].AC, 0)
    return hl.if_else(ht.locus.in_x_nonpar() | ht.locus.in_y_nonpar(), xy_ac, 0)


def get_possible_allele_number(ht: hl.Table) -> hl.Int32Expression:
    """
    Return the adj allele number each site would have if every sample were called.

    Autosomes and the pseudoautosomal regions have two alleles per sample. Outside
    them, chrX has two per XX sample and one per XY sample, and chrY one per XY
    sample. The sample counts are the Table's ``freq_meta_sample_count`` global
    (``joint_globals`` in the joint Table).

    AN divided by this number is the share of alleles with a high-quality genotype
    call; a low share (the gnomAD browser warns below 50%) means the site is poorly
    covered, and its frequencies rest on fewer samples than the release has.

    :param ht: Exomes, genomes, or joint variant Table.
    :return: Possible adj allele number at each row's locus.
    """
    _, meta, _ = _frequency_fields(ht, "get_possible_allele_number")
    if "freq_meta_sample_count" not in meta:
        raise ValueError(
            "get_possible_allele_number needs the freq_meta_sample_count global, "
            "which this Table does not have."
        )

    def samples(group: str) -> hl.Int32Expression:
        return meta.freq_meta_sample_count[meta.freq_index_dict[group]]

    return (
        hl.case()
        .when(ht.locus.in_autosome_or_par(), 2 * samples("adj"))
        .when(ht.locus.in_x_nonpar(), 2 * samples("XX_adj") + samples("XY_adj"))
        .default(samples("XY_adj"))
    )


def get_ancestry_callstats(
    gen_ancs: Union[str, List[str]],
    subset: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Extract callstats for specified ancestry group(s).

    The result has the variants' filters and one field per group with its adj
    callstats (AC, AF, AN, homozygote_count), and a `sample_count` global with the
    groups' sample counts. On the joint Table the callstats are the joint (exome +
    genome) ones, and the filters are `exomes_filters` and `genomes_filters`.

    :param gen_ancs: Genetic ancestry group(s), e.g. 'afr', 'amr', 'asj', 'eas',
        'fin', 'mid', 'nfe', 'remaining', 'sas', and 'ami' in genomes (gnomAD v4; v2
        has 'oth' instead of 'remaining'). With `subset`, the subset's groups, e.g.
        'yri' or 'han' in the genomes' 'hgdp' and 'tgp' subsets. Can be a single
        ancestry group or a list of ancestry groups.
    :param subset: Optional sample subset whose frequencies to use: 'non_ukb'
        (exomes), or 'hgdp' or 'tgp' (genomes). Default is None (all samples).
    :param kwargs: Keyword arguments to pass to _get_dataset.
    :return: Table with callstats for the given ancestry groups and variant.
    """
    # Load the Hail Table if not provided
    ht = _get_dataset(dataset="variant", **kwargs)

    # The joint Table keeps its frequencies in the joint struct.
    joint = "freq" not in ht.row and "joint" in ht.row
    if joint:
        freq = ht.joint.freq
        freq_meta = ht.joint_globals.freq_meta
        filters = {
            "exomes_filters": ht.exomes.filters,
            "genomes_filters": ht.genomes.filters,
        }
    else:
        _require_fields(ht, "get_ancestry_callstats", ["freq", "filters"])
        freq = ht.freq
        freq_meta = ht.freq_meta
        filters = {"filters": ht.filters}

    # Check if gen_ancs is a single ancestry group.
    one_anc = isinstance(gen_ancs, str)

    if one_anc:
        gen_ancs = [gen_ancs]

    # Format gen_ancs to lowercase and find each group's adj entry in the frequency
    # metadata, evaluated once (an evaluation is a Hail job of its own).
    gen_ancs = [gen_anc.lower() for gen_anc in gen_ancs]
    freq_meta = hl.eval(freq_meta)
    label = "gen_anc" if any("gen_anc" in m for m in freq_meta) else "pop"
    keys = {label, "group"} | ({"subset"} if subset else set())
    groups = {
        m[label]: i
        for i, m in enumerate(freq_meta)
        if set(m) == keys and m["group"] == "adj" and m.get("subset") == subset
    }
    missing = [g for g in gen_ancs if g not in groups]
    if missing:
        where = f"the {subset} subset of this Table" if subset else "this Table"
        raise ValueError(
            f"No adj frequencies for genetic ancestry group(s) {', '.join(missing)} "
            f"in {where}. Groups: {', '.join(sorted(groups)) or 'none'}."
        )
    found = {g: groups[g] for g in gen_ancs}
    ht = ht.select(**filters, **{g: freq[i] for g, i in found.items()})

    # Select a subset of the globals.
    kept = [g for g in ("date", "version") if g in ht.globals]
    counts = (ht.joint_globals if joint else ht.globals).get("freq_meta_sample_count")
    if counts is None:
        return ht.select_globals(*kept)
    if one_anc:
        sample_count = counts[found[gen_ancs[0]]]
    else:
        sample_count = hl.struct(**{g: counts[i] for g, i in found.items()})
    ht = ht.select_globals(*kept, sample_count=sample_count)

    return ht


def get_single_variant_ancestry_callstats(
    gen_ancs: Union[str, List[str]],
    subset: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Extract callstats for specified ancestry group(s) and a single variant.

    :param gen_ancs: Genetic ancestry group(s), as for `get_ancestry_callstats`.
        Can be a single ancestry group or a list of ancestry groups.
    :param subset: Optional sample subset, as for `get_ancestry_callstats`.
    :param kwargs: Keyword arguments to pass to get_single_variant.
    :return: Table with callstats for the given ancestry groups and variant.
    """
    ht = get_single_variant(**kwargs)

    return get_ancestry_callstats(gen_ancs, subset=subset, ht=ht)


def filter_by_max_af(
    max_af: float,
    freq_key: str = "adj",
    include_missing: bool = False,
    **kwargs,
) -> hl.Table:
    """
    Keep variants whose allele frequency in one frequency group is at most `max_af`.

    The group is looked up in the Table's `freq_index_dict`, so `freq_key` can be any
    of its keys, e.g. "adj" (all high-quality genotypes, the default), "afr_adj", or
    "non_ukb_adj". AF is missing when AN is 0; those variants are dropped unless
    `include_missing` is True.

    .. note::

        The joint Table has no top-level `freq`; use the exomes or genomes Table.

    :param max_af: Maximum allele frequency to keep (inclusive).
    :param freq_key: Key of `freq_index_dict` for the frequency group. Default is
        "adj".
    :param include_missing: Whether to keep variants with a missing AF. Default is
        False.
    :param kwargs: Keyword arguments to pass to `_get_dataset`.
    :return: Table with variants at or below the frequency cutoff.
    """
    ht = _get_dataset(dataset="variant", **kwargs)
    _require_fields(ht, "filter_by_max_af", ["freq"])
    keep = ht.freq[ht.freq_index_dict[freq_key]].AF <= max_af
    if include_missing:
        keep = hl.or_else(keep, True)

    return ht.filter(keep)


def get_frequencies_by_group(
    variant: Optional[str] = None,
    subset: Optional[str] = None,
    by_sex: bool = False,
    **kwargs,
) -> hl.Table:
    """
    Get the adj frequencies of every genetic ancestry group, one row per group.

    Each variant has one row for all samples (`gen_anc` missing) and one for each
    genetic ancestry group, like the browser's population table; with `by_sex`, also
    one for their XX and XY samples (`sex`). Each row has the group's AC, AN, AF,
    homozygote_count, hemizygote_count, faf95, and n_samples, and the variant's
    filters.

    On chrX and chrY outside the pseudoautosomal regions, XY carriers are hemizygous:
    `hemizygote_count` is their number (the group's XY AC), and `homozygote_count`
    counts XX homozygotes only. Elsewhere `hemizygote_count` is 0. `faf95` (filtering
    allele frequency) is missing for the groups FAF leaves out (e.g. asj, fin, and
    remaining).

    .. note::

        The result has one row per variant and group (about 10 per variant), so give
        one `variant`, or a Table already narrowed to a gene or region as `ht`.

    :param variant: Optional variant, e.g. "1-55051215-G-GA"; only its row is read,
        as with get_single_variant. Default is None (the rows of `ht`).
    :param subset: Optional sample subset whose groups to use: 'non_ukb' (exomes), or
        'hgdp' or 'tgp' (genomes, whose groups are populations such as 'yri'). Default
        is None (all samples).
    :param by_sex: Whether to add each group's XX and XY rows. Default is False.
    :param kwargs: Keyword arguments to pass to get_single_variant (with `variant`)
        or _get_dataset, e.g. `ht`, `data_type`, `version`.
    :return: Table with one row per variant and group.
    """
    if variant:
        ht = get_single_variant(variant, **kwargs)
    else:
        ht = _get_dataset(dataset="variant", **kwargs)
    root, meta_root, filters = _frequency_fields(ht, "get_frequencies_by_group", subset)

    # The groups' metadata, evaluated together (an evaluation is a Hail job).
    meta, faf_meta, counts = hl.eval(
        hl.tuple(
            [
                meta_root.freq_meta,
                meta_root.faf_meta,
                meta_root.get(
                    "freq_meta_sample_count", hl.missing(hl.tarray(hl.tint32))
                ),
            ]
        )
    )
    label = "gen_anc" if any("gen_anc" in m for m in meta) else "pop"
    allowed = {"group", label, "sex", "subset"}
    groups = sorted(
        (
            (i, m)
            for i, m in enumerate(meta)
            if m.get("group") == "adj"
            and set(m) <= allowed
            and m.get("subset") == subset
            and (by_sex or "sex" not in m)
        ),
        key=lambda g: (label in g[1], g[1].get(label, ""), g[1].get("sex", "")),
    )
    if not groups:
        raise ValueError(f"No adj frequencies for the {subset} subset in this Table.")

    def index(entries: List[dict], wanted: Optional[dict]) -> Optional[int]:
        return next((i for i, m in enumerate(entries) if m == wanted), None)

    rows = [
        hl.Struct(
            gen_anc=m.get(label),
            sex=m.get("sex"),
            i=i,
            faf_i=index(faf_meta, m),
            # The XY group whose carriers are hemizygous outside the PARs.
            xy_i=None if m.get("sex") == "XX" else index(meta, {**m, "sex": "XY"}),
            n_samples=counts[i] if counts else None,
        ) for i, m in groups
    ]
    group_type = hl.tstruct(
        gen_anc=hl.tstr,
        sex=hl.tstr,
        i=hl.tint32,
        faf_i=hl.tint32,
        xy_i=hl.tint32,
        n_samples=hl.tint64,
    )
    hemizygous = ht.locus.in_x_nonpar() | ht.locus.in_y_nonpar()
    ht = ht.select(
        **filters,
        group=hl.literal(rows, dtype=hl.tarray(group_type)).map(
            lambda g: hl.struct(
                gen_anc=g.gen_anc,
                sex=g.sex,
                **{f: root.freq[g.i][f] for f in CALLSTATS},
                hemizygote_count=hl.if_else(
                    hemizygous, hl.or_else(root.freq[g.xy_i].AC, 0), 0
                ),
                faf95=root.faf[g.faf_i].faf95,
                n_samples=g.n_samples,
            )
        ),
    )
    ht = ht.explode("group")

    return ht.transmute(**ht.group)


def filter_by_homozygote_count(
    min_count: int = 1,
    freq_key: str = "adj",
    include_hemizygotes: bool = True,
    **kwargs,
) -> hl.Table:
    """
    Keep variants with at least `min_count` homozygous (or hemizygous) carriers.

    With the default `min_count` of 1, this keeps variants seen homozygous at least
    once, e.g. possible "human knockouts" after keeping pLoF variants. On chrX and chrY
    outside the pseudoautosomal regions, XY carriers are hemizygous and gnomAD does
    not count them in homozygote_count; `include_hemizygotes` adds them.

    :param min_count: Smallest number of homozygous carriers to keep (inclusive).
        Default is 1.
    :param freq_key: Key of `freq_index_dict` for the frequency group, e.g. "adj"
        (all high-quality genotypes, the default), "afr_adj", or "non_ukb_adj".
    :param include_hemizygotes: Whether to count hemizygous XY carriers (the AC of
        the group's XY counterpart, e.g. "afr_XY_adj"). Default is True.
    :param kwargs: Keyword arguments to pass to `_get_dataset`.
    :return: Table with the variants that have enough homozygous carriers.
    """
    ht = _get_dataset(dataset="variant", **kwargs)
    root, meta_root, _ = _frequency_fields(ht, "filter_by_homozygote_count")
    index = meta_root.freq_index_dict
    count = root.freq[index[freq_key]].homozygote_count
    if include_hemizygotes:
        count = count + _hemizygote_count(ht, root.freq, index, freq_key)

    return ht.filter(hl.or_else(count, 0) >= min_count)


def filter_by_faf(
    max_faf: Optional[float] = None,
    min_faf: Optional[float] = None,
    faf: str = "faf95",
    subset: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Keep variants by their highest filtering allele frequency across groups (fafmax).

    A group's filtering allele frequency (FAF) is the highest true allele frequency
    that is still consistent with its observed allele count (at 95% or 99%
    confidence); fafmax is the highest FAF over the genetic ancestry groups FAF
    covers (not bottlenecked or mixed groups such as asj, fin, and remaining). It is
    the frequency for clinical rules: e.g. ACMG BA1 (stand-alone benign) applies
    above 0.05, so `min_faf=0.05` keeps BA1 candidates, and `max_faf` keeps
    variants rare enough for a disease's maximum credible allele frequency.

    fafmax is missing when every group's FAF is 0 (no group has two or more alternate
    alleles); such variants count as 0 here.

    :param max_faf: Optional largest fafmax to keep (inclusive).
    :param min_faf: Optional smallest fafmax to keep (inclusive).
    :param faf: 'faf95' (95% confidence, the default) or 'faf99'.
    :param subset: Optional sample subset: 'non_ukb' (exomes only). Default is None
        (all samples).
    :param kwargs: Keyword arguments to pass to `_get_dataset`.
    :return: Table with the variants in the fafmax range.
    """
    if max_faf is None and min_faf is None:
        raise ValueError("Give max_faf, min_faf, or both.")
    if faf not in ("faf95", "faf99"):
        raise ValueError(f"faf must be 'faf95' or 'faf99', not {faf!r}.")
    ht = _get_dataset(dataset="variant", **kwargs)
    value = hl.or_else(_fafmax(ht, "filter_by_faf", subset)[f"{faf}_max"], 0.0)
    keep = hl.bool(True)
    if max_faf is not None:
        keep = keep & (value <= max_faf)
    if min_faf is not None:
        keep = keep & (value >= min_faf)

    return ht.filter(keep)


def get_joint_frequencies(
    variant: Optional[str] = None,
    gen_anc: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Compare variants' exome, genome, and joint (exome + genome) frequencies.

    Uses the joint Table. Each row has, in `exomes`, `genomes`, and `joint`, the adj
    AC, AN, AF, and homozygote_count of all samples (or of the `gen_anc` group), with
    the exome and genome QC filters; `found_in` ('exomes', 'genomes', or 'both': the
    data types with an adj AC above 0); the tests of whether the exome and genome
    frequencies differ (`cmh_p_value`, a Cochran-Mantel-Haenszel test across genetic
    ancestry groups, and `stat_union_p_value` with `stat_union_test`, the test gnomAD
    uses to flag discrepant frequencies); and the region flags that explain a missing
    data type (e.g. `not_called_in_exomes`).

    A data type's fields are missing when the variant is not in it, and its filters
    are missing then too. The joint frequency counts both data types, even one whose
    filters are not empty (failed QC).

    :param variant: Optional variant, e.g. "1-55051215-G-GA"; only its row is read,
        as with get_single_variant. Default is None (the rows of `ht`).
    :param gen_anc: Optional genetic ancestry group, e.g. 'afr'. 'ami' has no exome
        frequencies. Default is None (all samples).
    :param kwargs: Keyword arguments to pass to get_single_variant (with `variant`)
        or _get_dataset. The data type is 'joint' unless `ht` is given.
    :return: Table with the exome, genome, and joint frequencies side by side.
    """
    if "ht" not in kwargs:
        kwargs.setdefault("data_type", "joint")
    if variant:
        ht = get_single_variant(variant, **kwargs)
    else:
        ht = _get_dataset(dataset="variant", **kwargs)
    _require_fields(ht, "get_joint_frequencies", ["joint", "exomes", "genomes"])
    key = f"{gen_anc.lower()}_adj" if gen_anc else "adj"

    def callstats(name: str, **fields: hl.Expression) -> hl.StructExpression:
        # Field by field, so that a data type without the variant has missing
        # fields, not a missing struct.
        index = ht[f"{name}_globals"].freq_index_dict.get(key)
        stats = ht[name].freq[index]
        return hl.struct(**{f: stats[f] for f in CALLSTATS}, **fields)

    exomes = callstats("exomes", filters=ht.exomes.filters)
    genomes = callstats("genomes", filters=ht.genomes.filters)
    in_exomes = hl.or_else(exomes.AC, 0) > 0
    in_genomes = hl.or_else(genomes.AC, 0) > 0
    stats = ht.freq_comparison_stats
    ht = ht.select(
        joint=callstats("joint"),
        exomes=exomes,
        genomes=genomes,
        found_in=hl.case()
        .when(in_exomes & in_genomes, "both")
        .when(in_exomes, "exomes")
        .when(in_genomes, "genomes")
        .or_missing(),
        cmh_p_value=stats.cochran_mantel_haenszel_test.p_value,
        stat_union_p_value=stats.stat_union.p_value,
        stat_union_test=stats.stat_union.stat_test_name,
        **{f: ht.region_flags[f] for f in JOINT_REGION_FLAGS},
    )

    return ht.select_globals()
