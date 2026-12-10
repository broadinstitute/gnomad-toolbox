"""Functions for filtering the gnomAD sites HT frequency data."""

from typing import List, Optional, Union

import hail as hl

from gnomad_toolbox.filtering.variant import get_single_variant
from gnomad_toolbox.load_data import _get_dataset, _require_fields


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
