"""Functions for filtering the gnomAD sites HT frequency data."""

from typing import List, Union

import hail as hl

from gnomad_toolbox.filtering.variant import get_single_variant
from gnomad_toolbox.load_data import _get_dataset


def get_ancestry_callstats(
    gen_ancs: Union[str, List[str]],
    **kwargs,
) -> hl.Table:
    """
    Extract callstats for specified ancestry group(s).

    :param gen_ancs: Genetic ancestry group(s) (e.g., 'afr', 'amr', 'asj', 'eas',
        'fin', 'nfe', 'oth', 'sas'). Can be a single ancestry group or a list of
        ancestry groups.
    :param kwargs: Keyword arguments to pass to _get_dataset.
    :return: Table with callstats for the given ancestry groups and variant.
    """
    # Load the Hail Table if not provided
    ht = _get_dataset(dataset="variant", **kwargs)

    # Check if gen_ancs is a single ancestry group.
    one_anc = isinstance(gen_ancs, str)

    if one_anc:
        gen_ancs = [gen_ancs]

    # Format gen_ancs to lowercase and find each group's adj entry in the frequency
    # metadata, evaluated once (an evaluation is a Hail job of its own).
    gen_ancs = [gen_anc.lower() for gen_anc in gen_ancs]
    freq_meta = hl.eval(ht.freq_meta)
    gen_anc_label = "gen_anc" if any("gen_anc" in m for m in freq_meta) else "pop"
    found = {
        m[gen_anc_label]: i
        for i, m in enumerate(freq_meta)
        if set(m) == {gen_anc_label, "group"}
        and m["group"] == "adj"
        and m[gen_anc_label] in gen_ancs
    }
    missing = [g for g in gen_ancs if g not in found]
    if missing:
        raise ValueError(
            f"No adj frequencies for genetic ancestry group(s) {', '.join(missing)} "
            "in this Table."
        )
    ht = ht.select("filters", **{g: ht.freq[i] for g, i in found.items()})

    # Select a subset of the globals.
    sample_count = ht.freq_meta_sample_count
    if one_anc:
        sample_count = sample_count[found[gen_ancs[0]]]
    else:
        sample_count = hl.struct(**{g: sample_count[i] for g, i in found.items()})
    ht = ht.select_globals("date", "version", sample_count=sample_count)

    return ht


def get_single_variant_ancestry_callstats(
    gen_ancs: Union[str, List[str]],
    **kwargs,
) -> hl.Table:
    """
    Extract callstats for specified ancestry group(s) and a single variant.

    :param gen_ancs: Genetic ancestry group(s) (e.g., 'afr', 'amr', 'asj', 'eas',
        'fin', 'nfe', 'oth', 'sas'). Can be a single ancestry group or a list of
        ancestry groups.
    :param kwargs: Keyword arguments to pass to get_single_variant.
    :return: Table with callstats for the given ancestry groups and variant.
    """
    ht = get_single_variant(**kwargs)

    return get_ancestry_callstats(gen_ancs, ht=ht)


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
    keep = ht.freq[ht.freq_index_dict[freq_key]].AF <= max_af
    if include_missing:
        keep = hl.or_else(keep, True)

    return ht.filter(keep)
