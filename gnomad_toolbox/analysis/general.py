"""Set of general functions for gnomAD analysis."""

from typing import Dict, List, Optional, Tuple

import hail as hl
from gnomad.assessment.summary_stats import freq_bin_expr

from gnomad_toolbox.load_data import _get_dataset, _require_fields

# AF cutoffs get_variant_count_by_freq_bin uses by default.
DEFAULT_AF_CUTOFFS = [0.001, 0.01]
# Names of the allele count bins of get_variant_count_by_freq_bin, by AC.
AC_BINS = {"AC0": 0, "singletons": 1, "doubletons": 2}


def get_variant_count_by_freq_bin(
    af_cutoffs: Optional[List[float]] = None,
    singletons: bool = False,
    doubletons: bool = False,
    pass_only: bool = True,
    **kwargs,
) -> Dict[str, int]:
    """
    Count variants by frequency bin.

    By default, this function counts PASS variants that are AC0, AF < 0.1% (and AC >
    0), AF 0.1% - 1%, and AF > 1%, using the adj frequencies.

    The function can also include counts of singletons and doubletons, with or
    without passing filters.

    .. note::

        This function works for gnomAD exomes and genomes data types, not yet for gnomAD
        joint data type, since the HT schema is slightly different.

    .. warning::

        Without `ht`, this counts every variant in the release Table, which reads
        hundreds of GB and takes hours on a laptop. Pass a Table filtered to genes or
        regions (e.g. from `filter_by_gene_symbol`), or run it on a cluster.

    :param af_cutoffs: List of allele frequencies cutoffs.
    :param singletons: Include singletons.
    :param doubletons: Include doubletons.
    :param pass_only: Include only PASS variants.
    :param kwargs: Keyword arguments to pass to `_get_dataset`. Includes 'ht',
        'data_type', and 'version'.
    :return: Dictionary with counts.
    """
    # Initialize af_cutoffs if not provided
    if af_cutoffs is None:
        af_cutoffs = DEFAULT_AF_CUTOFFS

    # Load the Hail Table if not provided
    ht = _get_dataset(dataset="variant", **kwargs)
    _require_fields(ht, "get_variant_count_by_freq_bin", ["freq", "filters"])

    # Filter to PASS variants.
    if pass_only:
        ht = ht.filter(hl.len(ht.filters) == 0)

    # Initialize allele count cutoffs with AC0.
    ac_cutoffs = [(0, "AC0")]

    if singletons:
        ac_cutoffs.append((1, "singletons"))

    if doubletons:
        ac_cutoffs.append((2, "doubletons"))

    freq_expr = freq_bin_expr(
        ht.freq, ac_cutoffs=ac_cutoffs, af_cutoffs=af_cutoffs, upper_af=None
    )

    return ht.aggregate(hl.agg.counter(freq_expr))


def _freq_bin_names(
    af_cutoffs: Optional[List[float]] = None,
    singletons: bool = False,
    doubletons: bool = False,
) -> List[str]:
    """
    List the bins get_variant_count_by_freq_bin counts in, rarest first.

    The names are those gnomad's freq_bin_expr gives, e.g. "AC0", "singletons",
    "doubletons - 0.01%" (AC above 2 and AF below 0.01%), "0.01% - 0.1%", and ">1.0%"
    (AF of at least 1%).

    :param af_cutoffs: AF cutoffs given to get_variant_count_by_freq_bin. Default is
        its default, [0.001, 0.01].
    :param singletons: Whether singletons were counted in their own bin.
    :param doubletons: Whether doubletons were counted in their own bin.
    :return: Bin names.
    """
    names = ["AC0"]
    names += ["singletons"] if singletons else []
    names += ["doubletons"] if doubletons else []
    previous = names[-1]
    for cutoff in sorted(DEFAULT_AF_CUTOFFS if af_cutoffs is None else af_cutoffs):
        # As freq_bin_expr names a cutoff.
        name = f"{cutoff * 100}%"
        names.append(f"{previous} - {name}")
        previous = name
    return names + [f">{previous}"]


def _freq_bin_sort_key(name: str) -> Tuple[int, float]:
    """
    Sort get_variant_count_by_freq_bin's bins rarest first.

    :param name: Bin name, e.g. "singletons" or "0.1% - 1.0%".
    :return: Key: AC bins by AC, then AF bins by their lower edge, then "Missing"
        (no AC).
    """
    if name in AC_BINS:
        return AC_BINS[name], 0.0
    if name == "Missing":
        return 5, 0.0
    if name.startswith(">"):
        return 4, float(name[1:].rstrip("%"))
    low = name.split(" - ")[0]
    if low in AC_BINS or low.startswith("<"):
        return 3, 0.0
    return 4, float(low.rstrip("%"))
