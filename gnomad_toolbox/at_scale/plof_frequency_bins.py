"""
Count pLoF variants by allele frequency across a whole release Table.

Keeps PASS variants whose most severe consequence is pLoF (stop gained, frameshift,
splice donor or acceptor, or transcript ablation, in any transcript), optionally
only those that LOFTEE calls high-confidence in a transcript, and counts them by adj
allele frequency: AC0, singletons, doubletons, AF below 0.1%, 0.1% to 1%, and above
1%. The counts are written as JSON.

Every variant of the Table is read (257 GB for exomes), so run it on a cluster.
"""

import argparse
import logging
from typing import Dict

import hail as hl

from gnomad_toolbox.analysis.general import get_variant_count_by_freq_bin
from gnomad_toolbox.at_scale.common import (
    get_base_argument_parser,
    read_release,
    save_result,
    start_hail,
)
from gnomad_toolbox.filtering.vep import (
    filter_by_consequence_category,
    filter_to_high_confidence_loftee,
)

logging.basicConfig(format="%(asctime)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("plof_frequency_bins")
logger.setLevel(logging.INFO)


def count_plof_by_freq_bin(ht: hl.Table, lof_hc: bool = False) -> Dict[str, int]:
    """
    Count a release Table's PASS pLoF variants by adj allele frequency bin.

    :param ht: Release Table (exomes or genomes), or part of one.
    :param lof_hc: Whether to keep only variants that LOFTEE calls high-confidence
        pLoF in a transcript. Default is False.
    :return: Number of variants in each bin, by the bin's name (e.g. "AC0",
        "singletons").
    """
    ht = filter_by_consequence_category(plof=True, ht=ht)
    if lof_hc:
        ht = filter_to_high_confidence_loftee(ht=ht)

    return get_variant_count_by_freq_bin(ht=ht, singletons=True, doubletons=True)


def main(args: argparse.Namespace) -> None:
    """Count pLoF variants by allele frequency and write the counts."""
    start_hail(args.local)
    ht = read_release(args.data_type, args.test)
    counts = count_plof_by_freq_bin(ht, lof_hc=args.lof_hc)
    logger.info("pLoF variants by frequency bin: %s", counts)
    save_result(counts, args.output)


def get_script_argument_parser() -> argparse.ArgumentParser:
    """Get the script's argument parser."""
    parser = get_base_argument_parser(__doc__.strip().splitlines()[0])
    parser.add_argument(
        "--lof-hc",
        action="store_true",
        help="Keep only variants that LOFTEE calls high-confidence pLoF.",
    )
    return parser


if __name__ == "__main__":
    main(get_script_argument_parser().parse_args())
