"""
List common variants that ClinVar classifies as pathogenic or likely pathogenic.

Keeps variants whose highest filtering allele frequency across genetic ancestry
groups (fafmax faf95) is at least 5%, the ACMG BA1 (stand-alone benign) cutoff, and
that ClinVar, in the release gnomAD hosts, classifies as pathogenic or likely
pathogenic (conflicting classifications are not). QC filters are not applied: each
row has the variant's filters, its fafmax, and its ClinVar classification, review
status, gold stars, and conditions. The table is written as a TSV.

Every variant of the Table is read (257 GB for exomes), so run it on a cluster.
"""

import argparse
import logging

import hail as hl

from gnomad_toolbox.at_scale.common import (
    get_base_argument_parser,
    read_release,
    save_result,
    start_hail,
)
from gnomad_toolbox.filtering.frequency import _fafmax, filter_by_faf
from gnomad_toolbox.filtering.variant import annotate_clinvar

logging.basicConfig(format="%(asctime)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("common_clinvar_pathogenic")
logger.setLevel(logging.INFO)


def common_clinvar_pathogenic(ht: hl.Table, min_faf: float = 0.05) -> hl.Table:
    """
    Keep variants with a high fafmax that ClinVar calls pathogenic or likely so.

    :param ht: Release Table (exomes or genomes), or part of one.
    :param min_faf: Smallest fafmax faf95 to keep (inclusive). Default is 0.05 (ACMG
        BA1).
    :return: Table keyed by locus and alleles, with filters, fafmax, and clinvar.
    """
    ht = filter_by_faf(min_faf=min_faf, ht=ht)
    ht = annotate_clinvar(ht)
    ht = ht.filter(hl.or_else(ht.clinvar.pathogenic_or_likely_pathogenic, False))

    return ht.select(
        "filters", fafmax=_fafmax(ht, "common_clinvar_pathogenic"), clinvar=ht.clinvar
    )


def main(args: argparse.Namespace) -> None:
    """List common ClinVar pathogenic or likely pathogenic variants."""
    start_hail(args.local)
    ht = read_release(args.data_type, args.test)
    ht = common_clinvar_pathogenic(ht, min_faf=args.min_faf)
    # One column per field, e.g. fafmax.faf95_max and clinvar.review_status.
    save_result(ht.flatten(), args.output)
    logger.info("Wrote %s.tsv.bgz", args.output)


def get_script_argument_parser() -> argparse.ArgumentParser:
    """Get the script's argument parser."""
    parser = get_base_argument_parser(__doc__.strip().splitlines()[0])
    parser.add_argument(
        "--min-faf",
        type=float,
        default=0.05,
        help="Smallest fafmax faf95 to keep. Default is 0.05 (ACMG BA1).",
    )
    return parser


if __name__ == "__main__":
    main(get_script_argument_parser().parse_args())
