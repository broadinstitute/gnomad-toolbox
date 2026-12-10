"""
List the genes with pLoF variants seen homozygous: possible human knockouts.

Keeps PASS variants whose most severe consequence is pLoF and that LOFTEE calls
high-confidence in a transcript, with at least one homozygous carrier, or on chrX and
chrY outside the pseudoautosomal regions a hemizygous XY carrier, among high-quality
(adj) genotypes. Each row of the output is a gene in which LOFTEE calls such a variant
high-confidence: the number of variants, the sums over them of homozygous and
hemizygous carriers (a person homozygous for two of the variants counts twice), and
the variants. The table is written as a TSV.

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
from gnomad_toolbox.filtering.frequency import (
    _hemizygote_count,
    filter_by_homozygote_count,
)
from gnomad_toolbox.filtering.vep import (
    filter_by_consequence_category,
    filter_to_high_confidence_loftee,
)

logging.basicConfig(format="%(asctime)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("knockout_genes")
logger.setLevel(logging.INFO)


def knockout_genes(ht: hl.Table) -> hl.Table:
    """
    Count, per gene, the high-confidence pLoF variants with homozygous carriers.

    :param ht: Release Table (exomes or genomes), or part of one.
    :return: Table keyed by gene_symbol and gene_id, with n_variants, n_homozygotes,
        n_hemizygotes, and variants (IDs such as "chr1-55051215-G-GA").
    """
    ht = filter_by_consequence_category(plof=True, ht=ht)
    # Keeps only each variant's high-confidence transcripts, so their genes are the
    # genes the variant knocks out.
    ht = filter_to_high_confidence_loftee(ht=ht)
    ht = filter_by_homozygote_count(min_count=1, ht=ht)
    adj = ht.freq[ht.freq_index_dict["adj"]]
    ht = ht.select(
        variant=hl.format(
            "%s-%s-%s-%s",
            ht.locus.contig,
            ht.locus.position,
            ht.alleles[0],
            ht.alleles[1],
        ),
        homozygotes=adj.homozygote_count,
        hemizygotes=_hemizygote_count(ht, ht.freq, ht.freq_index_dict, "adj"),
        gene=hl.set(
            ht.vep.transcript_consequences.map(
                lambda c: hl.struct(gene_symbol=c.gene_symbol, gene_id=c.gene_id)
            )
        ),
    )
    ht = ht.explode("gene")

    return ht.group_by(**ht.gene).aggregate(
        n_variants=hl.agg.count(),
        n_homozygotes=hl.agg.sum(ht.homozygotes),
        n_hemizygotes=hl.agg.sum(ht.hemizygotes),
        variants=hl.agg.collect(ht.variant),
    )


def main(args: argparse.Namespace) -> None:
    """List the genes with homozygous high-confidence pLoF variants."""
    start_hail(args.local)
    ht = knockout_genes(read_release(args.data_type, args.test))
    save_result(ht, args.output)
    logger.info("Wrote %s.tsv.bgz", args.output)


def get_script_argument_parser() -> argparse.ArgumentParser:
    """Get the script's argument parser."""
    return get_base_argument_parser(__doc__.strip().splitlines()[0])


if __name__ == "__main__":
    main(get_script_argument_parser().parse_args())
