"""
What the at_scale scripts share: arguments, starting Hail, reading, and writing.

Scripts that :func:`gnomad_toolbox.assistant.runner.cluster_script` makes from the
local tools' code write their result with :func:`save_result` too.
"""

import argparse
import json
from typing import Any

import hail as hl

from gnomad_toolbox.assistant.runner import to_json
from gnomad_toolbox.assistant.session import init_hail
from gnomad_toolbox.load_data import get_gnomad_release

# The region --test reads: one of the smallest chromosomes, as Hail's general advice
# suggests for a first run.
TEST_INTERVAL = "chr22"


def save_result(value: Any, path: str) -> None:
    """
    Write a result: a Table as a TSV, anything else as JSON.

    :param value: A Hail Table, a Hail expression, a plain value, or a dict of these
        (as the code run by the local tools assigns to ``result``).
    :param path: Path without an extension, e.g. "gs://my-bucket/result": a Table is
        written to ``<path>.tsv.bgz``, other values to ``<path>.json``, and each entry
        of a dict with Tables or expressions to ``<path>.<key>`` plus its extension.
    :return: None.
    """
    if isinstance(value, hl.Table):
        value.export(f"{path}.tsv.bgz")
        return
    if isinstance(value, dict) and any(
        isinstance(v, (hl.Table, hl.expr.Expression)) for v in value.values()
    ):
        for key, item in value.items():
            save_result(item, f"{path}.{key}")
        return
    if isinstance(value, hl.expr.Expression):
        value = hl.eval(value)
    with hl.hadoop_open(f"{path}.json", "w") as f:
        json.dump(to_json(value), f, indent=2)


def get_base_argument_parser(description: str) -> argparse.ArgumentParser:
    """
    Make the argument parser the scripts share.

    :param description: What the script does.
    :return: Argument parser with --output, --data-type, --test, and --local.
    """
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--output",
        required=True,
        help=(
            "Where to write the answer, without an extension: a Table goes to "
            "OUTPUT.tsv.bgz and other answers to OUTPUT.json. On a cluster, use a "
            "bucket you can write to (e.g. gs://my-bucket/plof_bins)."
        ),
    )
    parser.add_argument(
        "--data-type",
        choices=["exomes", "genomes"],
        default="exomes",
        help="Release Table to read. Default is exomes.",
    )
    parser.add_argument(
        "--test",
        action="store_true",
        help=(
            f"Read only {TEST_INTERVAL}, to check the script and estimate the time "
            "and cost of the full run."
        ),
    )
    parser.add_argument(
        "--local",
        action="store_true",
        help=(
            "Run on this machine, in the toolbox's local Hail session, instead of a "
            "cluster. Use it with --test: the full run takes hours."
        ),
    )
    return parser


def start_hail(local: bool) -> None:
    """
    Start Hail: the toolbox's local session, or the session of the cluster.

    :param local: Whether to start the local session (anonymous reads of the public
        bucket) instead of the cluster's (Dataproc, or Query-on-Batch after
        ``hailctl config set query/backend batch``).
    :return: None.
    """
    if local:
        init_hail()
    else:
        hl.init()


def read_release(data_type: str, test: bool) -> hl.Table:
    """
    Read a release Table, or only its test region.

    :param data_type: "exomes" or "genomes".
    :param test: Whether to read only :data:`TEST_INTERVAL`.
    :return: The release Table of the session's gnomAD version.
    """
    ht = get_gnomad_release(dataset="variant", data_type=data_type)
    if test:
        ht = hl.filter_intervals(
            ht, [hl.parse_locus_interval(TEST_INTERVAL, reference_genome="GRCh38")]
        )
    return ht
