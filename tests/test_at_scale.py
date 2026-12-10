"""Offline tests for the scripts that run whole-table questions on a cluster."""

import json

import hail as hl
import pytest

import gnomad_toolbox.at_scale.common as common
from evals.hail_grade import init_hail, release_table
from gnomad_toolbox.at_scale import (
    common_clinvar_pathogenic,
    knockout_genes,
    plof_frequency_bins,
)

SCRIPTS = [plof_frequency_bins, knockout_genes, common_clinvar_pathogenic]


@pytest.fixture
def written(monkeypatch, tmp_path):
    """Send Hail's file writes and Table exports to a local directory."""
    init_hail()
    exported = []
    monkeypatch.setattr(hl, "hadoop_open", lambda path, mode: open(path, mode))
    monkeypatch.setattr(hl.Table, "export", lambda self, path: exported.append(path))
    monkeypatch.setattr(hl, "eval", lambda expr: hl.Struct(n=2, gene="PCSK9"))
    return tmp_path, exported


def test_save_result_values_as_json(written) -> None:
    """Values and evaluated expressions are written as JSON, as the tools show them."""
    tmp_path, exported = written
    path = str(tmp_path / "bins")
    common.save_result({"AC0": 3, "singletons": 5}, path)
    with open(f"{path}.json", encoding="utf-8") as f:
        assert json.load(f) == {"AC0": 3, "singletons": 5}
    common.save_result(hl.literal(1), path)
    with open(f"{path}.json", encoding="utf-8") as f:
        assert json.load(f) == {"n": 2, "gene": "PCSK9"}
    assert not exported


def test_save_result_tables_as_tsv(written) -> None:
    """A Table is exported as a TSV; each Table or expression of a dict on its own."""
    tmp_path, exported = written
    ht = release_table("exomes")
    path = str(tmp_path / "result")
    common.save_result(ht, path)
    common.save_result({"exomes": ht, "n": hl.literal(1)}, path)
    assert exported == [f"{path}.tsv.bgz", f"{path}.exomes.tsv.bgz"]
    with open(f"{path}.n.json", encoding="utf-8") as f:
        assert json.load(f) == {"n": 2, "gene": "PCSK9"}


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda s: s.__name__.split(".")[-1])
def test_script_arguments(script) -> None:
    """Every script needs --output and reads all of exomes on a cluster by default."""
    parser = script.get_script_argument_parser()
    with pytest.raises(SystemExit):
        parser.parse_args([])
    args = parser.parse_args(["--output", "gs://bucket/answer"])
    assert (args.data_type, args.test, args.local) == ("exomes", False, False)
    args = parser.parse_args(
        ["--output", "out", "--data-type", "genomes", "--test", "--local"]
    )
    assert (args.data_type, args.test, args.local) == ("genomes", True, True)


@pytest.mark.parametrize(
    "script,transform,extra,kwargs",
    [
        (
            plof_frequency_bins,
            "count_plof_by_freq_bin",
            ["--lof-hc"],
            {"lof_hc": True},
        ),
        (knockout_genes, "knockout_genes", [], {}),
        (
            common_clinvar_pathogenic,
            "common_clinvar_pathogenic",
            ["--min-faf", "0.1"],
            {"min_faf": 0.1},
        ),
    ],
    ids=["plof_frequency_bins", "knockout_genes", "common_clinvar_pathogenic"],
)
def test_script_main(monkeypatch, script, transform, extra, kwargs) -> None:
    """A script starts Hail, reads the release Table, and writes the answer to --output."""
    calls = []

    class Answer:
        def flatten(self):
            return self

    answer = Answer()
    monkeypatch.setattr(script, "start_hail", lambda local: calls.append(local))
    monkeypatch.setattr(
        script, "read_release", lambda data_type, test: ("ht", data_type, test)
    )
    monkeypatch.setattr(
        script, transform, lambda ht, **kw: calls.append((ht, kw)) or answer
    )
    monkeypatch.setattr(
        script, "save_result", lambda value, path: calls.append((value, path))
    )
    args = ["--output", "gs://bucket/answer", "--test", "--local", *extra]
    script.main(script.get_script_argument_parser().parse_args(args))
    assert calls == [
        True,
        (("ht", "exomes", True), kwargs),
        (answer, "gs://bucket/answer"),
    ]


def test_read_release_test_region(monkeypatch) -> None:
    """--test reads only chr22 of the release Table."""
    init_hail()
    ht = release_table("exomes")
    monkeypatch.setattr(common, "get_gnomad_release", lambda **kwargs: ht)
    # Hail evaluates the interval to filter on, which the grader cannot do.
    monkeypatch.setattr(hl, "filter_intervals", lambda t, i: (t, i))
    assert common.read_release("exomes", test=False) is ht
    table, (interval,) = common.read_release("exomes", test=True)
    assert table is ht and '(Str "chr22")' in str(interval._ir)
