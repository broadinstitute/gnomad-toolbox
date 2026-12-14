"""Offline tests for the column catalog: schemas, IDs, names, and the code it renders."""

import gzip
import json
import keyword
import os
import re

import black
import hail as hl
import pytest

from evals.hail_grade import build_row, evaluate, release_globals, release_table
from gnomad_toolbox.assistant.columns import (
    AGGREGATIONS,
    DEFAULT_COLUMNS,
    MAX_AGGREGATES,
    MAX_COLUMNS,
    MAX_GROUP_BY,
    TABLES,
    VARIANT_SHOWN,
    VARIANT_TABLES,
    _arg_names,
    _by_id,
    aggregate_words,
    aggregations_for,
    call_lines,
    check_aggregates,
    check_columns,
    check_group_by,
    check_variant_columns,
    column_words,
    describe_columns,
    describe_variant_columns,
    group_lines,
    group_names,
    hail_path,
    parse_type,
    select_lines,
    table_columns,
    table_schemas,
    table_values,
    totals_lines,
    type_name,
    variant_column_tables,
)
from gnomad_toolbox.assistant.recipes import release_version
from tests.test_assistant_runner import constraint_stand_in

PUBLIC = os.path.join(os.path.dirname(__file__), "fixtures", "public")
FIXTURES = {
    "exomes": "gnomad.exomes.v4.1.1.sites",
    "genomes": "gnomad.genomes.v4.1.1.sites",
    "joint": "gnomad.joint.v4.1.sites",
    "constraint": "gnomad.v4.1.2.constraint_metrics",
}


def test_parse_type() -> None:
    """Scala-syntax types parse to nested tuples and print as Hail names them."""
    t = parse_type(
        "Struct{a:Array[Int32],`b c`:Dict[String,Set[Float64]],l:Locus(GRCh38),"
        "h:Struct{bin_edges:Array[Float64],bin_freq:Array[Int64],n_smaller:Int64,"
        "n_larger:Int64}}"
    )
    assert t[0] == "struct"
    fields = dict(t[1])
    assert fields["a"] == ("array", "Int32")
    assert fields["b c"] == ("dict", "String", ("set", "Float64"))
    assert [type_name(fields[f]) for f in ("a", "b c", "l", "h")] == [
        "array<int32>",
        "dict<str, set<float64>>",
        "locus<GRCh38>",
        "histogram",
    ]


@pytest.mark.parametrize(
    "bad", ["Struct{a:Int32", "Struct{a:", "Array[Int32", "Int32 Int32", ""]
)
def test_parse_type_rejects(bad) -> None:
    """Truncated or trailing text is not a type."""
    with pytest.raises(ValueError, match="not a Hail type"):
        parse_type(bad)


def test_hail_path_indexes_keywords() -> None:
    """Fields named like Python keywords are indexed, not read as attributes."""
    assert hail_path(["info", "AS_FS"]) == "ht.info.AS_FS"
    assert hail_path(["lof", "gen_anc_obs", "global"]) == 'ht.lof.gen_anc_obs["global"]'


@pytest.mark.parametrize("table", TABLES)
def test_schemas_match_the_release_metadata(table) -> None:
    """The packaged schemas are the release tables' own, at the versions load_data reads."""
    path = os.path.join(PUBLIC, f"{FIXTURES[table]}.metadata.json.gz")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        spec = json.load(f)["table_type"]
    key, row = re.fullmatch(r"Table\{global:.*,key:\[(.*?)\],row:(.*)\}", spec).groups()
    schema = table_schemas()[table]
    assert schema["key"] == key.split(",") and schema["row"] == row
    if table != "constraint":
        assert schema["version"] == release_version(table)


@pytest.mark.parametrize("table", TABLES)
def test_catalog_ids_and_names_are_unique(table) -> None:
    """Every column has its own ID and names; only fields of one array share a name."""
    columns = table_columns(table)
    assert len({c.id for c in columns}) == len(columns)
    assert not set(table_schemas()[table]["key"]) & {c.id for c in columns}
    owner = {}
    for c in columns:
        for name in c.names:
            assert name.isidentifier() and not keyword.iskeyword(name), name
            tag = c.path if c.subfield else c.id
            assert owner.setdefault(name, tag) == tag, name


def test_catalog_contents() -> None:
    """Spot checks of IDs, names, types, descriptions, and grouping."""
    exomes = _by_id("exomes")
    afr = exomes["freq[afr_adj]"]
    assert afr.names == ("AC_afr", "AN_afr", "AF_afr", "homozygote_count_afr")
    assert afr.description.startswith("All individuals in afr (African")
    assert not any(re.search(r"\d", i) for i in exomes if i.startswith("freq["))
    assert exomes["in_silico_predictors.cadd.phred"].names == ("cadd_phred",)
    assert exomes["vep.transcript_consequences.hgvsp"].subfield == "hgvsp"
    assert exomes["vep.most_severe_consequence"].groupable
    assert exomes["filters"].groupable and exomes["filters"].type == "set<str>"
    assert not exomes["vep.allele_string"].groupable
    assert not exomes["vep.transcript_consequences.lof"].groupable
    joint = _by_id("joint")
    assert joint["joint.freq[adj]"].names[0] == "joint_AC"
    assert joint["exomes.faf[afr_adj]"].index == "ht.exomes_globals.faf_index_dict"
    constraint = _by_id("constraint")
    assert constraint["lof.oe_ci.upper"].names == ("loeuf",)
    assert not any(c.groupable for c in table_columns("constraint"))


@pytest.mark.parametrize("table", TABLES)
def test_describe_columns(table) -> None:
    """The picker's catalog lists defaults, categories in order, and every column."""
    out = describe_columns(table)
    assert out["defaults"] == DEFAULT_COLUMNS.get(table, [])
    if out["defaults"]:
        assert check_columns(table, out["defaults"]) == out["defaults"]
    assert len(out["columns"]) == len(table_columns(table))
    assert {c["category"] for c in out["columns"]} == set(out["categories"])
    assert {
        "id", "names", "type", "category", "description", "groupable", "aggregate"
    } == set(out["columns"][0])
    assert set(out["aggregations"]) == set(AGGREGATIONS)
    if table in ("exomes", "genomes"):
        assert out["categories"][0] == "Frequencies (freq)"


@pytest.mark.parametrize(
    "ids,error",
    [
        ([], "at least one"),
        ("filters", "list of column IDs"),
        ([1], "list of column IDs"),
        (["nope"], "'nope' is not a column of the exomes table"),
        (["locus"], "is not a column"),
        ([c.id for c in table_columns("exomes")][: MAX_COLUMNS + 1], "at most"),
    ],
)
def test_check_columns_rejects(ids, error) -> None:
    """Unknown, empty, and over-long column lists are refused."""
    with pytest.raises(ValueError, match=error):
        check_columns("exomes", ids)


def test_check_columns_strips_and_dedupes() -> None:
    """Repeats are dropped and the order kept."""
    assert check_columns("exomes", [" filters", "freq[adj]", "filters"]) == [
        "filters",
        "freq[adj]",
    ]
    with pytest.raises(ValueError, match="table must be one of"):
        check_columns("joint_v4", ["filters"])


@pytest.mark.parametrize(
    "table,column",
    [
        ("exomes", "freq[adj]"),
        ("exomes", "vep.transcript_consequences.lof"),
        ("exomes", "vep.id"),
        ("exomes", "nope"),
        ("constraint", "gene_flags"),
    ],
)
def test_check_group_by_rejects(table, column) -> None:
    """Only str/bool columns outside arrays (and filters) can group variants."""
    with pytest.raises(ValueError, match="cannot group variants"):
        check_group_by(table, column)


def test_call_lines_wraps_like_black() -> None:
    """Calls fit on one line, wrap their arguments, or explode one per line."""
    short = call_lines("result = ht.select", ["a=ht.a", "b=ht.b"])
    assert short == ["result = ht.select(a=ht.a, b=ht.b)"]
    args = [f"field_{i}=ht.info.field_{i}" for i in range(6)]
    split = call_lines(
        "counts = grouped.aggregate",
        ["n=hl.agg.count()", f"x=hl.agg.stats(ht.{'y' * 80}).stdev"],
    )
    assert split[2:5] == ["    x=hl.agg.stats(", f"        ht.{'y' * 80}", "    ).stdev,"]
    for lines in (call_lines("result = ht.select", args), short, split):
        code = "\n".join(lines) + "\n"
        assert black.format_str(code, mode=black.Mode()) == code
    one = call_lines("grouped = ht.group_by", ["x" * 90])
    assert one == ["grouped = ht.group_by(", f"    {'x' * 90}", ")"]


def _chunks(ids, size=MAX_COLUMNS):
    """Split IDs into lists of at most size."""
    return [ids[i : i + size] for i in range(0, len(ids), size)]


@pytest.mark.parametrize("table", TABLES)
def test_every_column_renders_and_builds(table) -> None:
    """
    Every column's code is black-formatted and builds on the real schema.

    Columns are taken in schema order and reversed, so every column appears next
    to different neighbours, in groups of at most MAX_COLUMNS.
    """
    ht = constraint_stand_in() if table == "constraint" else release_table(table)
    ids = [c.id for c in table_columns(table)]
    for chunk in _chunks(ids) + _chunks(ids[::-1]):
        lines, names = select_lines(table, chunk)
        code = "\n".join(lines) + "\n"
        assert black.format_str(code, mode=black.Mode()) == code
        namespace = {"ht": ht, "hl": hl}
        exec(code, namespace)  # noqa: S102
        assert list(namespace["result"].row) == list(ht.key) + names


@pytest.mark.parametrize("table", ["exomes", "genomes", "joint"])
def test_every_groupable_column_builds(table) -> None:
    """Grouping code builds for each groupable column and counts per value."""
    ht = release_table(table)
    for c in table_columns(table):
        if not c.groupable:
            continue
        lines, names = group_lines(table, [c.id])
        code = "\n".join(lines) + "\n"
        assert black.format_str(code, mode=black.Mode()) == code
        namespace = {"ht": ht, "hl": hl}
        exec(code, namespace)  # noqa: S102
        assert list(namespace["result"].row) == names
        assert names == [c.names[0], "n_variants"]


@pytest.mark.parametrize(
    "table,ids,spec,expected",
    [
        (
            "exomes",
            [
                "freq[afr_adj]",
                "faf[adj]",
                "in_silico_predictors.cadd.phred",
                "vep.transcript_consequences.hgvsp",
                "vep.transcript_consequences.lof",
            ],
            {
                "freq[afr_adj].AC": 5,
                "faf[adj].faf95": 0.01,
                "in_silico_predictors.cadd.phred": 21.5,
                "vep.transcript_consequences": [
                    {"hgvsp": "p.Arg1Ter", "lof": "HC", "gene_symbol": "PCSK9"}
                ],
            },
            {
                "AC_afr": 5,
                "faf95": 0.01,
                "cadd_phred": 21.5,
                "transcript_consequences": [{"hgvsp": "p.Arg1Ter", "lof": "HC"}],
            },
        ),
        (
            "joint",
            ["joint.freq[adj]", "exomes.freq[afr_adj]", "genomes.filters"],
            {
                "joint.freq[adj].AC": 7,
                "exomes.freq[afr_adj].AC": 2,
                "genomes.filters": ["AC0"],
            },
            {"joint_AC": 7, "exomes_AC_afr": 2, "genomes_filters": {"AC0"}},
        ),
    ],
)
def test_chosen_columns_read_the_right_values(table, ids, spec, expected) -> None:
    """Indexed entries go through the right index dict; arrays keep the chosen fields."""
    lines, _ = select_lines(table, ids)
    namespace = {"ht": release_table(table), "hl": hl}
    exec("\n".join(lines), namespace)  # noqa: S102
    out = evaluate(
        namespace["result"]._tir.new_row,
        {"row": build_row(table, spec), "global": release_globals(table)},
    )
    for name, value in expected.items():
        assert out[name] == value, name


def test_column_words() -> None:
    """Chosen columns are described with their paths; array fields are grouped."""
    words = column_words(
        "exomes",
        [
            "freq[adj]",
            "vep.transcript_consequences.hgvsp",
            "in_silico_predictors.cadd.phred",
            "vep.transcript_consequences.lof",
        ],
    )
    assert words == (
        "AC, AN, AF, homozygote_count (freq[adj]); transcript_consequences (hgvsp, "
        "lof of each vep.transcript_consequences); cadd_phred "
        "(in_silico_predictors.cadd.phred)"
    )


def test_aggregations_for() -> None:
    """Numbers take the number stats, true/false the counts, and text the counter."""
    numeric = ["sum", "mean", "median", "min", "max", "stdev"]
    for t in ("int32", "int64", "float32", "float64"):
        assert aggregations_for(t) == numeric
    assert aggregations_for("bool") == ["count_true", "fraction_true"]
    assert aggregations_for("str") == ["counts"]
    assert aggregations_for("array<str>") == []


def test_table_values() -> None:
    """Values are numbers, true/false, groupable text, and indexed entry fields."""
    assert table_values("constraint") == {}
    exomes = table_values("exomes")
    assert exomes["freq[adj].AF"].expr == "adj.AF"
    assert exomes["freq[adj].AF"].type == "float64"
    assert exomes["region_flags.lcr"].type == "bool"
    assert exomes["in_silico_predictors.cadd.phred"].type == "float32"
    assert "vep.transcript_consequences.lof" not in exomes
    assert "freq[adj]" not in exomes and "filters" not in exomes
    for v in exomes.values():
        assert aggregations_for(v.type)
        assert v.type != "str" or v.column.groupable
    joint = table_values("joint")
    assert joint["exomes.freq[adj].AF"].expr == "exomes_adj.AF"
    assert "joint.freq[adj].AC" in joint


def test_check_group_by_takes_several_columns() -> None:
    """Several columns, stripped and without repeats; extra IDs are allowed by name."""
    assert check_group_by(
        "exomes", ["vep.most_severe_consequence", " filters", "filters"]
    ) == ["vep.most_severe_consequence", "filters"]
    assert check_group_by("exomes", "filters") == ["filters"]
    extra = {"gene_symbols": "counts per listed gene"}
    assert check_group_by("exomes", ["gene_symbols", "filters"], extra) == [
        "gene_symbols",
        "filters",
    ]
    with pytest.raises(ValueError, match=r"or gene_symbols \(counts per listed"):
        check_group_by("exomes", ["regions"], extra)


@pytest.mark.parametrize(
    "ids,error",
    [
        ([], "at least one"),
        ([1], "list of column IDs"),
        (
            [c.id for c in table_columns("exomes") if c.groupable][: MAX_GROUP_BY + 1],
            f"at most {MAX_GROUP_BY}",
        ),
    ],
)
def test_check_group_by_rejects_lists(ids, error) -> None:
    """Empty, non-text, and over-long lists are refused."""
    with pytest.raises(ValueError, match=error):
        check_group_by("exomes", ids)


def test_check_aggregates() -> None:
    """Aggregations are normalized, deduplicated, and kept in order."""
    assert check_aggregates(
        "exomes",
        [" sum : freq[adj].AF", "count_true:region_flags.lcr", "sum:freq[adj].AF"],
    ) == ["sum:freq[adj].AF", "count_true:region_flags.lcr"]
    assert check_aggregates("genomes", "counts:vep.variant_class") == [
        "counts:vep.variant_class"
    ]
    assert check_aggregates("joint", ["max:joint.freq[adj].AF"]) == [
        "max:joint.freq[adj].AF"
    ]


@pytest.mark.parametrize(
    "table,specs,error",
    [
        ("exomes", ["sum"], "'sum' is not an aggregation"),
        ("exomes", ["total:freq[adj].AF"], "is not an aggregation; write NAME:COLUMN"),
        ("exomes", ["sum:nope"], "'nope' cannot be aggregated in the exomes table"),
        ("exomes", ["sum:freq[adj]"], "cannot be aggregated"),
        ("exomes", ["counts:vep.transcript_consequences.lof"], "cannot be aggregated"),
        (
            "exomes",
            ["sum:region_flags.lcr"],
            r"sum does not apply to region_flags.lcr \(bool\); choose count_true, "
            "fraction_true",
        ),
        ("exomes", ["mean:vep.variant_class"], "choose counts"),
        ("constraint", ["sum:lof.oe"], "cannot be aggregated in the constraint"),
        ("exomes", [], "at least one"),
        ("exomes", [1], "list of NAME:COLUMN strings"),
        (
            "exomes",
            [f"sum:{v}" for v in list(table_values("exomes"))[: MAX_AGGREGATES + 1]],
            f"at most {MAX_AGGREGATES}",
        ),
    ],
)
def test_check_aggregates_rejects(table, specs, error) -> None:
    """Unknown names and values, and names that do not fit the value, are refused."""
    with pytest.raises(ValueError, match=error):
        check_aggregates(table, specs)


def _aggregate_chunks(table):
    """Each value with its first aggregation, then one value of each type with all."""
    values = table_values(table)
    specs = [f"{aggregations_for(v.type)[0]}:{i}" for i, v in values.items()]
    first = {}
    for i, v in values.items():
        first.setdefault(v.type, i)
    for type_, i in first.items():
        specs += [f"{a}:{i}" for a in aggregations_for(type_)[1:]]
    return _chunks(specs, MAX_AGGREGATES)


@pytest.mark.parametrize("table", ["exomes", "genomes", "joint"])
def test_every_value_aggregates_and_builds(table, monkeypatch) -> None:
    """Every value's aggregations are black-formatted and build, grouped or not."""
    ht = release_table(table)
    key = next(c.id for c in table_columns(table) if c.groupable)
    aggregate = hl.Table.aggregate
    # A stand-in table has no rows to read: build the expression, do not run it.
    monkeypatch.setattr(
        hl.Table, "aggregate", lambda self, expr: aggregate(self, expr, _localize=False)
    )
    for chunk in _aggregate_chunks(table):
        assert check_aggregates(table, chunk) == chunk
        grouped, names = group_lines(table, [key], chunk)
        totals, total_names = totals_lines(table, chunk)
        assert names == [*group_names(table, [key]), *total_names]
        for lines in (grouped, totals):
            code = "\n".join(lines) + "\n"
            assert black.format_str(code, mode=black.Mode()) == code
        namespace = {"ht": ht, "hl": hl}
        exec("\n".join(grouped), namespace)  # noqa: S102
        assert list(namespace["result"].row) == names
        exec("\n".join(totals), namespace)  # noqa: S102
        assert list(namespace["result"].dtype) == total_names


def test_group_and_totals_lines() -> None:
    """Indexed entries are read once; listed columns are exploded first."""
    lines, names = group_lines(
        "exomes",
        ["gene_symbols", "vep.most_severe_consequence"],
        ["sum:freq[adj].AF", "max:freq[adj].AC", "count_true:region_flags.lcr"],
        explode=("gene_symbols", "gene"),
    )
    assert lines[:2] == [
        'ht = ht.explode(ht.gene_symbols, name="gene")',
        'adj = ht.freq[ht.freq_index_dict["adj"]]',
    ]
    assert "    gene=ht.gene, most_severe_consequence=ht.vep.most_severe_consequence" in (
        lines
    )
    assert names == [
        "gene",
        "most_severe_consequence",
        "n_variants",
        "sum_AF",
        "max_AC",
        "count_true_region_flags_lcr",
    ]
    lines, names = totals_lines("exomes", ["mean:in_silico_predictors.cadd.phred"])
    assert lines == [
        "totals = hl.struct(",
        "    n_variants=hl.agg.count(),",
        "    mean_cadd_phred=hl.agg.mean(ht.in_silico_predictors.cadd.phred),",
        ")",
        "result = ht.aggregate(totals)",
    ]
    assert names == ["n_variants", "mean_cadd_phred"]
    assert aggregate_words("exomes", ["fraction_true:region_flags.lcr"]) == [
        "fraction_true_region_flags_lcr (fraction of variants where "
        "region_flags.lcr is true)"
    ]
    assert group_names("exomes", ["filters", "regions"]) == ["filters", "regions"]
    with pytest.raises(ValueError, match="both be named 'a'"):
        _arg_names(["a=ht.a", "b=ht.b", "a=ht.c"])


@pytest.mark.parametrize("table", VARIANT_TABLES)
def test_variant_shown_columns_exist(table) -> None:
    """The fields a variant lookup always shows are columns of its table."""
    assert set(VARIANT_SHOWN[table]) <= set(_by_id(table))


def test_describe_variant_columns() -> None:
    """A variant lookup can add the columns it does not show, from the tables it reads."""
    out = describe_variant_columns(["joint", "genomes", "exomes"])
    assert out["table"] == "variant"
    assert out["tables"] == ["exomes", "genomes", "joint"]
    assert out["versions"] == {
        t: table_schemas()[t]["version"] for t in ("exomes", "genomes", "joint")
    }
    assert out["defaults"] == [] and out["aggregations"] == {}
    by_id = {c["id"]: c for c in out["columns"]}
    assert len(by_id) == len(out["columns"])
    assert by_id["in_silico_predictors.cadd.phred"]["tables"] == ["exomes", "genomes"]
    assert by_id["freq[ami_adj]"]["tables"] == ["genomes"]
    assert by_id["joint.freq[nfe_adj]"]["tables"] == ["joint"]
    assert by_id["vep.transcript_consequences.impact"]["names"] == [
        "transcript_consequences"
    ]
    assert not any(i.startswith("region_flags.") for i in by_id)
    for table in VARIANT_TABLES:
        assert not set(VARIANT_SHOWN[table]) & set(by_id)
    assert not any(c["groupable"] or c["aggregate"] for c in out["columns"])
    assert {c["category"] for c in out["columns"]} == set(out["categories"])
    found = describe_variant_columns(["genomes"], search="cadd phred")
    assert [c["id"] for c in found["columns"]] == ["in_silico_predictors.cadd.phred"]
    assert found["versions"] == {"genomes": table_schemas()["genomes"]["version"]}


def test_check_variant_columns() -> None:
    """No columns is allowed; repeats are dropped; each column names its tables."""
    assert check_variant_columns(["exomes"], []) == []
    tables = ["exomes", "genomes", "joint"]
    ids = [" freq[nfe_adj]", "joint.freq[nfe_adj]", "freq[nfe_adj]"]
    assert check_variant_columns(tables, ids) == ["freq[nfe_adj]", "joint.freq[nfe_adj]"]
    assert variant_column_tables(tables, ["freq[nfe_adj]", "joint.freq[nfe_adj]"]) == {
        "freq[nfe_adj]": ("exomes", "genomes"),
        "joint.freq[nfe_adj]": ("joint",),
    }


@pytest.mark.parametrize(
    "tables,ids,error",
    [
        (["exomes"], ["filters"], "'filters' is shown already"),
        (["exomes"], ["region_flags.lcr"], "is shown already"),
        (["joint"], ["joint.grpmax.AF"], "is shown already"),
        (["exomes"], ["joint.freq[adj]"], "not a column of the exomes table;"),
        (["exomes", "genomes"], ["nope"], "of the exomes or genomes tables;"),
        (["exomes"], "filters", "list of column IDs"),
        ([], ["filters"], "Choose at least one of exomes, genomes, joint"),
        (
            ["exomes"],
            [c["id"] for c in describe_variant_columns(["exomes"])["columns"]][
                : MAX_COLUMNS + 1
            ],
            "at most",
        ),
    ],
)
def test_check_variant_columns_rejects(tables, ids, error) -> None:
    """Columns always shown, or in none of the tables read, are refused."""
    with pytest.raises(ValueError, match=error):
        check_variant_columns(tables, ids)
