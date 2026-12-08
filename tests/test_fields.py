"""Tests for field documentation and dataset facts, checked against release globals."""

import gzip
import json
import os

import pytest

from gnomad_toolbox.assistant.fields import (
    FIELD_DOCS,
    describe_datasets,
    explain_field,
    load_release_globals,
)
from gnomad_toolbox.assistant.reference import FAF_GEN_ANC_GROUPS
from gnomad_toolbox.load_data import VARIANT_DATA
from tests.conftest import PUBLIC

TABLES = {
    "exomes": "exomes_v4.1.1",
    "genomes": "genomes_v4.1.1",
    "joint": "joint_v4.1",
}


def table_globals(dt: str) -> dict:
    """
    Return the decoded globals for one v4 data type.

    :param dt: Data type ("exomes", "genomes", "joint").
    :return: Globals dictionary (joint_globals for the joint table).
    """
    t = load_release_globals()[TABLES[dt]]
    return t["joint_globals"] if dt == "joint" else t


def test_every_entry_is_complete() -> None:
    """Every field has the required keys and at least one source."""
    for name, doc in FIELD_DOCS.items():
        for key in ["summary", "definition", "hail", "pitfalls", "sources"]:
            assert key in doc, f"{name} lacks {key}"
        assert doc["sources"], name
    assert len(FIELD_DOCS) >= 35


def test_every_alias_resolves() -> None:
    """Every alias, and prefixed names like ht.<field>, resolve to their entry."""
    for name, doc in FIELD_DOCS.items():
        for alias in [name] + doc["aliases"]:
            assert explain_field(alias)["found"], alias
    assert explain_field("ht.freq_index_dict")["field"] == "freq_index_dict"
    assert explain_field("faf95_grpmax")["field"] == "fafmax"


def test_unknown_field_suggests() -> None:
    """Misspelled fields return close matches."""
    doc = explain_field("freq_indx_dict")
    assert not doc["found"] and "freq_index_dict" in doc["suggestions"]


@pytest.mark.parametrize("dt", ["exomes", "genomes", "joint"])
def test_adj_and_raw_indices(dt) -> None:
    """freq[0] is adj and freq[1] is raw in every v4 release table, as documented."""
    index = table_globals(dt)["freq_index_dict"]
    assert index["adj"] == 0 and index["raw"] == 1


@pytest.mark.parametrize("dt", ["exomes", "genomes", "joint"])
def test_faf_groups_match_globals(dt) -> None:
    """The FAF groups quoted in caveats are exactly those in faf_meta."""
    assert FAF_GEN_ANC_GROUPS[dt] == table_globals(dt)["faf_gen_anc_groups"]


@pytest.mark.parametrize("dt", ["exomes", "genomes", "joint"])
def test_sample_counts_match_globals(dt) -> None:
    """The adj sample counts quoted in the joint entry are the globals' counts."""
    count = table_globals(dt)["sample_count_by_freq_key"]["adj"]
    assert f"{count:,}" in FIELD_DOCS["joint"]["definition"]


def test_annotation_versions_match_globals() -> None:
    """The toolbox's VEP/GENCODE versions for v4.1.1 match the HT globals."""
    versions = VARIANT_DATA["4.1.1"]["dataset_versions"]
    for dt in ["exomes", "genomes"]:
        g = table_globals(dt)
        assert g["version"] == "4.1.1" and dt in VARIANT_DATA["4.1.1"]["data_types"]
        for which, struct in [("default", "vep"), ("latest", "vep115")]:
            assert g[struct]["vep_version"] == f"v{versions['vep'][which]}"
            gencode = versions["gencode"][which][1:]
            assert g[struct]["gencode_version"] == f"Release {gencode}"
    assert "joint" in VARIANT_DATA["4.1"]["data_types"]


def test_documented_readme_key_bug() -> None:
    """The HT README's example key uses hyphens that the real keys do not."""
    g = table_globals("exomes")
    assert "afr-XX-adj" in g["frequency_README"]
    assert "afr-XX-adj" not in g["freq_index_dict"]
    assert "afr_XX_adj" in g["freq_index_dict"]
    assert "ami_XX_adj" not in g["freq_index_dict"]
    assert "ami" not in g["gen_anc_groups"]
    assert "ami" in table_globals("genomes")["gen_anc_groups"]


def test_filter_cutoffs_quoted_from_globals() -> None:
    """The VQSR cutoffs quoted in the filters entry are the globals' values."""
    text = " ".join(FIELD_DOCS["filters"]["pitfalls"])
    for dt in ["exomes", "genomes"]:
        model = table_globals(dt)["filtering_model"]
        for cutoff in ["snv_cutoff", "indel_cutoff"]:
            assert f"{model[cutoff]['min_score']:g}" in text
    assert table_globals("exomes")["inbreeding_coeff_cutoff"] == -0.3


def table_schema(name: str) -> str:
    """
    Return a release HT's row type string from its metadata.json.gz fixture.

    :param name: Table file stem, e.g. "gnomad.joint.v4.1.sites".
    :return: Scala-style table type string.
    """
    with gzip.open(os.path.join(PUBLIC, f"{name}.metadata.json.gz"), "rt") as f:
        return json.load(f)["table_type"]


@pytest.mark.parametrize(
    "field,path,schema,typed",
    [
        (
            "cmh",
            "ht.freq_comparison_stats.cochran_mantel_haenszel_test.p_value",
            "gnomad.joint.v4.1.sites",
            "cochran_mantel_haenszel_test:Struct{p_value:Float64",
        ),
        (
            "stat_union",
            "ht.freq_comparison_stats.stat_union.p_value",
            "gnomad.joint.v4.1.sites",
            "stat_union:Struct{p_value:Float64",
        ),
        (
            "joint",
            "ht.exomes.filters",
            "gnomad.joint.v4.1.sites",
            "exomes:Struct{filters:Set[String]",
        ),
        (
            "joint",
            "ht.genomes.filters",
            "gnomad.joint.v4.1.sites",
            "genomes:Struct{filters:Set[String]",
        ),
        (
            "mane_select",
            "hl.is_defined(tc.mane_select)",
            "gnomad.exomes.v4.1.1.sites",
            "mane_select:String",
        ),
    ],
)
def test_hail_paths_match_schema(field, path, schema, typed) -> None:
    """The Hail paths that code-writing evals needed are given and match the HT schema."""
    assert path in explain_field(field)["hail"]
    assert typed in table_schema(schema)


def test_joint_index_dicts_match_globals() -> None:
    """The joint HT's per-struct index dicts are named and differ as documented."""
    g = load_release_globals()["joint_v4.1"]
    assert g["joint_globals"]["freq_index_dict"]["afr_adj"] == 8
    assert g["exomes_globals"]["freq_index_dict"]["afr_adj"] == 2
    assert "freq_index_dict" not in g
    for field in ["freq_index_dict", "joint"]:
        hail = explain_field(field)["hail"]
        for struct in ["joint", "exomes", "genomes"]:
            assert f"ht.{struct}_globals.freq_index_dict" in hail
    joint_text = " ".join(explain_field("freq_index_dict")["pitfalls"])
    assert "afr_adj is 8 in joint_globals but 2 in exomes_globals" in joint_text


def test_exome_fafmax_pitfall_matches_schema() -> None:
    """Only the exome sites HT nests fafmax by subset, as the pitfall says."""
    doc = explain_field("faf95_grpmax")
    assert "no top-level ht.fafmax.faf95_max" in " ".join(doc["pitfalls"])
    flat = "fafmax:Struct{faf95_max:Float64"
    exomes = table_schema("gnomad.exomes.v4.1.1.sites")
    assert "fafmax:Struct{gnomad:Struct{faf95_max:Float64" in exomes
    assert "non_ukb:Struct{faf95_max:Float64" in exomes
    assert flat not in exomes
    assert flat in table_schema("gnomad.genomes.v4.1.1.sites")
    assert table_schema("gnomad.joint.v4.1.sites").count(flat) == 3


def test_describe_datasets() -> None:
    """The dataset description gives the toolbox versions, release facts, and setup."""
    d = describe_datasets()
    assert d["toolbox_versions"]["variant"]["4.1"]["data_types"] == ["joint"]
    assert d["toolbox_versions"]["session_default"]["version"] == "4.1.1"
    assert d["release_tables"]["exomes_v4.1.1"]["adj_sample_count"] == 730947
    assert "UNAUTHENTICATED" in d["setup"]["gcs_connector"]
    assert d["local_limits"]
