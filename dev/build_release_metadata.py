"""
Summarize decoded release Hail Table globals into the JSON shipped with the package.

Reads the ``tests/fixtures/public/*.globals.json`` files written by
``decode_hail_globals.py`` and writes ``gnomad_toolbox/assistant/data/release_globals.json``,
which :mod:`gnomad_toolbox.assistant.fields` uses to answer questions such as "what index
of ``freq`` is ``afr_XX_adj``?" or "which VEP/GENCODE version annotated v4.1.1?".

Usage::

    python dev/build_release_metadata.py
"""

import json
import os

FIXTURES = os.path.join("tests", "fixtures", "public")
OUT = os.path.join("gnomad_toolbox", "assistant", "data", "release_globals.json")
TABLES = {
    "exomes_v4.1.1": "gnomad.exomes.v4.1.1.sites.globals.json",
    "genomes_v4.1.1": "gnomad.genomes.v4.1.1.sites.globals.json",
    "joint_v4.1": "gnomad.joint.v4.1.sites.globals.json",
}
SCHEMAS = {
    "exomes_v4.1.1": "gnomad.exomes.v4.1.1.sites.metadata.json.gz",
    "genomes_v4.1.1": "gnomad.genomes.v4.1.1.sites.metadata.json.gz",
    "joint_v4.1": "gnomad.joint.v4.1.sites.metadata.json.gz",
}


def summarize_freq(g: dict) -> dict:
    """
    Summarize frequency-related globals.

    :param g: Globals struct with freq_meta, freq_index_dict, freq_meta_sample_count,
        faf_meta, and faf_index_dict.
    :return: Summary dictionary.
    """
    freq_index = {d["key"]: d["value"] for d in g["freq_index_dict"]}
    counts = g.get("freq_meta_sample_count")
    metas = [{kv["key"]: kv["value"] for kv in m} for m in g["freq_meta"]]
    gen_ancs = sorted(
        {
            m["gen_anc"]
            for m in metas
            if "gen_anc" in m and "subset" not in m and "downsampling" not in m
        }
    )
    subsets = sorted({m["subset"] for m in metas if "subset" in m})
    faf_metas = [{kv["key"]: kv["value"] for kv in m} for m in g["faf_meta"]]
    return {
        "n_freq_entries": len(metas),
        "freq_index_dict": freq_index,
        "sample_count_by_freq_key": (
            {k: counts[i] for k, i in freq_index.items()} if counts else None
        ),
        "gen_anc_groups": gen_ancs,
        "subsets": subsets,
        "faf_gen_anc_groups": sorted(
            {m["gen_anc"] for m in faf_metas if "gen_anc" in m and "subset" not in m}
        ),
        "faf_index_dict": {d["key"]: d["value"] for d in g["faf_index_dict"]},
    }


def main() -> None:
    """
    Build the release metadata JSON.

    :return: None.
    """
    out = {
        "description": (
            "Facts read directly from the globals of the public gnomAD release Hail "
            "Tables (decoded without Java by dev/decode_hail_globals.py)."
        ),
        "tables": {},
    }
    for name, fname in TABLES.items():
        with open(os.path.join(FIXTURES, fname), encoding="utf-8") as f:
            decoded = json.load(f)
        g = decoded["globals"]
        entry = {"source": decoded["source"], "schema_file": SCHEMAS[name]}
        if "joint_globals" in g:
            for part in ["exomes_globals", "genomes_globals", "joint_globals"]:
                entry[part] = summarize_freq(g[part])
        else:
            entry.update(summarize_freq(g))
            entry["version"] = g["version"]
            entry["date"] = g["date"]
            entry["vep"] = {
                k: g["vep_globals"][k]
                for k in ["vep_version", "gencode_version", "mane_select_version"]
            }
            entry["vep115"] = {
                k: g["vep115_globals"][k]
                for k in ["vep_version", "gencode_version", "mane_select_version"]
            }
            entry["filtering_model"] = g["filtering_model"]
            entry["inbreeding_coeff_cutoff"] = g["inbreeding_coeff_cutoff"]
            entry["tool_versions"] = g["tool_versions"]
            entry["frequency_README"] = g["frequency_README"].strip()
        out["tables"][name] = entry
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
