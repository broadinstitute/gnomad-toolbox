"""Reference vocabulary and source pointers shared by the assistant modules."""

from typing import Dict, List

# Sources quoted in field documentation.
BROWSER_REF = "gnomad-browser@5e1ff276 (origin/main, 2026-09-21)"
METHODS_REF = "gnomad_methods@70a1594d (origin/main)"
PUBLIC_BUCKET = "gs://gcp-public-data--gnomad"

# Genetic ancestry group labels (gnomad_methods gnomad/sample_qc/ancestry.py
# GEN_ANC_NAMES). gnomAD v2 used "oth" where v4 uses "remaining".
GEN_ANC_LABELS: Dict[str, str] = {
    "afr": "African/African-American",
    "ami": "Amish",
    "amr": "Admixed American",
    "asj": "Ashkenazi Jewish",
    "eas": "East Asian",
    "fin": "Finnish",
    "mid": "Middle Eastern",
    "nfe": "Non-Finnish European",
    "oth": "Other",
    "remaining": "Remaining individuals",
    "sas": "South Asian",
}

# Groups that have a filtering allele frequency in the v4 release tables, read from
# `faf_meta` in the release HT globals (gnomad_toolbox/assistant/data/
# release_globals.json). Groups not listed (e.g. asj, fin, remaining) never appear
# as the FAF grpmax group.
FAF_GEN_ANC_GROUPS: Dict[str, List[str]] = {
    "exomes": ["afr", "amr", "eas", "mid", "nfe", "sas"],
    "genomes": ["afr", "amr", "eas", "nfe", "sas"],
    "joint": ["afr", "amr", "eas", "mid", "nfe", "sas"],
}

# VEP consequence terms in each category of
# gnomad_toolbox.filtering.vep.filter_by_consequence_category (which follows the
# browser's consequence category filter). Any consequence not listed is "other".
CONSEQUENCE_CATEGORIES: Dict[str, List[str]] = {
    "plof": [
        "transcript_ablation",
        "splice_acceptor_variant",
        "splice_donor_variant",
        "stop_gained",
        "frameshift_variant",
    ],
    "missense": [
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
        "missense_variant",
    ],
    "synonymous": ["synonymous_variant"],
}
