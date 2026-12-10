"""
Catalogue of the toolbox's public functions and what each one filters.

The notes say, in plain words, what each function keeps and what it does not filter
by default. Recipes use them to explain their code, and the code runner attaches them
for every toolbox function a piece of code calls.
"""

import ast
import inspect
from types import ModuleType
from typing import Any, Dict, List

import gnomad_toolbox.analysis.general as analysis_general
import gnomad_toolbox.filtering.constraint as filtering_constraint
import gnomad_toolbox.filtering.frequency as filtering_frequency
import gnomad_toolbox.filtering.pext as filtering_pext
import gnomad_toolbox.filtering.variant as filtering_variant
import gnomad_toolbox.filtering.vep as filtering_vep
import gnomad_toolbox.load_data as load_data

MODULES: List[ModuleType] = [
    load_data,
    filtering_variant,
    filtering_frequency,
    filtering_vep,
    filtering_constraint,
    filtering_pext,
    analysis_general,
]

NO_PASS = "No PASS filter: variants failing QC (non-empty filters) are kept."
NO_AF = "No frequency filter."

FUNCTION_NOTES: Dict[str, Dict[str, Any]] = {
    "get_gnomad_release": {
        "does": (
            "Loads a gnomAD release Hail Table (variant, constraint, coverage, "
            "...) for a data type and version from the public bucket."
        ),
        "applies": [],
        "does_not_apply": ["No filters of any kind."],
    },
    "get_compatible_dataset_versions": {
        "does": (
            "Looks up which version of another dataset (VEP, GENCODE, coverage, "
            "constraint, ...) goes with a gnomAD release."
        ),
        "applies": [],
        "does_not_apply": [],
    },
    "cache_dir": {
        "does": (
            "Returns the directory of the toolbox's local caches (e.g. GENCODE rows "
            "already read), Hail's temporary files and log."
        ),
        "applies": [],
        "does_not_apply": [],
    },
    "get_gencode_features": {
        "does": (
            "Returns the GENCODE gene, CDS, UTR, and exon rows of genes; GENCODE is "
            "read once per gene, then the rows come from a local cache."
        ),
        "applies": ["Gene symbols matched in any case."],
        "does_not_apply": [],
    },
    "get_single_variant": {
        "does": "Filters the variant Table to one locus and allele pair.",
        "applies": ["Locus and alleles equal the requested variant."],
        "does_not_apply": [NO_PASS, NO_AF],
    },
    "get_variants": {
        "does": "Filters the variant Table to a list of variants.",
        "applies": [
            "Locus and alleles equal one of the requested variants; variants not in "
            "the Table are absent from the result.",
        ],
        "does_not_apply": [NO_PASS, NO_AF],
    },
    "filter_by_intervals": {
        "does": "Filters the variant Table to genomic intervals (plus padding_bp).",
        "applies": ["Variants inside the intervals, padded by padding_bp."],
        "does_not_apply": [NO_PASS, NO_AF],
    },
    "filter_by_regions": {
        "does": (
            "Filters the variant Table to several regions (both ends included), and "
            "adds regions (the requested regions each variant is in)."
        ),
        "applies": ["Variants inside any of the regions, both ends included."],
        "does_not_apply": [NO_PASS, NO_AF, "No consequence filter."],
    },
    "filter_by_gene_symbol": {
        "does": "Keeps the variants the gnomAD browser lists for a gene.",
        "applies": [
            "Variants in the gene's GENCODE interval and in or within "
            "exon_padding_bp (default 75 bp) of its CDS, else UTR, else exons.",
        ],
        "does_not_apply": [NO_PASS, NO_AF, "No consequence filter."],
    },
    "filter_by_gene_symbols": {
        "does": (
            "Keeps the variants the gnomAD browser lists for each of several genes, "
            "and adds gene_symbols (the requested genes each variant is in)."
        ),
        "applies": [
            "For each gene: variants in its GENCODE interval and in or within "
            "exon_padding_bp (default 75 bp) of its CDS, else UTR, else exons.",
        ],
        "does_not_apply": [NO_PASS, NO_AF, "No consequence filter."],
    },
    "get_age_distribution": {
        "does": "Returns the age histograms of carriers of one variant.",
        "applies": ["One variant."],
        "does_not_apply": [NO_PASS],
    },
    "get_ancestry_callstats": {
        "does": "Selects adj AC/AF/AN/homozygote_count per genetic ancestry group.",
        "applies": [
            "Frequencies from adj (high-quality) genotypes, one struct per "
            "requested group; the filters field is kept for reference.",
            "subset= uses a subset's groups: non_ukb (exomes), hgdp or tgp "
            "(genomes). On the joint Table, the joint callstats, with "
            "exomes_filters and genomes_filters.",
        ],
        "does_not_apply": [NO_PASS],
    },
    "get_single_variant_ancestry_callstats": {
        "does": "get_single_variant, then get_ancestry_callstats.",
        "applies": [
            "One variant; adj frequencies for each requested genetic ancestry group.",
        ],
        "does_not_apply": [NO_PASS, "Does not work on the joint Table."],
    },
    "filter_by_max_af": {
        "does": "Keeps variants whose AF in one freq group is at most max_af.",
        "applies": [
            "AF of freq[freq_index_dict[freq_key]] (default adj) <= max_af; "
            "variants with missing AF (AN = 0) are dropped unless "
            "include_missing=True.",
        ],
        "does_not_apply": [NO_PASS, "Does not work on the joint Table."],
    },
    "filter_by_consequence_category": {
        "does": "Keeps variants in the chosen VEP consequence categories.",
        "applies": [
            "The variant's most severe consequence is in the chosen categories "
            "(pLoF, missense/inframe indel, synonymous, other): in any transcript "
            "of any gene (vep.most_severe_consequence), or with gene_symbol, in the "
            "transcripts of the gene(s), as on the browser's gene page.",
            "PASS only (empty filters) unless pass_filters=False.",
        ],
        "does_not_apply": [NO_AF, "Does not work on the joint Table."],
    },
    "get_gene_intervals": {
        "does": "Returns the GENCODE interval(s) of a gene symbol.",
        "applies": [],
        "does_not_apply": [],
    },
    "filter_to_high_confidence_loftee": {
        "does": "Keeps variants that are LOFTEE high-confidence pLoF.",
        "applies": [
            "LOFTEE HC in an Ensembl transcript (of gene_symbol, or any of a list of "
            "genes, if given); "
            "vep.transcript_consequences is rewritten to those transcripts and rows "
            "left with none are dropped.",
            "Optionally only transcripts without LOFTEE flags (no_lof_flags), MANE "
            "Select (mane_select_only), or canonical (canonical_only).",
        ],
        "does_not_apply": [NO_PASS, NO_AF],
    },
    "get_observed_plofs_for_gene_constraint": {
        "does": "Rebuilds the observed pLoF variants counted in gene constraint.",
        "applies": [
            "Exomes; PASS; SNVs; adj AF <= 0.001; exome coverage at or above the "
            "version's cutoff (v4.1.1 and v4.1.2: at least 20% of possible alleles "
            "called, from the all sites allele number table); LOFTEE HC in the canonical "
            "transcript of the gene.",
        ],
        "does_not_apply": [],
    },
    "annotate_an_percent": {
        "does": (
            "Adds AN_percent to an all sites allele number Table: the adj AN as a "
            "percent of the alleles possible at the site (2 per sample; on chrX "
            "and chrY outside the PARs, 2 per XX and 1 per XY sample, or 1 per XY "
            "sample), truncated to an integer."
        ),
        "applies": [],
        "does_not_apply": ["No filter; every row is kept."],
    },
    "get_gene_constraint": {
        "does": (
            "Returns the gene constraint metrics (pLI, LOEUF, missense Z, "
            "obs/exp) for one gene or a list of genes."
        ),
        "applies": [
            "Rows for the gene symbol(s) (exact match); Ensembl MANE Select or "
            "canonical transcripts unless a transcript is given (RefSeq rows "
            "dropped unless ensembl_only=False).",
        ],
        "does_not_apply": [],
    },
    "get_pext_for_variant": {
        "does": "Returns the annotation-level pext (expression) scores for a variant.",
        "applies": ["One variant."],
        "does_not_apply": [],
    },
    "get_variant_count_by_freq_bin": {
        "does": "Counts variants in adj allele frequency bins.",
        "applies": ["PASS only unless pass_only=False."],
        "does_not_apply": [
            "Scans the whole Table unless a pre-filtered ht= is passed; too slow "
            "on a laptop for a whole release Table.",
        ],
    },
}


def public_functions() -> Dict[str, Any]:
    """
    Find the public functions defined in the toolbox's Hail modules.

    :return: Mapping of function name to the function.
    """
    funcs = {}
    for module in MODULES:
        for name, func in inspect.getmembers(module, inspect.isfunction):
            if func.__module__ == module.__name__ and not name.startswith("_"):
                funcs[name] = func
    return funcs


def list_toolbox_functions() -> List[Dict[str, Any]]:
    """
    Describe every public toolbox function: import path, signature, docs, and filters.

    :return: One dictionary per function.
    """
    out = []
    for name, func in public_functions().items():
        notes = FUNCTION_NOTES.get(name, {})
        out.append(
            {
                "name": name,
                "import": f"from {func.__module__} import {name}",
                "signature": f"{name}{inspect.signature(func)}",
                "docstring": inspect.getdoc(func) or "",
                "does": notes.get("does", ""),
                "applies": notes.get("applies", []),
                "does_not_apply": notes.get("does_not_apply", []),
            }
        )
    return out


def toolbox_calls(code: str) -> List[str]:
    """
    List the toolbox functions that a piece of code calls, in order of first call.

    :param code: Python code.
    :return: Function names imported from gnomad_toolbox and called in the code.
    """
    tree = ast.parse(code)
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith(
            "gnomad_toolbox"
        ):
            imported.update(alias.asname or alias.name for alias in node.names)
    known = public_functions()
    calls = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            name = None
            if isinstance(node.func, ast.Name) and node.func.id in imported:
                name = node.func.id
            elif isinstance(node.func, ast.Attribute) and node.func.attr in known:
                name = node.func.attr
            if name and name not in calls:
                calls.append(name)
    calls.sort(key=lambda n: code.find(n + "("))
    return calls


def notes_for(names: List[str]) -> List[Dict[str, Any]]:
    """
    Return the filter notes for toolbox functions, by name.

    :param names: Function names.
    :return: One dictionary per function with 'function', 'does', 'applies', and
        'does_not_apply'.
    """
    return [{"function": n, **FUNCTION_NOTES.get(n, {})} for n in names]
