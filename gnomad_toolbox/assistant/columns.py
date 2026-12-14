"""
Columns of the gnomAD release Hail Tables, for choosing what an answer shows.

The catalog is read from each table's row schema (packaged in data/table_schemas.json,
copied from the tables' metadata.json.gz by dev/build_release_metadata.py) and from
the frequency index dicts in the release globals. A column's ID is its path in the
table, e.g. "in_silico_predictors.cadd.phred", "vep.transcript_consequences.hgvsp" (a
field of each VEP transcript), or "freq[afr_adj]" (one entry of an array indexed by a
global index dict). Recipes turn chosen columns into an explicit ``ht.select(...)``, or
group variants by columns and count and aggregate each group (e.g. the sum of
"freq[adj].AF"), so the code shown is still the code run.
"""

import functools
import json
import keyword
import os
import re
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from gnomad_toolbox.assistant.fields import FIELD_DOCS, load_release_globals
from gnomad_toolbox.assistant.reference import GEN_ANC_LABELS

SCHEMAS_PATH = os.path.join(os.path.dirname(__file__), "data", "table_schemas.json")
TABLES = ("exomes", "genomes", "joint", "constraint")
LINE_LENGTH = 88
MAX_COLUMNS = 80
MAX_GROUP_BY = 5
MAX_AGGREGATES = 20
# Structs whose fields are named without the struct's name in answers, as gnomAD
# usually names them (vep.most_severe_consequence -> most_severe_consequence).
NAMESPACES = ("vep", "info", "in_silico_predictors", "allele_info", "histograms")
# The usual names of the headline constraint metrics.
ALIASES = {
    "constraint": {
        "lof.oe_ci.upper": "loeuf",
        "lof.oe_ci.upper_bin_percentile": "loeuf_percentile",
        "lof.pLI": "pli",
        "mis.z_score": "mis_z",
        "syn.z_score": "syn_z",
    }
}
# What recipes show when no columns are chosen.
DEFAULT_COLUMNS = {
    "exomes": ["freq[adj]", "filters", "vep.most_severe_consequence"],
    "genomes": ["freq[adj]", "filters", "vep.most_severe_consequence"],
    "constraint": [
        "lof.oe_ci.upper",
        "lof.oe_ci.upper_bin_percentile",
        "lof.pLI",
        "lof.obs",
        "lof.exp",
        "lof.oe",
        "mis.z_score",
        "mis.obs",
        "mis.exp",
        "mis.oe",
        "syn.z_score",
        "syn.oe",
        "constraint_flags",
    ],
}
# Tables a variant lookup reads, and the columns its answer always shows (besides
# every region_flags field), which the column picker does not offer again.
VARIANT_TABLES = ("exomes", "genomes", "joint")
VARIANT_SHOWN = {
    "exomes": (
        "freq[adj]",
        "filters",
        "rsid",
        "vep.most_severe_consequence",
        "grpmax.gnomad.AF",
        "grpmax.gnomad.gen_anc",
        "fafmax.gnomad.faf95_max",
        "fafmax.gnomad.faf95_max_gen_anc",
    ),
    "genomes": (
        "freq[adj]",
        "filters",
        "rsid",
        "vep.most_severe_consequence",
        "grpmax.AF",
        "grpmax.gen_anc",
        "fafmax.faf95_max",
        "fafmax.faf95_max_gen_anc",
    ),
    "joint": (
        "joint.freq[adj]",
        "exomes.filters",
        "genomes.filters",
        "joint.grpmax.AF",
        "joint.grpmax.gen_anc",
        "joint.fafmax.faf95_max",
        "joint.fafmax.faf95_max_gen_anc",
        "freq_comparison_stats.cochran_mantel_haenszel_test.p_value",
        "freq_comparison_stats.stat_union.p_value",
    ),
}
# Arrays with one struct per sample group, read through an index dict in the globals.
INDEXED = {"freq": "freq_index_dict", "faf": "faf_index_dict"}
# Order of the fields of a frequency entry in answers, as the browser lists them.
STAT_ORDER = ["AC", "AN", "AF", "homozygote_count"]
HISTOGRAM = ("bin_edges", "bin_freq", "n_smaller", "n_larger")
# Strings that are (almost) unique per variant, so grouping by them is not useful.
NOT_GROUPABLE = {
    f"{vep}.{f}"
    for vep in ("vep", "vep115")
    for f in ("id", "input", "allele_string", "seq_region_name")
}
PRIMITIVES = {
    "Int32": "int32",
    "Int64": "int64",
    "Float32": "float32",
    "Float64": "float64",
    "String": "str",
    "Boolean": "bool",
}
CATEGORIES = {
    "freq": "Frequencies (freq)",
    "faf": "Filtering allele frequencies (faf)",
    "grpmax": "Group with the highest AF (grpmax)",
    "fafmax": "Group with the highest FAF (fafmax)",
    "filters": "QC filters",
    "vqsr_results": "QC filters",
    "info": "Site quality metrics (info)",
    "vep": "VEP 105, GENCODE v39 (vep): the toolbox's default",
    "vep115": "VEP 115, GENCODE v49 (vep115): newer",
    "in_silico_predictors": "In silico predictors",
    "region_flags": "Region flags",
    "allele_info": "Allele",
    "a_index": "Allele",
    "was_split": "Allele",
    "rsid": "Allele",
    "histograms": "Histograms",
    "joint": "Joint exome + genome (joint)",
    "exomes": "Exomes, in the joint table (exomes)",
    "genomes": "Genomes, in the joint table (genomes)",
    "freq_comparison_stats": "Exome vs genome tests",
    "gene_quality_metrics": "Gene quality metrics",
    "gene_flags": "Flags",
    "constraint_flags": "Flags",
    "lof": "pLoF, LOFTEE HC (lof)",
    "lof_hc_lc": "pLoF, LOFTEE HC and LC (lof_hc_lc)",
    "mis": "Missense (mis)",
    "syn": "Synonymous (syn)",
}
NUMERIC = ("int32", "int64", "float32", "float64")
CONSTRAINT_GENE = "Gene and transcript"
# Picker order: the columns most answers need first.
CATEGORY_ORDER = [
    CATEGORIES[f]
    for f in [
        "freq",
        "faf",
        "grpmax",
        "fafmax",
        "filters",
        "vep",
        "in_silico_predictors",
        "region_flags",
        "allele_info",
        "info",
        "histograms",
        "vep115",
        "joint",
        "exomes",
        "genomes",
        "freq_comparison_stats",
        "lof",
        "mis",
        "syn",
        "lof_hc_lc",
        "constraint_flags",
        "gene_quality_metrics",
    ]
]

INFO_DOCS = {
    "FS": "Phred-scaled p-value of Fisher's exact test for strand bias.",
    "MQ": "Root mean square of the mapping quality of reads across all samples.",
    "MQRankSum": (
        "Z-score of the rank sum test of alternate vs reference read mapping qualities."
    ),
    "QUALapprox": "Sum of PL[0] values; approximates the QUAL score.",
    "QD": "Variant call confidence normalized by the depth of reads supporting it.",
    "ReadPosRankSum": (
        "Z-score of the rank sum test of alternate vs reference read position bias."
    ),
    "SB": "Per-sample counts behind the Fisher's exact test for strand bias.",
    "SB_TABLE": "Per-sample counts behind the Fisher's exact test for strand bias.",
    "SOR": "Strand bias estimated by the symmetric odds ratio test.",
    "VarDP": "Depth over variant genotypes (excludes reference samples).",
    "VQSLOD": (
        "Log-odds of being a true variant vs a false positive under the trained VQSR "
        "model."
    ),
    "pab_max": (
        "Maximum p-value of the binomial test of allele balance in heterozygous "
        "genotypes (expectation 0.5)."
    ),
    "singleton": "Seen in only one sample.",
    "transmitted_singleton": (
        "A doubleton transmitted from a parent to a child (a singleton among unrelated "
        "samples)."
    ),
    "sibling_singleton": (
        "A doubleton present only in two siblings (a singleton among unrelated "
        "samples)."
    ),
    "omni": "On the Omni 2.5 genotyping array and found in 1000 Genomes.",
    "mills": "An indel in the Mills and Devine data.",
    "monoallelic": "Every carrier is homozygous for the alternate allele.",
    "only_het": "Every carrier is heterozygous.",
    "inbreeding_coeff": (
        "Excess heterozygosity: 1 - observed / expected heterozygous genotypes under "
        "Hardy-Weinberg equilibrium."
    ),
    "vrs": "GA4GH Variation Representation (VRS) identifiers and coordinates.",
}
TRANSCRIPT_DOCS = {
    "gene_symbol": "Gene symbol.",
    "gene_id": "Ensembl gene ID.",
    "transcript_id": "Transcript ID (Ensembl ENST or RefSeq NM_/XM_).",
    "consequence_terms": "Sequence Ontology consequence terms from VEP.",
    "impact": "VEP impact: HIGH, MODERATE, LOW, or MODIFIER.",
    "biotype": "Transcript biotype, e.g. protein_coding.",
    "canonical": "1 for the Ensembl canonical transcript.",
    "mane_select": "MANE Select transcript ID; missing unless MANE Select.",
    "mane_plus_clinical": "MANE Plus Clinical transcript ID, if any.",
    "mane": "MANE sets the transcript is in.",
    "hgvsc": "HGVS coding DNA notation.",
    "hgvsp": "HGVS protein notation.",
    "lof": "LOFTEE pLoF call: HC (high confidence), LC (low confidence), or OS.",
    "lof_filter": "Why LOFTEE called the pLoF low confidence.",
    "lof_flags": "LOFTEE warning flags on the call, e.g. SINGLE_EXON.",
    "lof_info": "LOFTEE details of the call.",
    "amino_acids": "Reference/alternate amino acids.",
    "codons": "Reference/alternate codons.",
    "exon": "Exon number / number of exons.",
    "intron": "Intron number / number of introns.",
    "protein_start": "First affected amino acid position.",
    "protein_end": "Last affected amino acid position.",
    "cds_start": "First affected position in the coding sequence.",
    "cds_end": "Last affected position in the coding sequence.",
    "cdna_start": "First affected position in the cDNA.",
    "cdna_end": "Last affected position in the cDNA.",
    "source": "Transcript source: Ensembl or RefSeq.",
    "domains": "Protein domains the variant overlaps.",
    "polyphen_prediction": "PolyPhen-2 prediction.",
    "polyphen_score": "PolyPhen-2 score (higher = more likely damaging).",
    "sift_prediction": "SIFT prediction.",
    "sift_score": "SIFT score (below 0.05 = predicted to affect the protein).",
    "distance": "Distance to the transcript for up- and downstream variants.",
    "strand": "Strand of the feature (1 or -1).",
    "tsl": "Transcript support level.",
    "appris": "APPRIS isoform annotation.",
    "ccds": "CCDS ID.",
    "hgnc_id": "HGNC gene ID.",
    "gene_pheno": "1 if the gene is associated with a phenotype.",
    "flags": "Transcript flags, e.g. cds_start_NF.",
    "protein_id": "Ensembl protein ID.",
    "uniprot_isoform": "UniProt isoform.",
    "clin_sig": "ClinVar clinical significance.",
    "pubmed": "PubMed IDs citing the variant.",
    "id": "ID of a known variant at the same position (e.g. an rsID or COSMIC ID).",
    "allele_num": "Index of the alternate allele VEP annotated.",
    "variant_allele": "Alternate allele VEP annotated.",
    "gene_symbol_source": "Source of the gene symbol, e.g. HGNC.",
    "hgvs_offset": "Bases the HGVS notation was shifted by (3' rule).",
    "swissprot": "UniProtKB/Swiss-Prot IDs.",
    "trembl": "UniProtKB/TrEMBL IDs.",
    "uniparc": "UniParc IDs.",
    "regulatory_feature_id": "Ensembl regulatory feature ID.",
    "motif_feature_id": "Ensembl motif feature ID.",
    "motif_name": "Name of the motif.",
    "motif_pos": "Position of the variant in the motif.",
    "motif_score_change": "Change in the motif score from reference to alternate.",
    "transcription_factors": "Transcription factors that bind the motif.",
    "high_inf_pos": (
        "Whether the variant is at a high-information position of the " "motif."
    ),
}
VEP_DOCS = {
    "most_severe_consequence": "Most severe consequence over all transcripts.",
    "variant_class": "Sequence Ontology variant class, e.g. SNV or insertion.",
    "allele_string": "Reference/alternate alleles as VEP saw them.",
    "input": "The VEP input line.",
    "start": "Start position VEP used.",
    "end": "End position VEP used.",
    "strand": "Strand VEP used.",
    "seq_region_name": "Contig VEP used.",
    "id": "Variant ID VEP used.",
}
GROUP_DOCS = {
    "AC": "Alternate allele count",
    "AN": "Number of alleles called",
    "AF": "Alternate allele frequency",
    "homozygote_count": "Homozygous individuals",
    "gen_anc": "Genetic ancestry group",
}
FAFMAX_DOCS = {
    "faf95_max": "Highest FAF95 over the genetic ancestry groups.",
    "faf95_max_gen_anc": "Genetic ancestry group with the highest FAF95.",
    "faf99_max": "Highest FAF99 over the genetic ancestry groups.",
    "faf99_max_gen_anc": "Genetic ancestry group with the highest FAF99.",
}
METRIC_DOCS = {
    "mu": "summed mutation rate",
    "possible": "possible variants",
    "obs": "observed variants",
    "exp": "expected variants",
    "oe": "observed / expected",
    "z_raw": "raw Z-score",
    "z_score": "Z-score (positive = fewer variants than expected)",
    "lower": "lower bound of the 90% CI of observed / expected",
    "upper": "upper bound of the 90% CI of observed / expected",
    "upper_rank": "rank of the upper bound among transcripts",
    "upper_bin_percentile": "percentile of the upper bound among transcripts",
    "upper_bin_decile": "decile of the upper bound among transcripts",
    "upper_bin_sextile": "sextile of the upper bound among transcripts",
    "pLI": "probability of being LoF intolerant (pLI)",
    "pNull": "probability of the unconstrained model",
    "pRec": "probability of the recessive model",
    "gen_anc_obs": "observed variants per genetic ancestry group",
    "gen_anc_exp": "expected variants per genetic ancestry group",
}
METRIC_NAMES = {
    "lof": "pLoF (HC)",
    "lof_hc_lc": "pLoF (HC and LC)",
    "mis": "Missense",
    "syn": "Synonymous",
}
HISTOGRAM_DOCS = {
    "gq_hist_all": "Genotype quality (GQ) of all individuals",
    "dp_hist_all": "Depth (DP) of all individuals",
    "gq_hist_alt": "Genotype quality (GQ) of carriers",
    "dp_hist_alt": "Depth (DP) of carriers",
    "ab_hist_alt": "Allele balance of heterozygous carriers",
    "age_hist_het": "Ages of heterozygous carriers",
    "age_hist_hom": "Ages of homozygous carriers",
}
DOCS = {
    "rsid": FIELD_DOCS["rsid"]["summary"],
    "filters": FIELD_DOCS["filters"]["summary"],
    "a_index": "Index of this alternate allele before multiallelic sites were split.",
    "was_split": "The site was multiallelic and split into biallelic variants.",
    "vqsr_results.AS_VQSLOD": INFO_DOCS["VQSLOD"],
    "vqsr_results.AS_culprit": "Annotation that most lowered the VQSR score.",
    "vqsr_results.positive_train_site": "In the VQSR positive training set.",
    "vqsr_results.negative_train_site": "In the VQSR negative training set.",
    "in_silico_predictors.cadd.phred": (
        "CADD Phred-scaled score (higher = more " "deleterious)."
    ),
    "in_silico_predictors.cadd.raw_score": "CADD raw score.",
    "in_silico_predictors.revel_max": (
        "REVEL score for missense variants (0 to 1, "
        "higher = more likely pathogenic)."
    ),
    "in_silico_predictors.spliceai_ds_max": (
        "Largest SpliceAI delta score over the " "four splice effects (0 to 1)."
    ),
    "in_silico_predictors.pangolin_largest_ds": "Largest Pangolin splice delta score.",
    "in_silico_predictors.phylop": (
        "phyloP conservation score over 241 mammals " "(Zoonomia)."
    ),
    "in_silico_predictors.sift_max": (
        "SIFT score (below 0.05 = predicted to affect " "the protein)."
    ),
    "in_silico_predictors.polyphen_max": (
        "PolyPhen-2 score (higher = more likely " "damaging)."
    ),
    "region_flags.non_par": "On chrX or chrY outside the pseudoautosomal regions.",
    "region_flags.lcr": "In a low-complexity region.",
    "region_flags.segdup": "In a segmental duplication.",
    "region_flags.fail_interval_qc": "In an exome interval that failed coverage QC.",
    "region_flags.outside_ukb_capture_region": (
        "Outside the UK Biobank exome capture " "regions."
    ),
    "region_flags.outside_broad_capture_region": (
        "Outside the Broad exome capture " "regions."
    ),
    "region_flags.outside_ukb_calling_region": (
        "Outside the UK Biobank exome calling " "regions."
    ),
    "region_flags.outside_broad_calling_region": (
        "Outside the Broad exome calling " "regions."
    ),
    "region_flags.not_called_in_exomes": "Not called in the exomes.",
    "region_flags.not_called_in_genomes": "Not called in the genomes.",
    "allele_info.variant_type": (
        "Variant type: snv, indel, multi-snv, multi-indel, " "or mixed."
    ),
    "allele_info.allele_type": "Allele type: snv, ins, del, or mixed.",
    "allele_info.n_alt_alleles": "Alternate alleles at the site before splitting.",
    "allele_info.has_star": "A spanning deletion (*) overlaps the site.",
    "allele_info.was_mixed": "The site had both SNV and indel alleles.",
    "freq_comparison_stats.contingency_table_test.p_value": (
        "p-value of the exome vs "
        "genome test of each group's counts (Fisher's exact or chi-squared)."
    ),
    "freq_comparison_stats.contingency_table_test.odds_ratio": (
        "Odds ratio of the " "exome vs genome test of each group's counts."
    ),
    "freq_comparison_stats.cochran_mantel_haenszel_test.p_value": (
        "p-value of the "
        "Cochran-Mantel-Haenszel test of exome vs genome counts over groups."
    ),
    "freq_comparison_stats.cochran_mantel_haenszel_test.chisq": (
        "Chi-squared " "statistic of the Cochran-Mantel-Haenszel test."
    ),
    "freq_comparison_stats.stat_union.p_value": (
        "p-value of the contingency table "
        "test where only one group can be tested, otherwise of the CMH test."
    ),
    "freq_comparison_stats.stat_union.stat_test_name": "Which test stat_union used.",
    "freq_comparison_stats.stat_union.gen_ancs": "Groups the stat_union test used.",
    "gene": "Gene symbol (GENCODE v39).",
    "gene_id": "Ensembl gene ID.",
    "transcript": "Transcript ID.",
    "canonical": "The Ensembl canonical transcript.",
    "mane_select": "The MANE Select transcript.",
    "transcript_version": "Transcript version.",
    "transcript_type": "Transcript biotype.",
    "transcript_level": "GENCODE transcript level.",
    "chromosome": "Chromosome.",
    "start_position": "Transcript start.",
    "end_position": "Transcript end.",
    "cds_length": "Length of the coding sequence (bp).",
    "num_coding_exons": "Number of coding exons.",
    "gene_quality_metrics.exome_prop_bp_AN90": (
        "Share of coding bases where at least " "90% of exome alleles were called."
    ),
    "gene_quality_metrics.exome_mean_AS_MQ": (
        "Mean allele-specific mapping quality " "of exome variants."
    ),
    "gene_quality_metrics.exome_prop_segdup": (
        "Share of coding bases in segmental " "duplications."
    ),
    "gene_quality_metrics.exome_prop_LCR": (
        "Share of coding bases in low-complexity " "regions."
    ),
    "gene_flags": "Flags on the gene.",
    "constraint_flags": FIELD_DOCS["constraint_flags"]["summary"],
}


@dataclass(frozen=True)
class Column:
    """
    One column a recipe can show.

    :param id: Path in the table, e.g. "info.FS" or "freq[afr_adj]".
    :param names: Field name(s) in the answer, e.g. ("FS",) or ("AC_afr", ...).
    :param path: Hail expression of the value, e.g. "ht.info.FS"; for a field of an
        array of structs, the array, e.g. "ht.vep.transcript_consequences"; for an
        indexed entry, the array, e.g. "ht.freq".
    :param type: Type, e.g. "float64" or "set<str>".
    :param category: Group shown in the column picker.
    :param description: What the value is.
    :param groupable: Whether variants can be grouped by it.
    :param subfield: Field of each struct of an array of structs, e.g. "hgvsp".
    :param index: Index dict expression of an indexed entry.
    :param key: Index dict key of an indexed entry, e.g. "afr_adj".
    :param var: Variable holding an indexed entry in the code, e.g. "afr".
    :param stats: Fields of an indexed entry, e.g. ("AC", "AN", "AF", ...).
    :param stat_types: Types of those fields, e.g. ("int32", "int32", "float64", ...).
    """

    id: str
    names: Tuple[str, ...]
    path: str
    type: str
    category: str
    description: str = ""
    groupable: bool = False
    subfield: str = ""
    index: str = ""
    key: str = ""
    var: str = ""
    stats: Tuple[str, ...] = ()
    stat_types: Tuple[str, ...] = ()


@dataclass(frozen=True)
class Aggregation:
    """
    One way to summarize a column's values over the variants of a group.

    :param code: Hail code, with {} for the value, e.g. "hl.agg.sum({})".
    :param words: What it computes, with {} for the value, e.g. "sum of {}".
    :param types: Value types it takes.
    """

    code: str
    words: str
    types: Tuple[str, ...]


# Aggregations by name. In answers, an aggregation is named by its name and the value's
# name, e.g. sum_AF or mean_cadd_phred.
AGGREGATIONS = {
    "sum": Aggregation("hl.agg.sum({})", "sum of {}", NUMERIC),
    "mean": Aggregation("hl.agg.mean({})", "mean of {}", NUMERIC),
    "median": Aggregation(
        "hl.agg.approx_median({})", "approximate median of {}", NUMERIC
    ),
    "min": Aggregation("hl.agg.min({})", "smallest {}", NUMERIC),
    "max": Aggregation("hl.agg.max({})", "largest {}", NUMERIC),
    "stdev": Aggregation("hl.agg.stats({}).stdev", "standard deviation of {}", NUMERIC),
    "count_true": Aggregation(
        "hl.agg.count_where({})", "number of variants where {} is true", ("bool",)
    ),
    "fraction_true": Aggregation(
        "hl.agg.fraction({})", "fraction of variants where {} is true", ("bool",)
    ),
    "counts": Aggregation(
        "hl.agg.counter({})", "number of variants with each value of {}", ("str",)
    ),
}


@dataclass(frozen=True)
class Value:
    """
    A value variants can be aggregated by: a column, or a field of an indexed entry.

    :param id: e.g. "in_silico_predictors.cadd.phred" or "freq[adj].AF".
    :param name: Name in the answer, e.g. "cadd_phred" or "AF".
    :param type: Type, e.g. "float64".
    :param expr: Hail expression, e.g. "ht.in_silico_predictors.cadd.phred", or
        "adj.AF" for a field of the indexed entry held in the variable adj.
    :param column: Column it is, or is a field of.
    """

    id: str
    name: str
    type: str
    expr: str
    column: Column


def parse_type(text: str) -> Any:
    """
    Parse a Hail type in the Scala syntax of table metadata.

    :param text: e.g. "Struct{a:Array[Int32],b:Locus(GRCh38)}".
    :return: ("struct", [(name, type), ...]), ("array", type), ("set", type),
        ("dict", key, value), ("locus", genome), or a primitive name, e.g. "Int32".
    :raises ValueError: If the text is not a type.
    """
    tokens = re.findall(r"`[^`]*`|\w+|[{}\[\](),:]", text)
    pos = 0

    def take(expected: Optional[str] = None) -> str:
        nonlocal pos
        if pos >= len(tokens) or (expected and tokens[pos] != expected):
            raise ValueError(f"not a Hail type: {text[:60]!r}")
        pos += 1
        return tokens[pos - 1]

    def peek() -> str:
        return tokens[pos] if pos < len(tokens) else ""

    def parse() -> Any:
        name = take()
        if name == "Struct":
            take("{")
            fields = []
            while peek() != "}":
                field_name = take().strip("`")
                take(":")
                fields.append((field_name, parse()))
                if peek() == ",":
                    take(",")
            take("}")
            return ("struct", fields)
        if name in ("Array", "Set"):
            take("[")
            element = parse()
            take("]")
            return (name.lower(), element)
        if name == "Dict":
            take("[")
            key = parse()
            take(",")
            value = parse()
            take("]")
            return ("dict", key, value)
        if name == "Locus":
            take("(")
            genome = take()
            take(")")
            return ("locus", genome)
        return name

    out = parse()
    if pos != len(tokens):
        raise ValueError(f"not a Hail type: {text[:60]!r}")
    return out


def hail_path(path: Sequence[str]) -> str:
    """
    Render the Hail expression of a field, e.g. ``ht.lof.gen_anc_obs["global"]``.

    :param path: Field path.
    :return: Expression; fields that are not Python names are indexed.
    """
    return "ht" + "".join(
        f".{p}" if p.isidentifier() and not keyword.iskeyword(p) else f'["{p}"]'
        for p in path
    )


def _is_histogram(t: Any) -> bool:
    """Tell whether a type is a gnomAD histogram struct."""
    return (
        isinstance(t, tuple)
        and t[0] == "struct"
        and [f for f, _ in t[1]] == list(HISTOGRAM)
    )


def type_name(t: Any) -> str:
    """
    Name a parsed type the way Hail's Python API does.

    :param t: Type from parse_type.
    :return: e.g. "float64", "set<str>", "array<struct>", or "histogram".
    """
    if isinstance(t, str):
        return PRIMITIVES.get(t, t.lower())
    if t[0] == "struct":
        return "histogram" if _is_histogram(t) else "struct"
    if t[0] in ("array", "set"):
        return f"{t[0]}<{type_name(t[1])}>"
    if t[0] == "dict":
        return f"dict<{type_name(t[1])}, {type_name(t[2])}>"
    return f"locus<{t[1]}>"


@functools.lru_cache(maxsize=None)
def table_schemas() -> Dict[str, Dict[str, Any]]:
    """
    Load the packaged release table schemas.

    :return: Dict of table to 'version', 'globals' (its release_globals.json entry),
        'key', and 'row' (Scala-syntax row type).
    """
    with open(SCHEMAS_PATH, encoding="utf-8") as f:
        return json.load(f)["tables"]


def _check_table(table: str) -> str:
    """
    Validate a table name.

    :param table: Table name.
    :return: The name.
    :raises ValueError: If it is not a table with a column catalog.
    """
    if table not in TABLES:
        raise ValueError(f"table must be one of {', '.join(TABLES)}")
    return table


def _index_dict(table: str, struct: str, array: str) -> Tuple[str, Dict[str, int]]:
    """
    Return the index dict of an indexed array and its Hail expression.

    :param table: Table name.
    :param struct: Struct holding the array in the joint table ("joint", "exomes",
        "genomes"), else "".
    :param array: "freq" or "faf".
    :return: Expression, e.g. 'ht.freq_index_dict', and the dict.
    """
    entry = load_release_globals()[table_schemas()[table]["globals"]]
    name = INDEXED[array]
    if struct:
        return f"ht.{struct}_globals.{name}", entry[f"{struct}_globals"][name]
    return f"ht.{name}", entry[name]


def _group_words(key: str) -> str:
    """
    Describe a frequency index dict key in words.

    :param key: e.g. "adj", "raw", "afr_XX_adj", "non_ukb_adj", "tgp_cdx_adj".
    :return: e.g. "XX individuals in afr (African/African-American)".
    """
    parts = key.split("_")
    genotypes = parts.pop() if parts[-1] in ("adj", "raw") else "adj"
    subset = ""
    if parts[:2] == ["non", "ukb"]:
        subset, parts = "the non-UK Biobank subset", parts[2:]
    elif parts and parts[0] in ("tgp", "hgdp"):
        subset = {"tgp": "the 1000 Genomes subset", "hgdp": "the HGDP subset"}[parts[0]]
        parts = parts[1:]
    sex = parts.pop() if parts and parts[-1] in ("XX", "XY") else ""
    group = "_".join(parts)
    words = f"{sex} individuals" if sex else "all individuals"
    if group:
        label = GEN_ANC_LABELS.get(group)
        words += f" in {group}" + (f" ({label})" if label else "")
    if subset:
        words += f" of {subset}"
    if genotypes == "raw":
        words += ", all genotypes (raw, not adj)"
    return words


def _indexed_columns(
    table: str, path: List[str], element: Any, category: str
) -> List[Column]:
    """
    List one column per group of an indexed array (freq or faf).

    :param table: Table name.
    :param path: Path of the array, e.g. ["freq"] or ["joint", "faf"].
    :param element: Parsed struct type of the array's elements.
    :param category: Category name.
    :return: Columns, in index order; downsamplings are left out.
    """
    struct = path[0] if len(path) == 2 else ""
    array = path[-1]
    index, keys = _index_dict(table, struct, array)
    fields = [f for f, _ in element[1]]
    types = {f: type_name(t) for f, t in element[1]}
    stats = tuple(sorted(fields, key=lambda f: (STAT_ORDER + fields).index(f)))
    prefix = f"{struct}_" if struct else ""
    type_ = f"struct{{{', '.join(stats)}}}"
    out = []
    for key in sorted(keys, key=keys.get):
        if re.search(r"\d", key):
            continue
        group = re.sub(r"_adj$", "", key)
        suffix = "" if key == "adj" else f"_{group}"
        var = prefix + ("faf_" if array == "faf" else "") + group
        words = _group_words(key)
        out.append(
            Column(
                id=f"{'.'.join(path)}[{key}]",
                names=tuple(f"{prefix}{s}{suffix}" for s in stats),
                path=hail_path(path),
                type=type_,
                category=category,
                description=f"{words[0].upper()}{words[1:]}.",
                index=index,
                key=key,
                var=var,
                stats=stats,
                stat_types=tuple(types[s] for s in stats),
            )
        )
    return out


def _describe(table: str, path: List[str]) -> str:
    """
    Describe a column of a release table.

    :param table: Table name.
    :param path: Path of the column.
    :return: One sentence, or "" when there is no description.
    """
    dotted = ".".join(path)
    leaf = path[-1]
    if table == "joint" and path[0] in ("joint", "exomes", "genomes") and path[1:]:
        inner = _describe("exomes", path[1:]).rstrip(".")
        return f"{inner} ({path[0]})." if inner else ""
    if dotted in DOCS:
        return DOCS[dotted]
    if "grpmax" in path and leaf in GROUP_DOCS:
        subset = " in the non-UK Biobank subset" if "non_ukb" in path else ""
        what = "Group" if leaf == "gen_anc" else GROUP_DOCS[leaf]
        return f"{what} of the genetic ancestry group with the highest AF{subset}."
    if "fafmax" in path and leaf in FAFMAX_DOCS:
        subset = " (non-UK Biobank subset)" if "non_ukb" in path else ""
        return FAFMAX_DOCS[leaf].rstrip(".") + subset + "."
    if path[0] in METRIC_NAMES:
        doc = METRIC_DOCS.get(leaf) or METRIC_DOCS.get(path[1] if path[1:] else "")
        return f"{METRIC_NAMES[path[0]]}: {doc}." if doc else ""
    if path[0] == "info":
        name = leaf[3:] if leaf.startswith("AS_") else leaf
        doc = INFO_DOCS.get(path[1]) or INFO_DOCS.get(name, "")
        return f"Allele-specific: {doc}" if doc and name != leaf else doc
    if path[0] == "histograms" and leaf in HISTOGRAM_DOCS:
        raw = ", raw genotypes" if path[1] == "raw_qual_hists" else ""
        return f"Histogram: {HISTOGRAM_DOCS[leaf]}{raw}."
    if path[0] in ("vep", "vep115"):
        return (TRANSCRIPT_DOCS if len(path) > 2 else VEP_DOCS).get(leaf, "")
    return ""


def _name(table: str, path: List[str]) -> str:
    """
    Name a column in answers.

    :param table: Table name.
    :param path: Path of the column.
    :return: Its alias, else the path joined with "_", without a leading namespace
        struct (see NAMESPACES).
    """
    alias = ALIASES.get(table, {}).get(".".join(path))
    if alias:
        return alias
    parts = path[1:] if len(path) > 1 and path[0] in NAMESPACES else path
    return "_".join(parts)


def _category(table: str, top: str) -> str:
    """Return the picker category of a top-level field."""
    if table == "constraint" and top not in CATEGORIES:
        return CONSTRAINT_GENE
    return CATEGORIES.get(top, "Other")


def _walk(table: str, path: List[str], t: Any, out: List[Column]) -> None:
    """
    Add the columns under one field to ``out``.

    :param table: Table name.
    :param path: Path of the field.
    :param t: Its parsed type.
    :param out: Columns so far.
    :return: None.
    """
    category = _category(table, path[0])
    dotted = ".".join(path)
    kind = t[0] if isinstance(t, tuple) else ""
    element = t[1] if kind == "array" else None
    is_struct_array = isinstance(element, tuple) and element[0] == "struct"
    if is_struct_array and path[-1] in INDEXED and table != "constraint":
        out.extend(_indexed_columns(table, path, element, category))
        return
    if kind == "struct" and not _is_histogram(t):
        for name, field_type in t[1]:
            _walk(table, path + [name], field_type, out)
        return
    if is_struct_array and not _is_histogram(element):
        for name, field_type in element[1]:
            out.append(
                Column(
                    id=f"{dotted}.{name}",
                    names=(_name(table, path),),
                    path=hail_path(path),
                    type=type_name(field_type),
                    category=category,
                    description=_describe(table, path + [name]),
                    subfield=name,
                )
            )
        return
    type_ = type_name(t)
    groupable = table != "constraint" and (
        (type_ in ("str", "bool") and dotted not in NOT_GROUPABLE)
        or path[-1] == "filters"
    )
    out.append(
        Column(
            id=dotted,
            names=(_name(table, path),),
            path=hail_path(path),
            type=type_,
            category=category,
            description=_describe(table, path),
            groupable=groupable,
        )
    )


@functools.lru_cache(maxsize=None)
def table_columns(table: str) -> Tuple[Column, ...]:
    """
    List the columns of a release table, in schema order.

    The key fields (locus and alleles; gene and transcript for constraint) are left
    out: every answer keeps them.

    :param table: "exomes", "genomes", "joint", or "constraint".
    :return: Columns.
    """
    schema = table_schemas()[_check_table(table)]
    out: List[Column] = []
    for name, t in parse_type(schema["row"])[1]:
        if name not in schema["key"]:
            _walk(table, [name], t, out)
    return tuple(out)


@functools.lru_cache(maxsize=None)
def _by_id(table: str) -> Dict[str, Column]:
    """Map column IDs to columns."""
    return {c.id: c for c in table_columns(table)}


def aggregations_for(type_: str) -> List[str]:
    """
    Name the aggregations that take values of a type.

    :param type_: Type, e.g. "float64".
    :return: Aggregation names, e.g. ["sum", "mean", ...]; [] if there are none.
    """
    return [name for name, a in AGGREGATIONS.items() if type_ in a.types]


@functools.lru_cache(maxsize=None)
def table_values(table: str) -> Dict[str, Value]:
    """
    Map the IDs of the values variants can be aggregated by to the values.

    Values are the columns that are numbers or true/false, the text columns variants
    can be grouped by, and each number field of an indexed entry (e.g.
    "freq[adj].AF"). The constraint table has none: its rows are transcripts.

    :param table: Table name.
    :return: Dict of value ID to value, in column order.
    """
    out: Dict[str, Value] = {}
    if _check_table(table) == "constraint":
        return out
    for c in table_columns(table):
        if c.key:
            for name, stat, type_ in zip(c.names, c.stats, c.stat_types):
                if aggregations_for(type_):
                    id_ = f"{c.id}.{stat}"
                    out[id_] = Value(id_, name, type_, f"{c.var}.{stat}", c)
        elif (
            not c.subfield
            and aggregations_for(c.type)
            and (c.type != "str" or c.groupable)
        ):
            out[c.id] = Value(c.id, c.names[0], c.type, c.path, c)
    return out


def describe_columns(
    table: str, search: Optional[str] = None, groupable_only: bool = False
) -> Dict[str, Any]:
    """
    Describe the columns of a release table, for people and agents choosing them.

    :param table: "exomes", "genomes", "joint", or "constraint".
    :param search: Keep only columns whose ID, names, or description contain every
        word of this (case-insensitive), e.g. "cadd" or "nfe freq".
    :param groupable_only: Keep only columns that can group variants.
    :return: Dict with 'table', 'version', 'key' (always shown), 'defaults' (shown
        when none are chosen), 'categories' (in order), 'aggregations' (each
        aggregation's name, what it computes, its Hail code, and the types it takes),
        and 'columns', each with 'id', 'names', 'type', 'category', 'description',
        'groupable', and 'aggregate' (the values it gives aggregations: its own ID,
        or for an indexed entry one ID per field, e.g. "freq[adj].AF", each with its
        name, type, and aggregations).
    """
    words = (search or "").lower().split()
    columns = [
        c
        for c in table_columns(table)
        if (c.groupable or not groupable_only)
        and all(w in " ".join([c.id, *c.names, c.description]).lower() for w in words)
    ]
    values: Dict[str, List[Value]] = {}
    for v in table_values(table).values():
        values.setdefault(v.column.id, []).append(v)
    schema = table_schemas()[table]
    return {
        "table": table,
        "version": schema["version"],
        "key": schema["key"],
        "defaults": DEFAULT_COLUMNS.get(table, []),
        "categories": sorted(
            dict.fromkeys(c.category for c in columns),
            key=lambda name: (CATEGORY_ORDER + [name]).index(name),
        ),
        "aggregations": {
            name: {
                "words": a.words.format("x"),
                "code": a.code.format("x"),
                "types": list(a.types),
            }
            for name, a in AGGREGATIONS.items()
        },
        "columns": [
            {
                "id": c.id,
                "names": list(c.names),
                "type": c.type,
                "category": c.category,
                "description": c.description,
                "groupable": c.groupable,
                "aggregate": [
                    {
                        "id": v.id,
                        "name": v.name,
                        "type": v.type,
                        "aggregations": aggregations_for(v.type),
                    }
                    for v in values.get(c.id, [])
                ],
            }
            for c in columns
        ],
    }


def check_columns(table: str, ids: Sequence[str]) -> List[str]:
    """
    Validate chosen column IDs.

    :param table: Table name.
    :param ids: Column IDs, in the order to show them.
    :return: The IDs, without repeats.
    :raises ValueError: If an ID is not a column of the table, none are given, there
        are more than MAX_COLUMNS, or two columns would get the same name.
    """
    known = _by_id(_check_table(table))
    if isinstance(ids, str) or not all(isinstance(i, str) for i in ids):
        raise ValueError("columns must be a list of column IDs")
    ids = list(dict.fromkeys(i.strip() for i in ids))
    if not ids:
        raise ValueError("Choose at least one column")
    if len(ids) > MAX_COLUMNS:
        raise ValueError(f"Choose at most {MAX_COLUMNS} columns")
    unknown = [i for i in ids if i not in known]
    if unknown:
        raise ValueError(
            f"{unknown[0]!r} is not a column of the {table} table; list them with "
            "list_table_columns (or the column picker)"
        )
    return ids


def _variant_tables(tables: Sequence[str]) -> Tuple[str, ...]:
    """
    Validate the tables of a variant lookup.

    :param tables: Any of "exomes", "genomes", "joint".
    :return: The tables, in the lookup's order.
    :raises ValueError: If none is a variant table.
    """
    if isinstance(tables, str) or not all(isinstance(t, str) for t in tables):
        raise ValueError("tables must be a list of table names")
    chosen = tuple(t for t in VARIANT_TABLES if t in set(tables))
    if not chosen:
        raise ValueError(f"Choose at least one of {', '.join(VARIANT_TABLES)}")
    return chosen


@functools.lru_cache(maxsize=None)
def _variant_columns(
    tables: Tuple[str, ...],
) -> Dict[str, Tuple[Column, Tuple[str, ...]]]:
    """
    Map the IDs of the columns a variant lookup can add to each column and its tables.

    :param tables: Valid variant tables (see _variant_tables).
    :return: Dict of column ID to the column (from the first table that has it) and
        the tables that have it, in the first table's column order, then the next
        table's other columns.
    """
    out: Dict[str, Tuple[Column, Tuple[str, ...]]] = {}
    for table in tables:
        shown = set(VARIANT_SHOWN[table])
        for c in table_columns(table):
            if c.id in shown or c.id.startswith("region_flags."):
                continue
            column, found = out.get(c.id, (c, ()))
            out[c.id] = (column, found + (table,))
    return out


def variant_column_tables(
    tables: Sequence[str], ids: Sequence[str]
) -> Dict[str, Tuple[str, ...]]:
    """
    Name the tables that have each chosen column of a variant lookup.

    :param tables: Tables the lookup reads.
    :param ids: Valid column IDs (see check_variant_columns).
    :return: Dict of column ID to tables.
    """
    known = _variant_columns(_variant_tables(tables))
    return {i: known[i][1] for i in ids}


def check_variant_columns(tables: Sequence[str], ids: Sequence[str]) -> List[str]:
    """
    Validate the columns chosen to add to a variant lookup's answer.

    The answer always shows the adj frequencies, filters, grpmax, FAF, region flags,
    most severe consequence, and rsID; these columns come after them, in each table
    that has them.

    :param tables: Tables the lookup reads.
    :param ids: Column IDs, in the order to show them; none for no extra columns.
    :return: The IDs, without repeats.
    :raises ValueError: If an ID is not a column the lookup can add from any of the
        tables, or there are more than MAX_COLUMNS.
    """
    known = _variant_columns(_variant_tables(tables))
    if isinstance(ids, str) or not all(isinstance(i, str) for i in ids):
        raise ValueError("columns must be a list of column IDs")
    ids = list(dict.fromkeys(i.strip() for i in ids))
    if len(ids) > MAX_COLUMNS:
        raise ValueError(f"Choose at most {MAX_COLUMNS} columns")
    for i in ids:
        if i in known:
            continue
        table = next((t for t in VARIANT_TABLES if i in _by_id(t)), None)
        if table and table in tables:
            raise ValueError(
                f"{i!r} is shown already: a variant's answer always has its adj "
                "frequencies, filters, grpmax, FAF, region flags, most severe "
                "consequence, and rsID"
            )
        raise ValueError(
            f"{i!r} is not a column of the {_tables_words(tables)} table"
            f"{'s' if len(_variant_tables(tables)) > 1 else ''}; list them with "
            "list_table_columns (or the column picker)"
        )
    return ids


def _tables_words(tables: Sequence[str]) -> str:
    """Name tables in words, e.g. "exomes, genomes, or joint"."""
    chosen = _variant_tables(tables)
    if len(chosen) == 1:
        return chosen[0]
    return f"{', '.join(chosen[:-1])}{',' if len(chosen) > 2 else ''} or {chosen[-1]}"


def describe_variant_columns(
    tables: Sequence[str], search: Optional[str] = None
) -> Dict[str, Any]:
    """
    Describe the columns a variant lookup can add, over the tables it reads.

    :param tables: Any of "exomes", "genomes", "joint".
    :param search: Keep only columns whose ID, names, or description contain every
        word of this (case-insensitive).
    :return: Dict as describe_columns gives (with no defaults, groupable columns, or
        aggregations), with 'table' "variant", 'tables' and their 'versions', and
        each column's 'tables': those of the chosen tables that have it.
    """
    chosen = _variant_tables(tables)
    words = (search or "").lower().split()
    columns = [
        (c, found)
        for c, found in _variant_columns(chosen).values()
        if all(w in " ".join([c.id, *c.names, c.description]).lower() for w in words)
    ]
    schemas = table_schemas()
    return {
        "table": "variant",
        "tables": list(chosen),
        "versions": {t: schemas[t]["version"] for t in chosen},
        "key": ["locus", "alleles"],
        "defaults": [],
        "categories": sorted(
            dict.fromkeys(c.category for c, _ in columns),
            key=lambda name: (CATEGORY_ORDER + [name]).index(name),
        ),
        "aggregations": {},
        "columns": [
            {
                "id": c.id,
                "names": list(c.names),
                "type": c.type,
                "category": c.category,
                "description": c.description,
                "groupable": False,
                "aggregate": [],
                "tables": list(found),
            }
            for c, found in columns
        ],
    }


def check_group_by(
    table: str,
    ids: Union[str, Sequence[str]],
    extra: Optional[Dict[str, str]] = None,
) -> List[str]:
    """
    Validate the columns to group variants by.

    :param table: Table name.
    :param ids: Column ID, or IDs, e.g. ["vep.most_severe_consequence", "filters"].
    :param extra: Other IDs allowed, with what grouping by them gives, e.g.
        {"gene_symbols": "counts per listed gene"}.
    :return: The IDs, in order, without repeats.
    :raises ValueError: If there are none or more than MAX_GROUP_BY, or one is not a
        groupable column of the table.
    """
    extra = extra or {}
    if isinstance(ids, str):
        ids = [ids]
    if not all(isinstance(i, str) for i in ids):
        raise ValueError("group_by must be a column ID or a list of column IDs")
    ids = list(dict.fromkeys(i.strip() for i in ids))
    if not ids:
        raise ValueError("Choose at least one column to group by")
    if len(ids) > MAX_GROUP_BY:
        raise ValueError(f"Group by at most {MAX_GROUP_BY} columns")
    known = _by_id(_check_table(table))
    for i in ids:
        found = known.get(i)
        if i not in extra and (found is None or not found.groupable):
            choices = ", ".join(c.id for c in table_columns(table) if c.groupable)
            raise ValueError(
                f"{i!r} cannot group variants in the {table} table; choose one of "
                f"{choices}" + "".join(f", or {k} ({v})" for k, v in extra.items())
            )
    return ids


def check_aggregates(table: str, specs: Union[str, Sequence[str]]) -> List[str]:
    """
    Validate aggregations, each written "NAME:VALUE", e.g. "sum:freq[adj].AF".

    :param table: Table name.
    :param specs: Aggregation, or aggregations, e.g. ["mean:in_silico_predictors.
        cadd.phred", "count_true:region_flags.lcr"].
    :return: The aggregations, without spaces around ":", in order, without repeats.
    :raises ValueError: If there are none or more than MAX_AGGREGATES, or one is not
        an aggregation that applies to a value of the table (see table_values).
    """
    if isinstance(specs, str):
        specs = [specs]
    if not all(isinstance(s, str) for s in specs):
        raise ValueError(
            "aggregates must be a list of NAME:COLUMN strings, e.g. 'sum:freq[adj].AF'"
        )
    values = table_values(_check_table(table))
    out = []
    for spec in specs:
        name, sep, value_id = (part.strip() for part in spec.partition(":"))
        if not sep or name not in AGGREGATIONS:
            raise ValueError(
                f"{spec.strip()!r} is not an aggregation; write NAME:COLUMN, e.g. "
                f"'sum:freq[adj].AF', with NAME one of {', '.join(AGGREGATIONS)}"
            )
        value = values.get(value_id)
        if value is None:
            raise ValueError(
                f"{value_id!r} cannot be aggregated in the {table} table: choose a "
                "number, true/false, or groupable text column, or a field of an "
                "indexed entry such as freq[adj].AF (list_table_columns, or the column "
                "picker, gives each column's aggregations)"
            )
        allowed = aggregations_for(value.type)
        if name not in allowed:
            raise ValueError(
                f"{name} does not apply to {value_id} ({value.type}); choose "
                f"{', '.join(allowed)}"
            )
        out.append(f"{name}:{value_id}")
    out = list(dict.fromkeys(out))
    if not out:
        raise ValueError("Choose at least one aggregation")
    if len(out) > MAX_AGGREGATES:
        raise ValueError(f"Choose at most {MAX_AGGREGATES} aggregations")
    return out


def _split_last_call(arg: str) -> str:
    """
    Split an argument at its last bracket pair, as black splits a line too long.

    :param arg: Argument source on one line, e.g. "x=hl.agg.sum(ht.a.b)".
    :return: The argument on three lines: up to the opening bracket, the inside
        indented, and the closing bracket with what follows it; the argument
        unchanged if it has no brackets.
    """
    close = max(arg.rfind(")"), arg.rfind("]"))
    if close < 0:
        return arg
    depth = 0
    for i in range(close, -1, -1):
        depth += arg[i] in ")]"
        depth -= arg[i] in "(["
        if not depth:
            return f"{arg[: i + 1]}\n    {arg[i + 1 : close]}\n{arg[close:]}"
    return arg


def call_lines(head: str, args: Sequence[str], indent: int = 0) -> List[str]:
    """
    Render ``head(args)`` wrapped the way black wraps it.

    :param head: Code before the opening parenthesis, e.g. "result = ht.select".
    :param args: Argument source strings (an argument may span lines).
    :param indent: Indent of the first line, in spaces.
    :return: Code lines.
    """
    pad = " " * indent
    multiline = any("\n" in a for a in args)
    one_line = f"{pad}{head}({', '.join(args)})"
    if not multiline and len(one_line) <= LINE_LENGTH:
        return [one_line]
    inner = f"{pad}    {', '.join(args)}"
    # One argument too long for its own line stays whole (black has nothing to split).
    if not multiline and (len(inner) <= LINE_LENGTH or len(args) == 1):
        return [f"{pad}{head}(", inner, f"{pad})"]
    return [f"{pad}{head}(", *arg_lines(args, indent), f"{pad})"]


def arg_lines(args: Sequence[str], indent: int = 0) -> List[str]:
    """
    Render the arguments of a call exploded one per line, as black wraps them.

    :param args: Argument source strings (an argument may span lines).
    :param indent: Indent of the call's first line, in spaces.
    :return: Code lines, each argument 4 spaces in from the call and followed by a
        comma.
    """
    pad = " " * indent
    lines: List[str] = []
    for a in args:
        if "\n" not in a and len(f"{pad}    {a},") > LINE_LENGTH:
            a = _split_last_call(a)
        lines += [f"{pad}    {line}" for line in a.split("\n")]
        lines[-1] += ","
    return lines


def _entry_lines(c: Column) -> List[str]:
    """
    Render the variable holding one entry of an indexed array, as black wraps it.

    :param c: Indexed column.
    :return: Code lines, e.g. ['afr = ht.freq[ht.freq_index_dict["afr_adj"]]'].
    """
    line = f'{c.var} = {c.path}[{c.index}["{c.key}"]]'
    if len(line) <= LINE_LENGTH:
        return [line]
    return [f"{c.var} = {c.path}[", f'    {c.index}["{c.key}"]', "]"]


def _array_arg(name: str, path: str, subfields: Sequence[str]) -> str:
    """
    Render ``name=path.map(lambda x: x.select(...))``, wrapped as black wraps it.

    :param name: Field name in the answer.
    :param path: Hail expression of the array of structs.
    :param subfields: Fields kept from each struct.
    :return: Argument source, possibly over several lines (indented from 0, as an
        argument of an exploded call, which call_lines indents by 4).
    """
    var = "".join(word[0] for word in name.split("_") if word)
    var = var if var.isidentifier() else "x"
    fields = [f'"{f}"' for f in subfields]
    one_line = f"{name}={path}.map(lambda {var}: {var}.select({', '.join(fields)}))"
    # As an argument of an exploded call it is 4 spaces in, followed by a comma.
    if len(one_line) + 5 <= LINE_LENGTH:
        return one_line
    body = call_lines(f"lambda {var}: {var}.select", fields, indent=8)
    return "\n".join([f"{name}={path}.map(", *[b[4:] for b in body], ")"])


def select_lines(
    table: str,
    ids: Sequence[str],
    extra: Sequence[str] = (),
    after: Sequence[str] = (),
) -> Tuple[List[str], List[str]]:
    """
    Render the code that keeps the chosen columns as ``result``.

    :param table: Table name.
    :param ids: Valid column IDs (see check_columns), in order.
    :param extra: Arguments to select first, e.g. ["gene_symbols=ht.gene_symbols"].
    :param after: Arguments to select last, e.g.
        ["most_severe_consequence=ht.vep115.most_severe_consequence"].
    :return: Code lines and the answer's field names.
    """
    lines, args = select_args(table, ids, extra, after)
    names = [a.split("=")[0] for a in args]
    return lines + call_lines("result = ht.select", args), names


def select_args(
    table: str,
    ids: Sequence[str],
    extra: Sequence[str] = (),
    after: Sequence[str] = (),
) -> Tuple[List[str], List[str]]:
    """
    Render the arguments of a select that keeps the chosen columns.

    :param table: Table name.
    :param ids: Valid column IDs, in order.
    :param extra: Arguments to select first.
    :param after: Arguments to select last.
    :return: Code lines holding the indexed entries the arguments read (e.g.
        'afr = ht.freq[ht.freq_index_dict["afr_adj"]]'), and the arguments; the
        fields of one array of structs share one argument.
    :raises ValueError: If two arguments would have the same name.
    """
    known = _by_id(table)
    columns = [known[i] for i in ids]
    lines = [line for c in columns if c.key for line in _entry_lines(c)]
    args: List[str] = list(extra)
    arrays: Dict[str, List[str]] = {}
    for c in columns:
        if c.key:
            args += [f"{n}={c.var}.{s}" for n, s in zip(c.names, c.stats)]
        elif c.subfield:
            if c.names[0] not in arrays:
                arrays[c.names[0]] = []
                args.append(c.names[0])
            arrays[c.names[0]].append(c.subfield)
        else:
            args.append(f"{c.names[0]}={c.path}")
    paths = {c.names[0]: c.path for c in columns if c.subfield}
    args = [
        _array_arg(a, paths[a], arrays[a]) if a in arrays and "=" not in a else a
        for a in args
    ] + list(after)
    names = [a.split("=")[0] for a in args]
    if len(set(names)) != len(names):
        repeated = sorted({n for n in names if names.count(n) > 1})
        raise ValueError(f"Two columns would both be named {repeated[0]!r}")
    return lines, args


def _aggregate_args(table: str, specs: Sequence[str]) -> Tuple[List[str], List[str]]:
    """
    Render the arguments that count the variants and compute each aggregation.

    :param table: Table name.
    :param specs: Valid aggregations (see check_aggregates).
    :return: Code lines holding the indexed entries the aggregations read (e.g.
        'adj = ht.freq[ht.freq_index_dict["adj"]]'), and the arguments, starting with
        "n_variants=hl.agg.count()".
    """
    values = table_values(table)
    entries: List[str] = []
    args = ["n_variants=hl.agg.count()"]
    for spec in specs:
        name, value_id = spec.split(":", 1)
        v = values[value_id]
        if v.column.key:
            entry = _entry_lines(v.column)
            if entry[0] not in entries:
                entries += entry
        args.append(f"{name}_{v.name}={AGGREGATIONS[name].code.format(v.expr)}")
    return entries, args


def _arg_names(args: Sequence[str]) -> List[str]:
    """
    Return the names of keyword arguments, checking that none repeats.

    :param args: Arguments, e.g. ["n_variants=hl.agg.count()"].
    :return: Names, e.g. ["n_variants"].
    :raises ValueError: If two arguments have the same name.
    """
    names = [a.split("=")[0] for a in args]
    repeated = sorted({n for n in names if names.count(n) > 1})
    if repeated:
        raise ValueError(
            f"Two fields of the answer would both be named {repeated[0]!r}"
        )
    return names


def group_lines(
    table: str,
    ids: Sequence[str],
    aggregates: Sequence[str] = (),
    explode: Optional[Tuple[str, str]] = None,
) -> Tuple[List[str], List[str]]:
    """
    Render the code that groups variants, counts and aggregates each group, largest first.

    :param table: Table name.
    :param ids: Valid column IDs to group by (see check_group_by).
    :param aggregates: Valid aggregations (see check_aggregates).
    :param explode: An array column among ids and the name of one of its entries,
        e.g. ("gene_symbols", "gene"). Each variant first gets one row per entry, so
        it counts once for each.
    :return: Code lines and the answer's field names.
    """
    known = _by_id(table)
    lines: List[str] = []
    keys: List[str] = []
    for i in ids:
        if explode and i == explode[0]:
            lines.append(f'ht = ht.explode(ht.{i}, name="{explode[1]}")')
            keys.append(f"{explode[1]}=ht.{explode[1]}")
        else:
            keys.append(f"{known[i].names[0]}={known[i].path}")
    entries, args = _aggregate_args(table, aggregates)
    names = _arg_names(keys + args)
    lines += [
        *entries,
        *call_lines("grouped = ht.group_by", keys),
        *call_lines("counts = grouped.aggregate", args),
        "result = counts.order_by(hl.desc(counts.n_variants))",
    ]
    return lines, names


def totals_lines(table: str, aggregates: Sequence[str]) -> Tuple[List[str], List[str]]:
    """
    Render the code that counts and aggregates all the variants, as one row.

    :param table: Table name.
    :param aggregates: Valid aggregations (see check_aggregates).
    :return: Code lines and the answer's field names.
    """
    entries, args = _aggregate_args(table, aggregates)
    names = _arg_names(args)
    lines = [
        *entries,
        *call_lines("totals = hl.struct", args),
        "result = ht.aggregate(totals)",
    ]
    return lines, names


def aggregate_words(table: str, aggregates: Sequence[str]) -> List[str]:
    """
    Describe aggregations in words, naming each with its field in the answer.

    :param table: Table name.
    :param aggregates: Valid aggregations.
    :return: e.g. ["sum_AF (sum of freq[adj].AF)"].
    """
    values = table_values(table)
    out = []
    for spec in aggregates:
        name, value_id = spec.split(":", 1)
        words = AGGREGATIONS[name].words.format(value_id)
        out.append(f"{name}_{values[value_id].name} ({words})")
    return out


def group_names(table: str, ids: Sequence[str]) -> List[str]:
    """
    Return the answer's names of the columns variants are grouped by.

    :param table: Table name.
    :param ids: Valid column IDs (an ID that is not a column is its own name).
    :return: Names, e.g. ["most_severe_consequence"].
    """
    known = _by_id(table)
    return [known[i].names[0] if i in known else i for i in ids]


def column_words(table: str, ids: Sequence[str]) -> str:
    """
    Describe chosen columns in words, naming each with its path.

    :param table: Table name.
    :param ids: Valid column IDs.
    :return: e.g. "AC, AN, AF, homozygote_count (freq[adj]); transcript_consequences
        (hgvsp, lof of each vep.transcript_consequences)".
    """
    known = _by_id(table)
    words: List[str] = []
    arrays: Dict[str, List[str]] = {}
    paths: Dict[str, str] = {}
    for i in ids:
        c = known[i]
        if not c.subfield:
            words.append(f"{', '.join(c.names)} ({c.id})")
            continue
        if c.names[0] not in arrays:
            arrays[c.names[0]], paths[c.names[0]] = [], c.path
            words.append(c.names[0])
        arrays[c.names[0]].append(c.subfield)
    return "; ".join(
        (f"{w} ({', '.join(arrays[w])} of each {paths[w][3:]})" if w in arrays else w)
        for w in words
    )
