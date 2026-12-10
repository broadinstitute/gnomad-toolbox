"""
Documentation for gnomAD release Hail Table fields, for people and AI agents.

Each entry gives the field's meaning, where it lives in the release Hail Tables, which
toolbox function reads it, common pitfalls, and the sources the text was taken from.
Facts that could not be confirmed from code, docs, or the release table globals are
marked TODO(verify).
"""

import difflib
import json
import os
import re
from typing import Any, Dict, List

from gnomad_toolbox.assistant.reference import (
    BROWSER_REF,
    CONSEQUENCE_CATEGORIES,
    FAF_GEN_ANC_GROUPS,
    GEN_ANC_LABELS,
    METHODS_REF,
    PUBLIC_BUCKET,
)
from gnomad_toolbox.load_data import CONSTRAINT_DATA, VARIANT_DATA, gnomad_session

HELP = f"{BROWSER_REF}: browser/help/topics"
PIPELINE = (
    f"{BROWSER_REF}: data-pipeline/src/data_pipeline/datasets/gnomad_v4/"
    "gnomad_v4_variants.py"
)
GLOBALS = "release HT globals (gnomad_toolbox/assistant/data/release_globals.json)"
SCHEMA = "release HT schemas (tests/fixtures/public/*.metadata.json.gz)"

RELEASE_GLOBALS_PATH = os.path.join(
    os.path.dirname(__file__), "data", "release_globals.json"
)

FIELD_DOCS: Dict[str, Dict[str, Any]] = {
    "adj": {
        "aliases": ["high quality genotypes", "group adj"],
        "summary": "High-quality genotypes; the default for every gnomAD frequency.",
        "definition": (
            "A genotype is 'adj' if GQ >= 20, DP >= 10 (DP >= 5 for haploid calls), "
            "and, for heterozygous calls, allele balance >= 0.2. The AC/AN/AF and "
            "homozygote counts shown on the browser are adj."
        ),
        "hail": (
            "ht.freq[ht.freq_index_dict['adj']] (index 0 in v4 exomes, genomes, "
            "and joint)"
        ),
        "pitfalls": [
            "freq[1] is 'raw' (all genotypes), not a genetic ancestry group.",
            "The release README and browser docs describe the AB rule as 'minor allele "
            "balance > 0.2'; gnomad_methods get_adj_expr uses adj_ab=0.2.",
        ],
        "sources": [
            f"{METHODS_REF}: gnomad/utils/annotations.py get_adj_expr (defaults "
            "adj_gq=20, adj_dp=10, adj_ab=0.2, haploid_adj_dp=5)",
            f"{HELP}/v4-hts.md#L71",
            f"{GLOBALS}: freq_index_dict['adj'] == 0 for all three tables",
        ],
    },
    "raw": {
        "aliases": ["ac_raw", "group raw"],
        "summary": "Counts over all genotypes, before adj genotype filtering.",
        "definition": (
            "Raw counts include low-quality genotypes. They are used to decide whether "
            "a variant exists in a data type (raw AC > 0) but should not be used as "
            "frequencies."
        ),
        "hail": "ht.freq[ht.freq_index_dict['raw']] (index 1 in v4)",
        "pitfalls": [
            "A variant can have raw AC > 0 and adj AC = 0; it then carries the AC0 "
            "filter.",
        ],
        "sources": [
            f"{GLOBALS}: freq_index_dict['raw'] == 1",
            f"{HELP}/v4-browser-hts.md#L48",
        ],
    },
    "freq": {
        "aliases": ["frequency array", "freq array"],
        "summary": "Array of AC/AF/AN/homozygote_count structs, one per sample group.",
        "definition": (
            "Each element is the frequency for one grouping (adj/raw, genetic ancestry "
            "group, sex karyotype, subset, downsampling). Look up the index with "
            "freq_index_dict or filter with freq_meta; never hard-code indices beyond "
            "0 (adj) and 1 (raw). gnomad_toolbox.filtering.frequency."
            "get_ancestry_callstats selects adj groups by genetic ancestry."
        ),
        "hail": "ht.freq[ht.freq_index_dict['afr_adj']].AF",
        "pitfalls": [
            "The v4.1 joint HT nests it: ht.joint.freq with "
            "ht.joint_globals.freq_index_dict.",
            "AF is missing when AN is 0.",
        ],
        "sources": [f"{HELP}/v4-hts.md#L20-L72", f"{GLOBALS}: frequency_README"],
    },
    "freq_index_dict": {
        "aliases": ["freq index dict", "index dict"],
        "summary": "Global dict mapping sample-group keys to indices of 'freq'.",
        "definition": (
            "Keys join group parts with underscores: 'adj', 'raw', 'XX_adj', "
            "'afr_adj', 'afr_XX_adj', 'non_ukb_afr_adj' (exomes), 'hgdp_adj' and "
            "'tgp_adj' (genomes), downsamplings like '10000_afr_adj'."
        ),
        "hail": (
            "exome/genome HTs: hl.eval(ht.freq_index_dict); joint HT: "
            "ht.joint_globals.freq_index_dict for ht.joint.freq, "
            "ht.exomes_globals.freq_index_dict for ht.exomes.freq, "
            "ht.genomes_globals.freq_index_dict for ht.genomes.freq"
        ),
        "pitfalls": [
            "The joint HT has no top-level freq_index_dict, and its three dicts "
            "differ: afr_adj is 8 in joint_globals but 2 in exomes_globals. The same "
            "holds for faf_index_dict.",
            "The frequency_README stored in the v4.1.1 exome HT globals indexes "
            "freq_index_dict['afr-XX-adj'] with hyphens; the actual keys use "
            "underscores ('afr_XX_adj'), so that example raises a KeyError.",
            "The browser's v4.1.1 HT docs list example keys 'non_ukb-raw' and "
            "'10_adj_eas'; the actual keys are 'non_ukb_raw' and '10_eas_adj'. Their "
            "'ami_XX_adj' example does not exist in the exomes (ami is a genome-only "
            "group).",
            "Exome groups: afr, amr, asj, eas, fin, mid, nfe, remaining, sas. Genome "
            "groups add ami.",
        ],
        "sources": [
            f"{GLOBALS}: exomes_v4.1.1.freq_index_dict (329 keys), frequency_README",
            f"{HELP}/v4-hts.md#L40-L49",
        ],
    },
    "freq_meta": {
        "aliases": ["freq meta"],
        "summary": "Ordered list of dicts describing each element of 'freq'.",
        "definition": (
            "freq_meta[i] is e.g. {'group': 'adj', 'gen_anc': 'afr'}; "
            "freq_meta_sample_count[i] is the number of samples in that group. "
            "gnomad_toolbox.filtering.frequency filters it with "
            "gnomad.utils.filtering.filter_arrays_by_meta."
        ),
        "hail": "hl.eval(ht.freq_meta)",
        "pitfalls": [
            "v4 uses the key 'gen_anc'; v2/v3 tables use 'pop'.",
        ],
        "sources": [
            "gnomad_toolbox/filtering/frequency.py#L37-L44",
            f"{HELP}/v4-hts.md#L81-L83",
        ],
    },
    "ac": {
        "aliases": ["allele count", "AC"],
        "summary": "Alternate allele count among adj genotypes.",
        "definition": "Number of alternate alleles called in high-quality genotypes.",
        "hail": "ht.freq[0].AC",
        "pitfalls": ["Use AC with AN; AC alone depends on how many samples called."],
        "sources": [f"{HELP}/v4-browser-hts.md#L48"],
    },
    "an": {
        "aliases": ["allele number", "AN"],
        "summary": "Number of called alleles among adj genotypes at the site.",
        "definition": (
            "AN varies by site. Its maximum is 2 x the number of samples on autosomes "
            "(exomes v4.1.1: 1,461,894; genomes: 152,430). Low AN means poor coverage "
            "or calling in that data type. Constraint v4.1.1 and v4.1.2 use AN as a "
            "coverage proxy (AN percent)."
        ),
        "hail": "ht.freq[0].AN",
        "pitfalls": [
            "Comparing AFs across data types without looking at AN hides coverage "
            "differences.",
            "On chrX non-PAR, XY samples contribute one allele.",
        ],
        "sources": [
            f"{GLOBALS}: sample_count_by_freq_key adj = 730,947 exomes, 76,215 genomes",
            f"{HELP}/constraint.md#L33-L35",
        ],
    },
    "af": {
        "aliases": ["allele frequency", "AF"],
        "summary": "AC / AN among adj genotypes.",
        "definition": (
            "Stored per group in freq. For gnomAD v4, the 'gnomAD AF' on the browser "
            "is the joint AF when both exomes and genomes are shown."
        ),
        "hail": "ht.freq[0].AF",
        "pitfalls": [
            "Always say which data type (exome, genome, joint) an AF comes from.",
            "For rarity filtering in variant interpretation, use the filtering allele "
            "frequency (faf95 grpmax), not AF.",
        ],
        "sources": [
            f"{BROWSER_REF}: browser/src/VariantList/mergeExomeAndGenomeData.ts",
        ],
    },
    "homozygote_count": {
        "aliases": ["hom", "homozygotes", "nhomalt"],
        "summary": "Number of individuals homozygous for the alternate allele (adj).",
        "definition": "Counted among adj genotypes.",
        "hail": "ht.freq[0].homozygote_count",
        "pitfalls": [
            "For v4.0/v4.1, heterozygous calls with AB > 0.9 at common sites (AF > "
            "0.01) were reset to homozygous to correct a HaplotypeCaller artifact.",
        ],
        "sources": [
            f"{BROWSER_REF}: browser/help/faq/technical-details/"
            "why-are-some-variants-depleted-for-homozygotes-out-of-hardy-weinberg-"
            "equilibrium.md#L7",
        ],
    },
    "hemizygote_count": {
        "aliases": ["hemi", "hemizygotes"],
        "summary": "Number of XY individuals carrying the allele on non-PAR X or Y.",
        "definition": (
            "The v4 HTs have no hemizygote field. The browser's pipeline uses the XY "
            "adj AC outside autosomes and pseudoautosomal regions, and 0 elsewhere."
        ),
        "hail": (
            "hl.if_else(ht.locus.in_autosome_or_par(), 0, "
            "hl.or_else(ht.freq[ht.freq_index_dict['XY_adj']].AC, 0))"
        ),
        "pitfalls": ["Always 0 on autosomes and in the PARs."],
        "sources": [f"{PIPELINE}#L97-L113 and #L342-L358"],
    },
    "gen_anc": {
        "aliases": [
            "genetic ancestry group",
            "pop",
            "population",
            "ancestry",
            "populations",
        ],
        "summary": "Inferred genetic ancestry group label.",
        "definition": (
            "v4 groups: afr (African/African-American), ami (Amish, genomes only), amr "
            "(Admixed American), asj (Ashkenazi Jewish), eas (East Asian), fin "
            "(Finnish), mid (Middle Eastern), nfe (Non-Finnish European), sas (South "
            "Asian), remaining (Remaining individuals; 'oth' in v2/v3)."
        ),
        "hail": (
            "freq_meta entries with key 'gen_anc'; "
            "gnomad_toolbox.filtering.frequency.get_ancestry_callstats(['afr', 'nfe'])"
        ),
        "pitfalls": [
            "v4 renamed 'pop' to 'gen_anc' and 'popmax' to 'grpmax'.",
            "Genomes also carry HGDP and 1000 Genomes subset groups (keys hgdp_* and "
            "tgp_*); get_ancestry_callstats and get_frequencies_by_group select them "
            "with subset='hgdp' or 'tgp'.",
        ],
        "sources": [
            f"{METHODS_REF}: gnomad/sample_qc/ancestry.py#L19 (GEN_ANC_NAMES)",
            f"{GLOBALS}: gen_anc_groups",
        ],
    },
    "grpmax": {
        "aliases": ["popmax", "group max", "grpmax af"],
        "summary": "AF data for the genetic ancestry group with the highest AF.",
        "definition": (
            "Computed over non-bottlenecked groups: gnomad_methods v4 removes asj, "
            "fin, ami, remaining (and oth) before taking the max. It is a maximum AF, "
            "not a filtering allele frequency."
        ),
        "hail": (
            "exomes: ht.grpmax.gnomad (and ht.grpmax.non_ukb); genomes: "
            "ht.grpmax; joint: ht.joint.grpmax"
        ),
        "pitfalls": [
            "The v4.1.1 docs say grpmax also excludes mid, but gnomad_methods "
            "GEN_ANC_GROUPS_TO_REMOVE_FOR_GRPMAX['v4'] keeps mid. TODO(verify).",
            "Exomes key grpmax by subset (gnomad, non_ukb); genomes do not.",
        ],
        "sources": [
            f"{METHODS_REF}: gnomad/resources/grch38/gnomad.py#L297-L301",
            f"{HELP}/v4-hts.md#L150",
            f"{SCHEMA}",
        ],
    },
    "faf": {
        "aliases": ["filtering allele frequency", "faf95", "faf99"],
        "summary": "Lower bound of the 95% (faf95) or 99% (faf99) CI of AF.",
        "definition": (
            "The highest true AF compatible with the observed AC/AN (Poisson CI). Used "
            "to filter out variants too common to cause a disease of a given "
            "prevalence (e.g. ACMG BA1/BS1)."
        ),
        "hail": "ht.faf[ht.faf_index_dict['afr_adj']].faf95",
        "pitfalls": [
            "FAF exists only for groups in faf_meta: exomes afr, amr, eas, mid, nfe, "
            "sas; genomes afr, amr, eas, nfe, sas; joint afr, amr, eas, mid, nfe, sas.",
            "Index faf with faf_index_dict, not freq_index_dict.",
        ],
        "sources": [
            f"{HELP}/v4-hts.md#L163-L165",
            f"{GLOBALS}: faf_index_dict / faf_gen_anc_groups",
        ],
    },
    "fafmax": {
        "aliases": [
            "faf95_max",
            "grpmax faf",
            "faf95 popmax",
            "popmax_population",
            "faf95_grpmax",
        ],
        "summary": "Filtering allele frequency of the group with the highest FAF.",
        "definition": (
            "faf95_max and faf95_max_gen_anc (also faf99). This is the number to use "
            "for frequency-based variant filtering."
        ),
        "hail": (
            "exomes: ht.fafmax.gnomad.faf95_max; genomes: ht.fafmax.faf95_max; "
            "joint: ht.joint.fafmax.faf95_max"
        ),
        "pitfalls": [
            "The exome sites HT nests fafmax by subset: ht.fafmax.gnomad.faf95_max "
            "(all exomes) and ht.fafmax.non_ukb.faf95_max. It has no top-level "
            "ht.fafmax.faf95_max. The flat layout belongs to the genome sites HT and "
            "to every fafmax in the joint HT; do not carry it over to the exome HT.",
            "The grpmax FAF group can differ from the group with the highest AF.",
            "Null when AC is too low for a FAF.",
        ],
        "sources": [
            f"{HELP}/v4-hts.md#L166-L176",
            f"{SCHEMA}: fafmax in the exome, genome, and joint HTs",
        ],
    },
    "filters": {
        "aliases": ["filter", "pass", "PASS", "qc filters"],
        "summary": "Set of failed variant QC filters; empty means PASS.",
        "definition": (
            "Per data type. Values: AC0 (no adj carriers), AS_VQSR (failed the "
            "allele-specific VQSR model), InbreedingCoeff (< -0.3)."
        ),
        "hail": (
            "hl.len(ht.filters) == 0  (PASS); toolbox: "
            "filter_by_consequence_category(pass_filters=True) applies it by default"
        ),
        "pitfalls": [
            "The joint HT has no top-level filters field; it carries each data type's "
            "filters as ht.exomes.filters and ht.genomes.filters (no join needed). "
            "Toolbox functions that read ht.filters therefore fail on the joint HT.",
            "On the joint HT, ht.exomes.filters is missing for a variant that is not "
            "in the exomes (and ht.genomes.filters for one not in the genomes), so "
            "ht.filter(hl.len(ht.exomes.filters) == 0) also drops genome-only "
            "variants; use hl.is_missing(f) | (hl.len(f) == 0) to keep them.",
            "A variant can PASS in genomes and fail in exomes.",
            "get_single_variant, filter_by_gene_symbol, and "
            "filter_to_high_confidence_loftee do not filter on PASS.",
            "The v4.1.1 docs give AS_VQSR thresholds -4.0598 (SNV) / 0.1078 (indel), "
            "but the v4.1.1 exome globals record min_score -1.4521 (SNV, bin 90) / "
            "0.073 (indel, bin 80); genomes -2.502 / -0.7156. TODO(verify).",
        ],
        "sources": [
            f"{HELP}/v4-hts.md#L180",
            f"{GLOBALS}: filtering_model, inbreeding_coeff_cutoff",
            "gnomad_toolbox/filtering/vep.py#L99-L100",
        ],
    },
    "AC0": {
        "aliases": ["ac0 filter"],
        "summary": "Filter: no high-quality (adj) genotype carries the allele.",
        "definition": "Raw AC > 0 but adj AC = 0.",
        "hail": "ht.filters.contains('AC0')",
        "pitfalls": ["A variant can be AC0 in one data type and PASS in the other."],
        "sources": [f"{HELP}/allele-count-zero.md"],
    },
    "AS_VQSR": {
        "aliases": ["vqsr", "AS_VQSLOD"],
        "summary": "Filter: failed the allele-specific VQSR model.",
        "definition": (
            "Variants with AS_VQSLOD below the model cutoff (globals filtering_model). "
            "Score in ht.vqsr_results.AS_VQSLOD."
        ),
        "hail": "ht.vqsr_results.AS_VQSLOD",
        "pitfalls": ["Cutoffs differ between exomes and genomes and between docs."],
        "sources": [f"{GLOBALS}: filtering_model", f"{HELP}/v4-hts.md#L218-L222"],
    },
    "InbreedingCoeff": {
        "aliases": ["inbreeding coefficient", "inbreedingcoeff"],
        "summary": "Filter: excess heterozygosity (InbreedingCoeff < -0.3).",
        "definition": "Hard filter on the GATK inbreeding coefficient.",
        "hail": "ht.info.inbreedingcoeff",
        "pitfalls": [],
        "sources": [f"{GLOBALS}: inbreeding_coeff_cutoff = -0.3"],
    },
    "joint": {
        "aliases": ["joint frequency", "combined", "exome+genome", "joint data"],
        "summary": "Combined exome + genome frequencies (gnomAD v4.1 joint table).",
        "definition": (
            "807,162 samples (730,947 exomes + 76,215 genomes). The joint table is "
            "v4.1 while exomes and genomes are v4.1.1; load it with "
            "get_gnomad_release(data_type='joint', version='4.1')."
        ),
        "hail": (
            "gnomad.joint.v4.1.sites.ht: ht.joint.freq (index with "
            "ht.joint_globals.freq_index_dict), ht.exomes.freq "
            "(ht.exomes_globals.freq_index_dict), ht.genomes.freq "
            "(ht.genomes_globals.freq_index_dict), ht.exomes.filters, "
            "ht.genomes.filters, ht.freq_comparison_stats"
        ),
        "pitfalls": [
            "No QC filters of its own and includes calls from a data type that fails "
            "QC; check ht.exomes.filters and ht.genomes.filters.",
            "ht.exomes.filters / ht.genomes.filters are missing when the variant is "
            "not in that data type.",
            "No top-level freq, filters, or vep, so the toolbox's consequence-"
            "category, max AF, and frequency-bin functions do not work on it "
            "(get_ancestry_callstats reads ht.joint.freq).",
            "Joint release version (4.1) differs from exome/genome (4.1.1).",
        ],
        "sources": [
            f"{GLOBALS}: joint_v4.1.joint_globals",
            "gnomad_toolbox/load_data.py VARIANT_DATA",
        ],
    },
    "joint_flags": {
        "aliases": [
            "discrepant_frequencies",
            "not_called_in_exomes",
            "not_called_in_genomes",
        ],
        "summary": "Joint flags: discrepant_frequencies, not_called_in_exomes/genomes.",
        "definition": (
            "discrepant_frequencies: exome and genome frequencies differ. The browser "
            "pipeline sets it when the CMH p-value < 10e-4 (= 0.001); the docs say "
            "stat_union (contingency table test for one group, CMH for several) p < "
            "1e-4. not_called_in_exomes/genomes: the site was not called in that "
            "data type."
        ),
        "hail": (
            "joint HT: ht.region_flags.not_called_in_exomes / not_called_in_genomes; "
            "discrepant_frequencies is not stored, so derive it from "
            "ht.freq_comparison_stats.cochran_mantel_haenszel_test.p_value or "
            "ht.freq_comparison_stats.stat_union.p_value"
        ),
        "pitfalls": [
            "1-55052214-G-T, the docs' contingency-table example, is flagged although "
            "its stat_union p = 0.0033 (> 1e-4); it meets the pipeline CMH rule.",
        ],
        "sources": [f"{PIPELINE}#L327-L331", f"{HELP}/combined-freq-stats.md#L16"],
    },
    "freq_comparison_stats": {
        "aliases": ["cmh", "contingency_table_test", "stat_union", "cmh test"],
        "summary": "Exome vs genome frequency comparison tests (joint table).",
        "definition": (
            "contingency_table_test (array, per frequency group), "
            "cochran_mantel_haenszel_test (stratified by ancestry), and stat_union "
            "(the test used: contingency table if one group, else CMH)."
        ),
        "hail": (
            "joint HT: ht.freq_comparison_stats.cochran_mantel_haenszel_test.p_value, "
            "ht.freq_comparison_stats.stat_union.p_value, "
            "ht.freq_comparison_stats.contingency_table_test[i].p_value (all float64)"
        ),
        "pitfalls": [
            "The CMH test and stat_union are different results; use the one the "
            "question names.",
            "See joint_flags for the two thresholds.",
        ],
        "sources": [
            f"{HELP}/combined-freq-stats.md",
            f"{SCHEMA}: joint freq_comparison_stats",
        ],
    },
    "flags": {
        "aliases": [
            "region_flags",
            "lcr",
            "segdup",
            "par",
            "fail_interval_qc",
            "outside_broad_capture_region",
            "outside_ukb_capture_region",
            "monoallelic",
        ],
        "summary": "Region and site flags (not QC filters).",
        "definition": (
            "ht.region_flags per data type: lcr (low-complexity region), segdup, "
            "non_par, and for exomes fail_interval_qc (< 85% of samples at 20X), "
            "outside_ukb_capture_region, outside_broad_capture_region. "
            "ht.info.monoallelic marks sites where every sample carries the allele."
        ),
        "hail": "ht.region_flags; ht.info.monoallelic",
        "pitfalls": ["Flagged variants can still PASS; flags are warnings."],
        "sources": [f"{PIPELINE}#L280-L297", f"{HELP}/v4-hts.md#L229-L235"],
    },
    "vep": {
        "aliases": ["vep version", "gencode", "gencode version", "annotation version"],
        "summary": (
            "VEP consequence annotations (v4: VEP 105, GENCODE v39, MANE v0.95)."
        ),
        "definition": (
            "gnomAD v4 HTs use VEP 105 / GENCODE v39 / MANE Select v0.95 in ht.vep. "
            "v4.1.1 HTs add ht.vep115 (VEP 115, GENCODE 49, MANE v1.4, GENCODE basic "
            "transcripts only). gnomAD v2 uses VEP 85 / GENCODE v19 (GRCh37)."
        ),
        "hail": "ht.vep.transcript_consequences; ht.vep115.transcript_consequences",
        "pitfalls": [
            "The toolbox defaults to VEP 105 / GENCODE v39; use_latest=True selects "
            "VEP 115 / GENCODE v49 for gene intervals and LOFTEE filtering.",
            "The browser shows VEP 115 only for RNU4ATAC.",
        ],
        "sources": [
            f"{GLOBALS}: vep / vep115",
            "gnomad_toolbox/load_data.py VARIANT_DATA['4.1.1']",
            f"{HELP}/vep.md#L10",
            f"{HELP}/v4-hts.md#L216-L217",
        ],
    },
    "consequence_category": {
        "aliases": [
            "major_consequence",
            "most_severe_consequence",
            "consequence",
            "plof",
            "missense",
            "synonymous",
            "category",
        ],
        "summary": (
            "Consequence categories: pLoF, missense/inframe indel, synonymous, "
            "other."
        ),
        "definition": (
            "pLoF: transcript_ablation, splice_acceptor_variant, "
            "splice_donor_variant, stop_gained, frameshift_variant. Missense: "
            "missense_variant, inframe_insertion, inframe_deletion, start_lost, "
            "stop_lost. Synonymous: synonymous_variant. Other: everything else."
        ),
        "hail": "gnomad_toolbox.filtering.vep.filter_by_consequence_category",
        "pitfalls": [
            "Without gene_symbol, filter_by_consequence_category uses a variant's "
            "most severe consequence in any transcript of any gene "
            "(vep.most_severe_consequence). The browser gene page uses the most "
            "severe consequence in the gene's transcripts; pass gene_symbol=... "
            "for that.",
            "It also keeps only PASS variants unless pass_filters=False.",
        ],
        "sources": [
            f"{HELP}/consequence-category-filter.md",
            "gnomad_toolbox/filtering/vep.py#L16-L104",
            f"{METHODS_REF}: gnomad/utils/vep.py filter_vep_transcript_csqs_expr",
        ],
    },
    "lof": {
        "aliases": ["loftee", "HC", "LC", "lof_filter", "high confidence"],
        "summary": "LOFTEE pLoF call per transcript: HC, LC, or OS.",
        "definition": (
            "LOFTEE evaluates stop-gained, splice-disrupting, and frameshift variants "
            "and marks likely false positives LC (with lof_filter reasons, e.g. "
            "END_TRUNC). HC = high confidence."
        ),
        "hail": (
            "ht.vep.transcript_consequences.lof (filter_to_high_confidence_loftee "
            "uses loftee_labels=['HC'])"
        ),
        "pitfalls": [
            "Transcript-specific: a variant can be HC in one transcript and LC or "
            "unannotated in another. Say which transcript.",
            "filter_to_high_confidence_loftee keeps only Ensembl transcripts of the "
            "gene that are HC and rewrites vep.transcript_consequences to those.",
            "Gene constraint counts pLoF as LOFTEE HC SNVs only.",
        ],
        "sources": [
            f"{HELP}/vep.md#L14-L16",
            "gnomad_toolbox/filtering/vep.py filter_to_high_confidence_loftee",
        ],
    },
    "lof_flags": {
        "aliases": ["loftee flags", "SINGLE_EXON", "NAGNAG_SITE", "PHYLOCSF_WEAK"],
        "summary": "LOFTEE warning flags on HC calls (e.g. SINGLE_EXON).",
        "definition": (
            "Flags do not change HC to LC but mark reasons for caution (e.g. "
            "SINGLE_EXON, NAGNAG_SITE, PHYLOCSF_WEAK, PHYLOCSF_UNLIKELY_ORF)."
        ),
        "hail": "ht.vep.transcript_consequences.lof_flags",
        "pitfalls": [
            "filter_to_high_confidence_loftee(no_lof_flags=True) drops flagged HC "
            "calls; by default they are kept.",
        ],
        "sources": ["gnomad_toolbox/filtering/vep.py#L132-L170"],
    },
    "mane_select": {
        "aliases": ["mane", "canonical", "is_mane_select", "is_canonical"],
        "summary": "MANE Select transcript (v4: MANE v0.95); canonical for v2.",
        "definition": (
            "One representative transcript per gene agreed by Ensembl and RefSeq. v4 "
            "constraint and the browser's preferred transcript use MANE Select, "
            "falling back to the Ensembl canonical transcript."
        ),
        "hail": (
            "ht.vep.transcript_consequences.mane_select (str, missing unless the "
            "transcript is MANE Select): hl.is_defined(tc.mane_select); toolbox: "
            "filter_to_high_confidence_loftee(mane_select_only=True)"
        ),
        "pitfalls": [
            "In Hail mane_select is a string, not a bool; test it with "
            "hl.is_defined, not hl.coalesce(tc.mane_select, False).",
        ],
        "sources": [
            f"{BROWSER_REF}: data-pipeline/src/data_pipeline/pipelines/genes.py#L354",
            f"{SCHEMA}: vep.transcript_consequences.mane_select is String",
            f"{METHODS_REF}: gnomad/utils/vep.py#L1013",
        ],
    },
    "in_silico_predictors": {
        "aliases": [
            "cadd",
            "revel",
            "revel_max",
            "spliceai",
            "spliceai_ds_max",
            "pangolin",
            "phylop",
            "sift",
            "polyphen",
        ],
        "summary": "In silico scores: CADD, REVEL, SpliceAI, Pangolin, phyloP, ...",
        "definition": (
            "v4.1.1 versions: CADD v1.6 (phred), REVEL v1.3 (max over transcripts), "
            "SpliceAI v1.3 (ds_max), Pangolin v1.3.12/v1.4.4 (largest_ds), phyloP v2, "
            "SIFT 5.2.2, PolyPhen 2.2.2."
        ),
        "hail": "ht.in_silico_predictors",
        "pitfalls": ["Scores are missing where the predictor did not score the site."],
        "sources": [f"{GLOBALS}: tool_versions"],
    },
    "pli": {
        "aliases": ["pLI", "lof.pLI"],
        "summary": "Probability of being loss-of-function intolerant.",
        "definition": (
            "Probability that a transcript is in the haploinsufficient class. Near 0 "
            "or 1 for most genes; intermediate values usually mean too little data."
        ),
        "hail": "constraint HT: ht.lof.pLI",
        "pitfalls": ["High pLI = intolerant (opposite direction to LOEUF)."],
        "sources": [f"{HELP}/constraint.md#L77"],
    },
    "loeuf": {
        "aliases": [
            "LOEUF",
            "oe_lof_upper",
            "lof.oe_ci.upper",
            "oe_lof_percentile",
            "loeuf_percentile",
        ],
        "summary": (
            "Upper bound of the observed/expected pLoF ratio; lower = constrained."
        ),
        "definition": (
            "gnomAD's recommended constraint metric. < 0.45 (about the most "
            "constrained 15% of genes) if a cutoff is needed."
        ),
        "hail": (
            "constraint HT: ht.lof.oe_ci.upper (percentile: "
            "ht.lof.oe_ci.upper_bin_percentile; decile, 0 = most constrained: "
            "ht.lof.oe_ci.upper_bin_decile)"
        ),
        "pitfalls": [
            "LOEUF is the 95th percentile of a Gamma(obs + 1, rate = exp) "
            "distribution, which is also the upper end of a 90% interval; the two "
            "descriptions in constraint.md agree (checked for all 18,256 v4.1.2 "
            "genes with a LOEUF).",
            "For deciles and percentiles use the upper_bin_* fields: the "
            "loeuf_percentile_thresholds global puts 869 v4.1.2 genes one decile "
            "off.",
            "For many genes, filter_by_constraint and get_all_gene_constraint read "
            "a local one-row-per-gene copy (about a second after the first call).",
        ],
        "sources": [
            f"{HELP}/constraint.md#L43-L71",
            "gnomad.v4.1.1.constraint_metrics.tsv (tests/fixtures/public)",
        ],
    },
    "oe": {
        "aliases": [
            "oe_lof",
            "oe_mis",
            "oe_syn",
            "obs_lof",
            "exp_lof",
            "obs_mis",
            "exp_mis",
            "observed",
            "expected",
        ],
        "summary": "Observed and expected variant counts and their ratio.",
        "definition": (
            "Observed: unique SNVs with AF < 0.1% passing QC in the exomes in the "
            "transcript (pLoF: LOFTEE HC nonsense and splice SNVs). Expected: from a "
            "mutational model at sites with AN percent >= 20, coverage-corrected "
            "between 20% and 90%."
        ),
        "hail": "constraint HT: ht.lof.obs / ht.lof.exp / ht.lof.oe",
        "pitfalls": [
            "Not comparable with variant-list counts (indels, common, or filtered "
            "variants are excluded from constraint).",
            "The docs say AF < 0.1%; the toolbox helper "
            "get_observed_plofs_for_gene_constraint uses AF <= cutoff.",
        ],
        "sources": [
            f"{HELP}/constraint.md#L27-L39",
            "gnomad_toolbox/filtering/constraint.py#L86-L91",
        ],
    },
    "z_score": {
        "aliases": ["mis_z", "syn_z", "lof_z", "missense z", "z"],
        "summary": "Signed Z-score of observed vs expected; positive = constrained.",
        "definition": (
            "sqrt(chi-squared) of the deviation, positive when fewer variants than "
            "expected; corrected by the SD of a reference distribution."
        ),
        "hail": "constraint HT: ht.mis.z_score",
        "pitfalls": ["Missense Z is the usual missense constraint metric."],
        "sources": [f"{HELP}/constraint.md#L81-L83"],
    },
    "constraint_flags": {
        "aliases": ["gene flags", "constraint flags"],
        "summary": "Flags marking unreliable constraint (e.g. no expected variants).",
        "definition": (
            "1,348 MANE Select transcripts are flagged for no expected variants or "
            "outlier counts; 17,063 remain for analyses."
        ),
        "hail": "constraint HT: ht.constraint_flags",
        "pitfalls": ["Do not interpret constraint for flagged transcripts."],
        "sources": [f"{HELP}/constraint.md#L25"],
    },
    "rsid": {
        "aliases": ["rsids", "dbsnp"],
        "summary": "dbSNP rsIDs (v4.1.1: dbSNP b156).",
        "definition": "One rsID can map to several gnomAD variants (alleles).",
        "hail": "ht.rsid",
        "pitfalls": ["Prefer variant IDs (chrom-pos-ref-alt) for exact lookups."],
        "sources": [f"{GLOBALS}: tool_versions.dbsnp_version"],
    },
    "subsets": {
        "aliases": ["non_ukb", "hgdp", "tgp", "1kg", "subset"],
        "summary": "Sample subsets: non_ukb (exomes), hgdp and tgp (genomes).",
        "definition": (
            "Exome non_ukb has 314,392 samples; genome hgdp 855 and tgp 2,484 (adj "
            "sample counts)."
        ),
        "hail": "ht.freq[ht.freq_index_dict['non_ukb_adj']]",
        "pitfalls": [],
        "sources": [f"{GLOBALS}: subsets, sample_count_by_freq_key"],
    },
    "variant_id": {
        "aliases": ["variant id", "chrom-pos-ref-alt", "locus", "alleles"],
        "summary": "Variant ID for get_single_variant: chrom-pos-ref-alt on the build.",
        "definition": (
            "gnomAD v4 is GRCh38 and its contigs carry 'chr' ('chr1-55051215-G-GA'); "
            "v2 is GRCh37 without 'chr'. Alleles must be normalized (left-aligned, "
            "minimal)."
        ),
        "hail": "ht.locus, ht.alleles; get_single_variant('chr1-55051215-G-GA')",
        "pitfalls": [
            "get_single_variant('1-55051215-G-GA') on a v4 table fails: contig '1' "
            "is not in GRCh38. Add 'chr'.",
            "A v2 (GRCh37) ID looked up in v4 (GRCh38) is a different site.",
        ],
        "sources": ["gnomad_toolbox/filtering/variant.py get_single_variant"],
    },
    "version": {
        "aliases": ["release", "data_type", "dataset", "versions"],
        "summary": "Release versions the toolbox loads, per data type.",
        "definition": (
            "GRCh38: exomes and genomes v4.1.1, joint v4.1 (session default 4.1.1 "
            "exomes). GRCh37: v2.1.1 exomes and genomes. Constraint v4.1.2."
        ),
        "hail": (
            "gnomad_toolbox.load_data.get_gnomad_release(dataset='variant', "
            "data_type=..., version=...); gnomad_session.set_default_data(...)"
        ),
        "pitfalls": [
            "The joint table needs version='4.1'; exomes and genomes need '4.1.1'.",
        ],
        "sources": ["gnomad_toolbox/load_data.py VARIANT_DATA"],
    },
    "gene_intervals": {
        "aliases": [
            "variants in gene",
            "gene variants",
            "cds",
            "75 bp",
            "filter_by_gene_symbol",
        ],
        "summary": "Variants within 75 bp of the gene's coding exons.",
        "definition": (
            "filter_by_gene_symbol keeps variants in the gene's GENCODE interval that "
            "lie in or within 75 bp of its CDS (else UTR, else exons), matching the "
            "browser gene page."
        ),
        "hail": "gnomad_toolbox.filtering.variant.filter_by_gene_symbol('PCSK9')",
        "pitfalls": [
            "UTR and intronic variants of coding genes are not included.",
            "It applies no PASS or frequency filter.",
        ],
        "sources": ["gnomad_toolbox/filtering/variant.py#L99-L147"],
    },
}


def _norm(name: str) -> str:
    """
    Normalize a field name for lookup.

    :param name: Field name as typed (e.g. "ht.freq_index_dict", "LOEUF").
    :return: Lowercase name without common prefixes.
    """
    name = name.strip().lower()
    name = re.sub(r"^(ht|variant|gene|ds|mt)\.", "", name)
    return name.replace("-", "_")


def _index() -> Dict[str, str]:
    """
    Map every normalized name and alias to its canonical field name.

    :return: Lookup dictionary.
    """
    index = {}
    for key, doc in FIELD_DOCS.items():
        for name in [key] + doc.get("aliases", []):
            index.setdefault(_norm(name), key)
    return index


def list_fields() -> List[Dict[str, str]]:
    """
    List documented fields with one-line summaries.

    :return: List of dictionaries with ``field`` and ``summary``.
    """
    return [{"field": k, "summary": v["summary"]} for k, v in FIELD_DOCS.items()]


def explain_field(name: str) -> Dict[str, Any]:
    """
    Explain a gnomAD field: meaning, Hail location, pitfalls, and sources.

    :param name: Field name or alias (e.g. "faf95", "LOEUF", "freq_index_dict").
    :return: Field documentation, or suggestions if the name is unknown.
    """
    index = _index()
    key = index.get(_norm(name))
    if key is None:
        suggestions = difflib.get_close_matches(_norm(name), list(index), n=5)
        return {
            "found": False,
            "query": name,
            "suggestions": sorted({index[s] for s in suggestions}),
            "available": sorted(FIELD_DOCS),
        }
    doc = FIELD_DOCS[key]
    return {
        "found": True,
        "query": name,
        "field": key,
        **doc,
        "todo_verify": any("TODO(verify)" in p for p in doc.get("pitfalls", [])),
    }


def load_release_globals() -> Dict[str, Any]:
    """
    Load facts read from the public release Hail Table globals.

    :return: Release globals dictionary keyed by table.
    """
    with open(RELEASE_GLOBALS_PATH, encoding="utf-8") as f:
        return json.load(f)["tables"]


def release_summary() -> Dict[str, Any]:
    """
    Summarize the release table globals that matter for interpreting results.

    :return: Dictionary per release table.
    """
    tables = load_release_globals()
    out = {}
    for name in ["exomes_v4.1.1", "genomes_v4.1.1"]:
        t = tables[name]
        out[name] = {
            "version": t["version"],
            "vep": t["vep"],
            "vep115": t["vep115"],
            "gen_anc_groups": t["gen_anc_groups"],
            "faf_gen_anc_groups": t["faf_gen_anc_groups"],
            "subsets": t["subsets"],
            "adj_sample_count": t["sample_count_by_freq_key"]["adj"],
            "filtering_model": {
                k: t["filtering_model"].get(k)
                for k in ["filter_name", "score_name", "snv_cutoff", "indel_cutoff"]
            },
            "inbreeding_coeff_cutoff": t["inbreeding_coeff_cutoff"],
            "tool_versions": t["tool_versions"],
            "source": t["source"],
        }
    joint = tables["joint_v4.1"]["joint_globals"]
    out["joint_v4.1"] = {
        "version": "4.1",
        "gen_anc_groups": joint.get("gen_anc_groups"),
        "faf_gen_anc_groups": joint.get("faf_gen_anc_groups"),
        "adj_sample_count": joint.get("sample_count_by_freq_key", {}).get("adj"),
        "source": tables["joint_v4.1"]["source"],
    }
    return out


SETUP = {
    "check": (
        "gnomad-toolbox doctor checks Java, the GCS connector, and access to the "
        "bucket, and prints the fix for each problem (--live also reads a table)."
    ),
    "container_image": (
        "The image built from the repository's Dockerfile has Java 11, Hail, and the "
        "connector set up. Podman, Colima, or Apple's container run it without Docker "
        "Desktop: podman run --rm gnomad-toolbox variant 1-55051215-G-GA"
    ),
    "java": (
        "Java 11, which Hail's install docs ask for (Hail 0.2.135 is tested here; "
        "Hail 0.2.140+ needs Java 21). When JAVA_HOME is set, Spark uses "
        "$JAVA_HOME/bin/java, not the java on PATH."
    ),
    "gcs_connector": (
        "A gcs-connector jar in pyspark's jars directory, built for your Java: 3.1.x "
        "for Java 11. curl -sSL https://broad.io/install-gcs-connector | python3 - "
        "--auth-type UNAUTHENTICATED installs the newest connector (4.x, which needs "
        "Java 17) and sets anonymous reads; gnomad-toolbox doctor prints the command "
        "for a 3.1.x jar."
    ),
    "hail_init": (
        "gnomad_toolbox.assistant.session.init_hail() runs hl.init(backend='spark', "
        "master='local[*]', spark_conf={'spark.hadoop.fs.gs.auth.type': "
        "'UNAUTHENTICATED', ...}); any hl.init with the GCS connector works."
    ),
}

LOCAL_LIMITS = [
    "Whole-table scans (genome-wide counts, every gene) read 70 to 700 GB from the "
    "bucket and take hours on a laptop; run them on a cluster (see running_at_scale). "
    "A run whose Spark job would need more than 20 more minutes is stopped "
    "(GNOMAD_TOOLBOX_MAX_MINUTES changes this; 0 turns it off).",
    "The joint table has no top-level freq, filters, or vep, so the toolbox's "
    "callstats, consequence-category, and frequency-bin functions need the exome "
    "or genome table.",
    "Structural, copy-number, and mitochondrial variants and regional missense "
    "constraint have no toolbox functions.",
]

# How to run code that reads most of a release table, which the runner returns (with
# the code as a cluster script) for a run too big for this machine.
RUNNING_AT_SCALE = {
    "when": (
        "Code that reads most of a release table (genome-wide counts, every gene, "
        "whole chromosomes) reads tens to hundreds of GB from the bucket (exomes "
        "257 GB, genomes 703 GB, joint 349 GB) and takes hours on a laptop. Genes, "
        "regions, variants, constraint, and pext stay quick here."
    ),
    "how": (
        "The same toolbox code runs on a Hail cluster. The script wraps it: it "
        "starts the cluster's Hail session with hl.init(), runs the code unchanged, "
        "and writes `result` under --output (a Table as OUTPUT.tsv.bgz, other "
        "results as OUTPUT.json) with gnomad_toolbox.at_scale.common.save_result. "
        "Try it on a small region first."
    ),
    "dataproc": [
        "hailctl dataproc start NAME --region REGION --packages gnomad-toolbox "
        "--max-idle 30m",
        "hailctl dataproc submit NAME script.py --region REGION -- --output "
        "gs://YOUR_BUCKET/result",
        "hailctl dataproc stop NAME --region REGION",
    ],
    "query_on_batch": [
        "hailctl auth login",
        "hailctl config set batch/billing_project YOUR_BILLING_PROJECT",
        "hailctl config set batch/remote_tmpdir gs://YOUR_BUCKET/tmp",
        "hailctl config set query/backend batch",
        "python script.py --output gs://YOUR_BUCKET/result",
    ],
    "notes": [
        "Dataproc needs a Google Cloud project with billing; hailctl comes with "
        "Hail. Query-on-Batch is in beta and needs a Hail Batch account (Broad "
        "Institute); its driver is this machine, so the toolbox installed here is "
        "the one used.",
        "--packages gnomad-toolbox installs the release on PyPI. For functions not "
        "released yet, install from GitHub (--packages "
        "git+https://github.com/broadinstitute/gnomad-toolbox@BRANCH) or pass a zip "
        "of a local gnomad_toolbox directory to submit with --pyfiles.",
        "The public bucket needs no credentials or requester-pays settings; the "
        "output needs a bucket you can write to.",
        "Hail's advice: start with a small cluster (2 workers is the default), run "
        "on chr22 first and scale up its time to estimate the cost, and stop "
        "clusters (--max-idle stops a forgotten one).",
        "Scripts for common whole-table questions are in gnomad_toolbox.at_scale: "
        "plof_frequency_bins, knockout_genes, and common_clinvar_pathogenic (each "
        "takes --test, which reads only chr22, and --local).",
    ],
    "docs": {
        "guide": "docs/running_at_scale.md in the gnomad-toolbox repository",
        "dataproc": "https://hail.is/docs/0.2/cloud/google_cloud.html",
        "query_on_batch": "https://hail.is/docs/0.2/cloud/query_on_batch.html",
        "general_advice": "https://hail.is/docs/0.2/cloud/general_advice.html",
    },
}


def describe_datasets() -> Dict[str, Any]:
    """
    Describe what the toolbox loads: versions, data types, setup, and local limits.

    :return: Dictionary with toolbox versions (from load_data), release-table facts,
        genetic ancestry groups, consequence categories, setup, limits, and how to
        run whole-table questions on a cluster.
    """
    return {
        "toolbox_versions": {
            "variant": VARIANT_DATA,
            "constraint": CONSTRAINT_DATA,
            "session_default": {
                "version": gnomad_session.version,
                "data_type": gnomad_session.data_type,
            },
        },
        "data_source": (
            f"Public release Hail Tables in {PUBLIC_BUCKET} (gnomad_methods "
            "resources, GOOGLE_CLOUD_PUBLIC_DATASETS source)."
        ),
        "release_tables": release_summary(),
        "gen_anc_labels": GEN_ANC_LABELS,
        "faf_gen_anc_groups": FAF_GEN_ANC_GROUPS,
        "consequence_categories": {**CONSEQUENCE_CATEGORIES, "other": "all others"},
        "setup": SETUP,
        "local_limits": LOCAL_LIMITS,
        "running_at_scale": RUNNING_AT_SCALE,
        "fields_documented": sorted(FIELD_DOCS),
    }
