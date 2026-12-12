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
import gnomad_toolbox.filtering.coverage as filtering_coverage
import gnomad_toolbox.filtering.frequency as filtering_frequency
import gnomad_toolbox.filtering.pext as filtering_pext
import gnomad_toolbox.filtering.variant as filtering_variant
import gnomad_toolbox.filtering.vep as filtering_vep
import gnomad_toolbox.load_data as load_data
import gnomad_toolbox.plotting as plotting

MODULES: List[ModuleType] = [
    load_data,
    filtering_variant,
    filtering_frequency,
    filtering_vep,
    filtering_constraint,
    filtering_coverage,
    filtering_pext,
    analysis_general,
    plotting,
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
    "filter_by_in_silico_predictors": {
        "does": "Keeps variants whose in silico scores reach the given cutoffs.",
        "applies": [
            "in_silico_predictors: revel_max >= min_revel, cadd.phred >= "
            "min_cadd_phred, spliceai_ds_max >= min_spliceai, "
            "abs(pangolin_largest_ds) >= min_pangolin, phylop >= min_phylop; all "
            "given cutoffs (require_all=True) or any one.",
            "A missing score does not reach its cutoff.",
        ],
        "does_not_apply": [NO_PASS, NO_AF, "Does not work on the joint Table."],
    },
    "get_variant_qc": {
        "does": (
            "The filters and the evidence behind them: AS_VQSLOD and its SNV or "
            "indel cutoff, inbreeding coefficient and cutoff, adj AC, AS_* site "
            "metrics, region flags, and the carriers' allele balance, GQ, and DP "
            "histograms."
        ),
        "applies": ["variant= reads one variant, otherwise the rows of ht=."],
        "does_not_apply": [NO_PASS, "Does not work on the joint Table."],
    },
    "annotate_clinvar": {
        "does": (
            "Adds a clinvar struct from the ClinVar Table gnomAD hosts (20250504): "
            "variation_id, clinical_significance, pathogenic_or_likely_pathogenic, "
            "review_status, gold_stars, conditions."
        ),
        "applies": [
            "Collects the Table's positions (one Hail job) and reads only those "
            "ClinVar rows; missing for variants not in ClinVar.",
            "pathogenic_or_likely_pathogenic: the classification starts with "
            "Pathogenic or Likely_pathogenic (conflicting classifications are not).",
        ],
        "does_not_apply": [
            "Does not filter: keep ClinVar variants with "
            "ht.filter(hl.is_defined(ht.clinvar)).",
            "Not for whole release Tables (it collects every position).",
        ],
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
    "get_possible_allele_number": {
        "does": "Returns the adj AN a site would have if every sample were called.",
        "applies": [
            "From the freq_meta_sample_count global: two alleles per sample on "
            "autosomes and PARs; on chrX two per XX and one per XY sample; on chrY "
            "one per XY sample.",
        ],
        "does_not_apply": [
            "Does not filter: AN / possible AN is the share of alleles called "
            "(the gnomAD browser warns below 50%).",
        ],
    },
    "get_single_variant_ancestry_callstats": {
        "does": "get_single_variant, then get_ancestry_callstats.",
        "applies": [
            "One variant; adj frequencies for each requested genetic ancestry group.",
        ],
        "does_not_apply": [NO_PASS],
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
    "get_frequencies_by_group": {
        "does": (
            "One row per variant and frequency group: all samples, then each "
            "genetic ancestry group (and XX/XY with by_sex=True), with adj AC, AN, "
            "AF, homozygote_count, hemizygote_count, faf95, and n_samples."
        ),
        "applies": [
            "Adj (high-quality genotype) frequencies; variant= reads one variant, "
            "otherwise the rows of ht=.",
            "subset= uses a subset's groups: non_ukb (exomes), hgdp or tgp "
            "(genomes). On the joint Table, the joint frequencies.",
            "hemizygote_count is the XY AC on chrX/chrY outside the PARs (XY "
            "carriers are not in homozygote_count there); 0 elsewhere.",
        ],
        "does_not_apply": [
            NO_PASS,
            "faf95 is missing for groups FAF leaves out (e.g. asj, fin, remaining).",
        ],
    },
    "filter_by_homozygote_count": {
        "does": "Keeps variants with at least min_count homozygous carriers.",
        "applies": [
            "homozygote_count of freq[freq_index_dict[freq_key]] (default adj) "
            ">= min_count (default 1); with include_hemizygotes=True (default), "
            "hemizygous XY carriers on chrX/chrY outside the PARs count too.",
        ],
        "does_not_apply": [NO_PASS, "No consequence filter."],
    },
    "filter_by_faf": {
        "does": (
            "Keeps variants by fafmax, the highest filtering allele frequency "
            "across genetic ancestry groups (faf95 by default)."
        ),
        "applies": [
            "max_faf >= fafmax and/or fafmax >= min_faf (inclusive); a missing "
            "fafmax (every group's FAF is 0) counts as 0.",
            "Exomes: fafmax.gnomad (fafmax.non_ukb with subset='non_ukb'); "
            "genomes: fafmax; joint: joint.fafmax.",
        ],
        "does_not_apply": [
            NO_PASS,
            "Bottlenecked groups (asj, fin, ...) are not in fafmax.",
        ],
    },
    "get_joint_frequencies": {
        "does": (
            "Exome, genome, and joint adj frequencies side by side, with each data "
            "type's filters, found_in, and the CMH and stat_union tests of whether "
            "the exome and genome frequencies differ."
        ),
        "applies": [
            "The joint Table (v4.1); variant= reads one variant; gen_anc= uses one "
            "genetic ancestry group's frequencies.",
            "found_in: the data types with adj AC > 0.",
        ],
        "does_not_apply": [
            NO_PASS,
            "The joint frequency includes a data type whose filters are not empty.",
        ],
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
    "get_all_gene_constraint": {
        "does": (
            "Constraint metrics of every gene, one row per gene (20,076 in v4.1.2; "
            "18,256 with a LOEUF), with the same field paths as get_gene_constraint. "
            "The first call reads the release (about 30 s) and keeps a local copy; "
            "later calls take about a second."
        ),
        "applies": [
            "Each gene's Ensembl MANE Select transcript, else its canonical "
            "transcript (RefSeq and other transcripts dropped).",
        ],
        "does_not_apply": [
            "No flag or metric filter (flagged genes and genes without a LOEUF are "
            "kept).",
            "Leaves out gen_anc_obs and gen_anc_exp (counts by genetic ancestry "
            "group at each downsampling); use get_gene_constraint for those.",
        ],
    },
    "filter_by_constraint": {
        "does": (
            "Genes that reach every cutoff given: max_loeuf, loeuf_decile (0 = most "
            "constrained 10%, LOEUF up to 0.36 in v4.1.2), min_pli, min_mis_z. A "
            "gene with no value for a metric with a cutoff is dropped."
        ),
        "applies": [
            "Drops genes with constraint_flags by default (exclude_flagged=True).",
            "One row per gene (get_all_gene_constraint) unless ht is given.",
        ],
        "does_not_apply": [
            "Deciles are the release's lof.oe_ci.upper_bin_decile, not cutoffs "
            "from the loeuf_percentile_thresholds global (which put 869 genes one "
            "decile off).",
        ],
    },
    "summarize_gene_list_constraint": {
        "does": (
            "How constrained a gene list is: pooled obs, exp, o/e and 90% CI for "
            "lof, mis, and syn (pooled.lof.oe_ci_upper is the list's LOEUF); median "
            "LOEUF and share in LOEUF decile 0 against the background, with "
            "Fisher's exact and Mann-Whitney U p-values (two-sided). Returns a "
            "Struct."
        ),
        "applies": [
            "Genes by symbol (any case) or Ensembl gene ID; each gene's MANE Select "
            "or canonical row.",
            "Drops genes with constraint_flags from the list and the background by "
            "default (exclude_flagged=True).",
            "Background: all other genes, or the background genes given (never the "
            "listed genes).",
        ],
        "does_not_apply": [
            "Genes without a LOEUF are left out of the LOEUF comparison (they still "
            "add to the pooled counts).",
            "No multiple-testing correction.",
        ],
    },
    "get_allele_number_at_sites": {
        "does": (
            "Allele number at sites (loci or variant IDs), whether or not gnomAD has "
            "a variant there: AN, AN_XX, AN_XY, possible_AN, AN_percent, and the "
            "exome capture and calling region flags."
        ),
        "applies": [
            "All sites allele number Table (v4.1), adj genotypes; all samples or "
            "one gen_anc group.",
            "AN_percent = AN / possible alleles (2 per sample; 2 per XX and 1 per XY "
            "on chrX outside the PARs; 1 per XY on chrY), truncated.",
        ],
        "does_not_apply": ["No variant filter: every requested base is listed."],
    },
    "summarize_variant_absence": {
        "does": (
            "For each variant: in_gnomad, adj AC, AN, filters, the site's "
            "AN_percent, and max_af, the highest AF consistent with no alternate "
            "allele in AN alleles (1 - (1 - confidence) ** (1 / AN))."
        ),
        "applies": [
            "AN is the variant's AN, else the site's all sites AN; max_af only when "
            "AC is 0 or the variant is absent.",
        ],
        "does_not_apply": [NO_PASS, "max_af is missing for variants with AC > 0."],
    },
    "summarize_gene_coverage": {
        "does": (
            "One row per gene: read depth over its coding bases (mean, median, "
            "mean over_N, bases and fraction well covered)."
        ),
        "applies": [
            "Coverage Table (exomes v4.0, genomes v3.0.1); CDS (else UTR, else "
            "exons) bases, padding_bp=0 by default.",
            "Well covered: at least min_sample_fraction (0.9) of samples with "
            "depth >= depth (20); bases without data count as not covered.",
        ],
        "does_not_apply": ["No sample or genotype filter (all samples' reads)."],
    },
    "summarize_gene_allele_number": {
        "does": (
            "One row per gene: AN_percent over its coding bases (mean, median, "
            "bases and fraction with AN_percent >= min_an_percent)."
        ),
        "applies": [
            "All sites allele number Table (v4.1), adj genotypes; CDS (else UTR, "
            "else exons) bases, padding_bp=0 by default.",
            "Callable: AN_percent >= 20 by default (the constraint v4.1.1+ "
            "cutoff); bases without data count as not callable.",
        ],
        "does_not_apply": [],
    },
    "find_low_coverage_regions": {
        "does": (
            "Stretches of a gene's coding bases with a metric below cutoff (default "
            "AN_percent < 20) or with no data."
        ),
        "applies": [
            "metric='AN_percent' reads the all sites allele number Table; mean, "
            "median_approx or over_N read the coverage Table.",
            "Collects the genes' bases in one Hail job and finds the stretches in "
            "Python.",
        ],
        "does_not_apply": [],
    },
    "get_pext_for_variant": {
        "does": "Returns the annotation-level pext (expression) scores for a variant.",
        "applies": ["One variant."],
        "does_not_apply": [
            "Indels and variants outside coding bases have no row; "
            "get_pext_for_variants falls back to the base-level score.",
        ],
    },
    "get_pext_regions": {
        "does": (
            "pext along genes' coding bases, one row per stretch of bases with the "
            "same scores, as on the browser's gene page (PCSK9: 13 regions): "
            "interval, bases, exp_prop_mean (mean over GTEx tissues), and requested "
            "tissues (any case, or 'all')."
        ),
        "applies": [
            "Base-level pext Table (v10, GTEx v10), the gene's own rows; NaN (gene "
            "not expressed) is 0, as on the browser.",
        ],
        "does_not_apply": [
            "Only coding bases have rows (no UTRs or introns).",
            "No cutoff is applied; choose one and say which.",
        ],
    },
    "get_pext_for_variants": {
        "does": (
            "pext of variants: one row per variant and gene annotation with "
            "most_severe_consequence, lof, pext, and pext_level."
        ),
        "applies": [
            "Annotation-level score (SNVs in coding bases; a row per consequence, "
            "e.g. missense and start_lost); else the base-level score of the "
            "position (indels), pext_level='base_level'.",
            "NaN (gene not expressed) is 0.",
        ],
        "does_not_apply": [
            "Variants outside coding bases (e.g. intronic splice sites) get one row "
            "with pext missing.",
        ],
    },
    "annotate_pext": {
        "does": (
            "Adds pext and pext_level to a variant Table (keyed by locus and "
            "alleles), e.g. to keep pLoFs in expressed exons: "
            "ht.filter(ht.pext >= 0.2)."
        ),
        "applies": [
            "Annotation-level score, else the base-level score of the position; "
            "in gene_symbol if given, else the highest over genes (and over a "
            "variant's consequences).",
            "Reads only the pext rows at the Table's positions (one job collects "
            "them first), so narrow the Table to genes, regions or variants first.",
        ],
        "does_not_apply": [
            "Intronic splice-site variants have no pext (missing; a filter on pext "
            "drops them).",
        ],
    },
    "get_variant_count_by_freq_bin": {
        "does": "Counts variants in adj allele frequency bins.",
        "applies": ["PASS only unless pass_only=False."],
        "does_not_apply": [
            "Scans the whole Table unless a pre-filtered ht= is passed; too slow "
            "on a laptop for a whole release Table: run that on a cluster (see "
            "running_at_scale in describe_datasets).",
        ],
    },
    "plot_frequencies_by_group": {
        "does": (
            "Draws a variant's adj AF in each genetic ancestry group (log scale), "
            "one row per group, from get_frequencies_by_group's Table for one "
            "variant, or a dict of up to three (e.g. exomes, genomes, joint); "
            "returns a matplotlib Figure. Assign it to `figure`."
        ),
        "applies": ["XX and XY rows (by_sex) are left out."],
        "does_not_apply": [
            "Plots the Table as given: no PASS or other filter of its own.",
        ],
    },
    "plot_variant_frequencies": {
        "does": (
            "Draws each of up to 40 variants' adj AF (log scale), one row per "
            "variant in genome order, from a variant Table (its AC, AN, AF fields, "
            "else the adj freq entry) or a dict of up to three (e.g. exomes, "
            "genomes, joint), one marker per Table; returns a matplotlib Figure. "
            "Assign it to `figure`."
        ),
        "applies": ["A variant missing from a Table has no marker for it."],
        "does_not_apply": [
            "Plots the Tables as given: no PASS or other filter of its own.",
        ],
    },
    "plot_gene_constraint": {
        "does": (
            "Draws each transcript's synonymous, missense, and pLoF o/e with 95% "
            "CIs and LOEUF, from get_gene_constraint's Table (up to 40 "
            "transcripts; more, up to 2,000, as pLoF o/e and CI ranked by LOEUF); "
            "returns a matplotlib Figure. Assign it to `figure`."
        ),
        "applies": [],
        "does_not_apply": [
            "Flagged transcripts are drawn too (their flags are named).",
        ],
    },
    "plot_variants": {
        "does": (
            "Draws a gene's or region's variants by position and adj AF (log "
            "scale), coloured by consequence category; with gene=, introns are "
            "shortened and the exons drawn below; with region=, the region is "
            "drawn to scale. Reads only the position, AF, and consequence of each "
            "row (up to 100,000); returns a matplotlib Figure. Assign it to "
            "`figure`."
        ),
        "applies": [
            "Variants with AF 0 are counted in a note, not drawn.",
            "With gene=, the category is the most severe consequence in the "
            "gene's transcripts (as on the browser gene page).",
        ],
        "does_not_apply": [
            "Plots the Table as given: no PASS or frequency filter of its own.",
        ],
    },
    "plot_variant_counts": {
        "does": (
            "Counts a variant Table's variants per listed gene (by='gene_symbols', "
            "from filter_by_gene_symbols) or region (by='regions', from "
            "filter_by_regions) by consequence category in one aggregation, and "
            "draws them as stacked bars, longest first (up to 100); returns a "
            "matplotlib Figure. Assign it to `figure`."
        ),
        "applies": [
            "For genes, the category is the most severe consequence in that "
            "gene's transcripts; otherwise in any transcript.",
            "A variant in two genes or regions counts in both bars (a note says "
            "how many).",
        ],
        "does_not_apply": [
            "Counts the Table as given: no PASS or frequency filter of its own.",
        ],
    },
    "plot_coverage": {
        "does": (
            "Draws a coverage metric (default mean depth) along a gene's or "
            "region's bases from a coverage Table narrowed to them, shading bases "
            "below a cutoff (default 20); with gene=, introns are shortened and "
            "the exons drawn below; with region=, the region is drawn to scale. "
            "Returns a matplotlib Figure. Assign it to `figure`."
        ),
        "applies": ["Bases without a coverage row are gaps, counted in a note."],
        "does_not_apply": ["No sample or genotype filter (all samples' reads)."],
    },
    "plot_pext": {
        "does": (
            "Draws pext (exp_prop_mean, the mean over GTEx tissues) at each base "
            "from the base-level pext Table narrowed to a gene or region, or from "
            "get_pext_regions' Table, one line per gene (up to 5); with gene=, "
            "along its coding exons, introns shortened, with the exons drawn "
            "below; with region=, to scale. Returns a matplotlib Figure. Assign it "
            "to `figure`."
        ),
        "applies": [
            "With gene=, only that gene's rows are drawn.",
            "Where the gene is not expressed (NaN or missing), the score is drawn "
            "as 0, as on the browser, and counted in a note.",
        ],
        "does_not_apply": [
            "Per-tissue scores are not drawn (see plot_pext_by_tissue)."
        ],
    },
    "plot_pext_by_tissue": {
        "does": (
            "Draws a variant's pext in each GTEx tissue, highest first, from "
            "get_pext_for_variant's Table before any select (one marker per gene "
            "and consequence, up to 3), with a dashed line at exp_prop_mean; "
            "returns a matplotlib Figure. Assign it to `figure`."
        ),
        "applies": [
            "Tissues left out of exp_prop_mean are named in grey.",
            "A tissue where the gene is not expressed (NaN) is drawn at 0.",
        ],
        "does_not_apply": [
            "A Table without rows (e.g. an indel) raises an error: nothing to draw.",
        ],
    },
    "plot_age_distribution": {
        "does": (
            "Draws a variant's heterozygous and homozygous carriers in each age "
            "bin, from get_age_distribution's Table for exomes or genomes (or a "
            "dict of them, one panel each), with a line for the number each bin "
            "would have if carriers' ages were spread like all samples' (the "
            "age_distribution global); returns a matplotlib Figure. Assign it to "
            "`figure`."
        ),
        "applies": ["Only samples whose age is known are counted."],
        "does_not_apply": [
            "Not for the joint Table: pass the exomes and genomes Tables.",
        ],
    },
    "plot_variant_count_by_freq_bin": {
        "does": (
            "Draws get_variant_count_by_freq_bin's counts as bars, rarest first "
            "(reads nothing more); given the same af_cutoffs, singletons, and "
            "doubletons, bins without variants are drawn as 0. Returns a "
            "matplotlib Figure. Assign it to `figure`."
        ),
        "applies": [],
        "does_not_apply": ["Plots the counts as given: no filter of its own."],
    },
    "figure_bytes": {
        "does": (
            "Renders a figure to PNG, SVG, or PDF bytes in memory (the runner "
            "does this itself for `figure`)."
        ),
        "applies": [],
        "does_not_apply": [],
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


def _describe(name: str, func: Any) -> Dict[str, str]:
    """
    Describe one toolbox function: import line, signature, and docstring.

    :param name: Function name.
    :param func: The function.
    :return: Dictionary with 'name', 'import', 'signature', and 'docstring'.
    """
    return {
        "name": name,
        "import": f"from {func.__module__} import {name}",
        "signature": f"{name}{inspect.signature(func)}",
        "docstring": inspect.getdoc(func) or "",
    }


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
                **_describe(name, func),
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


def function_docs(code: str) -> List[Dict[str, str]]:
    """
    Describe the toolbox functions a piece of code calls, so their docs can be read.

    :param code: Python code.
    :return: One dictionary per function, in order of first call, with 'name',
        'import', 'signature', and 'docstring' from the toolbox installed here. Code
        that is not valid Python has none.
    """
    try:
        names = toolbox_calls(code)
    except (SyntaxError, ValueError):
        return []
    funcs = public_functions()
    return [_describe(n, funcs[n]) for n in names if n in funcs]
