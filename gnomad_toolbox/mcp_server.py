"""
MCP server that answers gnomAD questions with gnomad-toolbox code (stdio transport).

Requires the ``mcp`` extra (``pip install 'gnomad-toolbox[mcp]'``), Java 11, and the
GCS connector (``gnomad-toolbox doctor`` checks them), or the container image
(``podman run -i --rm gnomad-toolbox mcp``). Every data tool runs gnomad-toolbox
functions on the public gnomAD release Hail Tables in a local Hail session (started
on the first data call) and returns the answer with the exact code that ran, what
each step does, the filters applied and not applied, and the tables read. A tool
asked for a plot also returns the figure as a PNG image. Run with
``gnomad-toolbox-mcp``.
"""

import inspect
import json
from typing import Any, Callable, Dict, List, Literal, Optional, Union

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import CallToolResult, ImageContent, TextContent, ToolAnnotations

from gnomad_toolbox.assistant import fields, functions, recipes
from gnomad_toolbox.assistant.columns import describe_columns
from gnomad_toolbox.assistant.runner import CodeRejected, at_scale, check_code, run_code

PRESENT = (
    "Show `code` verbatim in a ```python block, then explain each step (`steps`), "
    "list `filters_applied` and `filters_not_applied`, and name the data type and "
    "gnomAD version. Quote numbers only from `answer`/`result`."
)
PRESENT_AT_SCALE = (
    "No result was computed: say the code is work for a Hail cluster and why "
    "(`at_scale.when`), show `at_scale.script` verbatim in a ```python block, then "
    "the Dataproc commands (`at_scale.dataproc`) or the Query-on-Batch ones "
    "(`at_scale.query_on_batch`), the relevant notes, and the links in "
    "`at_scale.docs`. Give no numbers: none were computed."
)
# Printed output returned to the model, from the end; the runner keeps much more.
MAX_STDOUT = 2000

INSTRUCTIONS = f"""\
Answer gnomAD questions by running gnomad-toolbox code on the public gnomAD release
Hail Tables (gs://gcp-public-data--gnomad) in a local Hail session. Nothing here uses
the gnomAD browser or its API.

How to answer:
- Prefer a recipe tool: lookup_variant (one variant: frequencies, filters, grpmax,
  FAF, ancestry groups, transcripts), gene_variants (a gene's variants with
  consequence, LOFTEE, PASS, and AF filters), region_variants (the variants in a
  GRCh38 region, both ends included, with consequence, PASS, and AF filters),
  gene_constraint (LOEUF, pLI, missense Z, obs/exp). Each also takes a list
  (variants, genes, or regions) and answers for all of them in one run;
  gene_variants and region_variants with a list add gene_symbols or regions to each
  row and can group_by "gene_symbols" or "regions" for counts per listed gene or
  region. To show other fields (in silico
  scores, ancestry frequencies, HGVS, ...), count variants per value of one or more
  fields, or aggregate a field over each group or over all the variants (e.g.
  "sum:freq[adj].AF" for a cumulative AF, "mean:in_silico_predictors.cadd.phred"),
  find the column IDs with list_table_columns and pass them as columns, group_by,
  or aggregates. Every recipe tool takes plot=True for a figure, returned as an
  image after the JSON: one variant's AF by genetic ancestry group, or each listed
  variant's AF (up to 40); a gene's or region's variants by AF along it, or each
  listed gene's or region's variant count by consequence; the o/e ratios with their
  CIs (past 40 transcripts, pLoF o/e ranked by LOEUF).
- Otherwise write toolbox code and run it with run_toolbox_code. Call
  list_toolbox_functions for exact signatures and default filters, and explain_field
  for every field the code reads. The code must assign `result`. Toolbox functions
  for common questions: get_frequencies_by_group (every ancestry group's AC, AN,
  AF, homozygotes, hemizygotes, faf95), get_joint_frequencies (exome vs genome vs
  joint, with the CMH and stat_union tests), filter_by_faf (fafmax cutoffs, e.g.
  ACMG BA1), filter_by_homozygote_count, filter_by_in_silico_predictors,
  get_variant_qc (why a variant failed QC), annotate_clinvar (ClinVar 20250504);
  for coverage: get_allele_number_at_sites, summarize_variant_absence (how common
  an absent variant could be), summarize_gene_coverage (depth),
  summarize_gene_allele_number (AN_percent, the constraint metric), and
  find_low_coverage_regions; for constraint across genes: get_all_gene_constraint
  (one row per gene), filter_by_constraint (LOEUF, LOEUF decile, pLI, missense Z
  cutoffs), and summarize_gene_list_constraint (a gene list's pooled obs/exp and
  LOEUF, and its LOEUF compared with other genes); for expression (pext):
  get_pext_regions (a gene's pext regions, as on the browser), get_pext_for_variants,
  and annotate_pext (add pext to a variant table). For a figure, assign one from
  gnomad_toolbox.plotting to `figure` (plot_frequencies_by_group,
  plot_variant_frequencies, plot_gene_constraint, plot_variants,
  plot_variant_counts, plot_coverage for read depth along a gene or region,
  plot_pext for pext along a gene or region, plot_pext_by_tissue for a variant's
  pext in each tissue, plot_age_distribution for carrier ages,
  plot_variant_count_by_freq_bin for get_variant_count_by_freq_bin's counts); it is
  returned as an image.
- Every answer must contain: the answer with its data type (exomes, genomes, or
  joint) and gnomAD version; the exact `code` from the tool result in a ```python
  block, unchanged; what each step does; the filters applied and the filters NOT
  applied (e.g. no PASS filter); and relevant caveats. {PRESENT} Describe a
  returned figure in words: the user may not see the image.
- Never quote gnomAD numbers from memory. If a tool fails, show the code and the
  error instead of guessing.
- Versions: exomes and genomes v4.1.1, joint (exome + genome) v4.1, constraint
  v4.1.2, all GRCh38. Frequencies are adj (high-quality genotypes). Empty filters =
  PASS. Use faf95 grpmax, not AF, for frequency-based filtering (ACMG BA1/BS1).
- Data calls read the public bucket and take seconds to a minute. Code that reads
  most of a release table (genome-wide counts, every gene, whole chromosomes) takes
  hours on a laptop: call run_toolbox_code with for_cluster=True, which returns the
  code as a script for a Hail cluster (Dataproc or Query-on-Batch) with the commands
  and Hail's docs, and present that instead of an answer. A run whose Spark job
  would need more than 20 more minutes is stopped and returns the same `at_scale`.

Pitfalls (check before writing code or answering; the gnomad-data skill has more):
- Expressions belong to one table. After `ht = ht.filter(...)`, `annotate` or
  `select`, rebuild expressions such as `fi = ht.freq_index_dict` or
  `adj = ht.freq[...]` from the new `ht`. Otherwise Hail raises "Cannot combine
  expressions from different source objects".
- Index dict keys use underscores: `ht.freq_index_dict['afr_XX_adj']`, not
  `afr-XX-adj`. `ami` exists only in genomes and joint.
- Joint has no top-level `freq`, `filters` or `freq_index_dict`. Pair each struct
  with its own index dict (the indices differ): `ht.joint.freq` with
  `ht.joint_globals.freq_index_dict`, `ht.exomes.freq` with
  `ht.exomes_globals.freq_index_dict`, `ht.genomes.freq` with
  `ht.genomes_globals.freq_index_dict`; the same for `faf_index_dict`. QC filters
  are `ht.exomes.filters` and `ht.genomes.filters`, missing when the variant is not
  in that data type (so `hl.len(ht.exomes.filters) == 0` drops genome-only
  variants; use `hl.is_missing(f) | (hl.len(f) == 0)`). filter_by_max_af,
  filter_by_consequence_category, filter_by_in_silico_predictors, get_variant_qc
  and get_variant_count_by_freq_bin need top-level fields and fail on joint;
  get_ancestry_callstats, get_frequencies_by_group, filter_by_homozygote_count and
  filter_by_faf read `ht.joint`.
- Nesting differs. Exomes: `ht.grpmax.gnomad`, `ht.fafmax.gnomad.faf95_max` (also a
  `non_ukb` subset). Genomes: `ht.grpmax`, `ht.fafmax.faf95_max`. Joint:
  `ht.joint.grpmax`, `ht.joint.fafmax.faf95_max`.
- VEP `transcript_consequences`: `mane_select` is a string, missing unless MANE
  Select (test with `hl.is_defined`); `canonical` is an int (1); `lof` is "HC",
  "LC", "OS" or missing.
- QC: get_single_variant and filter_by_gene_symbol do not filter on PASS;
  filter_by_consequence_category keeps PASS only by default. A variant can PASS in
  genomes and fail in exomes, and the joint AF still includes the failing data type.
- filter_by_consequence_category uses a variant's most severe consequence in any
  gene; pass `gene_symbol=` to use only that gene's transcripts, as the browser gene
  page does. filter_to_high_confidence_loftee keeps HC in any transcript of the
  gene. Pass either function `mane_select_only=True` or `canonical_only=True` to
  count only that transcript, and `use_latest=True` to read VEP 115 (`vep115`,
  GENCODE v49) instead of VEP 105 (`vep`, GENCODE v39); give filter_by_gene_symbol
  the same `use_latest`.
- No row is not AF = 0: check AN, the `outside_*_region` and `not_called_in_*`
  region flags, the build (GRCh38), and the variant ID.
"""

server = MCPServer(name="gnomad-toolbox", instructions=INSTRUCTIONS)
DataType = Literal["exomes", "genomes", "joint"]
Category = Literal["plof", "missense", "synonymous", "other"]
READ_ONLY = ToolAnnotations(
    read_only_hint=True, idempotent_hint=True, open_world_hint=True
)
OFFLINE = ToolAnnotations(
    read_only_hint=True, idempotent_hint=True, open_world_hint=False
)
# The runner's check catches mistakes but is not a sandbox, so clients should ask the
# user before each run instead of treating it as read-only.
RUNS_CODE = ToolAnnotations(
    read_only_hint=False,
    destructive_hint=True,
    idempotent_hint=False,
    open_world_hint=True,
)


def tool(annotations: ToolAnnotations) -> Callable[[Callable], Callable]:
    """
    Register a tool, using its cleaned-up docstring as the description.

    :param annotations: MCP tool annotations.
    :return: Decorator.
    """

    def register(fn: Callable) -> Callable:
        server.add_tool(
            fn, description=inspect.cleandoc(fn.__doc__), annotations=annotations
        )
        return fn

    return register


def with_figure(out: Dict[str, Any]) -> Union[Dict[str, Any], CallToolResult]:
    """
    Return a tool's output, with its figure as an image if it drew one.

    :param out: Tool output; 'figure' (format and base64 data) if the code drew one.
    :return: The output unchanged without a figure. With one, a result whose content
        is the output as JSON (the figure's data replaced by a note) followed by the
        PNG image, and whose structured content is that output.
    """
    figure = out.pop("figure", None)
    if not figure:
        return out
    out = {**out, "figure": {"format": "png", "shown": "as the image after this JSON"}}
    return CallToolResult(
        content=[
            TextContent(type="text", text=json.dumps(out, indent=2, default=str)),
            ImageContent(type="image", data=figure["data"], mime_type="image/png"),
        ],
        structured_content={"result": out},
    )


def _respond(build: Callable[[], recipes.Recipe], code_only: bool, limit: int):
    """
    Build a recipe and run it, or return only its code and explanation.

    :param build: Function returning the recipe; ValueError means bad input.
    :param code_only: Return the code without running it.
    :param limit: Maximum rows returned per Table.
    :return: Answer dictionary, or a result with it and the figure (see
        :func:`with_figure`).
    """
    try:
        recipe = build()
    except ValueError as e:
        raise ToolError(str(e)) from e
    out = (
        recipes.recipe_dict(recipe)
        if code_only
        else recipes.answer(recipe, limit=limit)
    )
    return with_figure({**out, "present_as": PRESENT})


@tool(READ_ONLY)
def lookup_variant(
    variant: Union[str, List[str]],
    data_types: Optional[List[DataType]] = None,
    ancestry: bool = False,
    transcripts: bool = False,
    columns: Optional[List[str]] = None,
    plot: bool = False,
    code_only: bool = False,
) -> Dict[str, Any]:
    """
    Look up GRCh38 variants with gnomad-toolbox (get_single_variant, get_variants).

    For each data type (exomes v4.1.1, genomes v4.1.1, joint exome + genome v4.1):
    adj AC, AN, AF, homozygote and hemizygote counts, QC filters (empty = PASS;
    joint has exomes_filters and genomes_filters), grpmax AF and group, faf95 grpmax
    and group, region flags; exomes/genomes add the most severe consequence and rsID;
    joint adds the exome-vs-genome CMH and stat_union p-values. No PASS filter is
    applied. A list gives one row per variant found in each table, and the summary
    names the variants not found. Returns the answer with the exact code, steps,
    filters, and caveats.

    :param variant: Variant ID chrom-pos-ref-alt on GRCh38, e.g. "1-55051215-G-GA"
        ("chr" prefix and ":" separators accepted), or a list of up to 1,000. rsIDs
        are not accepted.
    :param data_types: Any of "exomes", "genomes", "joint". Default: all three.
    :param ancestry: Also return adj AC/AN/AF/homozygote count per genetic ancestry
        group (afr, ami, amr, asj, eas, fin, mid, nfe, remaining, sas).
    :param transcripts: Also return VEP 105 consequences per transcript with LOFTEE
        (lof, lof_filter, lof_flags), MANE Select, canonical, and HGVS.
    :param columns: More columns to return after those above, by ID from
        list_table_columns of each table read, e.g.
        ["in_silico_predictors.cadd.phred", "freq[nfe_adj]",
        "vep.transcript_consequences.impact", "joint.freq[nfe_adj]"]; each table
        shows those it has, and per-transcript fields come once.
    :param plot: Also draw a figure, returned as a PNG image: for one variant, its
        adj AF in each genetic ancestry group (plot_frequencies_by_group); for a
        list of up to 40, each variant's adj AF (plot_variant_frequencies). One
        marker per data type.
    :param code_only: Return the code and explanation without running it.
    :return: Dict with answer, code, steps, filters_applied, filters_not_applied,
        caveats, source (tables read, versions), and toolbox_functions; with plot,
        followed by the figure.
    """
    return _respond(
        lambda: (
            recipes.lookup_variant
            if isinstance(variant, str)
            else recipes.lookup_variants
        )(
            variant,
            data_types=data_types or recipes.DATA_TYPES,
            ancestry=ancestry,
            transcripts=transcripts,
            plot=plot,
            columns=columns,
        ),
        code_only,
        50,
    )


@tool(READ_ONLY)
def gene_variants(
    gene: Union[str, List[str]],
    categories: Optional[List[Category]] = None,
    lof_hc: bool = False,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    vep_version: Literal["105", "115"] = "105",
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: Literal["exomes", "genomes"] = "exomes",
    columns: Optional[List[str]] = None,
    group_by: Optional[Union[str, List[str]]] = None,
    aggregates: Optional[List[str]] = None,
    limit: int = 50,
    plot: bool = False,
    code_only: bool = False,
) -> Dict[str, Any]:
    """
    List a gene's variants with gnomad-toolbox code, as the browser gene page does.

    Runs filter_by_gene_symbol (variants in or within 75 bp of the gene's CDS, else
    UTR, else exons), then optionally filter_by_consequence_category,
    filter_to_high_confidence_loftee, and filter_by_max_af. answer.n_rows is the
    number of matching variants; rows holds the first `limit` with adj AC, AN, AF,
    homozygote count, filters, and most severe consequence (or the chosen columns).
    With group_by, rows are the groups (one per combination of the columns' values)
    with n_variants and any aggregates each, largest first; aggregates without
    group_by give one row over all the variants. For a list of genes,
    filter_by_gene_symbols keeps each gene's variants and adds gene_symbols (the
    listed genes each variant is in); group_by "gene_symbols" counts each gene's
    variants. Returns the exact code, steps, and filters applied and not applied.

    :param gene: GENCODE gene symbol, e.g. "PCSK9", or a list of up to 100.
    :param categories: Keep variants with a transcript consequence in any of "plof",
        "missense" (missense, inframe indels, start/stop lost), "synonymous", "other".
        Omit for all consequences.
    :param lof_hc: Keep only variants LOFTEE calls high-confidence pLoF in an Ensembl
        transcript of the gene.
    :param mane_select_only: Only the gene's Ensembl MANE Select transcript gives
        the consequence categories and the LOFTEE call. With no categories and no
        lof_hc, keeps the variants with any consequence in it.
    :param canonical_only: The same with the Ensembl canonical transcript.
    :param vep_version: "105" (VEP 105, GENCODE v39: the toolbox's default) or
        "115" (VEP 115, GENCODE v49) for the gene model, consequences, and LOFTEE.
    :param max_af: Keep variants with adj AF <= max_af in the chosen data type (e.g.
        0.001); variants with AN = 0 are dropped.
    :param pass_only: Keep only variants that pass QC in the chosen data type
        (default True).
    :param data_type: "exomes" (v4.1.1, default) or "genomes" (v4.1.1). The joint
        table has no VEP annotations.
    :param columns: Column IDs to show instead of the defaults, from
        list_table_columns, e.g. ["freq[adj]", "freq[nfe_adj]",
        "in_silico_predictors.cadd.phred", "vep.transcript_consequences.hgvsp"].
    :param group_by: Column ID(s) to count variants by instead of listing them, e.g.
        "vep.most_severe_consequence" or ["gene_symbols", "filters"] (groupable
        columns in list_table_columns). Not with columns.
    :param aggregates: What to compute for each group (or, without group_by, over
        all the variants), each "NAME:COLUMN": sum, mean, median (approximate), min,
        max, or stdev of a number, e.g. "sum:freq[adj].AF" or
        "mean:in_silico_predictors.cadd.phred"; count_true or fraction_true of a
        true/false column, e.g. "count_true:region_flags.lcr"; counts of a text
        column, e.g. "counts:vep.most_severe_consequence" (each column's "aggregate"
        in list_table_columns). Not with columns.
    :param limit: Maximum rows returned (default 50); n_rows is always the total.
    :param plot: Also draw a figure, returned as a PNG image: for one gene, every
        kept variant's adj AF along its exons (introns shortened), coloured by
        consequence (plot_variants); for a list, each gene's count of kept variants
        by consequence (plot_variant_counts).
    :param code_only: Return the code and explanation without running it.
    :return: Dict with answer, code, steps, filters_applied, filters_not_applied,
        caveats, source, and toolbox_functions; with plot, followed by the figure.
    """
    chosen = set(categories or [])
    return _respond(
        lambda: (
            recipes.gene_variants
            if isinstance(gene, str)
            else recipes.gene_list_variants
        )(
            gene,
            plof="plof" in chosen,
            missense="missense" in chosen,
            synonymous="synonymous" in chosen,
            other="other" in chosen,
            lof_hc=lof_hc,
            mane_select_only=mane_select_only,
            canonical_only=canonical_only,
            vep_version=vep_version,
            max_af=max_af,
            pass_only=pass_only,
            data_type=data_type,
            columns=columns,
            group_by=group_by,
            aggregates=aggregates,
            plot=plot,
        ),
        code_only,
        limit,
    )


@tool(READ_ONLY)
def region_variants(
    region: Union[str, List[str]],
    categories: Optional[List[Category]] = None,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    vep_version: Literal["105", "115"] = "105",
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: Literal["exomes", "genomes"] = "exomes",
    columns: Optional[List[str]] = None,
    group_by: Optional[Union[str, List[str]]] = None,
    aggregates: Optional[List[str]] = None,
    limit: int = 50,
    plot: bool = False,
    code_only: bool = False,
) -> Dict[str, Any]:
    """
    List the variants in a GRCh38 region with gnomad-toolbox code.

    Reads the release sites table and keeps the variants in the region (both ends
    included), then optionally runs filter_by_consequence_category and
    filter_by_max_af.
    answer.n_rows is the number of matching variants; rows holds the first `limit`
    with adj AC, AN, AF, homozygote count, filters, and most severe consequence (or
    the chosen columns). With group_by, rows are the groups (one per combination of
    the columns' values) with n_variants and any aggregates each, largest first;
    aggregates without group_by give one row over all the variants. For a list of
    regions, filter_by_regions keeps the variants in any of them and adds regions (the
    listed regions each variant is in); group_by "regions" counts each region's
    variants. There is no LOFTEE filter here (it needs a gene; use gene_variants).
    Returns the exact code, steps, and filters applied and not applied.

    :param region: GRCh38 region, both ends included, e.g. "1-55039447-55064852" or
        "chr1:55,039,447-55,064,852", up to 1 Mb; or a list of up to 100 regions,
        10 Mb in all.
    :param categories: Keep variants with a transcript consequence in any of "plof",
        "missense" (missense, inframe indels, start/stop lost), "synonymous", "other".
        Omit for all consequences.
    :param mane_select_only: Only Ensembl MANE Select transcripts give the
        consequence categories. With no categories, keeps the variants with any
        consequence in one.
    :param canonical_only: The same with Ensembl canonical transcripts.
    :param vep_version: "105" (VEP 105, GENCODE v39: the toolbox's default) or
        "115" (VEP 115, GENCODE v49) for the consequences.
    :param max_af: Keep variants with adj AF <= max_af in the chosen data type (e.g.
        0.001); variants with AN = 0 are dropped.
    :param pass_only: Keep only variants that pass QC in the chosen data type
        (default True).
    :param data_type: "exomes" (v4.1.1, default) or "genomes" (v4.1.1). The joint
        table has no VEP annotations. Exome calls are sparse outside the capture
        targets, so use genomes for intergenic or intronic regions.
    :param columns: Column IDs to show instead of the defaults, from
        list_table_columns, e.g. ["freq[adj]", "in_silico_predictors.cadd.phred"].
    :param group_by: Column ID(s) to count variants by instead of listing them, e.g.
        "vep.most_severe_consequence" or ["regions", "filters"] (groupable columns in
        list_table_columns). Not with columns.
    :param aggregates: What to compute for each group (or, without group_by, over
        all the variants), each "NAME:COLUMN", e.g. "sum:freq[adj].AF" or
        "count_true:region_flags.lcr" (see gene_variants for the names). Not with
        columns.
    :param limit: Maximum rows returned (default 50); n_rows is always the total.
    :param plot: Also draw a figure, returned as a PNG image: for one region, every
        kept variant's adj AF across it, to scale, coloured by consequence
        (plot_variants); for a list, each region's count of kept variants by
        consequence (plot_variant_counts).
    :param code_only: Return the code and explanation without running it.
    :return: Dict with answer, code, steps, filters_applied, filters_not_applied,
        caveats, source, and toolbox_functions; with plot, followed by the figure.
    """
    chosen = set(categories or [])
    return _respond(
        lambda: (
            recipes.region_variants
            if isinstance(region, str)
            else recipes.region_list_variants
        )(
            region,
            plof="plof" in chosen,
            missense="missense" in chosen,
            synonymous="synonymous" in chosen,
            other="other" in chosen,
            mane_select_only=mane_select_only,
            canonical_only=canonical_only,
            vep_version=vep_version,
            max_af=max_af,
            pass_only=pass_only,
            data_type=data_type,
            columns=columns,
            group_by=group_by,
            aggregates=aggregates,
            plot=plot,
        ),
        code_only,
        limit,
    )


@tool(READ_ONLY)
def gene_constraint(
    gene: Union[str, List[str]],
    columns: Optional[List[str]] = None,
    plot: bool = False,
    code_only: bool = False,
) -> Dict[str, Any]:
    """
    Get a gene's constraint metrics with gnomad-toolbox code (get_gene_constraint).

    Reads the gnomAD v4.1.2 constraint table and returns the Ensembl MANE Select and
    canonical transcript rows: LOEUF (lof.oe_ci.upper; lower = more constrained) and
    its percentile, pLI, pLoF/missense obs, exp, and o/e, missense and synonymous Z,
    and constraint_flags (do not interpret flagged rows).

    :param gene: GENCODE gene symbol, matched exactly, e.g. "PCSK9", or a list of up
        to 1,000 (the summary names any with no row).
    :param columns: Column IDs to show instead of the defaults, from
        list_table_columns("constraint"), e.g. ["lof.oe_ci.upper",
        "lof_hc_lc.oe_ci.upper", "mis.oe_ci.upper"].
    :param plot: Also draw the synonymous, missense, and pLoF o/e with their 95% CIs
        and LOEUF (plot_gene_constraint), returned as a PNG image; past 40
        transcripts, each pLoF o/e and CI, ranked by LOEUF.
    :param code_only: Return the code and explanation without running it.
    :return: Dict with answer, code, steps, filters_applied, filters_not_applied,
        caveats, source, and toolbox_functions; with plot, followed by the figure.
    """
    return _respond(
        lambda: (
            recipes.gene_constraint
            if isinstance(gene, str)
            else recipes.gene_list_constraint
        )(gene, columns=columns, plot=plot),
        code_only,
        50,
    )


@tool(RUNS_CODE)
def run_toolbox_code(
    code: str, limit: int = 50, for_cluster: bool = False
) -> Dict[str, Any]:
    """
    Run Python code that uses gnomad-toolbox functions in the local Hail session.

    Use when no recipe fits (e.g. other fields, ancestry-specific filters, age
    histograms, pext, counts by frequency bin on a filtered table). The code runs
    exactly as given and must assign `result`: a Hail Table (returns n_rows and the
    first `limit` rows), a Hail expression (evaluated), or a dict of these. Code may
    also assign a figure from gnomad_toolbox.plotting to `figure` (e.g.
    `figure = plot_coverage(ht, gene="PCSK9")`); it is returned as a PNG image. Imports
    are limited to hail, gnomad_toolbox, gnomad, math, collections, and typing, and
    a check refuses writes, exports, and hl.init/hl.stop. That check catches
    mistakes but is not a sandbox: the code runs as the user, on their computer, so
    only run code you would show them. Call list_toolbox_functions
    for signatures and explain_field for field paths first. Returns the code, result
    or error, the tables read, and each toolbox function's default filters.

    Code that reads most of a release table (genome-wide counts, every gene) takes
    hours here: pass for_cluster=True to get it as a script for a Hail cluster
    instead of running it. A run whose Spark job would need more than 20 more
    minutes is stopped and returns the same `at_scale`.

    :param code: Python code with its imports, e.g. three lines: "from
        gnomad_toolbox.filtering.variant import get_single_variant", "ht =
        get_single_variant('chr1-55051215-G-GA', data_type='exomes',
        version='4.1.1')", and "result = ht.select(ht.filters)".
    :param limit: Maximum rows returned per Table (default 50).
    :param for_cluster: Return `at_scale` (the code as a script for Dataproc or
        Query-on-Batch, the commands, and Hail's docs) without running the code.
        Default is False.
    :return: Dict with ok, code, result or error, toolbox_functions (with applies and
        does_not_apply), tables_read, runtime_s, and cache; at_scale with
        for_cluster, or when the run was stopped as too big for this machine; followed
        by the figure if the code assigned one.
    """
    if for_cluster:
        try:
            check_code(code)
        except CodeRejected as e:
            return {"code": code, "ok": False, "error": f"rejected: {e}", **e.at}
        return {
            "code": code,
            "ok": True,
            "ran": False,
            "at_scale": at_scale(code),
            "present_as": PRESENT_AT_SCALE,
        }
    out = run_code(code, limit=limit)
    if "stdout" in out:
        out["stdout"] = out["stdout"][-MAX_STDOUT:]
    return with_figure(
        {**out, "present_as": PRESENT_AT_SCALE if "at_scale" in out else PRESENT}
    )


@tool(OFFLINE)
def list_toolbox_functions(name: Optional[str] = None) -> List[Dict[str, Any]]:
    """
    List gnomad-toolbox functions: import line, signature, docstring, and filters.

    Each entry says what the function does, the filters it applies, and the filters
    it does not apply by default (e.g. no PASS filter). Use before writing code for
    run_toolbox_code. No data is read.

    :param name: Optional function name to return only that function.
    :return: List of dicts with name, import, signature, docstring, does, applies,
        and does_not_apply.
    """
    funcs = functions.list_toolbox_functions()
    if name:
        funcs = [f for f in funcs if f["name"] == name]
        if not funcs:
            raise ToolError(f"no toolbox function named {name!r}")
    return funcs


@tool(OFFLINE)
def list_table_columns(
    table: Literal["exomes", "genomes", "joint", "constraint"],
    search: Optional[str] = None,
    groupable_only: bool = False,
) -> Dict[str, Any]:
    """
    List a release table's columns, for the columns, group_by, and aggregates options.

    Every field of the table's rows, read from its schema: frequencies per genetic
    ancestry group (e.g. "freq[afr_adj]", "faf[adj]"), grpmax/fafmax, filters, VEP
    fields and per-transcript fields (e.g. "vep.transcript_consequences.hgvsp"), in
    silico predictors, region flags, site metrics, histograms, and constraint
    metrics. Each has an ID (pass it to gene_variants, region_variants,
    lookup_variant, or gene_constraint), the field name(s) in the answer, its type, a description,
    whether it can group variants, and the values it gives aggregates (with the
    aggregations each takes; for a frequency entry, one per field, e.g.
    "freq[adj].AF"). The key (locus and alleles; gene and transcript) is always
    shown. No data is read.

    :param table: "exomes", "genomes" (gene_variants, region_variants,
        lookup_variant), "joint" (lookup_variant), or "constraint" (gene_constraint).
    :param search: Keep columns whose ID, names, or description contain every word,
        e.g. "cadd", "spliceai", "nfe freq", "loeuf".
    :param groupable_only: Keep only the columns group_by accepts.
    :return: Dict with table, version, key, defaults, categories, and columns.
    """
    try:
        return describe_columns(table, search=search, groupable_only=groupable_only)
    except ValueError as e:
        raise ToolError(str(e)) from e


@tool(OFFLINE)
def explain_field(field: str) -> Dict[str, Any]:
    """
    Explain a gnomAD field: meaning, exact Hail expression, pitfalls, and sources.

    Covers frequencies (adj/raw, freq, freq_index_dict, AC/AN/AF, homozygote and
    hemizygote counts), genetic ancestry groups, grpmax, faf/fafmax, filters, joint
    table structs and comparison tests, region flags, VEP/LOFTEE/MANE fields, in
    silico predictors, constraint metrics, and version fields. Unknown names return
    suggestions. No data is read.

    :param field: Field name or alias, e.g. "faf95", "LOEUF", "freq_index_dict".
    :return: Field documentation.
    """
    return fields.explain_field(field)


@tool(OFFLINE)
def describe_datasets() -> Dict[str, Any]:
    """
    Describe what the toolbox loads and how: versions, setup, and local limits.

    Returns the dataset versions from gnomad_toolbox.load_data (variant, VEP,
    GENCODE, constraint, coverage), release-table facts (genetic ancestry groups,
    filtering-model cutoffs, sample counts), consequence categories, Java and GCS
    connector setup, what is too slow to run locally, and how to run that on a Hail
    cluster (Dataproc or Query-on-Batch). No data is read.

    :return: Dataset description.
    """
    return fields.describe_datasets()


def main() -> None:
    """Run the MCP server over stdio."""
    server.run("stdio")


if __name__ == "__main__":
    main()
