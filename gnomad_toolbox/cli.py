"""
``gnomad-toolbox`` command-line interface.

Each lookup runs gnomad-toolbox functions on the public gnomAD release Hail Tables in
a local Hail session and prints the answer, the exact code that ran, what each step
does, and the filters it did and did not apply. ``--code-only`` prints the code
without running it (no Java needed).
"""

import base64
import json
import os
import textwrap
from dataclasses import asdict
from typing import Any, Callable, Dict, List, Optional

import click

from gnomad_toolbox.assistant.columns import TABLES, describe_columns
from gnomad_toolbox.assistant.doctor import format_checks, run_checks
from gnomad_toolbox.assistant.environment import FAIL
from gnomad_toolbox.assistant.fields import (
    describe_datasets,
    explain_field,
    list_fields,
)
from gnomad_toolbox.assistant.functions import list_toolbox_functions
from gnomad_toolbox.assistant.recipes import (
    DATA_TYPES,
    Recipe,
    age_distribution,
    answer,
    freq_bin_counts,
    gene_constraint,
    gene_list_constraint,
    gene_list_variants,
    gene_variants,
    lookup_variant,
    lookup_variants,
    normalize_variant,
    read_list,
    region_coverage,
    region_list_variants,
    region_pext,
    region_variants,
    variant_pext,
)
from gnomad_toolbox.assistant.runner import (
    FIGURE_FORMATS,
    CodeRejected,
    at_scale,
    check_code,
    run_code,
)
from gnomad_toolbox.assistant.web import serve

CLI_HELP = """
Answer gnomAD questions with gnomad-toolbox functions, and show the code.

Lookups run in a local Hail session that reads the public release tables in
gs://gcp-public-data--gnomad (Java 11 and the GCS connector are required;
`gnomad-toolbox doctor` checks them). Outputs of identical runs are cached under
$GNOMAD_TOOLBOX_CACHE_DIR (default ~/.cache/gnomad-toolbox).

\b
Examples:
  gnomad-toolbox doctor
  gnomad-toolbox variant 1-55051215-G-GA
  gnomad-toolbox variant 1-55051215-G-GA --plot frequencies.png
  gnomad-toolbox variant X-31241164-C-T --data-type exomes --ancestry
  gnomad-toolbox variant --file candidates.vcf --data-type joint
  gnomad-toolbox variant 1-55051215-G-GA 1-55039870-G-A --plot variants.png
  gnomad-toolbox gene PCSK9 --plof --lof-hc --max-af 0.001
  gnomad-toolbox gene PCSK9 --plot pcsk9_variants.png
  gnomad-toolbox gene PCSK9 --plof --group-by vep.most_severe_consequence
  gnomad-toolbox gene PCSK9 LDLR APOB --plof --lof-hc --group-by gene_symbols \\
      --aggregate 'sum:freq[adj].AF'
  gnomad-toolbox gene PCSK9 LDLR APOB --plof --plot plof_counts.png
  gnomad-toolbox gene PCSK9 --missense --aggregate mean:in_silico_predictors.cadd.phred
  gnomad-toolbox region 1-55039447-55064852 --plof
  gnomad-toolbox region 1-55039447-55045000 --plot region.png
  gnomad-toolbox region --file panel.bed --group-by regions
  gnomad-toolbox columns exomes cadd
  gnomad-toolbox gene PCSK9 --missense --column 'freq[nfe_adj]' \\
      --column in_silico_predictors.cadd.phred
  gnomad-toolbox constraint PCSK9
  gnomad-toolbox constraint PCSK9 --plot pcsk9_constraint.pdf
  gnomad-toolbox constraint PCSK9 --code-only
  gnomad-toolbox coverage PCSK9 --plot pcsk9_depth.png
  gnomad-toolbox pext 1-55039870-G-A --plot pext_tissues.png
  gnomad-toolbox pext PCSK9 --plot pcsk9_pext.png
  gnomad-toolbox ages 1-55051215-G-GA --plot carrier_ages.png
  gnomad-toolbox freq-bins PCSK9 --plot pcsk9_bins.png
  gnomad-toolbox constraint --file genes.txt --json
  gnomad-toolbox constraint --file genes.txt --plot loeuf_ranked.png
  gnomad-toolbox run my_query.py
  gnomad-toolbox explain faf95
  gnomad-toolbox datasets
  gnomad-toolbox ui
"""

json_option = click.option(
    "--json", "as_json", is_flag=True, help="Print the full output as JSON."
)
code_only_option = click.option(
    "--code-only",
    is_flag=True,
    help="Print the toolbox code and its explanation without running it.",
)
limit_option = click.option(
    "--limit",
    default=50,
    show_default=True,
    type=click.IntRange(1, 1000),
    help="Maximum rows returned per Table.",
)
no_cache_option = click.option(
    "--no-cache", is_flag=True, help="Rerun even if an identical run is cached."
)


def figure_format(plot_path: Optional[str]) -> str:
    """
    Return the image format of a --plot file, from its extension.

    :param plot_path: File to write the figure to, or None.
    :return: "png", "svg", or "pdf" ("png" if there is no file).
    :raises click.BadParameter: If the extension is not one of those.
    """
    if plot_path is None:
        return "png"
    ext = os.path.splitext(plot_path)[1].lower().lstrip(".")
    if ext not in FIGURE_FORMATS:
        raise click.BadParameter(
            f"must end in .png, .svg, or .pdf, not {plot_path!r}", param_hint="--plot"
        )
    return ext


def _check_plot_path(ctx: Any, param: Any, value: Optional[str]) -> Optional[str]:
    """
    Check a --plot file's extension before anything runs.

    :param ctx: Click context.
    :param param: Click parameter.
    :param value: --plot file, or None.
    :return: The file.
    """
    figure_format(value)
    return value


plot_option = click.option(
    "--plot",
    "plot_path",
    type=click.Path(dir_okay=False),
    default=None,
    callback=_check_plot_path,
    help=(
        "Also draw a figure and write it to this file; .png, .svg, or .pdf sets the "
        "format. The code shown includes the plotting call."
    ),
)


def save_figure(out: Dict[str, Any], plot_path: Optional[str]) -> None:
    """
    Write a run's figure to the --plot file, and drop its image data from the output.

    :param out: Output of a run, with 'figure' if the code drew one; updated so
        'figure' has the format and the 'path' written (None without a file).
    :param plot_path: File to write the figure to, or None.
    :return: None.
    """
    figure = out.pop("figure", None)
    if not figure:
        return
    out["figure"] = {"format": figure["format"], "path": plot_path}
    if plot_path is not None:
        with open(plot_path, "wb") as f:
            f.write(base64.b64decode(figure["data"]))


def transcript_options(loftee: bool) -> Callable[[Callable], Callable]:
    """
    Options choosing the transcripts that give consequences, and the VEP version.

    :param loftee: Whether the command has --lof-hc, which the options also apply to.
    :return: Decorator adding --mane-select-only, --canonical-only, and --vep.
    """
    calls = " (and LOFTEE calls)" if loftee else ""
    options = [
        click.option(
            "--mane-select-only",
            is_flag=True,
            help=(
                f"Only MANE Select transcripts give consequences{calls}; with no "
                "consequence chosen, keep variants with any consequence in one."
            ),
        ),
        click.option(
            "--canonical-only",
            is_flag=True,
            help=f"Only canonical transcripts give consequences{calls}.",
        ),
        click.option(
            "--vep",
            "vep_version",
            default="105",
            show_default=True,
            type=click.Choice(["105", "115"]),
            help="VEP 105 (GENCODE v39) or VEP 115 (GENCODE v49).",
        ),
    ]

    def decorate(f: Callable) -> Callable:
        for option in reversed(options):
            f = option(f)
        return f

    return decorate


def file_option(what: str) -> Callable[[Callable], Callable]:
    """
    Option reading a list of variants, genes, or regions from a file.

    :param what: What the file lists, e.g. "variants (a VCF, or one per line)".
    :return: Click option.
    """
    return click.option(
        "--file",
        "list_file",
        type=click.File("r", encoding="utf-8"),
        default=None,
        help=(
            f"Read {what} from a file ('-' for stdin): one per line, or the first "
            "column of a TSV or CSV; lines starting with # and a header line are "
            "skipped. Combined with any given as arguments."
        ),
    )


def listed(items: tuple, list_file: Any, kind: str) -> List[str]:
    """
    Combine the entries given as arguments with those read from --file.

    :param items: Arguments.
    :param list_file: Open file, or None.
    :param kind: "variant", "gene", or "region" (see recipes.read_list).
    :return: Entries, arguments first.
    :raises click.UsageError: If there are none.
    """
    out = list(items)
    if list_file is not None:
        out += read_list(list_file.read(), kind, list_file.name)["items"]
    if not out:
        raise click.UsageError(f"Give a {kind}, or --file with a list of them.")
    return out


def column_option(table: str, default: str) -> Callable[[Callable], Callable]:
    """
    Option choosing the columns to show.

    :param table: Table named in the help, for `gnomad-toolbox columns`.
    :param default: The default columns, in words.
    :return: Click option.
    """
    return click.option(
        "--column",
        "columns",
        multiple=True,
        help=(
            f"Column to show, by ID (list them with `gnomad-toolbox columns {table}`); "
            f"repeat for several. Default: {default}."
        ),
    )


def group_by_option(listed: str) -> Callable[[Callable], Callable]:
    """
    Option choosing the columns to group variants by.

    :param listed: What a list of several genes or regions can also group by, e.g.
        "gene_symbols counts each gene's variants".
    :return: Click option.
    """
    return click.option(
        "--group-by",
        multiple=True,
        help=(
            "Count the variants per value of this column (e.g. "
            "vep.most_severe_consequence) instead of listing them; repeat to group "
            f"by several. For several {listed}."
        ),
    )


aggregate_option = click.option(
    "--aggregate",
    "aggregates",
    multiple=True,
    metavar="NAME:COLUMN",
    help=(
        "Compute this for each group, or for all the variants without --group-by, "
        "e.g. 'sum:freq[adj].AF' or mean:in_silico_predictors.cadd.phred; repeat for "
        "several. NAME: sum, mean, median, min, max, stdev (numbers), count_true, "
        "fraction_true (true/false), counts (text). `gnomad-toolbox columns` lists "
        "what each column takes."
    ),
)


def _bullets(title: str, items: List[str]) -> List[str]:
    """
    Format a titled bullet list.

    :param title: Section title.
    :param items: Bullet texts.
    :return: Lines (empty if there are no items).
    """
    return [f"{title}:", *[f"  - {i}" for i in items], ""] if items else []


def format_at_scale(a: Dict[str, Any]) -> List[str]:
    """
    Format how to run code on a Hail cluster as lines of text.

    :param a: :data:`gnomad_toolbox.assistant.fields.RUNNING_AT_SCALE`, or the
        'at_scale' of a run stopped as too big for this machine (which adds
        'script').
    :return: Lines.
    """
    lines = [textwrap.fill(a["when"], 88), "", textwrap.fill(a["how"], 88), ""]
    if a.get("script"):
        lines += ["Cluster script:", "", a["script"].rstrip(), ""]
    lines += ["On Dataproc:", *[f"  {c}" for c in a["dataproc"]], ""]
    lines += ["Or with Query-on-Batch:", *[f"  {c}" for c in a["query_on_batch"]], ""]
    lines += [
        textwrap.fill(n, 88, initial_indent="  - ", subsequent_indent="    ")
        for n in a["notes"]
    ]
    return lines + ["", "Docs:", *[f"  {k}: {v}" for k, v in a["docs"].items()]]


def format_answer(out: Dict[str, Any], show_answer: bool = True) -> str:
    """
    Format a recipe answer as text.

    Sections: summary, answer, code, steps, filters, caveats, source.

    :param out: Output of :func:`gnomad_toolbox.assistant.recipes.answer`, or a
        recipe dict when only the code is shown.
    :param show_answer: Whether to include the summary, answer, and source sections.
    :return: Text.
    """
    lines = []
    if show_answer:
        if out.get("ok"):
            if out.get("summary"):
                lines += [out["summary"]["text"], ""]
            lines += ["Answer:", json.dumps(out["answer"], indent=2), ""]
        else:
            lines += [f"Error: {out.get('error')}", ""]
            if out.get("at_scale"):
                lines += [*format_at_scale(out["at_scale"]), ""]
        if (out.get("figure") or {}).get("path"):
            lines += [f"Figure: wrote {out['figure']['path']}", ""]
    lines += [
        "Code (runs as-is in any Hail session that can read "
        "gs://gcp-public-data--gnomad):",
        "",
        out["code"].rstrip(),
        "",
        "What the code does:",
        *[f"  {i}. {s}" for i, s in enumerate(out["steps"], 1)],
        "",
    ]
    lines += _bullets("Filters applied", out["filters_applied"])
    lines += _bullets("Filters not applied", out["filters_not_applied"])
    lines += _bullets("Caveats", out["caveats"])
    if show_answer and "source" in out:
        src = out["source"]
        lines += [
            "Source:",
            *[f"  read {p}" for p in src.get("tables_read") or []],
            f"  Hail {src.get('hail_version')}, {src.get('runtime_s')} s, "
            f"cache {src.get('cache')}",
        ]
    return "\n".join(lines).rstrip() + "\n"


def emit(
    recipe: Recipe,
    code_only: bool,
    as_json: bool,
    limit: int,
    no_cache: bool,
    plot_path: Optional[str] = None,
):
    """
    Print a recipe's code only, or run it and print the answer.

    :param recipe: Recipe.
    :param code_only: Print the code and explanation without running it.
    :param as_json: Print JSON instead of text.
    :param limit: Maximum rows returned per Table.
    :param no_cache: Rerun even if an identical run is cached.
    :param plot_path: File to write the recipe's figure to, or None.
    :return: None.
    """
    if code_only:
        out = asdict(recipe)
    else:
        out = answer(
            recipe,
            limit=limit,
            use_cache=not no_cache,
            figure_format=figure_format(plot_path),
        )
        save_figure(out, plot_path)
    if as_json:
        click.echo(json.dumps(out, indent=2))
    else:
        click.echo(format_answer(out, show_answer=not code_only))
    if not code_only and not out["ok"]:
        raise SystemExit(1)


def build(fn, *args, **kwargs) -> Recipe:
    """
    Build a recipe, turning invalid input into a clean CLI error.

    :param fn: Recipe function.
    :param args: Positional arguments.
    :param kwargs: Keyword arguments.
    :return: Recipe.
    """
    try:
        return fn(*args, **kwargs)
    except ValueError as e:
        raise click.UsageError(str(e)) from e


@click.group(help=CLI_HELP)
def main() -> None:
    """Run the gnomad-toolbox CLI."""


@main.command()
@click.argument("variants", nargs=-1)
@file_option("variants (a VCF gives one per ALT allele)")
@click.option(
    "--data-type",
    "data_types",
    multiple=True,
    type=click.Choice(DATA_TYPES),
    help="Release table(s) to read; repeat for several. Default: all three.",
)
@click.option("--ancestry", is_flag=True, help="Add frequencies per ancestry group.")
@click.option(
    "--transcripts", is_flag=True, help="Add per-transcript VEP and LOFTEE calls."
)
@click.option(
    "--column",
    "columns",
    multiple=True,
    help=(
        "Column to add, by ID (list them with `gnomad-toolbox columns exomes`, "
        "genomes, or joint); each table shows those it has. Repeat for several."
    ),
)
@plot_option
@code_only_option
@json_option
@limit_option
@no_cache_option
def variant(
    variants: tuple,
    list_file: Any,
    data_types: tuple,
    ancestry: bool,
    transcripts: bool,
    columns: tuple,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    limit: int,
    no_cache: bool,
) -> None:
    """
    Look up GRCh38 variants, e.g. 1-55051215-G-GA (several, or --file, at once).

    --plot draws one variant's AF in each genetic ancestry group, or each listed
    variant's AF (up to 40), one marker per data type.
    """
    items = listed(variants, list_file, "variant")
    one = len(items) == 1 and list_file is None
    recipe = build(
        lookup_variant if one else lookup_variants,
        items[0] if one else items,
        data_types=data_types or DATA_TYPES,
        ancestry=ancestry,
        transcripts=transcripts,
        columns=list(columns) or None,
        plot=plot_path is not None,
    )
    emit(recipe, code_only, as_json, limit, no_cache, plot_path)


@main.command()
@click.argument("genes", nargs=-1)
@file_option("gene symbols")
@click.option("--plof", is_flag=True, help="Keep pLoF variants.")
@click.option("--missense", is_flag=True, help="Keep missense/inframe indel variants.")
@click.option("--synonymous", is_flag=True, help="Keep synonymous variants.")
@click.option("--other", is_flag=True, help="Keep all other consequences.")
@click.option("--lof-hc", is_flag=True, help="Keep LOFTEE HC pLoF in the gene only.")
@transcript_options(loftee=True)
@click.option("--max-af", type=float, default=None, help="Keep adj AF <= this.")
@click.option(
    "--include-failing", is_flag=True, help="Keep variants that fail QC filters."
)
@click.option(
    "--data-type",
    default="exomes",
    show_default=True,
    type=click.Choice(["exomes", "genomes"]),
    help="Release table to read.",
)
@column_option(
    "exomes", "adj AC, AN, AF, homozygote count, filters, most severe consequence"
)
@group_by_option("genes, gene_symbols counts each gene's variants")
@aggregate_option
@plot_option
@code_only_option
@json_option
@limit_option
@no_cache_option
def gene(
    genes: tuple,
    list_file: Any,
    plof: bool,
    missense: bool,
    synonymous: bool,
    other: bool,
    lof_hc: bool,
    mane_select_only: bool,
    canonical_only: bool,
    vep_version: str,
    max_af: Optional[float],
    include_failing: bool,
    data_type: str,
    columns: tuple,
    group_by: tuple,
    aggregates: tuple,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    limit: int,
    no_cache: bool,
) -> None:
    """
    List a gene's variants (as the browser gene page does), with filters.

    --plot draws one gene's kept variants by AF along the gene, coloured by
    consequence, or each listed gene's variant count by consequence.
    """
    items = listed(genes, list_file, "gene")
    one = len(items) == 1 and list_file is None
    recipe = build(
        gene_variants if one else gene_list_variants,
        items[0] if one else items,
        plof=plof,
        missense=missense,
        synonymous=synonymous,
        other=other,
        lof_hc=lof_hc,
        mane_select_only=mane_select_only,
        canonical_only=canonical_only,
        max_af=max_af,
        pass_only=not include_failing,
        data_type=data_type,
        vep_version=vep_version,
        columns=list(columns) or None,
        group_by=list(group_by) or None,
        aggregates=list(aggregates) or None,
        plot=plot_path is not None,
    )
    emit(recipe, code_only, as_json, limit, no_cache, plot_path)


@main.command()
@click.argument("genes", nargs=-1)
@file_option("gene symbols")
@column_option(
    "constraint", "LOEUF, pLI, pLoF and missense obs/exp/oe, Z scores, flags"
)
@plot_option
@code_only_option
@json_option
@no_cache_option
def constraint(
    genes: tuple,
    list_file: Any,
    columns: tuple,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    no_cache: bool,
) -> None:
    """
    Show LOEUF, pLI, missense Z, and obs/exp for the MANE Select/canonical row.

    --plot draws the synonymous, missense, and pLoF obs/exp with their 95% CIs
    (past 40 transcripts, each pLoF o/e and CI ranked by LOEUF).
    """
    items = listed(genes, list_file, "gene")
    one = len(items) == 1 and list_file is None
    recipe = build(
        gene_constraint if one else gene_list_constraint,
        items[0] if one else items,
        columns=list(columns) or None,
        plot=plot_path is not None,
    )
    emit(recipe, code_only, as_json, 50, no_cache, plot_path)


@main.command()
@click.argument("regions", nargs=-1)
@file_option("regions (a BED file gives one per line)")
@click.option("--plof", is_flag=True, help="Keep pLoF variants.")
@click.option("--missense", is_flag=True, help="Keep missense/inframe indel variants.")
@click.option("--synonymous", is_flag=True, help="Keep synonymous variants.")
@click.option("--other", is_flag=True, help="Keep all other consequences.")
@transcript_options(loftee=False)
@click.option("--max-af", type=float, default=None, help="Keep adj AF <= this.")
@click.option(
    "--include-failing", is_flag=True, help="Keep variants that fail QC filters."
)
@click.option(
    "--data-type",
    default="exomes",
    show_default=True,
    type=click.Choice(["exomes", "genomes"]),
    help="Release table to read.",
)
@column_option(
    "exomes", "adj AC, AN, AF, homozygote count, filters, most severe consequence"
)
@group_by_option("regions, regions counts each region's variants")
@aggregate_option
@plot_option
@code_only_option
@json_option
@limit_option
@no_cache_option
def region(
    regions: tuple,
    list_file: Any,
    plof: bool,
    missense: bool,
    synonymous: bool,
    other: bool,
    mane_select_only: bool,
    canonical_only: bool,
    vep_version: str,
    max_af: Optional[float],
    include_failing: bool,
    data_type: str,
    columns: tuple,
    group_by: tuple,
    aggregates: tuple,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    limit: int,
    no_cache: bool,
) -> None:
    """
    List the variants in GRCh38 regions, e.g. 1-55039447-55064852 (ends included).

    --plot draws one region's kept variants by AF across it, coloured by
    consequence, or each listed region's variant count by consequence.
    """
    items = listed(regions, list_file, "region")
    one = len(items) == 1 and list_file is None
    recipe = build(
        region_variants if one else region_list_variants,
        items[0] if one else items,
        plof=plof,
        missense=missense,
        synonymous=synonymous,
        other=other,
        mane_select_only=mane_select_only,
        canonical_only=canonical_only,
        max_af=max_af,
        pass_only=not include_failing,
        data_type=data_type,
        vep_version=vep_version,
        columns=list(columns) or None,
        group_by=list(group_by) or None,
        aggregates=list(aggregates) or None,
        plot=plot_path is not None,
    )
    emit(recipe, code_only, as_json, limit, no_cache, plot_path)


@main.command()
@click.argument("where")
@click.option(
    "--data-type",
    default="exomes",
    show_default=True,
    type=click.Choice(["exomes", "genomes"]),
    help="Coverage table to read.",
)
@plot_option
@code_only_option
@json_option
@limit_option
@no_cache_option
def coverage(
    where: str,
    data_type: str,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    limit: int,
    no_cache: bool,
) -> None:
    """
    Show read depth across a gene or GRCh38 region, e.g. PCSK9 or 1-55039447-55064852.

    --plot draws the mean depth at each base, shading bases below 20 reads.
    """
    recipe = build(
        region_coverage, where, data_type=data_type, plot=plot_path is not None
    )
    emit(recipe, code_only, as_json, limit, no_cache, plot_path)


def is_variant(text: str) -> bool:
    """
    Tell a variant ID from a gene symbol or region.

    :param text: Command-line argument.
    :return: Whether it is a variant ID, e.g. 1-55039870-G-A.
    """
    try:
        normalize_variant(text)
    except ValueError:
        return False
    return True


@main.command()
@click.argument("where")
@click.option(
    "--no-tissues",
    is_flag=True,
    help="For a variant: leave out its score in each GTEx tissue.",
)
@plot_option
@code_only_option
@json_option
@limit_option
@no_cache_option
def pext(
    where: str,
    no_tissues: bool,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    limit: int,
    no_cache: bool,
) -> None:
    """
    Show pext for a GRCh38 SNV (e.g. 1-55039870-G-A), a gene, or a region.

    --plot draws a variant's score in each GTEx tissue, or the score at each base
    along a gene's coding exons or across a region.
    """
    plot = plot_path is not None
    if is_variant(where):
        recipe = build(variant_pext, where, tissues=not no_tissues, plot=plot)
    else:
        recipe = build(region_pext, where, plot=plot)
    emit(recipe, code_only, as_json, limit, no_cache, plot_path)


@main.command()
@click.argument("variant")
@click.option(
    "--data-type",
    "data_types",
    multiple=True,
    type=click.Choice(["exomes", "genomes"]),
    help="Release table(s) to read; repeat for both. Default: both.",
)
@plot_option
@code_only_option
@json_option
@no_cache_option
def ages(
    variant: str,
    data_types: tuple,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    no_cache: bool,
) -> None:
    """
    Show the ages of a GRCh38 variant's carriers, e.g. 1-55051215-G-GA.

    --plot draws the carriers in each age bin, with a line for the number expected
    from all samples' ages.
    """
    recipe = build(
        age_distribution,
        variant,
        data_types=data_types or ("exomes", "genomes"),
        plot=plot_path is not None,
    )
    emit(recipe, code_only, as_json, 50, no_cache, plot_path)


@main.command(name="freq-bins")
@click.argument("where")
@click.option(
    "--af-cutoff",
    "af_cutoffs",
    multiple=True,
    type=float,
    help="AF bin edge; repeat for several. Default: 0.0001, 0.001, and 0.01.",
)
@click.option(
    "--no-singletons", is_flag=True, help="Count singletons with the AF bins."
)
@click.option(
    "--no-doubletons", is_flag=True, help="Count doubletons with the AF bins."
)
@click.option(
    "--include-failing", is_flag=True, help="Count variants that fail QC filters."
)
@click.option(
    "--data-type",
    default="exomes",
    show_default=True,
    type=click.Choice(["exomes", "genomes"]),
    help="Release table to read.",
)
@plot_option
@code_only_option
@json_option
@no_cache_option
def freq_bins(
    where: str,
    af_cutoffs: tuple,
    no_singletons: bool,
    no_doubletons: bool,
    include_failing: bool,
    data_type: str,
    plot_path: Optional[str],
    code_only: bool,
    as_json: bool,
    no_cache: bool,
) -> None:
    """
    Count a gene's or GRCh38 region's variants by adj AC and AF bin.

    --plot draws the number of variants in each bin, rarest first.
    """
    recipe = build(
        freq_bin_counts,
        where,
        af_cutoffs=af_cutoffs or (0.0001, 0.001, 0.01),
        singletons=not no_singletons,
        doubletons=not no_doubletons,
        pass_only=not include_failing,
        data_type=data_type,
        plot=plot_path is not None,
    )
    emit(recipe, code_only, as_json, 50, no_cache, plot_path)


def format_columns(d: Dict[str, Any]) -> str:
    """
    Format :func:`gnomad_toolbox.assistant.columns.describe_columns` as text.

    :param d: Column description.
    :return: Text.
    """
    lines = [f"{d['table']} v{d['version']}; always shown: {', '.join(d['key'])}"]
    if d["defaults"]:
        lines.append(
            textwrap.fill(
                f"Shown when no --column is given: {', '.join(d['defaults'])}",
                88,
                subsequent_indent="  ",
            )
        )
    if any(c["aggregate"] for c in d["columns"]):
        lines.append(
            textwrap.fill(
                "--aggregate NAME:COLUMN, with NAME sum, mean, median, min, max, or "
                "stdev for numbers; count_true or fraction_true for true/false; counts "
                "for text. For an entry such as freq[adj], name one of its fields, "
                "e.g. freq[adj].AF.",
                88,
                subsequent_indent="  ",
            )
        )
    if not d["columns"]:
        lines.append("No columns match.")
    for category in d["categories"]:
        lines += ["", f"{category}:"]
        for c in d["columns"]:
            if c["category"] != category:
                continue
            group = ", --group-by" if c["groupable"] else ""
            group += ", --aggregate" if c["aggregate"] else ""
            lines.append(f"  {c['id']}  ({c['type']}{group})")
            if c["description"]:
                lines.append(
                    textwrap.fill(
                        c["description"],
                        88,
                        initial_indent="      ",
                        subsequent_indent="      ",
                    )
                )
    return "\n".join(lines) + "\n"


@main.command(name="columns")
@click.argument("table", type=click.Choice(TABLES))
@click.argument("search", required=False)
@click.option("--groupable", is_flag=True, help="Only the columns --group-by accepts.")
@json_option
def columns_command(
    table: str, search: Optional[str], groupable: bool, as_json: bool
) -> None:
    """List a release table's columns for --column and --group-by; SEARCH filters."""
    d = describe_columns(table, search=search, groupable_only=groupable)
    click.echo(json.dumps(d, indent=2) if as_json else format_columns(d), nl=as_json)


@main.command(name="run")
@click.argument("path", type=click.Path(exists=True, dir_okay=False))
@plot_option
@json_option
@limit_option
@no_cache_option
@click.option(
    "--cluster-script",
    is_flag=True,
    help=(
        "Print the code as a script for a Hail cluster (Dataproc or Query-on-Batch) "
        "instead of running it, with the steps on stderr: for code that reads most "
        "of a release table."
    ),
)
def run_file(
    path: str,
    plot_path: Optional[str],
    as_json: bool,
    limit: int,
    no_cache: bool,
    cluster_script: bool,
) -> None:
    """
    Run toolbox code from a file; the code must assign `result`.

    Code that assigns a figure (from gnomad_toolbox.plotting) to `figure` writes it
    to the --plot file.
    """
    with open(path, encoding="utf-8") as f:
        code = f.read()
    if cluster_script:
        try:
            check_code(code)
        except CodeRejected as e:
            raise click.ClickException(f"rejected: {e}") from e
        a = at_scale(code)
        click.echo(a["script"], nl=False)
        click.echo("\n".join(format_at_scale({**a, "script": None})), err=True)
        return
    out = run_code(
        code,
        limit=limit,
        use_cache=not no_cache,
        figure_format=figure_format(plot_path),
    )
    save_figure(out, plot_path)
    if out.get("figure") and plot_path is None:
        click.echo(
            "The code assigned a figure; pass --plot FILE to write it.", err=True
        )
    elif plot_path is not None and out["ok"] and not out.get("figure"):
        click.echo("The code assigned no `figure`, so nothing was written.", err=True)
    if as_json:
        click.echo(json.dumps(out, indent=2))
    elif out["ok"]:
        click.echo(json.dumps(out["result"], indent=2))
        for note in out["toolbox_functions"]:
            click.echo(f"\n{note['function']}: {note.get('does', '')}")
            for a in note.get("applies", []):
                click.echo(f"  applies: {a}")
            for a in note.get("does_not_apply", []):
                click.echo(f"  does not apply: {a}")
        click.echo(f"\nread: {', '.join(out['tables_read']) or 'nothing'}")
        if (out.get("figure") or {}).get("path"):
            click.echo(f"Figure: wrote {out['figure']['path']}")
    else:
        click.echo(f"Error: {out['error']}", err=True)
        if out.get("line"):
            line = code.split("\n")[out["line"] - 1]
            click.echo(f"Line {out['line']}: {line.strip()}", err=True)
        if out.get("during") == "result":
            click.echo(
                "The code ran; Hail raised this while computing `result`, so the "
                "mistake can be on any line that builds it.",
                err=True,
            )
        if out.get("hint"):
            click.echo(out["hint"], err=True)
        if out.get("at_scale"):
            click.echo("\n" + "\n".join(format_at_scale(out["at_scale"])), err=True)
    if not out["ok"]:
        raise SystemExit(1)


@main.command()
@click.argument("field", required=False)
@json_option
def explain(field: Optional[str], as_json: bool) -> None:
    """Explain a gnomAD field (meaning, Hail location, pitfalls); no field lists all."""
    out: Any = explain_field(field) if field else list_fields()
    if as_json or not field:
        click.echo(json.dumps(out, indent=2))
        return
    if not out["found"]:
        raise click.ClickException(
            f"unknown field {field!r}; did you mean: {', '.join(out['suggestions'])}"
        )
    for key in ("field", "summary", "definition", "hail"):
        if out.get(key):
            click.echo(f"{key}: {out[key]}")
    for key in ("pitfalls", "sources"):
        for item in out.get(key, []):
            click.echo(f"{key[:-1]}: {item}")


def format_datasets(d: Dict[str, Any]) -> str:
    """
    Format :func:`gnomad_toolbox.assistant.fields.describe_datasets` as text.

    :param d: Dataset description.
    :return: Text.
    """
    default = d["toolbox_versions"]["session_default"]
    lines = [
        "gnomAD data the toolbox reads: public release Hail Tables in",
        "gs://gcp-public-data--gnomad, read without a Google account.",
        "",
        "Variant tables (get_gnomad_release; default "
        f"{default['data_type']} v{default['version']}):",
    ]
    for name, t in d["release_tables"].items():
        data_type = name.split("_v")[0]
        extra = (
            f"VEP {t['vep']['vep_version']} (vep) and {t['vep115']['vep_version']} "
            "(vep115)"
            if "vep" in t
            else "exomes and genomes combined: ht.joint, ht.exomes, ht.genomes"
        )
        lines.append(
            f"  {data_type:<8} v{t['version']:<6} {t['adj_sample_count']:>9,} "
            f"samples  {extra}"
        )
    versions = [
        f"{v} ({info['reference_genome']}: {', '.join(info['data_types'])})"
        for v, info in d["toolbox_versions"]["variant"].items()
    ]
    lines += [
        f"  All versions: {'; '.join(versions)}",
        "",
        "Gene constraint (get_gene_constraint): "
        f"{', '.join(d['toolbox_versions']['constraint'])}; default follows the "
        "session version",
        "",
        "Genetic ancestry groups (freq_index_dict keys such as afr_adj):",
        *[f"  {k:<10} {v}" for k, v in d["gen_anc_labels"].items()],
        "FAF groups (faf_index_dict):",
        *[f"  {k:<10} {', '.join(v)}" for k, v in d["faf_gen_anc_groups"].items()],
        "",
        "Consequence categories (filter_by_consequence_category):",
    ]
    for k, v in d["consequence_categories"].items():
        text = v if isinstance(v, str) else ", ".join(v)
        lines.append(
            textwrap.fill(
                text, 88, initial_indent=f"  {k:<11}", subsequent_indent=" " * 13
            )
        )
    for title, items in (
        ("Setup", d["setup"].values()),
        ("Local limits", d["local_limits"]),
    ):
        lines += ["", f"{title}:"]
        lines += [
            textwrap.fill(i, 88, initial_indent="  - ", subsequent_indent="    ")
            for i in items
        ]
    lines += [
        "",
        "Running at scale (gnomad-toolbox run FILE --cluster-script):",
        "",
        *format_at_scale(d["running_at_scale"]),
        "",
        "Documented fields (gnomad-toolbox explain FIELD):",
        textwrap.fill(
            ", ".join(d["fields_documented"]),
            88,
            initial_indent="  ",
            subsequent_indent="  ",
        ),
        "",
        "All of this and more (filtering models, tool versions) as JSON: "
        "gnomad-toolbox datasets --json",
    ]
    return "\n".join(lines) + "\n"


@main.command()
@json_option
def datasets(as_json: bool) -> None:
    """Versions the toolbox loads, release-table facts, setup, and limits."""
    d = describe_datasets()
    click.echo(json.dumps(d, indent=2) if as_json else format_datasets(d), nl=as_json)


@main.command()
@click.option("--offline", is_flag=True, help="Skip the check that needs the network.")
@click.option(
    "--live",
    is_flag=True,
    help="Also start Hail and read a release table's globals from the bucket.",
)
def doctor(offline: bool, live: bool) -> None:
    """Check Java, the GCS connector, and access to the public bucket; print fixes."""
    checks = run_checks(offline=offline, live=live)
    click.echo(format_checks(checks), nl=False)
    if any(c.status == FAIL for c in checks):
        raise SystemExit(1)


@main.command()
@click.argument("name", required=False)
@json_option
def functions(name: Optional[str], as_json: bool) -> None:
    """List toolbox functions with signatures and default filters."""
    funcs = list_toolbox_functions()
    if name:
        funcs = [f for f in funcs if f["name"] == name]
        if not funcs:
            raise click.ClickException(f"no toolbox function named {name!r}")
    if as_json:
        click.echo(json.dumps(funcs, indent=2))
        return
    for f in funcs:
        click.echo(f"{f['import']}\n  {f['signature']}\n  {f['does']}")
        for a in f["applies"]:
            click.echo(f"  applies: {a}")
        for a in f["does_not_apply"]:
            click.echo(f"  does not apply: {a}")
        if name:
            click.echo(f"\n{f['docstring']}")
        click.echo("")


@main.command()
@click.option(
    "--host",
    default="127.0.0.1",
    show_default=True,
    help="Address to listen on; 0.0.0.0 only inside a container.",
)
@click.option("--port", default=8765, show_default=True, type=click.IntRange(0, 65535))
@click.option("--no-browser", is_flag=True, help="Do not open the page in a browser.")
def ui(host: str, port: int, no_browser: bool) -> None:
    """Open a web page for lookups and your own code, with the code and filters."""
    serve(host=host, port=port, open_browser=not no_browser)


if __name__ == "__main__":
    main()
