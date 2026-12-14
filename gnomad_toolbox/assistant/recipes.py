"""
Recipes: toolbox code for common gnomAD questions, with a plain-words explanation.

Each recipe renders literal Python that calls gnomad_toolbox functions, plus the
steps it performs and the filters it does and does not apply. The code is what the
runner executes and what the user is shown, so it can be copied and rerun as-is in
any Hail session that can read the public gnomAD bucket.
"""

import csv
import re
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from gnomad_toolbox.analysis.general import _freq_bin_sort_key
from gnomad_toolbox.assistant.columns import (
    DEFAULT_COLUMNS,
    aggregate_words,
    arg_lines,
    check_aggregates,
    check_columns,
    check_group_by,
    check_variant_columns,
    column_words,
    group_lines,
    group_names,
    select_args,
    select_lines,
    totals_lines,
    variant_column_tables,
)
from gnomad_toolbox.assistant.fields import load_release_globals
from gnomad_toolbox.assistant.functions import public_functions
from gnomad_toolbox.assistant.runner import run_code
from gnomad_toolbox.filtering.constraint import _gene_symbol_case
from gnomad_toolbox.load_data import CONSTRAINT_DATA, VARIANT_DATA
from gnomad_toolbox.plotting import MAX_FOREST_ROWS, MAX_VARIANT_ROWS, _tissue_name

VARIANT_RE = re.compile(
    r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT|M)"
    r"[-:_ ](\d+)[-:_ ]([ACGTN]+)[-:_ >/]([ACGTN]+)",
    re.IGNORECASE,
)
REGION_RE = re.compile(
    r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT|M)[-:_ ]([\d,]+)[-_ ]([\d,]+)",
    re.IGNORECASE,
)
RSID_RE = re.compile(r"rs\d+", re.IGNORECASE)
# The gnomAD browser page that lists an rsID's variants. Questions never read from
# the browser; errors only point people to it.
RSID_URL = "https://gnomad.broadinstitute.org/variant/{}?dataset=gnomad_r4"
GENE_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}")
# Column names a gene list's header line may have.
GENE_HEADERS = {
    "gene",
    "genes",
    "symbol",
    "gene_symbol",
    "gene symbol",
    "gene_name",
    "gene name",
    "hgnc_symbol",
    "name",
}
DATA_TYPES = ("exomes", "genomes", "joint")
# Below this share of possible alleles called (AN / possible AN), a site is poorly
# covered; the gnomAD browser warns at the same point.
LOW_COVERAGE = 0.5
# Regions and lists are capped so that a question stays quick on a laptop.
MAX_REGION_BP = 1_000_000
MAX_VARIANTS = 1000
MAX_GENES = 100
MAX_CONSTRAINT_GENES = 1000
MAX_REGIONS = 100
MAX_REGIONS_BP = 10_000_000
LINE_LENGTH = 88
# The column of a gene or region list's answer naming the listed genes or regions
# each variant is in, and what one of them is called.
LIST_COLUMNS = {"gene_symbols": "gene", "regions": "region"}
# Code that keeps a region's rows in memory before its summary and row list. Without
# it each reads the rows from the bucket. MEMORY_ONLY rows are dropped, not written
# to disk, when Spark needs the memory.
PERSIST = [
    "# Keep the rows in memory, so the summary and the list of bases read them once.",
    'ht = ht.persist("MEMORY_ONLY")',
]
# The same when a figure reads them too.
PERSIST_ALL = [
    "# Keep the rows in memory, so the figure, summary, and base list read them once.",
    'ht = ht.persist("MEMORY_ONLY")',
]
# The same for a figure drawn from the rows the answer reads.
PERSIST_FIGURE = [
    "# Keep the rows in memory, so the figure and the answer read them once.",
    'ht = ht.persist("MEMORY_ONLY")',
]
PERSIST_FIGURE_STEP = (
    'ht.persist("MEMORY_ONLY") keeps these rows in memory, so they are read from the '
    "bucket once for both the figure and the answer."
)
# Module of each public toolbox function, for the imports of recipe code.
FUNCTION_MODULES = {name: f.__module__ for name, f in public_functions().items()}
TRANSCRIPT_FIELDS = (
    "gene_symbol",
    "transcript_id",
    "consequence_terms",
    "lof",
    "lof_filter",
    "lof_flags",
    "mane_select",
    "canonical",
    "hgvsc",
    "hgvsp",
)
ADJ = (
    "Frequencies are adj: genotypes with GQ >= 20, DP >= 10 (5 if haploid), and "
    "allele balance >= 0.2 for heterozygotes."
)
NO_PASS = (
    "No PASS filter: the variant is returned even if it fails QC; its filters are "
    "shown (empty = PASS)."
)


@dataclass
class Recipe:
    """
    Toolbox code for one question and what it does.

    :param name: Recipe name.
    :param query: Normalized parameters.
    :param code: Python code that assigns ``result``.
    :param steps: What each part of the code does, in order.
    :param filters_applied: Filters the code applies, in words.
    :param filters_not_applied: Filters a reader might assume but the code does not
        apply.
    :param caveats: Things to keep in mind when reading the result.
    :param if_empty: Caveats that apply only when a table of the result has no rows
        (e.g. what a variant with no row means); see recipe_dict.
    """

    name: str
    query: Dict[str, Any]
    code: str
    steps: List[str] = field(default_factory=list)
    filters_applied: List[str] = field(default_factory=list)
    filters_not_applied: List[str] = field(default_factory=list)
    caveats: List[str] = field(default_factory=list)
    if_empty: List[str] = field(default_factory=list)


# The result of code that has not run (see recipe_dict).
NOT_RUN = object()


def _has_empty_table(value: Any) -> bool:
    """
    Tell whether a run's result has a Table with no rows.

    :param value: Result of run_code: a Table (a dict with 'rows' and 'n_rows'), or
        a dict of them, possibly nested.
    :return: True if any Table in it has no rows.
    """
    if not isinstance(value, dict):
        return False
    if "rows" in value and "n_rows" in value:
        return value["n_rows"] == 0

    return any(_has_empty_table(v) for v in value.values())


def recipe_dict(recipe: Recipe, result: Any = NOT_RUN) -> Dict[str, Any]:
    """
    Give a recipe as a dict, with the caveats that apply.

    The caveats about a table with no rows (``if_empty``) are kept for code that has
    not run, and after a run only if a table of its result has no rows.

    :param recipe: Recipe.
    :param result: The result of running its code, or NOT_RUN.
    :return: The recipe's fields, without 'if_empty'.
    """
    out = asdict(recipe)
    empty = out.pop("if_empty")
    if result is NOT_RUN or _has_empty_table(result):
        out["caveats"] = out["caveats"] + empty

    return out


def _constraint_version() -> str:
    """
    Return the constraint version the toolbox pairs with the newest exome release.

    :return: e.g. "4.1.2".
    """
    return VARIANT_DATA[release_version("exomes")]["dataset_versions"]["constraint"]


def _constraint_note(version: str, constraint: str) -> List[str]:
    """
    Explain the release version passed to a constraint function, when it differs.

    :param version: Exome release passed as ``version``, e.g. "4.1.1".
    :param constraint: Constraint version the toolbox pairs with it, e.g. "4.1.2".
    :return: A comment line, or none if the versions match.
    """
    if version == constraint:
        return []
    return [
        f"# version is the gnomAD release ({version}); its constraint table is v{constraint}."
    ]


def release_versions() -> Dict[str, str]:
    """
    Return the versions questions read: each data type's release and constraint.

    :return: Dict of 'exomes', 'genomes', 'joint', and 'constraint' to versions.
    """
    return {
        **{dt: release_version(dt) for dt in DATA_TYPES},
        "constraint": _constraint_version(),
    }


def release_version(data_type: str) -> str:
    """
    Return the newest GRCh38 release the toolbox loads for a data type.

    :param data_type: "exomes", "genomes", or "joint".
    :return: Version string, e.g. "4.1.1".
    """
    versions = [
        v
        for v, info in VARIANT_DATA.items()
        if info["reference_genome"] == "GRCh38" and data_type in info["data_types"]
    ]
    return max(versions, key=lambda v: tuple(int(x) for x in v.split(".")))


def normalize_variant(variant: str) -> str:
    """
    Normalize a GRCh38 variant ID to the form get_single_variant expects.

    :param variant: e.g. "1-55051215-G-GA", "chr1:55051215:G:GA".
    :return: e.g. "chr1-55051215-G-GA".
    :raises ValueError: If the ID is not chrom-pos-ref-alt.
    """
    m = VARIANT_RE.fullmatch(variant.strip())
    if not m and RSID_RE.fullmatch(variant.strip()):
        rsid = variant.strip().lower()
        raise ValueError(
            f"{variant!r} is an rsID, not a variant ID like 1-55051215-G-GA (GRCh38); "
            f"the gnomAD browser finds its variant IDs: {RSID_URL.format(rsid)}"
        )
    if not m:
        raise ValueError(
            f"{variant!r} is not a variant ID like 1-55051215-G-GA (GRCh38)"
        )
    contig, pos, ref, alt = m.groups()
    contig = {"MT": "M"}.get(contig.upper(), contig.upper())
    return f"chr{contig}-{int(pos)}-{ref.upper()}-{alt.upper()}"


def check_gene(gene: str) -> str:
    """
    Validate a gene symbol and write it in the case of the gnomAD tables.

    The toolbox matches symbols in any case, so "pcsk9" is shown, and asked for, as
    PCSK9 (and "c1ORF112" as C1orf112).

    :param gene: Gene symbol in any case.
    :return: The symbol, stripped, in the tables' case.
    :raises ValueError: If it does not look like a gene symbol.
    """
    gene = gene.strip()
    if not GENE_RE.fullmatch(gene):
        raise ValueError(f"{gene!r} is not a gene symbol")
    return _gene_symbol_case(gene)


def normalize_region(region: str) -> Tuple[str, int, int]:
    """
    Parse a GRCh38 region, both ends included, as the gnomAD browser writes it.

    :param region: e.g. "1-55039447-55064852" or "chr1:55,039,447-55,064,852".
    :return: Contig (e.g. "chr1"), start, and end.
    :raises ValueError: If it is not a region, the ends are out of order, or it is
        longer than MAX_REGION_BP.
    """
    m = REGION_RE.fullmatch(region.strip())
    if not m:
        raise ValueError(
            f"{region!r} is not a region like 1-55039447-55064852 (GRCh38)"
        )
    contig, start, end = m.groups()
    contig = {"MT": "M"}.get(contig.upper(), contig.upper())
    start, end = int(start.replace(",", "")), int(end.replace(",", ""))
    if not 1 <= start <= end:
        raise ValueError("A region's start must be at least 1 and at most its end")
    if end - start + 1 > MAX_REGION_BP:
        raise ValueError(
            f"Regions are limited to {MAX_REGION_BP:,} bp here; use Your code (or "
            "run_toolbox_code) for larger ones"
        )
    return f"chr{contig}", start, end


def gene_or_region(where: str) -> Tuple[str, str]:
    """
    Tell a region from a gene symbol.

    :param where: Gene symbol or GRCh38 region.
    :return: ("region", e.g. "chr1:55039447-55064852") or ("gene", e.g. "PCSK9").
    :raises ValueError: If it is neither.
    """
    if REGION_RE.fullmatch(where.strip()):
        contig, start, end = normalize_region(where)
        return "region", f"{contig}:{start}-{end}"
    try:
        return "gene", check_gene(where)
    except ValueError:
        raise ValueError(
            f"{where!r} is not a gene symbol or a region like 1-55039447-55064852"
        ) from None


def _check_list(items: Sequence[str], check: Any, noun: str, limit: int) -> List[Any]:
    """
    Validate a list of variants, genes, or regions, reporting every bad entry.

    :param items: Entries as given.
    :param check: Function that validates (and normalizes) one entry.
    :param noun: Plural noun for messages, e.g. "variants".
    :param limit: Maximum number of distinct entries.
    :return: The normalized entries, without repeats, in order.
    :raises ValueError: If it is not a list, is empty or too long, or has bad entries.
    """
    if isinstance(items, str) or not isinstance(items, (list, tuple)):
        raise ValueError(f"{noun} must be a list")
    if len(items) > 10 * limit:
        raise ValueError(
            f"Lists are limited to {limit:,} {noun} here ({len(items):,} given)"
        )
    good, bad = [], []
    for item in items:
        try:
            good.append(check(str(item)))
        except ValueError as e:
            bad.append(str(e))
    if bad:
        more = f" (and {len(bad) - 3} more)" if len(bad) > 3 else ""
        raise ValueError(
            f"{len(bad)} of {len(items)} entries are not valid: {'; '.join(bad[:3])}"
            f"{more}"
        )
    good = list(dict.fromkeys(good))
    if not good:
        raise ValueError(f"The list has no {noun}")
    if len(good) > limit:
        raise ValueError(
            f"Lists are limited to {limit:,} {noun} here ({len(good):,} given); "
            "split the list, or use Your code (or run_toolbox_code)"
        )
    return good


def read_list(text: str, kind: str, filename: str = "") -> Dict[str, Any]:
    """
    Read a list of variants, genes, or regions from pasted text or a file's text.

    Entries are one per line, or the first column of a TSV or CSV file (genes can
    also be separated by commas or spaces, and variants by commas). A VCF gives one
    variant per ALT allele; a BED file gives one region per line (BED starts are
    0-based, so 1 is added). Blank lines, lines starting with #, BED track and
    browser lines, and a header line (a first line with no digits, or for genes a
    column name such as "gene_symbol") are skipped. Entries are not validated here.

    :param text: Text.
    :param kind: "variant", "gene", or "region".
    :param filename: File name, if any; a name ending in .csv reads comma-separated
        columns.
    :return: Dict with 'items' (entries, in order) and 'skipped' (header lines).
    :raises ValueError: If kind is not one of the three.
    """
    if kind not in ("variant", "gene", "region"):
        raise ValueError("kind must be variant, gene, or region")
    is_csv = filename.lower().endswith(".csv")
    items: List[str] = []
    skipped = 0
    first = True
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if kind == "region" and line.split()[0] in ("track", "browser"):
            continue
        fields = line.split("\t")
        if kind == "variant" and len(fields) >= 5 and fields[1].strip().isdigit():
            # VCF: CHROM, POS, ID, REF, ALT (comma-separated ALT alleles).
            chrom, pos, ref = fields[0].strip(), fields[1].strip(), fields[3].strip()
            alts = [a.strip() for a in fields[4].split(",")]
            items += [
                f"{chrom}-{pos}-{ref}-{a}" for a in alts if a not in ("", ".", "*")
            ]
            first = False
            continue
        if (
            kind == "region"
            and len(fields) >= 3
            and fields[1].strip().isdigit()
            and fields[2].strip().isdigit()
        ):
            # BED: 0-based start, end excluded.
            start, end = int(fields[1]) + 1, int(fields[2])
            items.append(f"{fields[0].strip()}-{start}-{end}")
            first = False
            continue
        value = fields[0]
        if is_csv:
            value = next(csv.reader([value]))[0] if value else ""
        value = value.strip()
        if first:
            first = False
            if kind == "gene" and value.lower() in GENE_HEADERS:
                skipped += 1
                continue
            if kind != "gene" and not re.search(r"\d", value):
                skipped += 1
                continue
        split = {"gene": r"[\s,;]+", "variant": r"[,;]", "region": r";"}[kind]
        items += [v.strip() for v in re.split(split, value) if v.strip()]
    return {"items": items, "skipped": skipped}


def _list_lines(name: str, items: Sequence[str]) -> List[str]:
    """
    Render ``name = ["a", "b"]`` wrapped the way black wraps it.

    :param name: Variable name.
    :param items: Strings, already validated (no quotes or backslashes).
    :return: Code lines.
    """
    quoted = [f'"{i}"' for i in items]
    one_line = f"{name} = [{', '.join(quoted)}]"
    if len(one_line) <= LINE_LENGTH:
        return [one_line]
    # Black puts each item of a list that does not fit on its own line.
    return [f"{name} = [", *[f"    {q}," for q in quoted], "]"]


@dataclass
class _Part:
    """Code lines of one step of a recipe, with what they do and filter."""

    code: List[str] = field(default_factory=list)
    steps: List[str] = field(default_factory=list)
    applied: List[str] = field(default_factory=list)
    not_applied: List[str] = field(default_factory=list)
    functions: List[str] = field(default_factory=list)


VEP_VERSIONS = ("105", "115")
CATEGORIES = ("plof", "missense", "synonymous", "other")


@dataclass(frozen=True)
class _Vep:
    """Which VEP annotations, and which of their transcripts, give consequences."""

    mane_select_only: bool = False
    canonical_only: bool = False
    use_latest: bool = False

    @property
    def root(self) -> str:
        """Field of the VEP annotations: "vep115" (VEP 115) or "vep" (VEP 105)."""
        return "vep115" if self.use_latest else "vep"

    @property
    def transcript(self) -> str:
        """Transcripts that count: "MANE Select", "canonical", or "" (all)."""
        if self.mane_select_only:
            return "MANE Select"
        return "canonical" if self.canonical_only else ""

    @property
    def gencode(self) -> str:
        """GENCODE version of the annotations."""
        return "v49" if self.use_latest else "v39"

    def args(self) -> List[str]:
        """
        Render the options as arguments of the toolbox functions that take them.

        :return: Argument source strings, e.g. ["mane_select_only=True"].
        """
        return (
            (["mane_select_only=True"] if self.mane_select_only else [])
            + (["canonical_only=True"] if self.canonical_only else [])
            + (["use_latest=True"] if self.use_latest else [])
        )

    def query(self) -> Dict[str, Any]:
        """
        Name the options in a recipe's query.

        :return: mane_select_only, canonical_only, and vep_version.
        """
        return {
            "mane_select_only": self.mane_select_only,
            "canonical_only": self.canonical_only,
            "vep_version": "115" if self.use_latest else "105",
        }


def _check_vep(
    mane_select_only: bool, canonical_only: bool, vep_version: Union[str, int]
) -> _Vep:
    """
    Validate the transcript and VEP version options of a variant list.

    :param mane_select_only: Whether only Ensembl MANE Select transcripts count.
    :param canonical_only: Whether only Ensembl canonical transcripts count.
    :param vep_version: "105" or "115" (an int, or "VEP 115", also works).
    :return: The options.
    :raises ValueError: If both transcript options are on, or the version is unknown.
    """
    if mane_select_only and canonical_only:
        raise ValueError("Choose mane_select_only or canonical_only, not both")
    version = str(vep_version).strip().lower()
    if version.startswith("vep"):
        version = version[3:].strip()
    if version not in VEP_VERSIONS:
        raise ValueError(
            "vep_version must be '105' (VEP 105, GENCODE v39) or '115' (VEP 115, "
            "GENCODE v49)"
        )
    return _Vep(bool(mane_select_only), bool(canonical_only), version == "115")


def _possessive(name: str) -> str:
    """
    Make the possessive of a gene or of words naming genes.

    :param name: e.g. "PCSK9" or "the listed genes".
    :return: e.g. "PCSK9's" or "the listed genes'".
    """
    return f"{name}'" if name.endswith("genes") else f"{name}'s"


def _imports(functions: Sequence[str], hail: bool = False) -> List[str]:
    """
    Render the imports of toolbox functions, sorted as isort sorts them.

    :param functions: Names of public toolbox functions.
    :param hail: Whether to import hail as hl first.
    :return: Code lines.
    """
    by_module: Dict[str, set] = {}
    for name in functions:
        by_module.setdefault(FUNCTION_MODULES[name], set()).add(name)
    lines = ["import hail as hl"] if hail else []
    for module in sorted(by_module):
        names = sorted(by_module[module])
        line = f"from {module} import {', '.join(names)}"
        if len(line) <= LINE_LENGTH:
            lines.append(line)
        else:
            lines += [f"from {module} import (", *[f"    {n}," for n in names], ")"]
    return lines


def _locate(
    where: str,
    table_args: Sequence[str],
    rows: str,
    reads: str,
    use_latest: bool = False,
) -> _Part:
    """
    Render the call that keeps the rows of a gene or a region.

    :param where: Gene symbol or region.
    :param table_args: Arguments picking the table, e.g. ['data_type="exomes"',
        'version="4.1.1"'], or ["ht=ht"] for a table already read.
    :param rows: What the rows are, e.g. "variants" or "bases".
    :param reads: What the call reads, e.g. "reads the gnomAD v4.1.1 exomes sites
        table and ", or "".
    :param use_latest: Whether to find a gene in GENCODE v49 (VEP 115's) rather than
        v39.
    :return: Part.
    """
    kind, value = gene_or_region(where)
    if kind == "gene":
        latest = ["use_latest=True"] if use_latest else []
        gencode = "GENCODE v49" if use_latest else "GENCODE"
        return _Part(
            code=_call(
                "ht", "filter_by_gene_symbol", [f'"{value}"', *latest, *table_args]
            ),
            steps=[
                f"filter_by_gene_symbol({value!r}"
                + (", use_latest=True" if use_latest else "")
                + f") {reads}keeps {rows} in {value}'s {gencode} interval that lie "
                "in or within 75 bp of its coding exons (else UTR, else exons), as "
                "the browser gene page does."
            ],
            applied=[
                f"Gene: in or within 75 bp of {value}'s CDS (else UTR, else exons)"
                + (", in GENCODE v49." if use_latest else ".")
            ],
            functions=["filter_by_gene_symbol"],
        )
    contig, span = value.split(":")
    start, end = (int(x) for x in span.split("-"))
    # Hail intervals exclude their end, so the interval ends one base past the region.
    interval = f"{contig}:{start}-{end + 1}"
    return _Part(
        code=[
            f"# Region {value}; Hail intervals exclude the end, hence the +1.",
            *_call("ht", "filter_by_intervals", [f'"{interval}"', *table_args]),
        ],
        steps=[
            f"filter_by_intervals({interval!r}) {reads}keeps {rows} at positions "
            f"{start:,} to {end:,} of {contig} (Hail's interval excludes its end, "
            f"{end + 1:,})."
        ],
        applied=[f"Region: {value} (GRCh38, both ends included)."],
        functions=["filter_by_intervals"],
    )


def _transcripts_words(
    gene_arg: Optional[str], gene_text: str, vep: _Vep
) -> Tuple[str, str]:
    """
    Name the transcripts whose consequences count, at length and briefly.

    :param gene_arg: See _consequence_filter.
    :param gene_text: See _consequence_filter.
    :param vep: Transcript and VEP version options.
    :return: e.g. ("in PCSK9's MANE Select transcript (Ensembl; VEP 115)", "in
        PCSK9's MANE Select transcript, VEP 115").
    """
    latest = "; VEP 115" if vep.use_latest else ""
    brief = ", VEP 115" if vep.use_latest else ""
    if gene_arg:
        whose = _possessive(gene_text)
        if not vep.transcript:
            return (
                f"in {whose} transcripts (Ensembl or RefSeq{latest}), as on the "
                "browser's gene page,",
                f"in {whose} transcripts{brief}",
            )
        kind = f"{vep.transcript} transcript" + ("s" if gene_arg == "genes" else "")
        return f"in {whose} {kind} (Ensembl{latest})", f"in {whose} {kind}{brief}"
    if not vep.transcript:
        return (
            "in any transcript of any gene (Ensembl or RefSeq; "
            f"{vep.root}.most_severe_consequence)",
            f"in any transcript{brief}",
        )
    return (
        f"in any {vep.transcript} transcript (Ensembl{latest})",
        f"in any {vep.transcript} transcript{brief}",
    )


def _consequence_filter(
    chosen: Sequence[str],
    pass_only: bool,
    data_type: str,
    gene_arg: Optional[str] = None,
    gene_text: str = "",
    vep: Optional[_Vep] = None,
    any_consequence: bool = False,
) -> _Part:
    """
    Render the consequence category and PASS filters of a variant list.

    :param chosen: Consequence categories ("plof", "missense", "synonymous", "other").
    :param pass_only: Keep only variants that pass QC.
    :param data_type: "exomes" or "genomes".
    :param gene_arg: Code for the gene(s) whose transcripts give the category, e.g.
        '"PCSK9"' or "genes"; None for any transcript of any gene.
    :param gene_text: The gene(s) in words, e.g. "PCSK9" or "the listed genes".
    :param vep: Transcript and VEP version options. Default is VEP 105, all
        transcripts.
    :param any_consequence: With no category chosen, keep variants with any
        consequence in the transcripts that count (all four categories), e.g. any
        consequence in a MANE Select transcript.
    :return: Part.
    """
    vep = vep or _Vep()
    part = _Part()
    categories = list(CATEGORIES) if any_consequence and not chosen else chosen
    if categories:
        gene = [f"gene_symbol={gene_arg}"] if gene_arg else []
        args = (
            [f"{c}=True" for c in categories]
            + gene
            + vep.args()
            + [f"pass_filters={pass_only}"]
        )
        part.code = _call("ht", "filter_by_consequence_category", args + ["ht=ht"])
        where, brief = _transcripts_words(gene_arg, gene_text, vep)
        passing = ", and only variants that pass QC." if pass_only else "."
        if chosen:
            part.steps.append(
                f"filter_by_consequence_category({', '.join(args)}) keeps variants "
                f"whose most severe consequence {where} is in the chosen categories"
                + passing
            )
            part.applied.append(
                f"Consequence category: {', '.join(chosen)} (most severe consequence "
                f"{brief})."
            )
        else:
            part.steps.append(
                f"filter_by_consequence_category({', '.join(args)}) keeps variants "
                f"with a consequence {where}: the four categories together are "
                "every consequence" + passing
            )
            part.applied.append(f"Transcripts: a consequence {brief}.")
        part.functions.append("filter_by_consequence_category")
    elif pass_only:
        part.code = ["ht = ht.filter(hl.len(ht.filters) == 0)"]
        part.steps.append(
            "ht.filter(hl.len(ht.filters) == 0) keeps variants that pass QC."
        )
    if pass_only:
        part.applied.append(f"QC: PASS in {data_type} (empty filters).")
    else:
        part.not_applied.append("No PASS filter: variants failing QC are included.")
    return part


def _max_af_filter(max_af: Optional[float], data_type: str) -> _Part:
    """
    Render the maximum allele frequency filter of a variant list.

    :param max_af: Keep variants with adj AF <= max_af; None for no filter.
    :param data_type: "exomes" or "genomes".
    :return: Part.
    """
    if max_af is None:
        return _Part(not_applied=["No frequency filter."])
    return _Part(
        code=_call("ht", "filter_by_max_af", [repr(max_af), "ht=ht"]),
        steps=[
            f"filter_by_max_af({max_af!r}) keeps variants whose adj AF in {data_type} "
            f"is <= {max_af!r} (variants with AN = 0 are dropped)."
        ],
        applied=[f"Frequency: adj AF in {data_type} <= {max_af!r}."],
        functions=["filter_by_max_af"],
    )


VARIANT_ROWS_STEP = (
    "The result has one row per variant with its adj AC, AN, AF, homozygote count, "
    "filters, and most severe consequence{vep}; n_rows is the count."
)
TABLE_KEYS = {
    "exomes": "locus and alleles",
    "genomes": "locus and alleles",
    "constraint": "gene, gene_id, transcript, canonical, and mane_select",
}


def _grouped(
    table: str,
    group_by: Optional[Union[str, Sequence[str]]],
    aggregates: Optional[Union[str, Sequence[str]]],
    listed: Optional[str],
) -> Tuple[_Part, List[str], Dict[str, Any]]:
    """
    Render variant counts and aggregations per group, or over all the variants.

    :param table: "exomes" or "genomes".
    :param group_by: Column ID(s) to group variants by; None for one row of totals.
    :param aggregates: Aggregations, e.g. ["sum:freq[adj].AF"]; None to only count.
    :param listed: See _output.
    :return: Part (code and steps), caveats, and the normalized group_by and
        aggregates.
    :raises ValueError: If a grouping column or an aggregation is not valid.
    """
    one = LIST_COLUMNS.get(listed or "", "")
    extra = {listed: f"counts per listed {one}"} if listed else {}
    ids = check_group_by(table, group_by, extra) if group_by is not None else []
    specs = check_aggregates(table, aggregates) if aggregates is not None else []
    computed = aggregate_words(table, specs)
    steps = []
    if ids:
        code, _ = group_lines(
            table, ids, specs, (listed, one) if listed in ids else None
        )
        if listed in ids:
            steps.append(
                f"explode gives each variant one row per listed {one} it is in "
                f"({one}), so a variant in two listed {one}s counts for each; listed "
                f"{one}s with no variants have no row."
            )
        keys = [
            f"listed {one} ({one})" if i == listed else i if i == n else f"{i} ({n})"
            for i, n in zip(ids, group_names(table, ids))
        ]
        steps.append(
            f"group_by groups the variants by {_and(keys)}, aggregate counts the "
            "variants in each group (n_variants)"
            + (f" and computes {_and(computed)}" if computed else "")
            + ", and order_by puts the largest group first; n_rows is the number of "
            "groups."
        )
    else:
        code, _ = totals_lines(table, specs)
        steps.append(
            "ht.aggregate computes, over all the variants, one row with their number "
            f"(n_variants) and {_and(computed)}."
        )
    caveats = []
    if any(i.endswith("filters") for i in ids):
        caveats.append("filters [] (empty) is PASS.")
    used = {s.split(":")[0] for s in specs}
    numeric = [a for a in ("sum", "mean", "median", "min", "max", "stdev") if a in used]
    if numeric:
        caveats.append(
            f"{_and(numeric)} {'skips' if len(numeric) == 1 else 'skip'} missing "
            "values: a variant with no value in the column is left out, not "
            "counted as 0."
        )
    if "median" in used:
        caveats.append("median is approximate (hl.agg.approx_median).")
    bools = [a for a in ("count_true", "fraction_true") if a in used]
    if bools:
        caveats.append(
            f"{_and(bools)} {'counts' if len(bools) == 1 else 'count'} a missing "
            "value as false."
        )
    if any(s.startswith("sum:") and s.endswith(".AF") for s in specs):
        caveats.append(
            "A sum of AF is a cumulative allele frequency: it approximates the share "
            "of alleles carrying any of the variants only when they are rare and not "
            "on the same chromosome, and each AF has its own AN. The carrier "
            "frequency is about twice a small cumulative AF."
        )
    shape = {"columns": None, "group_by": ids or None, "aggregates": specs or None}
    return _Part(code=code, steps=steps), caveats, shape


def _output(
    table: str,
    columns: Optional[Sequence[str]],
    default_step: Optional[str],
    group_by: Optional[Union[str, Sequence[str]]] = None,
    aggregates: Optional[Union[str, Sequence[str]]] = None,
    loftee_trimmed: bool = False,
    listed: Optional[str] = None,
    vep: Optional[_Vep] = None,
) -> Tuple[_Part, List[str], Dict[str, Any]]:
    """
    Render the result: chosen columns of each row, or counts and aggregations.

    :param table: "exomes", "genomes", or "constraint".
    :param columns: Column IDs to show (see columns.describe_columns); None for the
        default columns.
    :param default_step: Step explaining the default columns, if any.
    :param group_by: Column ID(s) to group variants by and count them, largest group
        first; None to list them (or, with aggregates, to aggregate them all).
    :param aggregates: Aggregations of each group, or of all the variants without
        group_by, each "NAME:COLUMN", e.g. "sum:freq[adj].AF" (see
        columns.check_aggregates).
    :param loftee_trimmed: Whether filter_to_high_confidence_loftee trimmed
        the transcript_consequences of vep's VEP annotations to the gene's HC
        transcripts.
    :param listed: For lists, the column naming the listed genes or regions each
        variant is in ("gene_symbols" from filter_by_gene_symbols, or "regions" from
        filter_by_regions). Rows keep it, and group_by may name it (counts per
        listed gene or region).
    :param vep: Transcript and VEP version options of the filters. With VEP 115, the
        default columns show VEP 115's most severe consequence. Default is VEP 105,
        all transcripts.
    :return: Part (code and steps), caveats, and the normalized columns, group_by,
        and aggregates, for the recipe's query.
    :raises ValueError: If columns are given with group_by or aggregates, or any of
        them is not valid for the table.
    """
    if group_by is not None or aggregates is not None:
        if columns is not None:
            raise ValueError(
                "Choose columns, or group_by and aggregates, not both: a grouped or "
                "aggregated answer has one row per group"
            )
        return _grouped(table, group_by, aggregates, listed)
    vep = vep or _Vep()
    extra = [f"{listed}=ht.{listed}"] if listed else []
    shape: Dict[str, Any] = {"columns": None, "group_by": None, "aggregates": None}
    caveats = []
    if vep.transcript and (
        columns is None or any(i.endswith(".most_severe_consequence") for i in columns)
    ):
        caveats.append(
            "most_severe_consequence is the most severe in any transcript of any "
            f"gene, so it can be more severe than the consequence in the "
            f"{vep.transcript} transcript that the filters used."
        )
    if columns is None:
        if vep.use_latest:
            # Named most_severe_consequence, as VEP 105's is in the default columns.
            ids = [
                i for i in DEFAULT_COLUMNS[table] if i != "vep.most_severe_consequence"
            ]
            after = ["most_severe_consequence=ht.vep115.most_severe_consequence"]
        else:
            ids, after = DEFAULT_COLUMNS[table], []
        code, _ = select_lines(table, ids, extra, after)
        return (
            _Part(code=code, steps=[default_step] if default_step else []),
            caveats,
            shape,
        )
    ids = check_columns(table, columns)
    shape["columns"] = ids
    code, _ = select_lines(table, ids, extra)
    step = (
        "ht.select keeps the chosen columns of each row, besides its key "
        f"({TABLE_KEYS[table]}"
        + (
            f" and {listed}, the listed {LIST_COLUMNS[listed]}s it is in"
            if listed
            else ""
        )
        + f"): {column_words(table, ids)}."
    )
    for root, name, label in (
        ("vep", "transcript_consequences", "VEP 105"),
        ("vep115", "vep115_transcript_consequences", "VEP 115"),
    ):
        if not any(i.startswith(f"{root}.transcript_consequences.") for i in ids):
            continue
        if loftee_trimmed and root == vep.root:
            caveats.append(
                f"{name} keeps only the Ensembl transcripts of the gene where LOFTEE "
                "calls the variant HC"
                + (f" and that are {vep.transcript}" if vep.transcript else "")
                + " (filter_to_high_confidence_loftee trims it)."
            )
        else:
            caveats.append(
                f"{name} lists every {label} transcript of the variant (Ensembl and "
                "RefSeq, in any gene)."
            )
    return _Part(code=code, steps=[step]), caveats, shape


def _variants_plot(
    title: str,
    gene: Optional[str] = None,
    region: Optional[str] = None,
    vep: Optional[_Vep] = None,
) -> _Part:
    """
    Render the figure of a gene's or a region's kept variants.

    :param title: Title of the figure (no quotes or backslashes).
    :param gene: Gene symbol, already validated.
    :param region: Region "chr1:start-end", already normalized.
    :param vep: Transcript and VEP version options, as the filters had them.
    :return: Part.
    """
    vep = vep or _Vep()
    options = "".join(f", {a}" for a in vep.args())
    _, brief = _transcripts_words('"gene"' if gene else None, gene or "", vep)
    if gene:
        where = f'gene="{gene}"'
        step = (
            f"plot_variants(ht, gene={gene!r}{options}) reads each kept variant's "
            f"position, adj AF, and consequence category (the most severe {brief}) "
            f"and draws them along {gene}'s exons"
            + (" (GENCODE v49)" if vep.use_latest else "")
            + ", introns shortened, "
        )
    else:
        where = f'region="{region}"'
        step = (
            f"plot_variants(ht, region={region!r}{options}) reads each kept "
            "variant's position, adj AF, and consequence category (the most severe "
            f"{brief}) and draws them across the region, to scale, "
        )
    return _Part(
        code=_call(
            "figure",
            "plot_variants",
            ["ht", where, *vep.args(), f'title="{title}"'],
        ),
        steps=[
            step + "AF on a log scale (the figure). Variants with AF 0 are counted "
            "in a note, not drawn."
        ],
        functions=["plot_variants"],
    )


def _counts_plot(listed: str, title: str, vep: Optional[_Vep] = None) -> _Part:
    """
    Render the figure of the kept variants of each listed gene or region.

    :param listed: "gene_symbols" (with a `genes` list) or "regions" (with a
        `regions` list).
    :param title: Title of the figure (no quotes or backslashes).
    :param vep: Transcript and VEP version options, as the filters had them.
    :return: Part.
    """
    vep = vep or _Vep()
    items, noun = (
        ("genes", "gene") if listed == "gene_symbols" else ("regions", "region")
    )
    _, brief = _transcripts_words(
        '"gene"' if listed == "gene_symbols" else None, "that gene", vep
    )
    category = f"the most severe {brief}"
    options = "".join(f", {a}" for a in vep.args())
    return _Part(
        code=_call(
            "figure",
            "plot_variant_counts",
            [
                "ht",
                f'by="{listed}"',
                f"groups={items}",
                *vep.args(),
                f'title="{title}"',
            ],
        ),
        steps=[
            f"plot_variant_counts(ht, by={listed!r}, groups={items}{options}) counts "
            f"the kept variants of each listed {noun} by consequence category "
            f"({category}) in one pass and draws them as bars, longest first, a "
            f"listed {noun} without variants as 0 (the figure). A variant in two "
            f"listed {noun}s counts in both bars."
        ],
        functions=["plot_variant_counts"],
    )


def _check_max_af(max_af: Optional[float]) -> Optional[float]:
    """
    Validate a maximum allele frequency.

    :param max_af: Value or None.
    :return: Value as a float, or None.
    :raises ValueError: If it is not between 0 and 1.
    """
    if max_af is None:
        return None
    max_af = float(max_af)
    if not 0 <= max_af <= 1:
        raise ValueError("max_af must be between 0 and 1")
    return max_af


def _check_data_type(data_type: str, allowed: Sequence[str]) -> str:
    """
    Validate a data type.

    :param data_type: Data type.
    :param allowed: Allowed data types.
    :return: The data type.
    :raises ValueError: If it is not allowed.
    """
    if data_type not in allowed:
        raise ValueError(f"data_type must be {' or '.join(repr(a) for a in allowed)}")
    return data_type


def _join(parts: Sequence[_Part]) -> _Part:
    """
    Concatenate parts.

    :param parts: Parts, in order.
    :return: One part.
    """
    out = _Part()
    for p in parts:
        out.code += p.code
        out.steps += p.steps
        out.applied += p.applied
        out.not_applied += p.not_applied
        out.functions += p.functions
    return out


def gen_anc_groups(data_type: str) -> List[str]:
    """
    Return the genetic ancestry groups of a v4 release table.

    :param data_type: "exomes", "genomes", or "joint".
    :return: Group codes from the release globals.
    """
    tables = load_release_globals()
    if data_type == "joint":
        return tables["joint_v4.1"]["joint_globals"]["gen_anc_groups"]
    return tables[f"{data_type}_v4.1.1"]["gen_anc_groups"]


def _call(target: str, func: str, args: Sequence[str]) -> List[str]:
    """
    Render ``target = func(*args)`` wrapped the way black wraps it.

    :param target: Name assigned to.
    :param func: Function called.
    :param args: Argument source strings.
    :return: Code lines.
    """
    head = f"{target} = {func}("
    one_line = head + ", ".join(args) + ")"
    if len(one_line) <= LINE_LENGTH:
        return [one_line]
    inner = "    " + ", ".join(args)
    if len(inner) <= LINE_LENGTH:
        return [head, inner, ")"]
    return [head, *[f"    {a}," for a in args], ")"]


def _variant_block(
    data_type: str,
    ancestry: bool,
    transcripts: bool,
    many: bool = False,
    persist: bool = False,
    columns: Sequence[str] = (),
) -> Dict[str, List[str]]:
    """
    Render the code and steps for one data type of the variant lookup.

    :param data_type: "exomes", "genomes", or "joint".
    :param ancestry: Whether to add frequencies by genetic ancestry group.
    :param transcripts: Whether to add per-transcript VEP and LOFTEE annotations.
    :param many: Whether to read a list of variants (get_variants) instead of one.
    :param persist: Whether to keep the rows in memory (for a figure as well as the
        answer).
    :param columns: IDs of more columns of this table to show after the usual ones
        (see columns.check_variant_columns).
    :return: Dict with 'code' lines and 'steps'.
    """
    version = release_version(data_type)
    label = {"exomes": "Exomes", "genomes": "Genomes", "joint": "Joint exome + genome"}
    # Per-transcript fields share one argument: the usual ones, then those chosen.
    usual = TRANSCRIPT_FIELDS if transcripts and data_type != "joint" else ()
    entries, extra = select_args(
        data_type,
        list(
            dict.fromkeys(
                [f"vep.transcript_consequences.{f}" for f in usual] + list(columns)
            )
        ),
    )
    if data_type == "joint":
        freq, index, grpmax, fafmax = (
            "ht.joint.freq",
            "ht.joint_globals.freq_index_dict",
            "ht.joint.grpmax",
            "ht.joint.fafmax",
        )
    else:
        freq, index = "ht.freq", "ht.freq_index_dict"
        sub = ".gnomad" if data_type == "exomes" else ""
        grpmax, fafmax = f"ht.grpmax{sub}", f"ht.fafmax{sub}"
    code = [
        f"# {label[data_type]} (gnomAD v{version}).",
        *_call(
            "ht",
            "get_variants" if many else "get_single_variant",
            [
                "variants" if many else "variant",
                f'data_type="{data_type}"',
                f'version="{version}"',
            ],
        ),
        *(PERSIST_FIGURE if persist else []),
        f'adj = {freq}[{index}["adj"]]',
        f'xy = {freq}[{index}["XY_adj"]]',
        *entries,
        f"{data_type} = ht.select(",
        "    AC=adj.AC,",
        "    AN=adj.AN,",
        "    AN_possible=get_possible_allele_number(ht),",
        "    AF=adj.AF,",
        "    homozygote_count=adj.homozygote_count,",
        "    hemizygote_count=hl.if_else(ht.locus.in_autosome_or_par(), 0, "
        "hl.or_else(xy.AC, 0)),",
    ]
    if data_type == "joint":
        code += [
            "    exomes_filters=ht.exomes.filters,",
            "    genomes_filters=ht.genomes.filters,",
        ]
    else:
        code += ["    filters=ht.filters,"]
    code += [
        f"    grpmax_AF={grpmax}.AF,",
        f"    grpmax_gen_anc={grpmax}.gen_anc,",
        f"    faf95_grpmax={fafmax}.faf95_max,",
        f"    faf95_grpmax_gen_anc={fafmax}.faf95_max_gen_anc,",
    ]
    if data_type == "joint":
        stats = "ht.freq_comparison_stats"
        code += [
            f"    cmh_p_value={stats}.cochran_mantel_haenszel_test.p_value,",
            f"    stat_union_p_value={stats}.stat_union.p_value,",
            "    region_flags=ht.region_flags,",
        ]
    else:
        code += [
            "    region_flags=ht.region_flags,",
            "    most_severe_consequence=ht.vep.most_severe_consequence,",
            "    rsid=ht.rsid,",
        ]
    code += [*arg_lines(extra), ")"]

    where = (
        f"gnomAD v{version} {data_type} sites table"
        if data_type != "joint"
        else f"gnomAD v{version} joint (exome + genome) sites table"
    )
    steps = [
        (
            f"get_variants(variants, data_type={data_type!r}, version={version!r}) "
            f"reads the {where} from the public bucket and keeps the rows whose locus "
            "and alleles match a listed variant; listed variants not in the table "
            "have no row."
            if many
            else f"get_single_variant(variant, data_type={data_type!r}, "
            f"version={version!r}) reads the {where} from the public bucket and keeps "
            "the one row whose locus and alleles match the variant."
        ),
        *([PERSIST_FIGURE_STEP] if persist else []),
    ]
    if data_type == "joint":
        steps += [
            "The joint table nests its frequencies in ht.joint and has its own index "
            "dict, ht.joint_globals.freq_index_dict; adj is the combined "
            "high-quality exome + genome frequency.",
            "exomes_filters / genomes_filters are each data type's QC filters (the "
            "joint table has none of its own; missing when the variant is not in "
            "that data type); cmh_p_value and stat_union_p_value "
            "test whether exome and genome frequencies differ.",
        ]
    else:
        steps += [
            f"{freq}[{index}['adj']] picks the adj frequencies (AC, AN, AF, "
            "homozygote count).",
        ]
    steps += [
        "get_possible_allele_number(ht) is the AN the site would have if every "
        "sample were called (from the table's sample counts); AN / AN_possible is "
        "the share of alleles called, and below 50% the site is poorly covered.",
        "hemizygote_count is the XY adj AC outside autosomes and pseudoautosomal "
        "regions, and 0 there (the browser's definition; the table has no "
        "hemizygote field).",
        f"{grpmax} is the AF of the genetic ancestry group with the highest AF; "
        f"{fafmax}.faf95_max is the filtering allele frequency (FAF95) of the group "
        "with the highest FAF, the value to use for frequency-based filtering."
        + (
            " Exomes nest both under 'gnomad' (all exomes; 'non_ukb' is the "
            "non-UK Biobank subset)."
            if data_type == "exomes"
            else ""
        ),
    ]
    if transcripts and data_type != "joint":
        steps.append(
            "transcript_consequences lists VEP 105 consequences per transcript "
            "(Ensembl and RefSeq), with LOFTEE calls (lof HC/LC), MANE Select, "
            "and HGVS."
        )
    if ancestry:
        groups = ", ".join(f'"{g}"' for g in gen_anc_groups(data_type))
        code += [f"gen_ancs = [{groups}]"]
        if data_type == "joint":
            code += [
                f"index = {index}",
                *_call(
                    f"{data_type}_by_ancestry",
                    "ht.select",
                    ['**{g: ht.joint.freq[index[f"{g}_adj"]] for g in gen_ancs}'],
                ),
            ]
            steps.append(
                "joint_by_ancestry picks each genetic ancestry group's adj "
                "frequencies with the joint index dict (the toolbox's callstats "
                "functions need a top-level freq, which the joint table lacks)."
            )
        else:
            code += _call(
                f"{data_type}_by_ancestry",
                "get_ancestry_callstats",
                ["gen_ancs", "ht=ht"],
            )
            steps.append(
                "get_ancestry_callstats(gen_ancs, ht=ht) selects the adj AC, AF, AN, "
                f"and homozygote count of each {data_type} genetic ancestry group "
                "from the same row."
            )
    return {"code": code, "steps": steps}


def _per_transcript(column: str) -> bool:
    """Whether a column ID is a field of each VEP transcript consequence."""
    return column.startswith(
        ("vep.transcript_consequences.", "vep115.transcript_consequences.")
    )


def _variant_columns(
    data_types: Sequence[str], columns: Optional[Sequence[str]]
) -> Tuple[Dict[str, List[str]], List[str], List[str]]:
    """
    Share the columns chosen for a variant lookup among the tables it reads.

    Per-transcript VEP fields are shown once, from the first of exomes and genomes
    read (their VEP annotations are the same), as the transcripts option is.

    :param data_types: Tables read, in order.
    :param columns: Column IDs, or None for none.
    :return: Each table's columns, the steps that name them, and the caveats.
    """
    ids = check_variant_columns(data_types, columns) if columns else []
    if not ids:
        return {dt: [] for dt in data_types}, [], []
    found = variant_column_tables(data_types, ids)
    vep_from = next((d for d in data_types if d != "joint"), None)
    own = {
        dt: [
            i
            for i in ids
            if dt in found[i] and (dt == vep_from or not _per_transcript(i))
        ]
        for dt in data_types
    }
    words: Dict[str, List[str]] = {}
    for dt in data_types:
        if own[dt]:
            words.setdefault(column_words(dt, own[dt]), []).append(dt)
    steps = [
        "ht.select also keeps the chosen columns, after the usual ones, in each "
        "table that has them: "
        + "; and ".join(f"from {_and(dts)}, {w}" for w, dts in words.items())
        + "."
    ]
    caveats = []
    # Per-transcript fields are left to the caveat below.
    partial: Dict[Tuple[str, ...], List[str]] = {}
    for i in ids:
        if len(found[i]) < len(data_types) and not _per_transcript(i):
            partial.setdefault(found[i], []).append(i)
    if partial:
        caveats.append(
            "Each table shows only the chosen columns it has: "
            + "; ".join(
                f"{', '.join(i)} only in {_and(list(t))}" for t, i in partial.items()
            )
            + "."
        )
    if any(_per_transcript(i) for i in ids) and vep_from:
        caveats.append(
            f"Per-transcript VEP fields are shown once, from {vep_from}: exomes and "
            "genomes have the same VEP annotations."
        )
    return own, steps, caveats


def lookup_variant(
    variant: str,
    data_types: Sequence[str] = DATA_TYPES,
    ancestry: bool = False,
    transcripts: bool = False,
    plot: bool = False,
    columns: Optional[Sequence[str]] = None,
) -> Recipe:
    """
    Build the toolbox code for a single-variant lookup.

    :param variant: GRCh38 variant ID, e.g. "1-55051215-G-GA".
    :param data_types: Any of "exomes", "genomes", "joint". Default is all three.
    :param ancestry: Whether to add frequencies by genetic ancestry group.
    :param transcripts: Whether to add per-transcript VEP and LOFTEE annotations.
    :param plot: Whether to add a figure of the AF in each genetic ancestry group
        (plot_frequencies_by_group).
    :param columns: More columns to show, by ID (see
        columns.describe_variant_columns), e.g. ["in_silico_predictors.cadd.phred",
        "freq[nfe_adj]"], in each table that has them; per-transcript VEP fields
        once. Default is none.
    :return: Recipe.
    """
    variant_id = normalize_variant(variant)
    data_types = [d for d in DATA_TYPES if d in set(data_types)]
    if not data_types:
        raise ValueError(f"data_types must include one of {DATA_TYPES}")
    functions = ["get_single_variant", "get_possible_allele_number"]
    if ancestry and data_types != ["joint"]:
        functions.append("get_ancestry_callstats")
    if plot:
        functions += ["get_frequencies_by_group", "plot_frequencies_by_group"]
    own, column_steps, column_caveats = _variant_columns(data_types, columns)
    lines = _imports(functions, hail=True) + ["", f'variant = "{variant_id}"', ""]
    # VEP is the same in exomes and genomes, so transcripts are shown once.
    vep_from = next((d for d in data_types if d != "joint"), None)
    steps = []
    outputs = []
    for dt in data_types:
        block = _variant_block(
            dt,
            ancestry,
            transcripts and dt == vep_from,
            persist=plot,
            columns=own[dt],
        )
        lines += block["code"]
        if plot:
            lines += _call(f"{dt}_groups", "get_frequencies_by_group", ["ht=ht"])
        lines += [""]
        # A step that is the same for each table is said once.
        steps += [s for s in block["steps"] if s not in steps]
        outputs.append(dt)
        if ancestry:
            outputs.append(f"{dt}_by_ancestry")
    if plot:
        groups = ", ".join(f'"{dt}": {dt}_groups' for dt in data_types)
        lines += _call("figure", "plot_frequencies_by_group", [f"{{{groups}}}"])
        lines += [""]
        steps.append(
            "get_frequencies_by_group(ht=ht) turns each data type's row into one row "
            "per genetic ancestry group (adj AC, AN, AF), and "
            "plot_frequencies_by_group draws each group's AF on a log scale, one "
            "marker per data type (the figure)."
        )
    # Always keyed by data type, so the answer has the same shape for any selection.
    if len(outputs) == 1:
        lines.append(f'result = {{"{outputs[0]}": {outputs[0]}}}')
    else:
        lines += ["result = {", *[f'    "{o}": {o},' for o in outputs], "}"]
    return Recipe(
        name="lookup_variant",
        query={
            "variant": variant_id,
            "data_types": data_types,
            "ancestry": ancestry,
            "transcripts": transcripts,
            "plot": plot,
            "columns": check_variant_columns(data_types, columns) if columns else None,
        },
        code="\n".join(lines) + "\n",
        steps=steps + column_steps,
        filters_applied=[f"Variant: locus and alleles equal {variant_id}.", ADJ],
        filters_not_applied=[
            NO_PASS,
            "Raw (all-genotype) counts are not shown.",
        ],
        caveats=[
            "Joint frequencies are gnomAD v4.1; exome and genome frequencies are "
            "v4.1.1.",
            "Use faf95_grpmax, not AF, for ACMG BA1/BS1-style frequency filtering.",
            *column_caveats,
        ],
        if_empty=[
            "0 rows for a data type means the variant is not in that table: not "
            "observed, not called there, a different build (v4 is GRCh38), or an "
            "unnormalized ID. Check AN for coverage.",
        ],
    )


def _loftee_part(
    gene_arg: str,
    shown: str,
    transcript: str,
    genes: str,
    vep: _Vep,
    version: str,
) -> _Part:
    """
    Render the LOFTEE high-confidence filter of a gene's or a gene list's variants.

    :param gene_arg: The gene_symbol argument in the code, e.g. '"PCSK9"' or "genes".
    :param shown: The argument in the step text, e.g. "'PCSK9'" or "genes".
    :param transcript: Which transcripts, e.g. "an Ensembl PCSK9 transcript".
    :param genes: The gene(s) in the filter text, e.g. "the gene".
    :param vep: Transcript and VEP version options: require HC in the MANE Select
        or canonical transcript, and read VEP 115.
    :param version: Release version.
    :return: Part.
    """
    extra = "".join(f", {a}" for a in vep.args())
    notes = ([vep.transcript] if vep.transcript else []) + (
        ["VEP 115"] if vep.use_latest else []
    )
    return _Part(
        code=_call(
            "ht",
            "filter_to_high_confidence_loftee",
            [f"gene_symbol={gene_arg}", *vep.args(), f'version="{version}"', "ht=ht"],
        ),
        steps=[
            f"filter_to_high_confidence_loftee(gene_symbol={shown}{extra}) keeps "
            f"variants that LOFTEE calls high-confidence pLoF in {transcript}"
            + (f" that is {vep.transcript}" if vep.transcript else "")
            + (" (VEP 115)" if vep.use_latest else "")
            + f", and trims {vep.root}.transcript_consequences to those transcripts."
        ],
        applied=[
            f"LOFTEE: HC in an Ensembl transcript of {genes}"
            + (f" ({', '.join(notes)})." if notes else ".")
        ],
        not_applied=["LOFTEE flags (e.g. SINGLE_EXON) do not exclude variants."],
        functions=["filter_to_high_confidence_loftee"],
    )


def _loftee_caveats(chosen: List[str], lof_hc: bool) -> List[str]:
    """
    Say which asked-for variants the LOFTEE HC filter removes.

    filter_to_high_confidence_loftee keeps only high-confidence pLoF variants, so
    with another consequence category (or none, which keeps every consequence) it
    removes every variant of those.

    :param chosen: Consequence categories asked for, e.g. ["plof", "missense"].
    :param lof_hc: Whether the LOFTEE HC filter is applied.
    :return: Caveats, empty if pLoF is the only category or there is no HC filter.
    """
    others = [CATEGORY_NAMES[c] for c in chosen if c != "plof"]
    if not lof_hc or (chosen and not others):
        return []
    what = f"the {_and(others)}" if others else "all non-pLoF"
    return [
        f"LOFTEE HC keeps only high-confidence pLoF variants, so it removes {what} "
        "variants asked for: ask without lof_hc to keep them."
    ]


def _vep_caveats(vep: _Vep) -> List[str]:
    """
    Explain what the transcript and VEP version options change.

    :param vep: Transcript and VEP version options.
    :return: Caveats.
    """
    caveats = []
    if vep.transcript:
        caveats.append(
            f"Only Ensembl {vep.transcript} transcripts give consequences: a variant "
            f"whose only consequences are in other transcripts (or a gene without a "
            f"{vep.transcript} transcript) is left out."
        )
    if vep.use_latest:
        caveats.append(
            "VEP 115 (GENCODE v49) is newer than the toolbox's default, VEP 105 "
            "(GENCODE v39): transcripts, MANE Select versions, gene models, and "
            "LOFTEE calls can differ between them."
        )
    return caveats


def gene_variants(
    gene: str,
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    lof_hc: bool = False,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: str = "exomes",
    vep_version: Union[str, int] = "105",
    columns: Optional[Sequence[str]] = None,
    group_by: Optional[Union[str, Sequence[str]]] = None,
    aggregates: Optional[Sequence[str]] = None,
    plot: bool = False,
) -> Recipe:
    """
    Build the toolbox code that lists a gene's variants with optional filters.

    :param gene: GENCODE gene symbol.
    :param plof: Keep pLoF variants.
    :param missense: Keep missense / inframe indel variants.
    :param synonymous: Keep synonymous variants.
    :param other: Keep all other consequences.
    :param lof_hc: Keep only LOFTEE high-confidence pLoF variants in the gene.
    :param mane_select_only: Only Ensembl MANE Select transcripts give the
        consequence category and the LOFTEE calls; with no category and no lof_hc, keep the variants
        with any consequence in one.
    :param canonical_only: The same, with Ensembl canonical transcripts.
    :param max_af: Keep variants with adj AF <= max_af.
    :param pass_only: Keep only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no VEP).
    :param vep_version: "105" (VEP 105, GENCODE v39: the toolbox's default) or
        "115" (VEP 115, GENCODE v49), for the consequences, LOFTEE, and the gene model.
    :param columns: Columns to show, by ID (see columns.describe_columns), e.g.
        ["freq[adj]", "in_silico_predictors.cadd.phred"]. Default: adj AC, AN, AF,
        homozygote count, filters, and most severe consequence.
    :param group_by: Column ID(s) to group the variants by and count them, e.g.
        ["vep.most_severe_consequence", "filters"]; not with columns.
    :param aggregates: Aggregations of each group, or of all the variants without
        group_by, each "NAME:COLUMN", e.g. ["sum:freq[adj].AF",
        "mean:in_silico_predictors.cadd.phred"]; not with columns.
    :param plot: Whether to add a figure of the kept variants along the gene
        (plot_variants).
    :return: Recipe.
    """
    gene = check_gene(gene)
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    vep = _check_vep(mane_select_only, canonical_only, vep_version)
    max_af = _check_max_af(max_af)
    version = release_version(data_type)
    categories = {
        "plof": plof,
        "missense": missense,
        "synonymous": synonymous,
        "other": other,
    }
    chosen = [c for c, on in categories.items() if on]
    locate = _locate(
        gene,
        [f'data_type="{data_type}"', f'version="{version}"'],
        "variants",
        f"reads the gnomAD v{version} {data_type} sites table and ",
        vep.use_latest,
    )
    loftee = (
        _loftee_part(
            f'"{gene}"',
            repr(gene),
            f"an Ensembl {gene} transcript",
            "the gene",
            vep,
            version,
        )
        if lof_hc
        else _Part()
    )
    body = _join(
        [
            locate,
            _consequence_filter(
                chosen,
                pass_only,
                data_type,
                f'"{gene}"',
                gene,
                vep,
                any_consequence=bool(vep.transcript) and not lof_hc,
            ),
            loftee,
            _max_af_filter(max_af, data_type),
            (
                _variants_plot(f"{gene} ({data_type} v{version})", gene=gene, vep=vep)
                if plot
                else _Part()
            ),
        ]
    )
    out, out_caveats, shape = _output(
        data_type,
        columns,
        VARIANT_ROWS_STEP.format(vep=" (VEP 115)" if vep.use_latest else ""),
        group_by,
        aggregates,
        loftee_trimmed=lof_hc,
        vep=vep,
    )
    lines = _imports(body.functions, hail=True) + ["", *body.code, *out.code]
    return Recipe(
        name="gene_variants",
        query={
            "gene": gene,
            "categories": chosen,
            "lof_hc": lof_hc,
            **vep.query(),
            "max_af": max_af,
            "pass_only": pass_only,
            "data_type": data_type,
            "plot": plot,
            **shape,
        },
        code="\n".join(lines) + "\n",
        steps=body.steps + out.steps,
        filters_applied=body.applied + [ADJ],
        filters_not_applied=body.not_applied,
        caveats=[
            f"Only {data_type} (v{version}); the other data type is not checked. A "
            "variant can PASS in one data type and fail in the other.",
            "UTR and intronic variants of coding genes are outside the gene list.",
            "These counts are not the constraint observed counts (rare PASS exome "
            "SNVs only; see gene_constraint).",
            *_loftee_caveats(chosen, lof_hc),
            *_vep_caveats(vep),
            *out_caveats,
        ],
    )


def region_variants(
    region: str,
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: str = "exomes",
    vep_version: Union[str, int] = "105",
    columns: Optional[Sequence[str]] = None,
    group_by: Optional[Union[str, Sequence[str]]] = None,
    aggregates: Optional[Sequence[str]] = None,
    plot: bool = False,
) -> Recipe:
    """
    Build the toolbox code that lists the variants in a region with optional filters.

    :param region: GRCh38 region, both ends included, e.g. "1-55039447-55064852".
    :param plof: Keep pLoF variants.
    :param missense: Keep missense / inframe indel variants.
    :param synonymous: Keep synonymous variants.
    :param other: Keep all other consequences.
    :param mane_select_only: Only Ensembl MANE Select transcripts give the
        consequence category; with no category, keep the variants
        with any consequence in one.
    :param canonical_only: The same, with Ensembl canonical transcripts.
    :param max_af: Keep variants with adj AF <= max_af.
    :param pass_only: Keep only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no VEP).
    :param vep_version: "105" (VEP 105, GENCODE v39: the toolbox's default) or
        "115" (VEP 115, GENCODE v49), for the consequences.
    :param columns: Columns to show, by ID (see columns.describe_columns), e.g.
        ["freq[adj]", "in_silico_predictors.cadd.phred"]. Default: adj AC, AN, AF,
        homozygote count, filters, and most severe consequence.
    :param group_by: Column ID(s) to group the variants by and count them, e.g.
        ["vep.most_severe_consequence", "filters"]; not with columns.
    :param aggregates: Aggregations of each group, or of all the variants without
        group_by, each "NAME:COLUMN", e.g. ["sum:freq[adj].AF",
        "mean:in_silico_predictors.cadd.phred"]; not with columns.
    :param plot: Whether to add a figure of the kept variants across the region
        (plot_variants).
    :return: Recipe.
    """
    contig, start, end = normalize_region(region)
    region = f"{contig}:{start}-{end}"
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    vep = _check_vep(mane_select_only, canonical_only, vep_version)
    max_af = _check_max_af(max_af)
    version = release_version(data_type)
    categories = {
        "plof": plof,
        "missense": missense,
        "synonymous": synonymous,
        "other": other,
    }
    chosen = [c for c, on in categories.items() if on]
    body = _join(
        [
            _locate(
                region,
                [f'data_type="{data_type}"', f'version="{version}"'],
                "variants",
                f"reads the gnomAD v{version} {data_type} sites table and ",
            ),
            _consequence_filter(
                chosen,
                pass_only,
                data_type,
                vep=vep,
                any_consequence=bool(vep.transcript),
            ),
            _max_af_filter(max_af, data_type),
            (
                _variants_plot(
                    f"{region} ({data_type} v{version})", region=region, vep=vep
                )
                if plot
                else _Part()
            ),
        ]
    )
    out, out_caveats, shape = _output(
        data_type,
        columns,
        VARIANT_ROWS_STEP.format(vep=" (VEP 115)" if vep.use_latest else ""),
        group_by,
        aggregates,
        vep=vep,
    )
    lines = _imports(body.functions, hail=True) + ["", *body.code, *out.code]
    return Recipe(
        name="region_variants",
        query={
            "region": region,
            "categories": chosen,
            **vep.query(),
            "max_af": max_af,
            "pass_only": pass_only,
            "data_type": data_type,
            "plot": plot,
            **shape,
        },
        code="\n".join(lines) + "\n",
        steps=body.steps + out.steps,
        filters_applied=body.applied + [ADJ],
        filters_not_applied=body.not_applied,
        caveats=[
            f"Only {data_type} (v{version}); the other data type is not checked. A "
            "variant can PASS in one data type and fail in the other.",
            "Exome calls are sparse outside the capture targets; check AN (or the "
            "Coverage questions) before reading a missing variant as absent.",
            *_vep_caveats(vep),
            *out_caveats,
        ],
    )


def gene_constraint(
    gene: str, columns: Optional[Sequence[str]] = None, plot: bool = False
) -> Recipe:
    """
    Build the toolbox code for a gene's constraint metrics.

    :param gene: GENCODE gene symbol.
    :param columns: Columns of the constraint table to show, by ID (see
        columns.describe_columns), e.g. ["lof.oe_ci.upper", "mis.z_score"]. Default:
        LOEUF and its percentile, pLI, pLoF and missense obs/exp/oe, missense and
        synonymous Z, synonymous oe, and constraint_flags.
    :param plot: Whether to add a figure of the o/e ratios and their CIs
        (plot_gene_constraint).
    :return: Recipe.
    """
    gene = check_gene(gene)
    version = release_version("exomes")
    constraint = VARIANT_DATA[version]["dataset_versions"]["constraint"]
    out, _, _ = _output("constraint", columns, None)
    functions = ["get_gene_constraint"] + (["plot_gene_constraint"] if plot else [])
    code = "\n".join(
        [
            *_imports(functions),
            "",
            *_constraint_note(version, constraint),
            *_call("ht", "get_gene_constraint", [f'"{gene}"', f'version="{version}"']),
            *(PERSIST_FIGURE + ["figure = plot_gene_constraint(ht)"] if plot else []),
            *out.code,
        ]
    )
    plot_steps = (
        [
            PERSIST_FIGURE_STEP,
            "plot_gene_constraint(ht) draws the synonymous, missense, and pLoF "
            "obs/exp with their 95% CIs, and LOEUF (the figure).",
        ]
        if plot
        else []
    )
    return Recipe(
        name="gene_constraint",
        query={
            "gene": gene,
            "columns": check_columns("constraint", columns) if columns else None,
            "plot": plot,
        },
        code=code + "\n",
        steps=[
            f"get_gene_constraint({gene!r}, version={version!r}) reads the gnomAD "
            f"v{constraint} constraint table (the constraint release paired with "
            f"v{version}) and keeps {gene}'s Ensembl MANE Select and canonical "
            "transcript rows (usually one row with both flags).",
            "LOEUF is lof.oe_ci.upper (lower = more constrained; < 0.45 if a cutoff "
            "is needed), pLI is lof.pLI, missense Z is mis.z_score, and obs/exp/oe "
            "are the observed and expected counts and their ratio.",
            *plot_steps,
            *out.steps,
        ],
        filters_applied=[
            f"Gene symbol equals {gene}.",
            "Ensembl MANE Select or canonical transcripts only.",
        ],
        filters_not_applied=["Other transcripts of the gene are not shown."],
        caveats=[
            "Constraint observed counts are rare (AF < 0.1%) PASS exome SNVs in the "
            "transcript (pLoF: LOFTEE HC); they do not match gene variant lists.",
            "Do not interpret constraint for transcripts with constraint_flags.",
        ],
        if_empty=[
            "0 rows: the symbol is not a GENCODE v39 gene symbol in the table (check "
            "aliases).",
        ],
    )


def lookup_variants(
    variants: Sequence[str],
    data_types: Sequence[str] = DATA_TYPES,
    ancestry: bool = False,
    transcripts: bool = False,
    plot: bool = False,
    columns: Optional[Sequence[str]] = None,
) -> Recipe:
    """
    Build the toolbox code that looks up a list of variants.

    :param variants: GRCh38 variant IDs, e.g. ["1-55051215-G-GA", "1-55039870-G-A"].
    :param data_types: Any of "exomes", "genomes", "joint". Default is all three.
    :param ancestry: Whether to add frequencies by genetic ancestry group.
    :param transcripts: Whether to add per-transcript VEP and LOFTEE annotations.
    :param plot: Whether to add a figure of each variant's AF, one marker per data
        type (plot_variant_frequencies); up to 40 variants.
    :param columns: More columns to show, by ID (see lookup_variant).
    :return: Recipe.
    """
    ids = _check_list(variants, normalize_variant, "variants", MAX_VARIANTS)
    data_types = [d for d in DATA_TYPES if d in set(data_types)]
    if not data_types:
        raise ValueError(f"data_types must include one of {DATA_TYPES}")
    if plot and len(ids) > MAX_VARIANT_ROWS:
        raise ValueError(
            f"plot draws up to {MAX_VARIANT_ROWS} variants, one row each, and "
            f"{len(ids):,} are listed; list fewer, or leave plot off"
        )
    functions = ["get_variants", "get_possible_allele_number"]
    if ancestry and data_types != ["joint"]:
        functions.append("get_ancestry_callstats")
    if plot:
        functions.append("plot_variant_frequencies")
    own, column_steps, column_caveats = _variant_columns(data_types, columns)
    lines = _imports(functions, hail=True) + [
        "",
        *_list_lines("variants", ids),
        "",
    ]
    vep_from = next((d for d in data_types if d != "joint"), None)
    steps = []
    outputs = []
    for dt in data_types:
        block = _variant_block(
            dt,
            ancestry,
            transcripts and dt == vep_from,
            many=True,
            persist=plot,
            columns=own[dt],
        )
        lines += block["code"] + [""]
        # A step that is the same for each table is said once.
        steps += [s for s in block["steps"] if s not in steps]
        outputs.append(dt)
        if ancestry:
            outputs.append(f"{dt}_by_ancestry")
    if plot:
        tables = ", ".join(f'"{dt}": {dt}' for dt in data_types)
        lines += _call("figure", "plot_variant_frequencies", [f"{{{tables}}}"])
        lines += [""]
        steps.append(
            "plot_variant_frequencies draws each listed variant's adj AF on a log "
            "scale, one row per variant in genome order and one marker per data type "
            "(the figure); a variant not in a table has no marker for it."
        )
    if len(outputs) == 1:
        lines.append(f'result = {{"{outputs[0]}": {outputs[0]}}}')
    else:
        lines += ["result = {", *[f'    "{o}": {o},' for o in outputs], "}"]
    return Recipe(
        name="lookup_variants",
        query={
            "variants": ids,
            "data_types": data_types,
            "ancestry": ancestry,
            "transcripts": transcripts,
            "plot": plot,
            "columns": check_variant_columns(data_types, columns) if columns else None,
        },
        code="\n".join(lines) + "\n",
        steps=steps + column_steps,
        filters_applied=[
            f"Variants: locus and alleles equal one of the {len(ids):,} listed.",
            ADJ,
        ],
        filters_not_applied=[
            "No PASS filter: listed variants are returned even if they fail QC; "
            "their filters are shown (empty = PASS).",
            "Raw (all-genotype) counts are not shown.",
        ],
        caveats=[
            "Joint frequencies are gnomAD v4.1; exome and genome frequencies are "
            "v4.1.1.",
            "A listed variant with no row in a table is not in that table: not "
            "observed, not called there, a different build (v4 is GRCh38), or an "
            "unnormalized ID. Check AN for coverage.",
            "Use faf95_grpmax, not AF, for ACMG BA1/BS1-style frequency filtering.",
            *column_caveats,
        ],
    )


def _overlap_caveat(listed: str, where: str, shape: Dict[str, Any]) -> str:
    """
    Say how a variant in two listed genes or regions counts in a list's answer.

    :param listed: "gene_symbols" or "regions".
    :param where: e.g. "two listed genes".
    :param shape: The normalized columns, group_by, and aggregates (see _output).
    :return: Caveat.
    """
    if listed in (shape["group_by"] or []):
        return f"A variant in {where} counts for each."
    if shape["group_by"] or shape["aggregates"]:
        return f"A variant in {where} counts once."
    return f"A variant in {where} is one row, with both in {listed}."


def gene_list_variants(
    genes: Sequence[str],
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    lof_hc: bool = False,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: str = "exomes",
    vep_version: Union[str, int] = "105",
    columns: Optional[Sequence[str]] = None,
    group_by: Optional[Union[str, Sequence[str]]] = None,
    aggregates: Optional[Sequence[str]] = None,
    plot: bool = False,
) -> Recipe:
    """
    Build the toolbox code that lists the variants of several genes.

    :param genes: GENCODE gene symbols.
    :param plof: Keep pLoF variants.
    :param missense: Keep missense / inframe indel variants.
    :param synonymous: Keep synonymous variants.
    :param other: Keep all other consequences.
    :param lof_hc: Keep only LOFTEE high-confidence pLoF variants in the genes.
    :param mane_select_only: Only Ensembl MANE Select transcripts give the
        consequence category and the LOFTEE calls; with no category and no lof_hc, keep the variants
        with any consequence in one.
    :param canonical_only: The same, with Ensembl canonical transcripts.
    :param max_af: Keep variants with adj AF <= max_af.
    :param pass_only: Keep only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no VEP).
    :param vep_version: "105" (VEP 105, GENCODE v39: the toolbox's default) or
        "115" (VEP 115, GENCODE v49), for the consequences, LOFTEE, and the gene models.
    :param columns: Columns to show, by ID (see columns.describe_columns), besides
        gene_symbols. Default: adj AC, AN, AF, homozygote count, filters, and most
        severe consequence.
    :param group_by: Column ID(s) to group the variants by and count them;
        "gene_symbols" counts per listed gene. Not with columns.
    :param aggregates: Aggregations of each group, or of all the variants without
        group_by, each "NAME:COLUMN", e.g. ["sum:freq[adj].AF"]; not with columns.
    :param plot: Whether to add a figure of each gene's variant count by
        consequence category (plot_variant_counts).
    :return: Recipe.
    """
    genes = _check_list(genes, check_gene, "genes", MAX_GENES)
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    vep = _check_vep(mane_select_only, canonical_only, vep_version)
    max_af = _check_max_af(max_af)
    version = release_version(data_type)
    categories = {
        "plof": plof,
        "missense": missense,
        "synonymous": synonymous,
        "other": other,
    }
    chosen = [c for c, on in categories.items() if on]
    latest = ["use_latest=True"] if vep.use_latest else []
    locate = _Part(
        code=_call(
            "ht",
            "filter_by_gene_symbols",
            ["genes", *latest, f'data_type="{data_type}"', f'version="{version}"'],
        ),
        steps=[
            "filter_by_gene_symbols(genes"
            + (", use_latest=True" if vep.use_latest else "")
            + f") reads the gnomAD v{version} {data_type} sites table and keeps, for "
            "each listed gene, the variants in its GENCODE"
            + (" v49" if vep.use_latest else "")
            + " interval that lie in or within 75 bp of its coding exons (else UTR, "
            "else exons), as the browser gene pages do; gene_symbols names the "
            "listed genes each variant is in."
        ],
        applied=[
            f"Genes: in or within 75 bp of the CDS (else UTR, else exons) of one of "
            f"the {len(genes):,} listed genes"
            + (", in GENCODE v49." if vep.use_latest else ".")
        ],
        functions=["filter_by_gene_symbols"],
    )
    loftee = (
        _loftee_part(
            "genes",
            "genes",
            "an Ensembl transcript of a listed gene",
            "a listed gene",
            vep,
            version,
        )
        if lof_hc
        else _Part()
    )
    body = _join(
        [
            locate,
            _consequence_filter(
                chosen,
                pass_only,
                data_type,
                "genes",
                "the listed genes",
                vep,
                any_consequence=bool(vep.transcript) and not lof_hc,
            ),
            loftee,
            _max_af_filter(max_af, data_type),
            (
                _counts_plot(
                    "gene_symbols", f"Variants per gene ({data_type} v{version})", vep
                )
                if plot
                else _Part()
            ),
        ]
    )
    out, out_caveats, shape = _output(
        data_type,
        columns,
        "The result has one row per variant with gene_symbols (the listed genes it "
        "is in), its adj AC, AN, AF, homozygote count, filters, and most severe "
        "consequence" + (" (VEP 115)" if vep.use_latest else "") + "; n_rows is the "
        "count.",
        group_by,
        aggregates,
        loftee_trimmed=lof_hc,
        listed="gene_symbols",
        vep=vep,
    )
    lines = _imports(body.functions, hail=True) + [
        "",
        *_list_lines("genes", genes),
        "",
        *body.code,
        *out.code,
    ]
    return Recipe(
        name="gene_list_variants",
        query={
            "genes": genes,
            "categories": chosen,
            "lof_hc": lof_hc,
            **vep.query(),
            "max_af": max_af,
            "pass_only": pass_only,
            "data_type": data_type,
            "plot": plot,
            **shape,
        },
        code="\n".join(lines) + "\n",
        steps=body.steps + out.steps,
        filters_applied=body.applied + [ADJ],
        filters_not_applied=body.not_applied,
        caveats=[
            f"Only {data_type} (v{version}); the other data type is not checked. A "
            "variant can PASS in one data type and fail in the other.",
            "A listed gene with no rows is either not a GENCODE gene symbol or has "
            "no variants passing the filters.",
            _overlap_caveat("gene_symbols", "two listed genes", shape),
            *_loftee_caveats(chosen, lof_hc),
            *_vep_caveats(vep),
            *out_caveats,
        ],
    )


def region_list_variants(
    regions: Sequence[str],
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    mane_select_only: bool = False,
    canonical_only: bool = False,
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: str = "exomes",
    vep_version: Union[str, int] = "105",
    columns: Optional[Sequence[str]] = None,
    group_by: Optional[Union[str, Sequence[str]]] = None,
    aggregates: Optional[Sequence[str]] = None,
    plot: bool = False,
) -> Recipe:
    """
    Build the toolbox code that lists the variants in several regions.

    :param regions: GRCh38 regions, both ends included, e.g. ["1-55039447-55064852"].
    :param plof: Keep pLoF variants.
    :param missense: Keep missense / inframe indel variants.
    :param synonymous: Keep synonymous variants.
    :param other: Keep all other consequences.
    :param mane_select_only: Only Ensembl MANE Select transcripts give the
        consequence category; with no category, keep the variants
        with any consequence in one.
    :param canonical_only: The same, with Ensembl canonical transcripts.
    :param max_af: Keep variants with adj AF <= max_af.
    :param pass_only: Keep only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no VEP).
    :param vep_version: "105" (VEP 105, GENCODE v39: the toolbox's default) or
        "115" (VEP 115, GENCODE v49), for the consequences.
    :param columns: Columns to show, by ID (see columns.describe_columns).
    :param group_by: Column ID(s) to group the variants by and count them;
        "regions" counts per listed region. Not with columns.
    :param aggregates: Aggregations of each group, or of all the variants without
        group_by, each "NAME:COLUMN", e.g. ["sum:freq[adj].AF"]; not with columns.
    :param plot: Whether to add a figure of each region's variant count by
        consequence category (plot_variant_counts).
    :return: Recipe.
    """
    spans = _check_list(regions, normalize_region, "regions", MAX_REGIONS)
    total = sum(end - start + 1 for _, start, end in spans)
    if total > MAX_REGIONS_BP:
        raise ValueError(
            f"The regions span {total:,} bp; lists of regions are limited to "
            f"{MAX_REGIONS_BP:,} bp here"
        )
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    vep = _check_vep(mane_select_only, canonical_only, vep_version)
    max_af = _check_max_af(max_af)
    version = release_version(data_type)
    categories = {
        "plof": plof,
        "missense": missense,
        "synonymous": synonymous,
        "other": other,
    }
    chosen = [c for c, on in categories.items() if on]
    listed = [f"{contig}:{start}-{end}" for contig, start, end in spans]
    locate = _Part(
        code=_call(
            "ht",
            "filter_by_regions",
            ["regions", f'data_type="{data_type}"', f'version="{version}"'],
        ),
        steps=[
            f"filter_by_regions(regions) reads the gnomAD v{version} {data_type} "
            f"sites table and keeps variants in any of the {len(spans):,} regions "
            "(both ends included); regions names the listed regions each variant is "
            "in."
        ],
        applied=[
            f"Regions: {len(spans):,} listed (GRCh38, both ends included; "
            f"{total:,} bp in all)."
        ],
        functions=["filter_by_regions"],
    )
    body = _join(
        [
            locate,
            _consequence_filter(
                chosen,
                pass_only,
                data_type,
                vep=vep,
                any_consequence=bool(vep.transcript),
            ),
            _max_af_filter(max_af, data_type),
            (
                _counts_plot(
                    "regions", f"Variants per region ({data_type} v{version})", vep
                )
                if plot
                else _Part()
            ),
        ]
    )
    out, out_caveats, shape = _output(
        data_type,
        columns,
        "The result has one row per variant with regions (the listed regions it is "
        "in), its adj AC, AN, AF, homozygote count, filters, and most severe "
        "consequence" + (" (VEP 115)" if vep.use_latest else "") + "; n_rows is the "
        "count.",
        group_by,
        aggregates,
        listed="regions",
        vep=vep,
    )
    lines = _imports(body.functions, hail=True) + [
        "",
        *_list_lines("regions", listed),
        "",
        *body.code,
        *out.code,
    ]
    return Recipe(
        name="region_list_variants",
        query={
            "regions": listed,
            "categories": chosen,
            **vep.query(),
            "max_af": max_af,
            "pass_only": pass_only,
            "data_type": data_type,
            "plot": plot,
            **shape,
        },
        code="\n".join(lines) + "\n",
        steps=body.steps + out.steps,
        filters_applied=body.applied + [ADJ],
        filters_not_applied=body.not_applied,
        caveats=[
            f"Only {data_type} (v{version}); the other data type is not checked. A "
            "variant can PASS in one data type and fail in the other.",
            _overlap_caveat("regions", "overlapping regions", shape),
            "Exome calls are sparse outside the capture targets; check AN (or the "
            "Coverage questions) before reading a missing variant as absent.",
            *_vep_caveats(vep),
            *out_caveats,
        ],
    )


def gene_list_constraint(
    genes: Sequence[str], columns: Optional[Sequence[str]] = None, plot: bool = False
) -> Recipe:
    """
    Build the toolbox code for the constraint metrics of several genes.

    :param genes: GENCODE gene symbols.
    :param columns: Columns of the constraint table to show, by ID (see
        columns.describe_columns). Default: as gene_constraint.
    :param plot: Whether to add a figure of the o/e ratios and their CIs
        (plot_gene_constraint; past 40 transcripts, pLoF o/e ranked by LOEUF).
    :return: Recipe.
    """
    genes = _check_list(genes, check_gene, "genes", MAX_CONSTRAINT_GENES)
    version = release_version("exomes")
    constraint = VARIANT_DATA[version]["dataset_versions"]["constraint"]
    out, _, _ = _output("constraint", columns, None)
    functions = ["get_gene_constraint"] + (["plot_gene_constraint"] if plot else [])
    code = "\n".join(
        [
            *_imports(functions),
            "",
            *_list_lines("genes", genes),
            "",
            *_constraint_note(version, constraint),
            *_call("ht", "get_gene_constraint", ["genes", f'version="{version}"']),
            *(PERSIST_FIGURE + ["figure = plot_gene_constraint(ht)"] if plot else []),
            *out.code,
        ]
    )
    plot_steps = (
        [
            PERSIST_FIGURE_STEP,
            "plot_gene_constraint(ht) draws each transcript's synonymous, missense, "
            f"and pLoF obs/exp with their 95% CIs while there are {MAX_FOREST_ROWS} "
            "or fewer; more, each transcript's pLoF o/e and CI ranked by LOEUF, most "
            "constrained first (the figure).",
        ]
        if plot
        else []
    )
    return Recipe(
        name="gene_list_constraint",
        query={
            "genes": genes,
            "columns": check_columns("constraint", columns) if columns else None,
            "plot": plot,
        },
        code=code + "\n",
        steps=[
            f"get_gene_constraint(genes, version={version!r}) reads the gnomAD "
            f"v{constraint} constraint table (the constraint release paired with "
            f"v{version}) and keeps each listed gene's Ensembl MANE Select and "
            "canonical transcript rows (usually one row per gene, with both flags).",
            "LOEUF is lof.oe_ci.upper (lower = more constrained; < 0.45 if a cutoff "
            "is needed), pLI is lof.pLI, missense Z is mis.z_score, and obs/exp/oe "
            "are the observed and expected counts and their ratio.",
            *plot_steps,
            *out.steps,
        ],
        filters_applied=[
            f"Gene symbol equals one of the {len(genes):,} listed.",
            "Ensembl MANE Select or canonical transcripts only.",
        ],
        filters_not_applied=["Other transcripts of the genes are not shown."],
        caveats=[
            "Constraint observed counts are rare (AF < 0.1%) PASS exome SNVs in the "
            "transcript (pLoF: LOFTEE HC); they do not match gene variant lists.",
            "Do not interpret constraint for transcripts with constraint_flags.",
            "A listed gene with no row is not a GENCODE v39 gene symbol in the table "
            "(check aliases and case).",
        ],
    )


def constraint_plofs(gene: str) -> Recipe:
    """
    Build the toolbox code that lists the pLoF variants a gene's constraint counts.

    :param gene: GENCODE gene symbol.
    :return: Recipe.
    """
    gene = check_gene(gene)
    version = release_version("exomes")
    constraint = VARIANT_DATA[version]["dataset_versions"]["constraint"]
    info = CONSTRAINT_DATA[constraint]
    cov_field, cov_cutoff = info["exome_coverage_field"], info["exome_coverage_cutoff"]
    if cov_field == "AN_percent":
        an = VARIANT_DATA[version]["dataset_versions"]["all_sites_an"]
        coverage = (
            f"at least {cov_cutoff}% of the possible alleles called at the site "
            f"(AN_percent, from the v{an} all sites allele number table)"
        )
    else:
        coverage = f"exome {cov_field} coverage >= {cov_cutoff}"
    lines = [
        *_imports(["get_observed_plofs_for_gene_constraint"]),
        "",
        *_constraint_note(version, constraint),
        *_call(
            "ht",
            "get_observed_plofs_for_gene_constraint",
            [f'"{gene}"', f'version="{version}"'],
        ),
        'adj = ht.freq[ht.freq_index_dict["adj"]]',
        "tc = ht.vep.transcript_consequences",
        "result = ht.select(",
        "    AC=adj.AC,",
        "    AN=adj.AN,",
        "    AF=adj.AF,",
        "    exome_coverage=ht.exome_coverage,",
        "    transcript_id=tc.transcript_id,",
        "    hgvsc=tc.hgvsc,",
        "    hgvsp=tc.hgvsp,",
        "    lof_flags=tc.lof_flags,",
        ")",
    ]
    return Recipe(
        name="constraint_plofs",
        query={"gene": gene},
        code="\n".join(lines) + "\n",
        steps=[
            f"get_observed_plofs_for_gene_constraint({gene!r}, version={version!r}) "
            f"reads the gnomAD v{version} exomes sites table and keeps the variants "
            f"that gnomAD constraint v{constraint} counts as observed pLoFs in "
            f"{gene}: PASS SNVs with adj AF <= {info['af_cutoff']}, {coverage}, "
            "that LOFTEE calls high-confidence in the gene's Ensembl canonical "
            "transcript. "
            "It trims vep.transcript_consequences to those transcripts.",
            "The result has one row per variant with its adj AC, AN, AF, the exome "
            "coverage value it was filtered on, and the HGVS and LOFTEE flags of that "
            "transcript.",
        ],
        filters_applied=[
            f"Gene: {gene}'s Ensembl canonical transcript, LOFTEE HC.",
            "QC: PASS in exomes (empty filters).",
            "SNVs only.",
            f"Frequency: adj AF in exomes <= {info['af_cutoff']}.",
            f"Coverage: {coverage}.",
            ADJ,
        ],
        filters_not_applied=[
            "LOFTEE flags (e.g. SINGLE_EXON) do not exclude variants.",
            "Indels and genome-only variants are not counted.",
        ],
        caveats=[
            "The number of rows should equal lof_obs in Constraint > Gene metrics "
            "for the canonical transcript (checked for DRD2, PCSK9, SCN2A, MYH7, and "
            "DMD).",
            "This is not the gene's full pLoF list; use Variants > In a gene for "
            "that.",
        ],
    )


def age_distribution(
    variant: str,
    data_types: Sequence[str] = ("exomes", "genomes"),
    plot: bool = False,
) -> Recipe:
    """
    Build the toolbox code for the ages of a variant's carriers.

    :param variant: GRCh38 variant ID, e.g. "1-55051215-G-GA".
    :param data_types: "exomes", "genomes", or both. Default is both.
    :param plot: Whether to add a figure of the carriers in each age bin against
        those expected from all samples' ages (plot_age_distribution).
    :return: Recipe.
    """
    variant_id = normalize_variant(variant)
    data_types = [d for d in ("exomes", "genomes") if d in set(data_types)]
    if not data_types:
        raise ValueError("data_types must include 'exomes' or 'genomes'")
    functions = ["get_age_distribution"] + (["plot_age_distribution"] if plot else [])
    lines = [*_imports(functions), "", f'variant = "{variant_id}"']
    steps = []
    for dt in data_types:
        version = release_version(dt)
        lines += _call(
            dt,
            "get_age_distribution",
            ["variant", f'data_type="{dt}"', f'version="{version}"'],
        )
        steps.append(
            f"get_age_distribution(variant, data_type={dt!r}, version={version!r}) "
            f"reads the gnomAD v{version} {dt} sites table, keeps the variant's row, "
            "and selects histograms.age_hists as age_distributions."
        )
    if plot:
        tables = ", ".join(f'"{dt}": {dt}' for dt in data_types)
        versions = sorted({release_version(dt) for dt in data_types})
        title = (
            f"Ages of {_shown(variant_id)} carriers (gnomAD v{', v'.join(versions)})"
        )
        lines += [
            "# Keep the rows in memory, so the figure and the answer read them once.",
            *[f'{dt} = {dt}.persist("MEMORY_ONLY")' for dt in data_types],
            *_call(
                "figure", "plot_age_distribution", [f"{{{tables}}}", f'title="{title}"']
            ),
        ]
        steps += [
            '.persist("MEMORY_ONLY") keeps each row in memory, so it is read from the '
            "bucket once for both the figure and the answer.",
            "plot_age_distribution draws, for each data type, the carriers in each "
            "age bin (heterozygous, with homozygous stacked on top) and a line for "
            "how many each bin would have if carriers' ages were spread like all "
            "samples' ages, from the table's age_distribution global (the figure).",
        ]
    if len(data_types) == 1:
        lines.append(f'result = {{"{data_types[0]}": {data_types[0]}}}')
    else:
        lines += ["result = {", *[f'    "{d}": {d},' for d in data_types], "}"]
    steps.append(
        "age_hist_het and age_hist_hom count the heterozygous and homozygous "
        "carriers by age: bin_edges are the bin boundaries in years, bin_freq the "
        "carriers in each bin, and n_smaller / n_larger the carriers younger than "
        "the first edge and older than the last."
    )
    return Recipe(
        name="age_distribution",
        query={"variant": variant_id, "data_types": data_types, "plot": plot},
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=[
            f"Variant: locus and alleles equal {variant_id}.",
            "Carriers are counted from high-quality (adj) genotypes.",
        ],
        filters_not_applied=[
            "No PASS filter: carriers are counted even if the variant fails QC, and "
            "this answer does not show its filters (Variant › Frequencies and "
            "annotations does)."
        ],
        caveats=[
            "Age is known for only some samples, so the carriers counted here are "
            "fewer than the allele count.",
        ],
        if_empty=["0 rows for a data type means the variant is not in that table."],
    )


def freq_bin_counts(
    where: str,
    af_cutoffs: Sequence[float] = (0.0001, 0.001, 0.01),
    singletons: bool = True,
    doubletons: bool = True,
    pass_only: bool = True,
    data_type: str = "exomes",
    plot: bool = False,
) -> Recipe:
    """
    Build the toolbox code that counts a gene's or region's variants by frequency.

    :param where: Gene symbol or GRCh38 region.
    :param af_cutoffs: Allele frequency bin edges, each between 0 and 1.
    :param singletons: Count singletons (AC = 1) in their own bin.
    :param doubletons: Count doubletons (AC = 2) in their own bin.
    :param pass_only: Count only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no top-level freq).
    :param plot: Whether to add a figure of the count in each bin
        (plot_variant_count_by_freq_bin).
    :return: Recipe.
    """
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    cutoffs = sorted({float(c) for c in af_cutoffs})
    if not 1 <= len(cutoffs) <= 8 or not all(0 < c < 1 for c in cutoffs):
        raise ValueError("af_cutoffs must be 1 to 8 numbers between 0 and 1")
    version = release_version(data_type)
    kind, value = gene_or_region(where)
    locate = _locate(
        where,
        [f'data_type="{data_type}"', f'version="{version}"'],
        "variants",
        f"reads the gnomAD v{version} {data_type} sites table and ",
    )
    functions = locate.functions + ["get_variant_count_by_freq_bin"]
    bins = [
        f"af_cutoffs={cutoffs!r}",
        f"singletons={singletons}",
        f"doubletons={doubletons}",
    ]
    lines = [
        *_imports(functions + (["plot_variant_count_by_freq_bin"] if plot else [])),
        "",
        *locate.code,
        *_call(
            "result",
            "get_variant_count_by_freq_bin",
            [*bins, f"pass_only={pass_only}", "ht=ht"],
        ),
    ]
    plot_steps = []
    if plot:
        qc = ", PASS" if pass_only else ""
        title = f"{value} variants by frequency ({data_type} v{version}{qc})"
        lines += _call(
            "figure",
            "plot_variant_count_by_freq_bin",
            ["result", *bins, f'title="{title}"'],
        )
        plot_steps.append(
            "plot_variant_count_by_freq_bin draws the number of variants in each "
            "bin as a bar, rarest first; given the same cutoffs, it draws the bins "
            "without variants as 0 (the figure). It reads nothing more."
        )
    ac_bins = (
        ["AC0"]
        + (["singletons"] if singletons else [])
        + (["doubletons"] if doubletons else [])
    )
    return Recipe(
        name="freq_bin_counts",
        query={
            kind: value,
            "af_cutoffs": cutoffs,
            "singletons": singletons,
            "doubletons": doubletons,
            "pass_only": pass_only,
            "data_type": data_type,
            "plot": plot,
        },
        code="\n".join(lines) + "\n",
        steps=locate.steps
        + [
            "get_variant_count_by_freq_bin(..., ht=ht) "
            + ("keeps variants that pass QC and " if pass_only else "")
            + "puts each variant in the first bin it fits, by its adj AC and AF: "
            f"{', '.join(ac_bins)} (by AC), then AF below each cutoff in turn "
            f"({', '.join(repr(c) for c in cutoffs)}), and the rest above the last "
            "cutoff. It returns the number of variants in each bin.",
            "AC0 variants have no allele in high-quality (adj) genotypes; they were "
            "seen only in low-quality genotypes.",
            *plot_steps,
        ],
        filters_applied=locate.applied
        + ([f"QC: PASS in {data_type} (empty filters)."] if pass_only else [])
        + [ADJ],
        filters_not_applied=(
            [] if pass_only else ["No PASS filter: variants failing QC are counted."]
        )
        + ["No consequence filter: every variant in the gene or region is counted."],
        caveats=[
            f"Only {data_type} (v{version}).",
            "Each bin is a range of adj AC or AF: 'AF 0.01% to below 0.1%' includes "
            "0.01%; 'AC 3 or more and AF below 0.01%' comes after the doubletons; "
            "the last bin, e.g. 'AF 1.0% or more', starts at the last cutoff. A "
            "downloaded table also has each bin's toolbox name (e.g. '0.01% - "
            "0.1%').",
            "Bins with no variants are left out of the table"
            + (", and drawn at 0 in the figure." if plot else "."),
        ],
    )


PEXT_EXAMPLE = "1-55039870-G-A"


def variant_pext(variant: str, tissues: bool = True, plot: bool = False) -> Recipe:
    """
    Build the toolbox code for a variant's annotation-level pext score.

    :param variant: GRCh38 SNV ID, e.g. "1-55039870-G-A" (pext has no indels).
    :param tissues: Whether to add the pext score of each GTEx tissue.
    :param plot: Whether to add a figure of the score in each GTEx tissue
        (plot_pext_by_tissue).
    :return: Recipe.
    :raises ValueError: If the variant is not an SNV.
    """
    variant_id = normalize_variant(variant)
    _, _, ref, alt = variant_id.split("-")
    if len(ref) != 1 or len(alt) != 1:
        raise ValueError(
            f"pext scores single-nucleotide variants only, and {variant.strip()!r} "
            "is an indel (the annotation-level table has no indels). Try "
            f"{PEXT_EXAMPLE}, a stop-gain in PCSK9."
        )
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    functions = ["get_pext_for_variant"] + (["plot_pext_by_tissue"] if plot else [])
    lines = [
        *_imports(functions, hail=tissues),
        "",
        *_call("ht", "get_pext_for_variant", [f'"{variant_id}"', f'version="{pext}"']),
    ]
    if plot:
        title = f"{_shown(variant_id)} pext by tissue ({pext})"
        lines += [
            *PERSIST_FIGURE,
            *_call("figure", "plot_pext_by_tissue", ["ht", f'title="{title}"']),
        ]
    fields = ["gene_symbol", "most_severe_consequence", "lof", "lof_flags"]
    if tissues:
        lines += [
            "tissues = hl.eval(ht.tissues)",
            "result = ht.select(",
            *[f'    "{f}",' for f in fields + ["exp_prop_mean"]],
            "    **{t: ht[t].expression_proportion for t in tissues},",
            ")",
        ]
    else:
        lines += _call(
            "result", "ht.select", [f'"{f}"' for f in fields + ["exp_prop_mean"]]
        )
    steps = [
        f"get_pext_for_variant({variant_id!r}, version={pext!r}) reads the pext "
        f"{pext} annotation-level table and keeps the variant's rows (one per gene).",
        "exp_prop_mean is the variant's pext score: the expression of the "
        "transcripts on which it has this consequence, as a proportion of the gene's "
        "expression, averaged over the GTEx tissues in exp_prop_mean_tissues (from "
        "0, not expressed, to 1).",
    ]
    if plot:
        steps += [
            PERSIST_FIGURE_STEP,
            "plot_pext_by_tissue(ht) draws the variant's score in each GTEx tissue "
            "(expression_proportion), highest first, with a dashed line at "
            "exp_prop_mean; tissues left out of that mean are grey, and a tissue "
            "where the gene is not expressed (NaN) is drawn at 0 (the figure).",
        ]
    if tissues:
        steps.append(
            "Each tissue column is that tissue's expression_proportion; the tissue "
            "names come from the table's tissues global."
        )
    caveats = [
        "pext is from GTEx expression; a low score suggests the variant hits "
        "exons little used in the tissues measured, which may not include the "
        "tissue relevant to a disease.",
    ]
    if plot:
        caveats.append(
            "With the figure, a variant without a row stops with that error, since "
            "there is nothing to draw."
        )
    return Recipe(
        name="variant_pext",
        query={"variant": variant_id, "tissues": tissues, "plot": plot},
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=[f"Variant: locus and alleles equal {variant_id}."],
        filters_not_applied=[
            "No QC or frequency filter (pext is not about gnomAD calls)."
        ],
        caveats=caveats,
        if_empty=[
            "The annotation-level table scores the possible single-nucleotide "
            "variants in the coding exons of genes; an SNV outside them has no "
            "row, so it returns 0 rows."
        ],
    )


def region_pext(where: str, plot: bool = False) -> Recipe:
    """
    Build the toolbox code for base-level pext scores across a gene or region.

    :param where: Gene symbol or GRCh38 region.
    :param plot: Whether to add a figure of the score at each base (plot_pext).
    :return: Recipe.
    """
    kind, value = gene_or_region(where)
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    locate = _locate(where, ["ht=ht"], "bases", "")
    functions = ["get_gnomad_release"] + locate.functions
    lines = [
        *_imports(functions + (["plot_pext"] if plot else []), hail=True),
        "",
        *_call(
            "ht",
            "get_gnomad_release",
            ['dataset="pext"', 'data_type="base_level"', f'version="{pext}"'],
        ),
        *locate.code,
    ]
    steps = [
        f"get_gnomad_release(dataset='pext', data_type='base_level', version={pext!r}) "
        f"reads the pext {pext} base-level table: for each base of each gene's "
        "exons, the expression of the transcripts that include it, as a proportion "
        "of the gene's expression (exp_prop_mean, averaged over GTEx tissues).",
        *locate.steps,
    ]
    applied = list(locate.applied)
    if kind == "gene":
        symbol = value.upper()
        lines.append(f'ht = ht.filter(ht.gene_symbol.upper() == "{symbol}")')
        steps.append(
            f"ht.filter(ht.gene_symbol.upper() == {symbol!r}) drops rows of other "
            "genes that overlap the same bases."
        )
        applied.append(f"Rows of {value} only.")
    lines += [
        "# exp_prop_mean is NaN where the gene is not expressed; make it missing,",
        "# which the aggregations skip.",
        "ht = ht.select(",
        '    "gene_symbol",',
        "    exp_prop_mean=hl.or_missing(~hl.is_nan(ht.exp_prop_mean), ht.exp_prop_mean),",
        ")",
        *(PERSIST_ALL if plot else PERSIST),
        *(
            _call(
                "figure",
                "plot_pext",
                [
                    "ht",
                    f'{kind}="{value}"',
                    f'title="{value} (pext {pext}, mean over GTEx tissues)"',
                ],
            )
            if plot
            else []
        ),
        "summary = ht.aggregate(",
        "    hl.struct(",
        *_requested_bases(kind, value),
        "        bases=hl.agg.count(),",
        "        bases_without_score=hl.agg.count_where(hl.is_missing(ht.exp_prop_mean)),",
        "        genes=hl.agg.collect_as_set(ht.gene_symbol),",
        "        min_exp_prop_mean=hl.agg.min(ht.exp_prop_mean),",
        "        mean_exp_prop_mean=hl.agg.mean(ht.exp_prop_mean),",
        "        max_exp_prop_mean=hl.agg.max(ht.exp_prop_mean),",
        "    )",
        ")",
        'result = {"summary": summary, "bases": ht}',
    ]
    steps += [
        "ht.select keeps the gene and score; a NaN score (the gene is not expressed) "
        "becomes missing, so the summary skips it.",
        'ht.persist("MEMORY_ONLY") keeps these rows in memory, so they are read from '
        "the bucket once for "
        + ("the figure, " if plot else "both ")
        + "the summary"
        + ("," if plot else "")
        + " and the list of bases.",
        *(
            [
                "plot_pext draws exp_prop_mean at each base"
                + (
                    f" along {value}'s coding exons, introns shortened,"
                    if kind == "gene"
                    else " across the region, to scale, one line per gene,"
                )
                + " with the bases where the gene is not expressed (missing here) "
                "at 0, as the browser draws them (the figure)."
            ]
            if plot
            else []
        ),
        "summary gives the lowest, mean, and highest exp_prop_mean over the bases "
        f"with a score. {_bases_text(kind)} bases lists each base's score.",
    ]
    return Recipe(
        name="region_pext",
        query={kind: value, "plot": plot},
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=applied,
        filters_not_applied=["Per-tissue scores are not shown (use Your code)."],
        caveats=[
            "The browser draws these scores as the pext track of the gene page.",
            "Bases with no row in the pext table (e.g. outside the gene's transcripts) "
            "have no score.",
        ],
    )


def _shown(variant_id: str) -> str:
    """
    Write a normalized variant ID as the browser does, e.g. "1-55051215-G-GA".

    :param variant_id: Variant ID from normalize_variant, e.g. "chr1-55051215-G-GA".
    :return: The ID without "chr".
    """
    return variant_id[3:] if variant_id.startswith("chr") else variant_id


def _requested_bases(kind: str, value: str) -> List[str]:
    """
    Render the summary field with the number of bases a region asks for.

    :param kind: "gene" or "region".
    :param value: Gene symbol, or region "chr1:100-200".
    :return: Code lines; none for a gene, whose bases depend on its exons.
    """
    if kind != "region":
        return []
    start, end = (int(x) for x in value.split(":")[1].split("-"))
    return [f"        bases_requested={end - start + 1},"]


def _bases_text(kind: str) -> str:
    """
    Describe which bases a summary counts.

    :param kind: "gene" or "region".
    :return: Sentence.
    """
    return (
        "bases counts the bases with a row (bases_requested is the region's length; "
        "bases with no row have no data)."
        if kind == "region"
        else "bases counts the bases with a row, in or within 75 bp of the gene's "
        "coding exons."
    )


def region_coverage(
    where: str, data_type: str = "exomes", plot: bool = False
) -> Recipe:
    """
    Build the toolbox code for read depth across a gene or region.

    :param where: Gene symbol or GRCh38 region.
    :param data_type: "exomes" or "genomes".
    :param plot: Whether to add a figure of the mean depth along the bases
        (plot_coverage).
    :return: Recipe.
    """
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    variant_version = release_version(data_type)
    version = VARIANT_DATA[variant_version]["dataset_versions"]["coverage"][data_type]
    kind, value = gene_or_region(where)
    locate = _locate(where, ["ht=ht"], "bases", "")
    figure_args = ["ht", f'{kind}="{value}"']
    figure_args.append(f'title="{value} ({data_type} coverage v{version})"')
    lines = [
        *_imports(
            ["get_gnomad_release"]
            + locate.functions
            + (["plot_coverage"] if plot else []),
            hail=True,
        ),
        "",
        *_call(
            "ht",
            "get_gnomad_release",
            ['dataset="coverage"', f'data_type="{data_type}"', f'version="{version}"'],
        ),
        *locate.code,
        *(PERSIST_ALL if plot else PERSIST),
        *(_call("figure", "plot_coverage", figure_args) if plot else []),
        "summary = ht.aggregate(",
        "    hl.struct(",
        *_requested_bases(kind, value),
        "        bases=hl.agg.count(),",
        "        mean_depth=hl.agg.mean(ht.mean),",
        "        median_depth=hl.median(hl.agg.collect(ht.median_approx)),",
        "        mean_fraction_over_10=hl.agg.mean(ht.over_10),",
        "        mean_fraction_over_20=hl.agg.mean(ht.over_20),",
        "        mean_fraction_over_30=hl.agg.mean(ht.over_30),",
        "    )",
        ")",
        'result = {"summary": summary, "bases": ht}',
    ]
    return Recipe(
        name="region_coverage",
        query={kind: value, "data_type": data_type, "plot": plot},
        code="\n".join(lines) + "\n",
        steps=[
            f"get_gnomad_release(dataset='coverage', data_type={data_type!r}, "
            f"version={version!r}) reads the gnomAD v{version} {data_type} coverage "
            "table (the one paired with the "
            f"v{variant_version} release): per base, the mean and approximate median "
            "read depth over samples, and over_N, the fraction of samples with a "
            "depth of at least N.",
            *locate.steps,
            'ht.persist("MEMORY_ONLY") keeps these rows in memory, so they are read '
            "from the bucket once for "
            + ("the figure, the summary," if plot else "both the summary")
            + " and the list of bases.",
            "summary describes the bases: mean_depth is the mean of the per-base mean "
            "depth, median_depth the median of the per-base median depth, and "
            "mean_fraction_over_N the mean of over_N (the average fraction of "
            f"samples with at least N reads). {_bases_text(kind)} bases lists each "
            "base.",
            *(
                [
                    "plot_coverage draws the mean depth at each base"
                    + (
                        f" along {value}'s exons, introns shortened,"
                        if kind == "gene"
                        else " across the region, to scale,"
                    )
                    + " shading bases below 20 reads (the figure)."
                ]
                if plot
                else []
            ),
        ],
        filters_applied=locate.applied,
        filters_not_applied=["No sample or genotype filter (all samples' reads)."],
        caveats=[
            f"Coverage is v{version}, the coverage release the toolbox pairs with "
            f"v{variant_version}"
            + (
                " (71,702 genomes; the v4.1.1 genome release has 76,215)."
                if data_type == "genomes"
                else "."
            ),
            f"Constraint v{_constraint_version()} uses the percent of possible alleles "
            "called (Coverage > Allele number), not read depth.",
        ],
    )


def region_allele_number(where: str, data_type: str = "exomes") -> Recipe:
    """
    Build the toolbox code for the allele number at every base of a gene or region.

    :param where: Gene symbol or GRCh38 region.
    :param data_type: "exomes" or "genomes".
    :return: Recipe.
    """
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    variant_version = release_version(data_type)
    version = VARIANT_DATA[variant_version]["dataset_versions"]["all_sites_an"]
    kind, value = gene_or_region(where)
    locate = _locate(where, ["ht=ht"], "bases", "")
    flags = (
        [
            "outside_broad_capture_region",
            "outside_ukb_capture_region",
            "outside_broad_calling_region",
            "outside_ukb_calling_region",
        ]
        if data_type == "exomes"
        else []
    )
    lines = [
        *_imports(
            ["annotate_an_percent", "get_gnomad_release"] + locate.functions, hail=True
        ),
        "",
        *_call(
            "ht",
            "get_gnomad_release",
            [
                'dataset="all_sites_an"',
                f'data_type="{data_type}"',
                f'version="{version}"',
            ],
        ),
        *locate.code,
        "ht = annotate_an_percent(ht)",
        "strata = hl.eval(ht.strata_meta)",
        'adj = strata.index({"group": "adj"})',
        'xx = strata.index({"group": "adj", "sex": "XX"})',
        'xy = strata.index({"group": "adj", "sex": "XY"})',
        "ht = ht.select(",
        "    AN=ht.AN[adj],",
        "    AN_XX=ht.AN[xx],",
        "    AN_XY=ht.AN[xy],",
        "    AN_percent=ht.AN_percent,",
        *[f"    {f}=ht.{f}," for f in flags],
        ")",
        *PERSIST,
        "summary = ht.aggregate(",
        "    hl.struct(",
        *_requested_bases(kind, value),
        "        bases=hl.agg.count(),",
        "        mean_AN=hl.agg.mean(ht.AN),",
        "        mean_AN_percent=hl.agg.mean(ht.AN_percent),",
        "        median_AN_percent=hl.median(hl.agg.collect(ht.AN_percent)),",
        "        fraction_AN_percent_20_or_more=hl.agg.fraction(ht.AN_percent >= 20),",
        "        fraction_AN_percent_90_or_more=hl.agg.fraction(ht.AN_percent >= 90),",
        "    )",
        ")",
        'result = {"summary": summary, "bases": ht}',
    ]
    steps = [
        f"get_gnomad_release(dataset='all_sites_an', data_type={data_type!r}, "
        f"version={version!r}) reads the gnomAD v{version} {data_type} all sites "
        "allele number table: the allele number (AN, alleles called) at every base, "
        "whether or not a variant was seen there, by sample group (strata_meta).",
        *locate.steps,
        "annotate_an_percent(ht) adds AN_percent: the adj AN as a percent of the "
        "alleles possible at the base (2 per sample; on chrX and chrY outside the "
        "PARs, 2 per XX and 1 per XY sample, or 1 per XY sample).",
        "strata.index(...) finds the adj, XX, and XY groups in strata_meta, and "
        "ht.select keeps their AN"
        + (" and the exome capture and calling region flags." if flags else "."),
        'ht.persist("MEMORY_ONLY") keeps these rows in memory, so they are read from '
        "the bucket once for both the summary and the list of bases.",
        "summary describes the bases: the mean AN and AN_percent, the median "
        "AN_percent, and fraction_AN_percent_20_or_more, the share of bases that "
        f"pass the coverage filter of constraint v{_constraint_version()} "
        f"(AN_percent >= 20). {_bases_text(kind)} bases lists each base.",
    ]
    return Recipe(
        name="region_allele_number",
        query={kind: value, "data_type": data_type},
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=locate.applied + [ADJ],
        filters_not_applied=["No variant filter: every base is listed."],
        caveats=[
            f"Allele numbers are v{version}, the version the toolbox pairs with "
            f"v{variant_version}.",
            "A low AN where you expected a variant means the site is poorly called, "
            "not that the variant is absent.",
        ],
    )


RECIPES = {
    "lookup_variant": lookup_variant,
    "gene_variants": gene_variants,
    "region_variants": region_variants,
    "gene_constraint": gene_constraint,
    "constraint_plofs": constraint_plofs,
    "age_distribution": age_distribution,
    "freq_bin_counts": freq_bin_counts,
    "variant_pext": variant_pext,
    "region_pext": region_pext,
    "region_coverage": region_coverage,
    "region_allele_number": region_allele_number,
    "lookup_variants": lookup_variants,
    "gene_list_variants": gene_list_variants,
    "region_list_variants": region_list_variants,
    "gene_list_constraint": gene_list_constraint,
}


CATEGORY_NAMES = {
    "plof": "pLoF",
    "missense": "missense/inframe",
    "synonymous": "synonymous",
    "other": "other",
}


SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def format_number(x: Optional[float]) -> str:
    """
    Format a number the way the web page shows it.

    Integers get thousands separators. Other numbers get 4 significant digits, or
    3 decimals in scientific notation below 0.0001 (7.087 × 10⁻⁷, as prose writes
    it), and never lose digits before the decimal point (at most one decimal from
    1,000 up).

    :param x: Number, or None.
    :return: Text; "missing" for None.
    """
    if x is None:
        return "missing"
    if float(x).is_integer() and abs(x) < 1e15:
        return f"{int(x):,}"
    if abs(x) < 1e-4:
        mantissa, exponent = f"{x:.3e}".split("e")
        return f"{mantissa}\u00a0×\u00a010{str(int(exponent)).translate(SUPERSCRIPT)}"
    if abs(x) >= 1000:
        return f"{x:,.1f}"
    return f"{float(f'{x:.4g}'):g}"


def _percent(fraction: Optional[float]) -> str:
    """Format a fraction as a percentage with one decimal."""
    return "missing" if fraction is None else f"{fraction * 100:.1f}%"


def _number(x: Optional[float]) -> str:
    """Format a percentage that is already in percent, with one decimal."""
    return "missing" if x is None else f"{x:.1f}"


def _ordinal(n: float) -> str:
    """Write a whole number as an ordinal, e.g. 71 as "71st" and 12 as "12th"."""
    n = int(n)
    suffix = (
        "th" if 11 <= n % 100 <= 13 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    )
    return f"{n}{suffix}"


def _fixed(x: Optional[float]) -> str:
    """Format a score with two decimals, as gnomAD shows LOEUF, pLI, and Z."""
    return "missing" if x is None else f"{x:.2f}"


def _label(data_type: str) -> str:
    """Name a release table, e.g. "exomes v4.1.1"."""
    return f"{data_type} v{release_version(data_type)}"


def _and(items: Sequence[str]) -> str:
    """Join words as English: "a", "a and b", "a, b and c"."""
    items = list(items)
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}"


def _rows(table: Any) -> List[Dict[str, Any]]:
    """Return the rows of a Table result; [] for None (a table not asked for)."""
    if table is None:
        return []
    if not isinstance(table, dict) or "rows" not in table:
        raise TypeError("not a Table result")
    return table["rows"]


def _where(query: Dict[str, Any]) -> str:
    """Return the gene, region, or list a recipe is about."""
    if query.get("genes"):
        n = len(query["genes"])
        return f"{n:,} listed gene{'' if n == 1 else 's'}"
    if query.get("regions"):
        n = len(query["regions"])
        return f"{n:,} listed region{'' if n == 1 else 's'}"
    return query.get("gene") or query.get("region") or ""


def _an_share(row: Dict[str, Any]) -> Optional[float]:
    """
    Return the share of a site's possible alleles that were called.

    :param row: Result row with AN and AN_possible.
    :return: AN / AN_possible, or None without both.
    """
    an, possible = row.get("AN"), row.get("AN_possible")
    if an is None or not possible:
        return None
    return an / possible


def _whole_percent(share: float) -> str:
    """Format a share as a whole percent, e.g. "28%" ("<1%" for a small share)."""
    return "<1%" if 0 < share < 0.005 else f"{share:.0%}"


def _coverage(row: Dict[str, Any]) -> Dict[str, Any]:
    """
    Return the coverage entries of a QC state: AN as a share of the possible AN.

    :param row: Result row with AN and AN_possible.
    :return: Dict with 'an_share' and 'low_coverage' (below LOW_COVERAGE), or empty.
    """
    share = _an_share(row)
    if share is None:
        return {}
    return {"an_share": round(share, 4), "low_coverage": share < LOW_COVERAGE}


def _qc(found: Dict[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
    """
    Return the QC state of a variant in exomes and genomes.

    :param found: Row of the variant in each table it is in.
    :return: List of dicts with 'data_type', 'filters' ("PASS" or the failing filters),
        and 'status' ("pass", "fail", or "absent"), and, for a table read directly,
        'an_share' (AN / possible AN) and 'low_coverage'; see also _list_qc.
    """
    qc: List[Dict[str, Any]] = []
    for dt in ("exomes", "genomes"):
        if dt in found:
            filters = found[dt].get("filters")
        elif "joint" in found:
            filters = found["joint"].get(f"{dt}_filters")
        else:
            continue
        if filters is None:
            qc.append(
                {"data_type": _label(dt), "filters": "absent", "status": "absent"}
            )
        elif filters:
            qc.append(
                {
                    "data_type": _label(dt),
                    "filters": ", ".join(filters),
                    "status": "fail",
                }
            )
        else:
            qc.append({"data_type": _label(dt), "filters": "PASS", "status": "pass"})
        if dt in found:
            qc[-1].update(_coverage(found[dt]))
    return qc


def _list_qc(data_type: str, pass_only: bool) -> List[Dict[str, str]]:
    """
    Return the QC filter of a variant list or count, in the shape of _qc.

    :param data_type: "exomes" or "genomes".
    :param pass_only: Whether only variants that pass QC are kept.
    :return: One dict; 'status' is "pass", or "notapplied" without a PASS filter.
    """
    if pass_only:
        return [
            {"data_type": _label(data_type), "filters": "PASS only", "status": "pass"}
        ]
    return [
        {
            "data_type": _label(data_type),
            "filters": "PASS and failing QC",
            "status": "notapplied",
        }
    ]


def _qc_text(qc: Sequence[Dict[str, str]]) -> str:
    """Describe QC states in words, e.g. "PASS in exomes and genomes"."""
    words = []
    passing = [q["data_type"].split()[0] for q in qc if q["status"] == "pass"]
    if passing:
        words.append(f"PASS in {_and(passing)}")
    for q in qc:
        dt = q["data_type"].split()[0]
        if q["status"] == "fail":
            words.append(f"fails QC in {dt} ({q['filters']})")
        elif q["status"] == "absent":
            words.append(f"not in {dt}")
    return "; ".join(words)


def _summary_lookup_variant(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize a variant lookup: its AF, QC, and grpmax FAF."""
    q = recipe.query
    variant_id = q["variant"]
    found = {
        dt: _rows(result.get(dt))[0] for dt in q["data_types"] if _rows(result.get(dt))
    }
    if not found:
        tables = _and([_label(dt) for dt in q["data_types"]])
        return {
            "text": (
                f"{_shown(variant_id)} is not in {tables}. No row is not AF = 0: check the "
                "variant ID and the allele number at the site."
            ),
            "label": "Variant",
            "value": "Not found",
            "detail": f"0 rows in {tables}",
            "data": tables,
            "variant": variant_id,
        }
    main = next(dt for dt in ("joint", "exomes", "genomes") if dt in found)
    row = found[main]
    af, ac, an = row.get("AF"), row.get("AC"), row.get("AN")
    qc = _qc(found)
    detail = [f"{format_number(row.get('homozygote_count'))} homozygotes"]
    if row.get("hemizygote_count"):
        detail.append(f"{format_number(row['hemizygote_count'])} hemizygotes")
    detail.extend(
        f"{_label(dt)} AF {format_number(r.get('AF'))}"
        for dt, r in found.items()
        if dt != main
    )
    text = (
        f"AF {format_number(af)} ({format_number(ac)} of {format_number(an)} "
        f"alleles) in {_label(main)}"
    )
    if qc:
        text += f"; {_qc_text(qc)}"
    low = [
        f"{dt} (AN {_whole_percent(_an_share(r))} of possible)"
        for dt, r in found.items()
        if _coverage(r).get("low_coverage")
    ]
    if low:
        text += f"; low coverage in {_and(low)}"
    if row.get("faf95_grpmax") is not None:
        faf = (
            f"grpmax FAF95 {format_number(row['faf95_grpmax'])} "
            f"({row.get('faf95_grpmax_gen_anc')})"
        )
        text += f"; {faf}"
    return {
        "text": text + ".",
        "label": "AF",
        "value": format_number(af),
        "detail": " · ".join(detail),
        "data": f"{_label(main)}, adj genotypes",
        "variant": variant_id,
        "af": af,
        "afs": {dt: r.get("AF") for dt, r in found.items() if dt != main},
        "qc": qc,
        **_coverage(row),
    }


def _row_id(row: Dict[str, Any]) -> str:
    """Return the variant ID of a result row, e.g. "chr1-55051215-G-GA"."""
    return "-".join([*str(row["locus"]).split(":"), *row["alleles"]])


def _names(items: Sequence[str], limit: int = 5) -> str:
    """Name a few items, e.g. "A, B, C and 2 more"."""
    shown = list(items[:limit])
    more = len(items) - len(shown)
    return ", ".join(shown) + (f" and {more} more" if more else "")


def _summary_lookup_variants(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize a variant list lookup: how many were found, where, and QC."""
    q = recipe.query
    listed = q["variants"]
    found_any: set = set()
    parts, qc = [], []
    complete = True
    for dt in q["data_types"]:
        table = result[dt]
        rows = table["rows"]
        complete = complete and not table.get("truncated")
        found_any.update(_row_id(r) for r in rows)
        if dt == "joint":
            failing = sum(
                1 for r in rows if r.get("exomes_filters") or r.get("genomes_filters")
            )
        else:
            failing = sum(1 for r in rows if r.get("filters"))
        low = sum(1 for r in rows if _coverage(r).get("low_coverage"))
        n = table["n_rows"]
        # QC is read from the rows returned: when the table was cut, the counts are
        # of the rows shown.
        shown = len(rows) if table.get("truncated") else n
        passing = shown - failing
        parts.append(f"{format_number(n)} in {_label(dt)}")
        qc.append(
            {
                "data_type": _label(dt),
                "filters": (
                    f"{format_number(n)} found · "
                    + (f"of the {format_number(shown)} shown, " if shown < n else "")
                    + f"{format_number(passing)} PASS"
                    + (f" · {format_number(failing)} fail QC" if failing else "")
                    + (f" · {format_number(low)} low coverage" if low else "")
                ),
                "status": "absent" if not n else "mixed" if failing else "pass",
                "n_found": n,
                "n_shown": shown,
                "n_pass": passing,
                "n_fail": failing,
                "n_low_coverage": low,
            }
        )
    missing = [v for v in listed if v not in found_any] if complete else []
    text = (
        f"Found {format_number(len(found_any))} of {format_number(len(listed))} "
        f"listed variants: {_and(parts)}."
    )
    if missing:
        text += f" Not in any table read: {_names(missing)}."
    return {
        "text": text,
        "label": "Found",
        "value": f"{format_number(len(found_any))} of {format_number(len(listed))}",
        "detail": "PASS counts use each table's own filters (joint: exome or genome).",
        "data": ", ".join(_label(dt) for dt in q["data_types"]),
        "qc": qc,
        **_missing("Listed variants not in any table read", missing),
    }


def _missing(label: str, items: List[str]) -> Dict[str, Any]:
    """Return the summary entry naming the listed items an answer did not find."""
    return {"missing": {"label": label, "items": items}} if items else {}


def _missing_listed(
    q: Dict[str, Any], listed: str, rows: List[Dict[str, Any]]
) -> List[str]:
    """
    List the listed genes or regions with no variants.

    :param q: Recipe query, with 'genes' or 'regions'.
    :param listed: "gene_symbols" or "regions" (see LIST_COLUMNS).
    :param rows: Variant rows (with the list column) or counts per gene or region.
    :return: Listed genes or regions with no row (genes compared in upper case, as
        filter_by_gene_symbols matches them).
    """
    one = LIST_COLUMNS[listed]
    seen = set()
    for r in rows:
        if one in r and "n_variants" in r:
            seen.add(str(r[one]).upper())
        for v in r.get(listed) or []:
            seen.add(str(v).upper())
    key = "genes" if listed == "gene_symbols" else "regions"
    return [v for v in q[key] if v.upper() not in seen]


def _summary_variant_list(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize a gene's or region's variant list: the count and its filters."""
    q = recipe.query
    cats = [CATEGORY_NAMES[c] for c in q["categories"]]
    only = (
        " in MANE Select"
        if q.get("mane_select_only")
        else " in canonical" if q.get("canonical_only") else ""
    )
    if cats:
        bits = [", ".join(cats) + only]
    else:
        bits = [f"any consequence{only}" if only else "all consequences"]
    if q.get("lof_hc"):
        bits.append("LOFTEE HC" + only)
    if q.get("vep_version") == "115":
        bits.append("VEP 115")
    bits.append("PASS" if q["pass_only"] else "PASS or failing QC")
    if q["max_af"] is not None:
        bits.append(f"adj AF ≤ {q['max_af']}")
    data = _label(q["data_type"])
    qc = _list_qc(q["data_type"], q["pass_only"])
    if q.get("aggregates") and not q.get("group_by"):
        return _summary_totals(q, result, bits, data, qc)
    missing = []
    listed = "gene_symbols" if q.get("genes") else "regions" if q.get("regions") else ""
    by = q.get("group_by") or []
    # Rows name their listed genes or regions when they are variants or grouped by
    # them; a truncated answer may leave some out.
    if listed and (not by or listed in by) and not result.get("truncated"):
        missing = _missing_listed(q, listed, result["rows"])
    no_variants = (
        _missing(f"Listed {LIST_COLUMNS[listed]}s with no variants", missing)
        if listed
        else {}
    )
    if by:
        out = _summary_grouped(q, result, bits, data, qc)
        if missing:
            out["text"] += f" No variants for {_names(missing)}."
        return {**out, **no_variants}
    n = result["n_rows"]
    noun = "variant" if n == 1 else "variants"
    return {
        "text": (
            f"{format_number(n)} {noun} in {_where(q)} ({data}): {'; '.join(bits)}."
            + (f" No variants for {_names(missing)}." if missing else "")
        ),
        "label": noun.capitalize(),
        "value": format_number(n),
        "data": data,
        "qc": qc,
        **no_variants,
    }


def _group_value(value: Any) -> str:
    """Show a grouping value in words; an empty filters set is PASS."""
    if isinstance(value, list):
        return ", ".join(str(v) for v in value) if value else "PASS"
    if value is None:
        return "missing"
    if isinstance(value, bool):
        return str(value).lower()
    return str(value)


def _aggregate_value(value: Any) -> str:
    """Show an aggregation's result in words, e.g. "0.0012" or "a 3, b 2, c 1, ..."."""
    if isinstance(value, dict):
        counts = sorted(value.items(), key=lambda kv: -(kv[1] or 0))
        shown = ", ".join(f"{k} {format_number(n)}" for k, n in counts[:3])
        return shown + (", ..." if len(counts) > 3 else "") if counts else "none"
    if isinstance(value, bool) or not isinstance(value, (int, float, type(None))):
        return str(value)
    return format_number(value)


def _summary_grouped(
    q: Dict[str, Any],
    result: Any,
    bits: Sequence[str],
    data: str,
    qc: List[Dict[str, str]],
) -> Dict[str, Any]:
    """
    Summarize variant counts grouped by columns: the total and the largest group.

    :param q: Recipe query.
    :param result: Table result, one row per group (its group_by fields first) with
        n_variants and any aggregations, largest first.
    :param bits: The filters, in words.
    :param data: Table name and version.
    :param qc: QC filter, as from _list_qc.
    :return: Summary.
    """
    rows = result["rows"]
    groups = result["n_rows"]
    total = sum(r["n_variants"] for r in rows)
    noun = "variant" if total == 1 else "variants"
    where = f"{_where(q)} ({data}): {'; '.join(bits)}"
    keys = q["group_by"]
    by = _and([LIST_COLUMNS.get(k, k) for k in keys])
    listed = next((LIST_COLUMNS[k] for k in keys if k in LIST_COLUMNS), "")
    if len(keys) == 1:
        values = "value" if groups == 1 else "values"
    else:
        values = "group" if groups == 1 else "groups"
    if not rows:
        text = f"No variants in {where}."
    else:
        top = rows[0]
        fields = list(top)
        value = " / ".join(_group_value(top[k]) for k in fields[: len(keys)])
        computed = fields[fields.index("n_variants") + 1 :]
        first = (
            f"; {computed[0]} = {_aggregate_value(top[computed[0]])}"
            if computed
            else ""
        )
        the = "the largest " if groups > 1 else ""
        largest = (
            f"{the}{value} ({format_number(top['n_variants'])} variants{first})"
            if first
            else f"{the}{value} ({format_number(top['n_variants'])})"
        )
        if result.get("truncated"):
            text = (
                f"{where}. By {by}: {format_number(groups)} {values}; the "
                f"{len(rows)} largest hold {format_number(total)} variants, {largest}."
            )
        elif keys[0] in LIST_COLUMNS and len(keys) == 1:
            n_listed = len(q["genes"] if listed == "gene" else q["regions"])
            text = (
                f"{where}. {groups} of {n_listed} listed {listed}s have variants; "
                f"the most, {value}, has {format_number(top['n_variants'])}{first}."
            )
        elif listed:
            # A variant in two listed genes or regions counts for each.
            text = f"{where}. By {by}: {groups} {values}, {largest}."
        else:
            text = (
                f"{format_number(total)} {noun} in {where}. By {by}: "
                f"{groups} {values}, {largest}."
            )
    plural = "group" if groups == 1 else "groups"
    detail = f"{format_number(groups)} {plural} by {by}"
    if listed:
        detail += f"; a variant in two listed {listed}s counts for each"
    return {
        "text": text,
        "label": "Variants",
        "value": ("≥ " if result.get("truncated") else "") + format_number(total),
        "detail": detail,
        "data": data,
        "qc": qc,
    }


def _summary_totals(
    q: Dict[str, Any],
    result: Any,
    bits: Sequence[str],
    data: str,
    qc: List[Dict[str, str]],
) -> Dict[str, Any]:
    """
    Summarize aggregations over all the variants: the first number is the headline.

    :param q: Recipe query.
    :param result: Dict with n_variants and each aggregation.
    :param bits: The filters, in words.
    :param data: Table name and version.
    :param qc: QC filter, as from _list_qc.
    :return: Summary.
    """
    n = result["n_variants"]
    noun = "variant" if n == 1 else "variants"
    computed = [(k, v) for k, v in result.items() if k != "n_variants"]
    parts = "; ".join(f"{k} = {_aggregate_value(v)}" for k, v in computed)
    numbers = [
        (k, v)
        for k, v in computed
        if v is None or (isinstance(v, (int, float)) and not isinstance(v, bool))
    ]
    label, value = numbers[0] if numbers else ("Variants", n)
    return {
        "text": (
            f"{format_number(n)} {noun} in {_where(q)} ({data}): {'; '.join(bits)}. "
            f"{parts}."
        ),
        "label": label,
        "value": format_number(value),
        "detail": f"over {format_number(n)} {noun}" if numbers else "",
        "data": data,
        "qc": qc,
    }


def _summary_gene_constraint(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize a gene's constraint: LOEUF, pLI, and missense Z."""
    gene = recipe.query["gene"]
    version = release_version("exomes")
    data = f"constraint v{VARIANT_DATA[version]['dataset_versions']['constraint']}"
    rows = _rows(result)
    if not rows:
        return {
            "text": (
                f"{gene} has no row in {data}: it is not a GENCODE v39 gene "
                "symbol there (check aliases and case)."
            ),
            "label": "LOEUF",
            "value": "Not found",
            "detail": "0 rows",
            "data": data,
        }
    row = next((r for r in rows if r.get("mane_select")), rows[0])
    which = "MANE Select" if row.get("mane_select") else "canonical"
    if "loeuf" not in row:
        # Columns were chosen without LOEUF: name the row the answer is about.
        return {
            "text": f"{gene}: {row.get('transcript')} ({which}), {data}.",
            "label": "Transcript",
            "value": str(row.get("transcript")),
            "detail": f"{len(rows)} rows",
            "data": data,
        }
    percentile = row.get("loeuf_percentile")
    rank = f" ({_ordinal(percentile)} percentile)" if percentile is not None else ""
    text = (
        f"{gene}: LOEUF {_fixed(row.get('loeuf'))}{rank}, pLI "
        f"{_fixed(row.get('pli'))}, missense Z {_fixed(row.get('mis_z'))} for "
        f"{row.get('transcript')} ({which}), {data}."
    )
    if row.get("constraint_flags"):
        text += (
            f" Flagged ({', '.join(row['constraint_flags'])}): do not interpret these "
            "metrics."
        )
    return {
        "text": text,
        "label": "LOEUF",
        "value": _fixed(row.get("loeuf")),
        "detail": " · ".join(
            (
                [
                    f"{_ordinal(percentile)} percentile of genes (lower is more constrained)"
                ]
                if percentile is not None
                else []
            )
            + [
                f"pLoF observed {format_number(row.get('lof_obs'))} of "
                f"{format_number(row.get('lof_exp'))} expected"
            ]
        ),
        "data": f"{data}, {row.get('transcript')} ({which})",
        "loeuf": row.get("loeuf"),
        "flagged": bool(row.get("constraint_flags")),
    }


def _summary_gene_list_constraint(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize constraint for a gene list: genes found and the lowest LOEUF."""
    listed = recipe.query["genes"]
    version = release_version("exomes")
    data = f"constraint v{VARIANT_DATA[version]['dataset_versions']['constraint']}"
    rows = _rows(result)
    # One row per gene: MANE Select if there is one, else the canonical row.
    by_gene: Dict[str, Dict[str, Any]] = {}
    for r in rows:
        if r.get("gene") not in by_gene or r.get("mane_select"):
            by_gene[r.get("gene")] = r
    missing = [g for g in listed if g not in by_gene]
    if result.get("truncated"):
        missing = []
    text = (
        f"Constraint for {format_number(len(by_gene))} of "
        f"{format_number(len(listed))} listed genes ({data}, MANE Select or "
        "canonical)."
    )
    scored = [r for r in by_gene.values() if r.get("loeuf") is not None]
    if scored:
        low = min(scored, key=lambda r: r["loeuf"])
        text += f" Lowest LOEUF: {low['gene']} {_fixed(low['loeuf'])}."
    flagged = [g for g, r in by_gene.items() if r.get("constraint_flags")]
    if flagged:
        text += f" Flagged, do not interpret: {_names(flagged)}."
    if missing:
        text += f" No row for {_names(missing)} (check aliases and case)."
    return {
        "text": text,
        "label": "Genes found",
        "value": f"{format_number(len(by_gene))} of {format_number(len(listed))}",
        "detail": f"{format_number(len(rows))} transcript rows",
        "data": data,
        **_missing("Listed genes with no constraint row", missing),
    }


def _summary_constraint_plofs(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize the pLoFs that constraint counts as observed in a gene."""
    gene = recipe.query["gene"]
    version = release_version("exomes")
    constraint = VARIANT_DATA[version]["dataset_versions"]["constraint"]
    n = result["n_rows"]
    return {
        "text": (
            f"{format_number(n)} pLoF variants in {gene} are counted as observed "
            f"(lof_obs) by constraint v{constraint}, from exomes v{version}."
        ),
        "label": "Observed pLoFs",
        "value": format_number(n),
        "detail": (
            "PASS SNVs, LOFTEE HC in the canonical transcript, rare, well covered"
        ),
        "data": f"exomes v{version}, constraint v{constraint}",
    }


def _carriers(hist: Optional[Dict[str, Any]]) -> int:
    """Count the carriers in an age histogram, including those outside its bins."""
    if not hist:
        return 0
    return (
        sum(hist.get("bin_freq") or [])
        + (hist.get("n_smaller") or 0)
        + (hist.get("n_larger") or 0)
    )


def _summary_age_distribution(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize carrier ages: how many carriers have a known age."""
    q = recipe.query
    counts = {}
    for dt in q["data_types"]:
        rows = _rows(result.get(dt))
        if rows:
            hists = rows[0].get("age_distributions") or {}
            counts[dt] = (
                _carriers(hists.get("age_hist_het")),
                _carriers(hists.get("age_hist_hom")),
            )
    tables = _and([_label(dt) for dt in q["data_types"]])
    if not counts:
        return {
            "text": f"{_shown(q['variant'])} is not in {tables}.",
            "label": "Carriers with a known age",
            "value": "Not found",
            "detail": f"0 rows in {tables}",
            "data": tables,
            "variant": q["variant"],
        }
    parts = [
        f"{format_number(het)} heterozygous and {format_number(hom)} homozygous in "
        f"{_label(dt)}"
        for dt, (het, hom) in counts.items()
    ]
    total = sum(het + hom for het, hom in counts.values())
    return {
        "text": (
            f"Carriers of {_shown(q['variant'])} with a known age: {'; '.join(parts)}."
        ),
        "label": "Carriers with a known age",
        "value": format_number(total),
        "data": f"{tables}, adj genotypes",
        "variant": q["variant"],
    }


def bin_label(name: str) -> str:
    """
    Spell out a frequency bin name from get_variant_count_by_freq_bin.

    E.g. "doubletons - 0.01%" is "AC 3 or more and AF below 0.01%".

    :param name: Bin name.
    :return: Label.
    """
    fixed = {
        "AC0": "AC 0 (no high-quality alleles)",
        "singletons": "Singletons (AC 1)",
        "doubletons": "Doubletons (AC 2)",
    }
    if name in fixed:
        return fixed[name]
    if name.startswith(">"):
        return f"AF {name[1:]} or more"
    low, high = name.split(" - ")
    after = {"AC0": "AC 1 or more", "singletons": "AC 2 or more"}
    if low in after or low == "doubletons":
        return f"{after.get(low, 'AC 3 or more')} and AF below {high}"
    return f"AF {low} to below {high}"


def _summary_freq_bin_counts(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize variant counts by frequency bin, in frequency order."""
    q = recipe.query
    bins = [
        {"bin": name, "label": bin_label(name), "count": count}
        for name, count in sorted(
            result.items(), key=lambda kv: _freq_bin_sort_key(kv[0])
        )
    ]
    total = sum(b["count"] for b in bins)
    data = _label(q["data_type"])
    qc = "PASS" if q["pass_only"] else "PASS or failing QC"

    # The bins are in the table under the call: the sentence names the singletons
    # and the common end.
    def counted(n: int) -> str:
        return f"{format_number(n)} ({_whole_percent(n / total) if total else '0%'})"

    parts = [
        f"{counted(b['count'])} are singletons"
        for b in bins[:3]
        if b["bin"] == "singletons"
    ]
    if bins and bins[-1]["bin"].startswith(">"):
        parts.append(f"{counted(bins[-1]['count'])} have {bins[-1]['label']}")
    return {
        "text": (
            f"{format_number(total)} {qc} variants in {_where(q)} ({data}), binned by "
            f"adj AC and AF" + (f": {_and(parts)}." if parts else ".")
        ),
        "label": "Variants",
        "value": format_number(total),
        "detail": "Each variant is in the first bin its adj AC and AF fit",
        "data": data,
        "qc": _list_qc(q["data_type"], q["pass_only"]),
        "bins": bins,
    }


def _summary_variant_pext(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize a variant's pext score."""
    q = recipe.query
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    rows = _rows(result)
    if not rows:
        return {
            "text": (
                f"{_shown(q['variant'])} has no row in pext {pext}: annotation-level pext "
                "covers coding SNVs only."
            ),
            "label": "pext",
            "value": "Not found",
            "detail": "0 rows",
            "data": f"pext {pext}",
            "variant": q["variant"],
        }
    row = rows[0]
    consequence = row.get("most_severe_consequence")
    if row.get("lof"):
        consequence = f"{consequence}, LOFTEE {row['lof']}"
    detail = []
    fixed = {"locus", "alleles", "gene_id", "gene_symbol", "exp_prop_mean"}
    fixed.update(["most_severe_consequence", "lof", "lof_flags"])
    tissues = {
        k: v for k, v in row.items() if k not in fixed and isinstance(v, (int, float))
    }
    if tissues:
        top = max(tissues, key=tissues.get)
        zero = sum(1 for v in tissues.values() if v == 0)
        detail.append(f"highest in {_tissue_name(top)} ({_fixed(tissues[top])})")
        detail.append(f"0 in {zero} of {len(tissues)} tissues")
    others = (
        f" ({len(rows)} rows, one per gene and annotation; the first is shown)"
        if len(rows) > 1
        else ""
    )
    return {
        "text": (
            f"pext {_fixed(row.get('exp_prop_mean'))} (mean over GTEx tissues) "
            f"for {_shown(q['variant'])} in {row.get('gene_symbol')} ({consequence}), "
            f"pext {pext}{others}."
        ),
        "label": "pext",
        "value": _fixed(row.get("exp_prop_mean")),
        "detail": " · ".join(detail),
        "data": f"pext {pext}, annotation level",
        "variant": q["variant"],
    }


def _without_data(summary: Dict[str, Any]) -> str:
    """
    Name the requested bases of a region that have no row.

    :param summary: Region summary, with 'bases' and maybe 'bases_requested'.
    :return: e.g. "; 120 of 1,000 bases have no data", or "".
    """
    requested = summary.get("bases_requested")
    if not requested or requested <= summary["bases"]:
        return ""
    return (
        f"; {format_number(requested - summary['bases'])} of "
        f"{format_number(requested)} bases have no data"
    )


def _summary_region_pext(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize base-level pext across a gene or region."""
    q = recipe.query
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    s = result["summary"]
    where = _where(q)
    if s.get("mean_exp_prop_mean") is None:
        return {
            "text": f"No base of {where} has a pext {pext} score.",
            "label": "Mean pext",
            "value": "None",
            "detail": "0 bases",
            "data": f"pext {pext}, base level",
        }
    return {
        "text": (
            f"Mean pext {_fixed(s.get('mean_exp_prop_mean'))} over "
            f"{format_number(s['bases'] - (s.get('bases_without_score') or 0))} "
            f"bases of {where} with a score (from "
            f"{_fixed(s.get('min_exp_prop_mean'))} to {_fixed(s.get('max_exp_prop_mean'))}), "
            f"pext {pext}{_without_data(s)}."
        ),
        "label": "Mean pext",
        "value": _fixed(s.get("mean_exp_prop_mean")),
        "data": f"pext {pext}, base level",
    }


def _summary_region_coverage(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize read depth across a gene or region."""
    q = recipe.query
    dt = q["data_type"]
    version = VARIANT_DATA[release_version(dt)]["dataset_versions"]["coverage"][dt]
    data = f"{dt} coverage v{version}"
    s = result["summary"]
    where = _where(q)
    if not s.get("bases"):
        return {
            "text": f"No base of {where} is in {data}.",
            "label": "Mean depth",
            "value": "None",
            "detail": "0 bases",
            "data": data,
        }
    over = [
        f"at least {n}x: {_percent(s.get(f'mean_fraction_over_{n}'))}" for n in (10, 30)
    ]
    return {
        "text": (
            f"Mean depth {format_number(s.get('mean_depth'))}x over "
            f"{format_number(s['bases'])} bases of {where} ({data}{_without_data(s)}); "
            f"on average {_percent(s.get('mean_fraction_over_20'))} of samples have "
            "at least 20x."
        ),
        "label": "Mean depth",
        "value": f"{format_number(s.get('mean_depth'))}x",
        "detail": (
            f"Median {format_number(s.get('median_depth'))}x · samples {', '.join(over)}"
        ),
        "data": data,
    }


def _summary_region_allele_number(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize the allele number across a gene or region."""
    q = recipe.query
    dt = q["data_type"]
    version = VARIANT_DATA[release_version(dt)]["dataset_versions"]["all_sites_an"]
    data = f"{dt} all-sites AN v{version}, adj"
    s = result["summary"]
    where = _where(q)
    if not s.get("bases"):
        return {
            "text": f"No base of {where} is in {data}.",
            "label": "Mean allele number",
            "value": "None",
            "detail": "0 bases",
            "data": data,
        }
    mean_an = s.get("mean_AN")
    value = "missing" if mean_an is None else f"{round(mean_an):,}"
    return {
        "text": (
            f"Mean AN {value} ({_number(s.get('mean_AN_percent'))}% of possible "
            f"alleles) over {format_number(s['bases'])} bases of {where} "
            f"({data}{_without_data(s)}); "
            f"{_percent(s.get('fraction_AN_percent_20_or_more'))} of bases have at least "
            "20%."
        ),
        "label": "Mean allele number",
        "value": value,
        "detail": (
            f"{_percent(s.get('fraction_AN_percent_90_or_more'))} of bases have at least "
            "90%"
        ),
        "data": data,
    }


SUMMARIES = {
    "lookup_variant": _summary_lookup_variant,
    "gene_variants": _summary_variant_list,
    "region_variants": _summary_variant_list,
    "gene_constraint": _summary_gene_constraint,
    "constraint_plofs": _summary_constraint_plofs,
    "age_distribution": _summary_age_distribution,
    "freq_bin_counts": _summary_freq_bin_counts,
    "variant_pext": _summary_variant_pext,
    "region_pext": _summary_region_pext,
    "region_coverage": _summary_region_coverage,
    "region_allele_number": _summary_region_allele_number,
    "lookup_variants": _summary_lookup_variants,
    "gene_list_variants": _summary_variant_list,
    "region_list_variants": _summary_variant_list,
    "gene_list_constraint": _summary_gene_list_constraint,
}


def min_rows(recipe: Recipe) -> int:
    """
    Return the rows a recipe's answer needs to cover its list, so none are cut off.

    :param recipe: Recipe.
    :return: Rows per Table: one per listed variant, two per listed gene for
        constraint (MANE Select and canonical can be separate rows), else 0.
    """
    if recipe.name == "lookup_variants":
        return len(recipe.query["variants"])
    if recipe.name == "gene_list_constraint":
        return 2 * len(recipe.query["genes"])
    return 0


def summarize(recipe: Recipe, result: Any) -> Optional[Dict[str, Any]]:
    """
    Summarize a recipe's result in one sentence, with its headline value.

    :param recipe: Recipe that produced the result.
    :param result: The result, as converted by the runner.
    :return: Dict with 'text' (one sentence), 'label' and 'value' (the headline,
        e.g. "AF" and "0.002014"), 'detail', and 'data' (table, version, and
        genotypes), plus 'variant', 'af', 'qc' (QC state or filter per data type), or
        'bins' where they apply. None
        if the result does not have the recipe's usual shape.
    """
    try:
        return SUMMARIES[recipe.name](recipe, result)
    except (AttributeError, KeyError, IndexError, TypeError, ValueError):
        return None


def answer(
    recipe: Recipe, limit: int = 50, use_cache: bool = True, figure_format: str = "png"
) -> Dict[str, Any]:
    """
    Run a recipe's code and combine its result with the explanation.

    :param recipe: Recipe to run.
    :param limit: Maximum rows returned per Table; raised to cover a list (see
        min_rows).
    :param use_cache: Whether to reuse cached outputs of identical runs.
    :param figure_format: Image format of the recipe's figure, if it draws one:
        "png" (default), "svg", or "pdf".
    :return: Dict with 'answer' (the result), 'summary' (see summarize), 'code',
        'steps', 'filters_applied', 'filters_not_applied', 'caveats', and 'source';
        'figure' (format and base64 data) if the recipe draws one; 'error' instead
        of the answer if the run failed, 'cancelled' if it was cancelled, and
        'at_scale' if it was stopped as too big for this machine.
    """
    run = run_code(
        recipe.code,
        limit=max(limit, min_rows(recipe)),
        use_cache=use_cache,
        figure_format=figure_format,
    )
    out = recipe_dict(recipe, run["result"] if run["ok"] else NOT_RUN)
    out["ok"] = run["ok"]
    if run["ok"]:
        out["answer"] = run["result"]
        out["summary"] = summarize(recipe, run["result"])
        if run.get("figure"):
            out["figure"] = run["figure"]
    else:
        out["error"] = run["error"]
        if run.get("cancelled"):
            out["cancelled"] = True
        if run.get("at_scale"):
            out["at_scale"] = run["at_scale"]
    out["source"] = {
        "tables_read": run.get("tables_read", []),
        "versions": release_versions(),
        "hail_version": run.get("hail_version"),
        "runtime_s": run.get("runtime_s"),
        "cache": run.get("cache"),
        "backend": "local Hail session reading gs://gcp-public-data--gnomad",
    }
    out["toolbox_functions"] = run.get("toolbox_functions", [])
    return out
