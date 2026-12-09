"""
Recipes: toolbox code for common gnomAD questions, with a plain-words explanation.

Each recipe renders literal Python that calls gnomad_toolbox functions, plus the
steps it performs and the filters it does and does not apply. The code is what the
runner executes and what the user is shown, so it can be copied and rerun as-is in
any Hail session that can read the public gnomAD bucket.
"""

import re
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

from gnomad_toolbox.assistant.columns import (
    DEFAULT_COLUMNS,
    check_columns,
    check_group_by,
    column_words,
    group_lines,
    select_lines,
)
from gnomad_toolbox.assistant.fields import load_release_globals
from gnomad_toolbox.assistant.functions import public_functions
from gnomad_toolbox.assistant.runner import run_code
from gnomad_toolbox.load_data import CONSTRAINT_DATA, VARIANT_DATA

VARIANT_RE = re.compile(
    r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT|M)"
    r"[-:_ ](\d+)[-:_ ]([ACGTN]+)[-:_ >/]([ACGTN]+)",
    re.IGNORECASE,
)
REGION_RE = re.compile(
    r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT|M)[-:_ ]([\d,]+)[-_ ]([\d,]+)",
    re.IGNORECASE,
)
GENE_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}")
DATA_TYPES = ("exomes", "genomes", "joint")
# Regions are capped so that a question stays quick on a laptop.
MAX_REGION_BP = 1_000_000
LINE_LENGTH = 88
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
    """

    name: str
    query: Dict[str, Any]
    code: str
    steps: List[str] = field(default_factory=list)
    filters_applied: List[str] = field(default_factory=list)
    filters_not_applied: List[str] = field(default_factory=list)
    caveats: List[str] = field(default_factory=list)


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
    if not m:
        raise ValueError(
            f"{variant!r} is not a variant ID like 1-55051215-G-GA (GRCh38)"
        )
    contig, pos, ref, alt = m.groups()
    contig = {"MT": "M"}.get(contig.upper(), contig.upper())
    return f"chr{contig}-{int(pos)}-{ref.upper()}-{alt.upper()}"


def check_gene(gene: str) -> str:
    """
    Validate a gene symbol.

    :param gene: Gene symbol.
    :return: The symbol, stripped.
    :raises ValueError: If it does not look like a gene symbol.
    """
    gene = gene.strip()
    if not GENE_RE.fullmatch(gene):
        raise ValueError(f"{gene!r} is not a gene symbol")
    return gene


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


@dataclass
class _Part:
    """Code lines of one step of a recipe, with what they do and filter."""

    code: List[str] = field(default_factory=list)
    steps: List[str] = field(default_factory=list)
    applied: List[str] = field(default_factory=list)
    not_applied: List[str] = field(default_factory=list)
    functions: List[str] = field(default_factory=list)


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


def _locate(where: str, table_args: Sequence[str], rows: str, reads: str) -> _Part:
    """
    Render the call that keeps the rows of a gene or a region.

    :param where: Gene symbol or region.
    :param table_args: Arguments picking the table, e.g. ['data_type="exomes"',
        'version="4.1.1"'], or ["ht=ht"] for a table already read.
    :param rows: What the rows are, e.g. "variants" or "bases".
    :param reads: What the call reads, e.g. "reads the gnomAD v4.1.1 exomes sites
        table and ", or "".
    :return: Part.
    """
    kind, value = gene_or_region(where)
    if kind == "gene":
        return _Part(
            code=_call("ht", "filter_by_gene_symbol", [f'"{value}"', *table_args]),
            steps=[
                f"filter_by_gene_symbol({value!r}) {reads}keeps {rows} in {value}'s "
                "GENCODE interval that lie in or within 75 bp of its coding exons "
                "(else UTR, else exons), as the browser gene page does."
            ],
            applied=[
                f"Gene: in or within 75 bp of {value}'s CDS (else UTR, else exons)."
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


def _consequence_filter(
    chosen: Sequence[str], pass_only: bool, data_type: str
) -> _Part:
    """
    Render the consequence category and PASS filters of a variant list.

    :param chosen: Consequence categories ("plof", "missense", "synonymous", "other").
    :param pass_only: Keep only variants that pass QC.
    :param data_type: "exomes" or "genomes".
    :return: Part.
    """
    part = _Part()
    if chosen:
        args = ", ".join(f"{c}=True" for c in chosen)
        part.code = _call(
            "ht",
            "filter_by_consequence_category",
            [f"{c}=True" for c in chosen] + [f"pass_filters={pass_only}", "ht=ht"],
        )
        part.steps.append(
            f"filter_by_consequence_category({args}, pass_filters={pass_only}) keeps "
            "variants with a transcript consequence (any gene, Ensembl or RefSeq) "
            "whose most severe consequence is in the chosen categories"
            + (", and only variants that pass QC." if pass_only else ".")
        )
        part.applied.append(
            f"Consequence category: {', '.join(chosen)} (any transcript)."
        )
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
    "filters, and most severe consequence; n_rows is the count."
)
TABLE_KEYS = {
    "exomes": "locus and alleles",
    "genomes": "locus and alleles",
    "constraint": "gene, gene_id, transcript, canonical, and mane_select",
}


def _output(
    table: str,
    columns: Optional[Sequence[str]],
    group_by: Optional[str],
    default_step: Optional[str],
    loftee_trimmed: bool = False,
) -> Tuple[_Part, List[str]]:
    """
    Render the result: chosen columns of each row, or variant counts per value.

    :param table: "exomes", "genomes", or "constraint".
    :param columns: Column IDs to show (see columns.describe_columns); None for the
        default columns.
    :param group_by: Column ID to group variants by and count them; None to list
        them.
    :param default_step: Step explaining the default columns, if any.
    :param loftee_trimmed: Whether filter_to_high_confidence_loftee trimmed
        vep.transcript_consequences to the gene's HC transcripts.
    :return: Part (code and steps) and caveats.
    :raises ValueError: If both are given, or either is not valid for the table.
    """
    if group_by is not None:
        if columns is not None:
            raise ValueError(
                "Choose columns or group_by, not both: a grouped answer has one row "
                "per value"
            )
        group_by = check_group_by(table, group_by)
        code, name = group_lines(table, group_by)
        step = (
            f"group_by groups the variants by {group_by} (named {name}), aggregate "
            "counts the variants in each group (n_variants), and order_by puts the "
            "largest group first; n_rows is the number of groups."
        )
        caveats = (
            ["filters [] (empty) is PASS."] if group_by.endswith("filters") else []
        )
        return _Part(code=code, steps=[step]), caveats
    if columns is None:
        code, _ = select_lines(table, DEFAULT_COLUMNS[table])
        return _Part(code=code, steps=[default_step] if default_step else []), []
    ids = check_columns(table, columns)
    code, _ = select_lines(table, ids)
    step = (
        "ht.select keeps the chosen columns of each row, besides its key "
        f"({TABLE_KEYS[table]}): {column_words(table, ids)}."
    )
    caveats = []
    if any(i.startswith("vep.transcript_consequences.") for i in ids):
        caveats.append(
            "transcript_consequences keeps only the Ensembl transcripts of the gene "
            "where LOFTEE calls the variant HC (filter_to_high_confidence_loftee "
            "trims it)."
            if loftee_trimmed
            else "transcript_consequences lists every VEP 105 transcript of the "
            "variant (Ensembl and RefSeq, in any gene)."
        )
    if any(i.startswith("vep115.transcript_consequences.") for i in ids):
        caveats.append(
            "vep115_transcript_consequences lists every VEP 115 transcript of the "
            "variant (Ensembl and RefSeq, in any gene)."
        )
    return _Part(code=code, steps=[step]), caveats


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
    data_type: str, ancestry: bool, transcripts: bool
) -> Dict[str, List[str]]:
    """
    Render the code and steps for one data type of the variant lookup.

    :param data_type: "exomes", "genomes", or "joint".
    :param ancestry: Whether to add frequencies by genetic ancestry group.
    :param transcripts: Whether to add per-transcript VEP and LOFTEE annotations.
    :return: Dict with 'code' lines and 'steps'.
    """
    version = release_version(data_type)
    label = {"exomes": "Exomes", "genomes": "Genomes", "joint": "Joint exome + genome"}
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
            "get_single_variant",
            ["variant", f'data_type="{data_type}"', f'version="{version}"'],
        ),
        f'adj = {freq}[{index}["adj"]]',
        f'xy = {freq}[{index}["XY_adj"]]',
        f"{data_type} = ht.select(",
        "    AC=adj.AC,",
        "    AN=adj.AN,",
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
        if transcripts:
            code += [
                "    transcript_consequences=ht.vep.transcript_consequences.map(",
                "        lambda tc: tc.select(",
                *[f'            "{f}",' for f in TRANSCRIPT_FIELDS],
                "        )",
                "    ),",
            ]
    code += [")"]

    where = (
        f"gnomAD v{version} {data_type} sites table"
        if data_type != "joint"
        else f"gnomAD v{version} joint (exome + genome) sites table"
    )
    steps = [
        f"get_single_variant(variant, data_type={data_type!r}, version={version!r}) "
        f"reads the {where} from the public bucket and keeps the one row whose locus "
        "and alleles match the variant.",
    ]
    if data_type == "joint":
        steps += [
            "The joint table nests its frequencies in ht.joint and has its own index "
            "dict, ht.joint_globals.freq_index_dict; adj is the combined "
            "high-quality exome + genome frequency.",
            "exomes_filters / genomes_filters are each data type's QC filters (the "
            "joint table has none of its own); cmh_p_value and stat_union_p_value "
            "test whether exome and genome frequencies differ.",
        ]
    else:
        steps += [
            f"{freq}[{index}['adj']] picks the adj frequencies (AC, AN, AF, "
            "homozygote count).",
        ]
    steps += [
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


def lookup_variant(
    variant: str,
    data_types: Sequence[str] = DATA_TYPES,
    ancestry: bool = False,
    transcripts: bool = False,
) -> Recipe:
    """
    Build the toolbox code for a single-variant lookup.

    :param variant: GRCh38 variant ID, e.g. "1-55051215-G-GA".
    :param data_types: Any of "exomes", "genomes", "joint". Default is all three.
    :param ancestry: Whether to add frequencies by genetic ancestry group.
    :param transcripts: Whether to add per-transcript VEP and LOFTEE annotations.
    :return: Recipe.
    """
    variant_id = normalize_variant(variant)
    data_types = [d for d in DATA_TYPES if d in set(data_types)]
    if not data_types:
        raise ValueError(f"data_types must include one of {DATA_TYPES}")
    lines = ["import hail as hl"]
    if ancestry and data_types != ["joint"]:
        lines.append(
            "from gnomad_toolbox.filtering.frequency import get_ancestry_callstats"
        )
    lines += [
        "from gnomad_toolbox.filtering.variant import get_single_variant",
        "",
        f'variant = "{variant_id}"',
        "",
    ]
    # VEP is the same in exomes and genomes, so transcripts are shown once.
    vep_from = next((d for d in data_types if d != "joint"), None)
    steps = []
    outputs = []
    for dt in data_types:
        block = _variant_block(dt, ancestry, transcripts and dt == vep_from)
        lines += block["code"] + [""]
        steps += block["steps"]
        outputs.append(dt)
        if ancestry:
            outputs.append(f"{dt}_by_ancestry")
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
        },
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=[f"Variant: locus and alleles equal {variant_id}.", ADJ],
        filters_not_applied=[
            NO_PASS,
            "Raw (all-genotype) counts are not shown.",
        ],
        caveats=[
            "Joint frequencies are gnomAD v4.1; exome and genome frequencies are "
            "v4.1.1.",
            "0 rows for a data type means the variant is not in that table: not "
            "observed, not called there, a different build (v4 is GRCh38), or an "
            "unnormalized ID. Check AN for coverage.",
            "Use faf95_grpmax, not AF, for ACMG BA1/BS1-style frequency filtering.",
        ],
    )


def gene_variants(
    gene: str,
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    lof_hc: bool = False,
    mane_select_only: bool = False,
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: str = "exomes",
    columns: Optional[Sequence[str]] = None,
    group_by: Optional[str] = None,
) -> Recipe:
    """
    Build the toolbox code that lists a gene's variants with optional filters.

    :param gene: GENCODE gene symbol.
    :param plof: Keep pLoF variants.
    :param missense: Keep missense / inframe indel variants.
    :param synonymous: Keep synonymous variants.
    :param other: Keep all other consequences.
    :param lof_hc: Keep only LOFTEE high-confidence pLoF variants in the gene.
    :param mane_select_only: With lof_hc, require HC in the MANE Select transcript.
    :param max_af: Keep variants with adj AF <= max_af.
    :param pass_only: Keep only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no VEP).
    :param columns: Columns to show, by ID (see columns.describe_columns), e.g.
        ["freq[adj]", "in_silico_predictors.cadd.phred"]. Default: adj AC, AN, AF,
        homozygote count, filters, and most severe consequence.
    :param group_by: Column ID to group the variants by and count them, e.g.
        "vep.most_severe_consequence"; not with columns.
    :return: Recipe.
    """
    gene = check_gene(gene)
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    if mane_select_only and not lof_hc:
        raise ValueError("mane_select_only applies to lof_hc")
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
    )
    loftee = _Part()
    if lof_hc:
        extra = ", mane_select_only=True" if mane_select_only else ""
        loftee = _Part(
            code=_call(
                "ht",
                "filter_to_high_confidence_loftee",
                [f'gene_symbol="{gene}"']
                + (["mane_select_only=True"] if mane_select_only else [])
                + [f'version="{version}"', "ht=ht"],
            ),
            steps=[
                f"filter_to_high_confidence_loftee(gene_symbol={gene!r}{extra}) keeps "
                f"variants that LOFTEE calls high-confidence pLoF in an Ensembl {gene} "
                "transcript"
                + (" that is MANE Select" if mane_select_only else "")
                + ", and trims vep.transcript_consequences to those transcripts."
            ],
            applied=[
                "LOFTEE: HC in an Ensembl transcript of the gene"
                + (" (MANE Select)." if mane_select_only else ".")
            ],
            not_applied=["LOFTEE flags (e.g. SINGLE_EXON) do not exclude variants."],
            functions=["filter_to_high_confidence_loftee"],
        )
    body = _join(
        [
            locate,
            _consequence_filter(chosen, pass_only, data_type),
            loftee,
            _max_af_filter(max_af, data_type),
        ]
    )
    out, out_caveats = _output(
        data_type, columns, group_by, VARIANT_ROWS_STEP, loftee_trimmed=lof_hc
    )
    lines = _imports(body.functions, hail=True) + ["", *body.code, *out.code]
    return Recipe(
        name="gene_variants",
        query={
            "gene": gene,
            "categories": chosen,
            "lof_hc": lof_hc,
            "mane_select_only": mane_select_only,
            "max_af": max_af,
            "pass_only": pass_only,
            "data_type": data_type,
            "columns": check_columns(data_type, columns) if columns else None,
            "group_by": group_by.strip() if group_by else None,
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
            *out_caveats,
        ],
    )


def region_variants(
    region: str,
    plof: bool = False,
    missense: bool = False,
    synonymous: bool = False,
    other: bool = False,
    max_af: Optional[float] = None,
    pass_only: bool = True,
    data_type: str = "exomes",
    columns: Optional[Sequence[str]] = None,
    group_by: Optional[str] = None,
) -> Recipe:
    """
    Build the toolbox code that lists the variants in a region with optional filters.

    :param region: GRCh38 region, both ends included, e.g. "1-55039447-55064852".
    :param plof: Keep pLoF variants.
    :param missense: Keep missense / inframe indel variants.
    :param synonymous: Keep synonymous variants.
    :param other: Keep all other consequences.
    :param max_af: Keep variants with adj AF <= max_af.
    :param pass_only: Keep only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no VEP).
    :param columns: Columns to show, by ID (see columns.describe_columns), e.g.
        ["freq[adj]", "in_silico_predictors.cadd.phred"]. Default: adj AC, AN, AF,
        homozygote count, filters, and most severe consequence.
    :param group_by: Column ID to group the variants by and count them, e.g.
        "vep.most_severe_consequence"; not with columns.
    :return: Recipe.
    """
    contig, start, end = normalize_region(region)
    region = f"{contig}:{start}-{end}"
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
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
            _consequence_filter(chosen, pass_only, data_type),
            _max_af_filter(max_af, data_type),
        ]
    )
    out, out_caveats = _output(data_type, columns, group_by, VARIANT_ROWS_STEP)
    lines = _imports(body.functions, hail=True) + ["", *body.code, *out.code]
    return Recipe(
        name="region_variants",
        query={
            "region": region,
            "categories": chosen,
            "max_af": max_af,
            "pass_only": pass_only,
            "data_type": data_type,
            "columns": check_columns(data_type, columns) if columns else None,
            "group_by": group_by.strip() if group_by else None,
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
            *out_caveats,
        ],
    )


def gene_constraint(gene: str, columns: Optional[Sequence[str]] = None) -> Recipe:
    """
    Build the toolbox code for a gene's constraint metrics.

    :param gene: GENCODE gene symbol.
    :param columns: Columns of the constraint table to show, by ID (see
        columns.describe_columns), e.g. ["lof.oe_ci.upper", "mis.z_score"]. Default:
        LOEUF and its percentile, pLI, pLoF and missense obs/exp/oe, missense and
        synonymous Z, synonymous oe, and constraint_flags.
    :return: Recipe.
    """
    gene = check_gene(gene)
    version = release_version("exomes")
    constraint = VARIANT_DATA[version]["dataset_versions"]["constraint"]
    out, _ = _output("constraint", columns, None, None)
    code = "\n".join(
        [
            "from gnomad_toolbox.filtering.constraint import get_gene_constraint",
            "",
            *_call("ht", "get_gene_constraint", [f'"{gene}"', f'version="{version}"']),
            *out.code,
        ]
    )
    return Recipe(
        name="gene_constraint",
        query={
            "gene": gene,
            "columns": check_columns("constraint", columns) if columns else None,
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
            *out.steps,
        ],
        filters_applied=[
            f"Gene symbol equals {gene} (exact, case-sensitive).",
            "Ensembl MANE Select or canonical transcripts only.",
        ],
        filters_not_applied=["Other transcripts of the gene are not shown."],
        caveats=[
            "Constraint observed counts are rare (AF < 0.1%) PASS exome SNVs in the "
            "transcript (pLoF: LOFTEE HC); they do not match gene variant lists.",
            "Do not interpret constraint for transcripts with constraint_flags.",
            "0 rows: the symbol is not a GENCODE v39 gene symbol in the table (check "
            "aliases and case).",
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
    variant: str, data_types: Sequence[str] = ("exomes", "genomes")
) -> Recipe:
    """
    Build the toolbox code for the ages of a variant's carriers.

    :param variant: GRCh38 variant ID, e.g. "1-55051215-G-GA".
    :param data_types: "exomes", "genomes", or both. Default is both.
    :return: Recipe.
    """
    variant_id = normalize_variant(variant)
    data_types = [d for d in ("exomes", "genomes") if d in set(data_types)]
    if not data_types:
        raise ValueError("data_types must include 'exomes' or 'genomes'")
    lines = [*_imports(["get_age_distribution"]), "", f'variant = "{variant_id}"']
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
        query={"variant": variant_id, "data_types": data_types},
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=[
            f"Variant: locus and alleles equal {variant_id}.",
            "Carriers are counted from high-quality (adj) genotypes.",
        ],
        filters_not_applied=[NO_PASS],
        caveats=[
            "Age is known for only some samples, so the carriers counted here are "
            "fewer than the allele count.",
            "0 rows for a data type means the variant is not in that table.",
        ],
    )


def freq_bin_counts(
    where: str,
    af_cutoffs: Sequence[float] = (0.0001, 0.001, 0.01),
    singletons: bool = True,
    doubletons: bool = True,
    pass_only: bool = True,
    data_type: str = "exomes",
) -> Recipe:
    """
    Build the toolbox code that counts a gene's or region's variants by frequency.

    :param where: Gene symbol or GRCh38 region.
    :param af_cutoffs: Allele frequency bin edges, each between 0 and 1.
    :param singletons: Count singletons (AC = 1) in their own bin.
    :param doubletons: Count doubletons (AC = 2) in their own bin.
    :param pass_only: Count only variants that pass QC. Default is True.
    :param data_type: "exomes" or "genomes" (the joint table has no top-level freq).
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
    lines = [
        *_imports(locate.functions + ["get_variant_count_by_freq_bin"]),
        "",
        *locate.code,
        *_call(
            "result",
            "get_variant_count_by_freq_bin",
            [
                f"af_cutoffs={cutoffs!r}",
                f"singletons={singletons}",
                f"doubletons={doubletons}",
                f"pass_only={pass_only}",
                "ht=ht",
            ],
        ),
    ]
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
            "Bins are named by their edges, as AF percentages: '0.01% - 0.1%' is AF "
            "from 0.01% up to (not including) 0.1%; 'doubletons - 0.01%' is AC above "
            "2 and AF below 0.01%; the last bin, e.g. '>1.0%', is AF of at least the "
            "last cutoff. Bins with no variants are left out.",
        ],
    )


def variant_pext(variant: str, tissues: bool = True) -> Recipe:
    """
    Build the toolbox code for a variant's annotation-level pext score.

    :param variant: GRCh38 variant ID, e.g. "1-55051215-G-GA".
    :param tissues: Whether to add the pext score of each GTEx tissue.
    :return: Recipe.
    """
    variant_id = normalize_variant(variant)
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    lines = [
        *_imports(["get_pext_for_variant"], hail=tissues),
        "",
        *_call("ht", "get_pext_for_variant", [f'"{variant_id}"', f'version="{pext}"']),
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
    if tissues:
        steps.append(
            "Each tissue column is that tissue's expression_proportion; the tissue "
            "names come from the table's tissues global."
        )
    return Recipe(
        name="variant_pext",
        query={"variant": variant_id, "tissues": tissues},
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=[f"Variant: locus and alleles equal {variant_id}."],
        filters_not_applied=[
            "No QC or frequency filter (pext is not about gnomAD calls)."
        ],
        caveats=[
            "pext is from GTEx expression; a low score suggests the variant hits "
            "exons little used in the tissues measured, which may not include the "
            "tissue relevant to a disease.",
            "The annotation-level table scores possible single-nucleotide variants "
            "in coding genes; indels such as frameshifts have no row, so they "
            "return 0 rows.",
        ],
    )


def region_pext(where: str) -> Recipe:
    """
    Build the toolbox code for base-level pext scores across a gene or region.

    :param where: Gene symbol or GRCh38 region.
    :return: Recipe.
    """
    kind, value = gene_or_region(where)
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    locate = _locate(where, ["ht=ht"], "bases", "")
    lines = [
        *_imports(["get_gnomad_release"] + locate.functions, hail=True),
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
        lines.append(f'ht = ht.filter(ht.gene_symbol == "{value}")')
        steps.append(
            f"ht.filter(ht.gene_symbol == {value!r}) drops rows of other genes that "
            "overlap the same bases."
        )
        applied.append(f"Rows of {value} only.")
    lines += [
        'ht = ht.select("gene_symbol", "exp_prop_mean")',
        "summary = ht.aggregate(",
        "    hl.struct(",
        "        bases=hl.agg.count(),",
        "        genes=hl.agg.collect_as_set(ht.gene_symbol),",
        "        min_exp_prop_mean=hl.agg.min(ht.exp_prop_mean),",
        "        mean_exp_prop_mean=hl.agg.mean(ht.exp_prop_mean),",
        "        max_exp_prop_mean=hl.agg.max(ht.exp_prop_mean),",
        "    )",
        ")",
        'result = {"summary": summary, "bases": ht}',
    ]
    steps.append(
        "summary counts the bases and gives the lowest, mean, and highest "
        "exp_prop_mean; bases lists each base's score."
    )
    return Recipe(
        name="region_pext",
        query={kind: value},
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


def region_coverage(where: str, data_type: str = "exomes") -> Recipe:
    """
    Build the toolbox code for read depth across a gene or region.

    :param where: Gene symbol or GRCh38 region.
    :param data_type: "exomes" or "genomes".
    :return: Recipe.
    """
    data_type = _check_data_type(data_type, ("exomes", "genomes"))
    variant_version = release_version(data_type)
    version = VARIANT_DATA[variant_version]["dataset_versions"]["coverage"][data_type]
    kind, value = gene_or_region(where)
    locate = _locate(where, ["ht=ht"], "bases", "")
    lines = [
        *_imports(["get_gnomad_release"] + locate.functions, hail=True),
        "",
        *_call(
            "ht",
            "get_gnomad_release",
            ['dataset="coverage"', f'data_type="{data_type}"', f'version="{version}"'],
        ),
        *locate.code,
        "summary = ht.aggregate(",
        "    hl.struct(",
        "        bases=hl.agg.count(),",
        "        mean_depth=hl.agg.mean(ht.mean),",
        "        median_depth=hl.agg.approx_median(ht.median_approx),",
        "        mean_fraction_over_10=hl.agg.mean(ht.over_10),",
        "        mean_fraction_over_20=hl.agg.mean(ht.over_20),",
        "        mean_fraction_over_30=hl.agg.mean(ht.over_30),",
        "    )",
        ")",
        'result = {"summary": summary, "bases": ht}',
    ]
    return Recipe(
        name="region_coverage",
        query={kind: value, "data_type": data_type},
        code="\n".join(lines) + "\n",
        steps=[
            f"get_gnomad_release(dataset='coverage', data_type={data_type!r}, "
            f"version={version!r}) reads the gnomAD v{version} {data_type} coverage "
            "table (the one paired with the "
            f"v{variant_version} release): per base, the mean and approximate median "
            "read depth over samples, and over_N, the fraction of samples with depth "
            "over N.",
            *locate.steps,
            "summary averages over the bases: mean_depth is the mean of the per-base "
            "mean depth, median_depth the approximate median of the per-base median "
            "depth, and mean_fraction_over_N the mean of over_N. bases lists each "
            "base.",
        ],
        filters_applied=locate.applied,
        filters_not_applied=["No sample or genotype filter (all samples' reads)."],
        caveats=[
            f"Coverage is v{version}, the coverage release the toolbox pairs with "
            f"v{variant_version}.",
            "Constraint v4.1.1 uses the percent of possible alleles called "
            "(Coverage > Allele number), not read depth.",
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
        "summary = ht.aggregate(",
        "    hl.struct(",
        "        bases=hl.agg.count(),",
        "        mean_AN=hl.agg.mean(ht.AN),",
        "        mean_AN_percent=hl.agg.mean(ht.AN_percent),",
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
        "summary averages over the bases; fraction_AN_percent_20_or_more is the "
        "share of bases that pass the coverage filter of constraint v4.1.1 "
        "(AN_percent >= 20). bases lists each base.",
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
}


CATEGORY_NAMES = {
    "plof": "pLoF",
    "missense": "missense/inframe",
    "synonymous": "synonymous",
    "other": "other",
}


def format_number(x: Optional[float]) -> str:
    """
    Format a number the way the web page shows it.

    Integers get thousands separators. Other numbers get 4 significant digits, or
    3 decimals in scientific notation below 0.0001, and never lose digits before the
    decimal point (at most one decimal from 1,000 up).

    :param x: Number, or None.
    :return: Text; "missing" for None.
    """
    if x is None:
        return "missing"
    if float(x).is_integer() and abs(x) < 1e15:
        return f"{int(x):,}"
    if abs(x) < 1e-4:
        mantissa, exponent = f"{x:.3e}".split("e")
        return f"{mantissa}e{int(exponent)}"
    if abs(x) >= 1000:
        return f"{x:,.1f}"
    return f"{float(f'{x:.4g}'):g}"


def _percent(fraction: Optional[float]) -> str:
    """Format a fraction as a percentage with one decimal."""
    return "missing" if fraction is None else f"{fraction * 100:.1f}%"


def _number(x: Optional[float]) -> str:
    """Format a percentage that is already in percent, with one decimal."""
    return "missing" if x is None else f"{x:.1f}"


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
    """Return the gene or region a recipe is about."""
    return query.get("gene") or query.get("region") or ""


def _qc(found: Dict[str, Dict[str, Any]]) -> List[Dict[str, str]]:
    """
    Return the QC state of a variant in exomes and genomes.

    :param found: Row of the variant in each table it is in.
    :return: List of dicts with 'data_type', 'filters' ("PASS" or the failing filters),
        and 'status' ("pass", "fail", or "absent"); see also _list_qc.
    """
    qc = []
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
                f"{variant_id} is not in {tables}. No row is not AF = 0: check the "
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
        "qc": qc,
    }


def _summary_variant_list(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize a gene's or region's variant list: the count and its filters."""
    q = recipe.query
    n = result["n_rows"]
    cats = [CATEGORY_NAMES[c] for c in q["categories"]]
    bits = [", ".join(cats) if cats else "all consequences"]
    if q.get("lof_hc"):
        bits.append(
            "LOFTEE HC" + (" in MANE Select" if q.get("mane_select_only") else "")
        )
    bits.append("PASS" if q["pass_only"] else "PASS or failing QC")
    if q["max_af"] is not None:
        bits.append(f"adj AF ≤ {q['max_af']}")
    data = _label(q["data_type"])
    qc = _list_qc(q["data_type"], q["pass_only"])
    if q.get("group_by"):
        return _summary_grouped(q, result, bits, data, qc)
    noun = "variant" if n == 1 else "variants"
    return {
        "text": (
            f"{format_number(n)} {noun} in {_where(q)} ({data}): {'; '.join(bits)}."
        ),
        "label": noun.capitalize(),
        "value": format_number(n),
        "data": data,
        "qc": qc,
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


def _summary_grouped(
    q: Dict[str, Any],
    result: Any,
    bits: Sequence[str],
    data: str,
    qc: List[Dict[str, str]],
) -> Dict[str, Any]:
    """
    Summarize variant counts grouped by one column: the total and the largest group.

    :param q: Recipe query.
    :param result: Table result, one row per value with n_variants, largest first.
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
    if not rows:
        text = f"No variants in {where}."
    else:
        top = rows[0]
        value = next(v for k, v in top.items() if k != "n_variants")
        largest = (
            f"the largest {_group_value(value)} ({format_number(top['n_variants'])})"
        )
        if result.get("truncated"):
            text = (
                f"{where}. By {q['group_by']}: {format_number(groups)} values; the "
                f"{len(rows)} largest hold {format_number(total)} variants, {largest}."
            )
        else:
            values = "value" if groups == 1 else "values"
            text = (
                f"{format_number(total)} {noun} in {where}. By {q['group_by']}: "
                f"{groups} {values}, {largest}."
            )
    return {
        "text": text,
        "label": "Variants",
        "value": ("≥ " if result.get("truncated") else "") + format_number(total),
        "detail": f"{format_number(groups)} groups by {q['group_by']}",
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
    text = (
        f"{gene}: LOEUF {_fixed(row.get('loeuf'))}, pLI {_fixed(row.get('pli'))}, "
        f"missense Z {_fixed(row.get('mis_z'))} for {row.get('transcript')} "
        f"({which}), {data}."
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
        "detail": (
            f"pLoF observed {format_number(row.get('lof_obs'))} of "
            f"{format_number(row.get('lof_exp'))} expected"
        ),
        "data": f"{data}, {row.get('transcript')} ({which})",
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
            "text": f"{q['variant']} is not in {tables}.",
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
        "text": f"Carriers of {q['variant']} with a known age: {'; '.join(parts)}.",
        "label": "Carriers with a known age",
        "value": format_number(total),
        "data": f"{tables}, adj genotypes",
        "variant": q["variant"],
    }


def _bin_order(name: str) -> Tuple[int, float]:
    """Sort key of a frequency bin name from get_variant_count_by_freq_bin."""
    ac_bins = {"AC0": 0, "singletons": 1, "doubletons": 2}
    if name in ac_bins:
        return ac_bins[name], 0.0
    if name.startswith(">"):
        return 4, float(name[1:].rstrip("%"))
    low = name.split(" - ")[0]
    if low in ac_bins:
        return 3, 0.0
    return 4, float(low.rstrip("%"))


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
        for name, count in sorted(result.items(), key=lambda kv: _bin_order(kv[0]))
    ]
    total = sum(b["count"] for b in bins)
    data = _label(q["data_type"])
    qc = "PASS" if q["pass_only"] else "PASS or failing QC"
    listed = "; ".join(f"{b['label']}: {format_number(b['count'])}" for b in bins)
    return {
        "text": (
            f"{format_number(total)} {qc} variants in {_where(q)} ({data}), by "
            f"adj AC and AF. {listed}."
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
                f"{q['variant']} has no row in pext {pext}: annotation-level pext "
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
        detail.append(f"highest in {top} ({_fixed(tissues[top])})")
        detail.append(f"0 in {zero} of {len(tissues)} tissues")
    others = f" ({len(rows)} genes; the first is shown)" if len(rows) > 1 else ""
    return {
        "text": (
            f"pext {_fixed(row.get('exp_prop_mean'))} (mean over GTEx tissues) "
            f"for {q['variant']} in {row.get('gene_symbol')} ({consequence}), "
            f"pext {pext}{others}."
        ),
        "label": "pext",
        "value": _fixed(row.get("exp_prop_mean")),
        "detail": " · ".join(detail),
        "data": f"pext {pext}, annotation level",
        "variant": q["variant"],
    }


def _summary_region_pext(recipe: Recipe, result: Any) -> Dict[str, Any]:
    """Summarize base-level pext across a gene or region."""
    q = recipe.query
    pext = VARIANT_DATA[release_version("exomes")]["dataset_versions"]["pext"]
    s = result["summary"]
    where = _where(q)
    if not s.get("bases"):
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
            f"{format_number(s['bases'])} bases of {where} (from "
            f"{_fixed(s.get('min_exp_prop_mean'))} to {_fixed(s.get('max_exp_prop_mean'))}), "
            f"pext {pext}."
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
        f"over {n}x: {_percent(s.get(f'mean_fraction_over_{n}'))}" for n in (10, 30)
    ]
    return {
        "text": (
            f"Mean depth {format_number(s.get('mean_depth'))}x over "
            f"{format_number(s['bases'])} bases of {where} ({data}); on average "
            f"{_percent(s.get('mean_fraction_over_20'))} of samples are over 20x."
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
            f"alleles) over {format_number(s['bases'])} bases of {where} ({data}); "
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
}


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


def answer(recipe: Recipe, limit: int = 50, use_cache: bool = True) -> Dict[str, Any]:
    """
    Run a recipe's code and combine its result with the explanation.

    :param recipe: Recipe to run.
    :param limit: Maximum rows returned per Table.
    :param use_cache: Whether to reuse cached outputs of identical runs.
    :return: Dict with 'answer' (the result), 'summary' (see summarize), 'code',
        'steps', 'filters_applied', 'filters_not_applied', 'caveats', and 'source'.
    """
    run = run_code(recipe.code, limit=limit, use_cache=use_cache)
    out = asdict(recipe)
    out["ok"] = run["ok"]
    if run["ok"]:
        out["answer"] = run["result"]
        out["summary"] = summarize(recipe, run["result"])
    else:
        out["error"] = run["error"]
    out["source"] = {
        "tables_read": run.get("tables_read", []),
        "versions": {dt: release_version(dt) for dt in DATA_TYPES},
        "hail_version": run.get("hail_version"),
        "runtime_s": run.get("runtime_s"),
        "cache": run.get("cache"),
        "backend": "local Hail session reading gs://gcp-public-data--gnomad",
    }
    out["toolbox_functions"] = run.get("toolbox_functions", [])
    return out
