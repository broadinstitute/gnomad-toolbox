"""
Recipes: toolbox code for common gnomAD questions, with a plain-words explanation.

Each recipe renders literal Python that calls gnomad_toolbox functions, plus the
steps it performs and the filters it does and does not apply. The code is what the
runner executes and what the user is shown, so it can be copied and rerun as-is in
any Hail session that can read the public gnomAD bucket.
"""

import re
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Sequence

from gnomad_toolbox.assistant.fields import load_release_globals
from gnomad_toolbox.assistant.runner import run_code
from gnomad_toolbox.load_data import VARIANT_DATA

VARIANT_RE = re.compile(
    r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT|M)"
    r"[-:_ ](\d+)[-:_ ]([ACGTN]+)[-:_ >/]([ACGTN]+)",
    re.IGNORECASE,
)
GENE_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}")
DATA_TYPES = ("exomes", "genomes", "joint")
LINE_LENGTH = 88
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
    :return: Recipe.
    """
    gene = check_gene(gene)
    if data_type not in ("exomes", "genomes"):
        raise ValueError("data_type must be 'exomes' or 'genomes'")
    if mane_select_only and not lof_hc:
        raise ValueError("mane_select_only applies to lof_hc")
    if max_af is not None:
        max_af = float(max_af)
        if not 0 <= max_af <= 1:
            raise ValueError("max_af must be between 0 and 1")
    version = release_version(data_type)
    categories = {
        "plof": plof,
        "missense": missense,
        "synonymous": synonymous,
        "other": other,
    }
    chosen = [c for c, on in categories.items() if on]

    lines = ["import hail as hl"]
    if max_af is not None:
        lines.append("from gnomad_toolbox.filtering.frequency import filter_by_max_af")
    lines.append("from gnomad_toolbox.filtering.variant import filter_by_gene_symbol")
    vep_imports = (["filter_by_consequence_category"] if chosen else []) + (
        ["filter_to_high_confidence_loftee"] if lof_hc else []
    )
    if len(vep_imports) == 1:
        lines.append(f"from gnomad_toolbox.filtering.vep import {vep_imports[0]}")
    elif vep_imports:
        lines += [
            "from gnomad_toolbox.filtering.vep import (",
            *[f"    {name}," for name in vep_imports],
            ")",
        ]
    lines += [
        "",
        *_call(
            "ht",
            "filter_by_gene_symbol",
            [f'"{gene}"', f'data_type="{data_type}"', f'version="{version}"'],
        ),
    ]
    steps = [
        f"filter_by_gene_symbol({gene!r}, data_type={data_type!r}, "
        f"version={version!r}) reads the gnomAD v{version} {data_type} sites table "
        f"and keeps variants in {gene}'s GENCODE interval that lie in or within 75 bp "
        "of its coding exons (else UTR, else exons), as the browser gene page does.",
    ]
    applied = [
        f"Gene: in or within 75 bp of {gene}'s CDS (else UTR, else exons).",
    ]
    not_applied = []
    if chosen:
        args = ", ".join(f"{c}=True" for c in chosen)
        lines += _call(
            "ht",
            "filter_by_consequence_category",
            [f"{c}=True" for c in chosen] + [f"pass_filters={pass_only}", "ht=ht"],
        )
        steps.append(
            f"filter_by_consequence_category({args}, pass_filters={pass_only}) keeps "
            "variants with a transcript consequence (any gene, Ensembl or RefSeq) "
            "whose most severe consequence is in the chosen categories"
            + (", and only variants that pass QC." if pass_only else ".")
        )
        applied.append(f"Consequence category: {', '.join(chosen)} (any transcript).")
    elif pass_only:
        lines.append("ht = ht.filter(hl.len(ht.filters) == 0)")
        steps.append("ht.filter(hl.len(ht.filters) == 0) keeps variants that pass QC.")
    if pass_only:
        applied.append(f"QC: PASS in {data_type} (empty filters).")
    else:
        not_applied.append("No PASS filter: variants failing QC are included.")
    if lof_hc:
        extra = ", mane_select_only=True" if mane_select_only else ""
        lines += _call(
            "ht",
            "filter_to_high_confidence_loftee",
            [f'gene_symbol="{gene}"']
            + (["mane_select_only=True"] if mane_select_only else [])
            + [f'version="{version}"', "ht=ht"],
        )
        steps.append(
            f"filter_to_high_confidence_loftee(gene_symbol={gene!r}{extra}) keeps "
            f"variants that LOFTEE calls high-confidence pLoF in an Ensembl {gene} "
            "transcript"
            + (" that is MANE Select" if mane_select_only else "")
            + ", and trims vep.transcript_consequences to those transcripts."
        )
        applied.append(
            "LOFTEE: HC in an Ensembl transcript of the gene"
            + (" (MANE Select)." if mane_select_only else ".")
        )
        not_applied.append("LOFTEE flags (e.g. SINGLE_EXON) do not exclude variants.")
    if max_af is not None:
        lines += _call("ht", "filter_by_max_af", [repr(max_af), "ht=ht"])
        steps.append(
            f"filter_by_max_af({max_af!r}) keeps variants whose adj AF in {data_type} "
            f"is <= {max_af!r} (variants with AN = 0 are dropped)."
        )
        applied.append(f"Frequency: adj AF in {data_type} <= {max_af!r}.")
    else:
        not_applied.append("No frequency filter.")
    lines += [
        'adj = ht.freq[ht.freq_index_dict["adj"]]',
        "result = ht.select(",
        "    AC=adj.AC,",
        "    AN=adj.AN,",
        "    AF=adj.AF,",
        "    homozygote_count=adj.homozygote_count,",
        "    filters=ht.filters,",
        "    most_severe_consequence=ht.vep.most_severe_consequence,",
        ")",
    ]
    steps.append(
        "The result has one row per variant with its adj AC, AN, AF, homozygote "
        "count, filters, and most severe consequence; n_rows is the count."
    )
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
        },
        code="\n".join(lines) + "\n",
        steps=steps,
        filters_applied=applied + [ADJ],
        filters_not_applied=not_applied,
        caveats=[
            f"Only {data_type} (v{version}); the other data type is not checked. A "
            "variant can PASS in one data type and fail in the other.",
            "UTR and intronic variants of coding genes are outside the gene list.",
            "These counts are not the constraint observed counts (rare PASS exome "
            "SNVs only; see gene_constraint).",
        ],
    )


def gene_constraint(gene: str) -> Recipe:
    """
    Build the toolbox code for a gene's constraint metrics.

    :param gene: GENCODE gene symbol.
    :return: Recipe.
    """
    gene = check_gene(gene)
    version = release_version("exomes")
    constraint = VARIANT_DATA[version]["dataset_versions"]["constraint"]
    code = "\n".join(
        [
            "from gnomad_toolbox.filtering.constraint import get_gene_constraint",
            "",
            *_call("ht", "get_gene_constraint", [f'"{gene}"', f'version="{version}"']),
            "result = ht.select(",
            "    loeuf=ht.lof.oe_ci.upper,",
            "    loeuf_percentile=ht.lof.oe_ci.upper_bin_percentile,",
            "    pli=ht.lof.pLI,",
            "    lof_obs=ht.lof.obs,",
            "    lof_exp=ht.lof.exp,",
            "    lof_oe=ht.lof.oe,",
            "    mis_z=ht.mis.z_score,",
            "    mis_obs=ht.mis.obs,",
            "    mis_exp=ht.mis.exp,",
            "    mis_oe=ht.mis.oe,",
            "    syn_z=ht.syn.z_score,",
            "    syn_oe=ht.syn.oe,",
            "    constraint_flags=ht.constraint_flags,",
            ")",
        ]
    )
    return Recipe(
        name="gene_constraint",
        query={"gene": gene},
        code=code + "\n",
        steps=[
            f"get_gene_constraint({gene!r}, version={version!r}) reads the gnomAD "
            f"v{constraint} constraint table (the constraint release paired with "
            f"v{version}) and keeps {gene}'s Ensembl MANE Select and canonical "
            "transcript rows (usually one row with both flags).",
            "LOEUF is lof.oe_ci.upper (lower = more constrained; < 0.45 if a cutoff "
            "is needed), pLI is lof.pLI, missense Z is mis.z_score, and obs/exp/oe "
            "are the observed and expected counts and their ratio.",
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


RECIPES = {
    "lookup_variant": lookup_variant,
    "gene_variants": gene_variants,
    "gene_constraint": gene_constraint,
}


def answer(recipe: Recipe, limit: int = 50, use_cache: bool = True) -> Dict[str, Any]:
    """
    Run a recipe's code and combine its result with the explanation.

    :param recipe: Recipe to run.
    :param limit: Maximum rows returned per Table.
    :param use_cache: Whether to reuse cached outputs of identical runs.
    :return: Dict with 'answer' (the result), 'code', 'steps', 'filters_applied',
        'filters_not_applied', 'caveats', and 'source'.
    """
    run = run_code(recipe.code, limit=limit, use_cache=use_cache)
    out = asdict(recipe)
    out["ok"] = run["ok"]
    if run["ok"]:
        out["answer"] = run["result"]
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
