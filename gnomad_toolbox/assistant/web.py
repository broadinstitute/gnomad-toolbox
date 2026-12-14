"""
``gnomad-toolbox ui``: a local web page for the recipes and the code runner.

The page is served on the loopback address with a random token in its URL (as
Jupyter does), and the API only accepts JSON requests that carry the token and a
local ``Host`` header, so other websites open in the browser cannot run code.
"""

import ast
import contextlib
import errno
import hmac
import html
import inspect
import json
import os
import re
import secrets
import tempfile
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple
from urllib.parse import parse_qs, urlparse

from gnomad_toolbox.assistant.columns import describe_columns, describe_variant_columns
from gnomad_toolbox.assistant.examples import notebook_examples
from gnomad_toolbox.assistant.functions import function_docs, public_functions
from gnomad_toolbox.assistant.recipes import (
    DATA_TYPES,
    GENE_RE,
    VARIANT_RE,
    age_distribution,
    answer,
    constraint_plofs,
    freq_bin_counts,
    gene_constraint,
    gene_list_constraint,
    gene_list_variants,
    gene_variants,
    lookup_variant,
    lookup_variants,
    read_list,
    recipe_dict,
    region_allele_number,
    region_coverage,
    region_list_variants,
    region_pext,
    region_variants,
    release_versions,
    variant_pext,
)
from gnomad_toolbox.assistant.runner import (
    cache_usage,
    cancel,
    clear_cache,
    progress,
    redraw_figure,
    run_code,
    similar_gene_symbols,
)

PAGE_PATH = os.path.join(os.path.dirname(__file__), "data", "ui.html")
# The README's setup section, which the page links to; a source checkout has it, an
# installed package does not.
README_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "README.md",
)
README_SECTION = "### Getting started"
# The page can show the gnomAD browser in a frame; answers never come from it.
BROWSER_URL = "https://gnomad.broadinstitute.org"
TOKEN_ENV = "GNOMAD_TOOLBOX_UI_TOKEN"
LOCAL_HOSTS = {"localhost", "127.0.0.1", "::1"}
MAX_BODY = 1_000_000
# The most rows of a table the page downloads; ui.html's DOWNLOAD_MAX matches it.
MAX_DOWNLOAD_ROWS = 100_000
# Control characters in a request line are logged escaped, so a client cannot send
# terminal escape sequences to the terminal running the server.
CONTROL_CHARS = str.maketrans(
    {c: f"\\x{c:02x}" for c in [*range(0x20), *range(0x7F, 0xA0)]}
)
INTERVAL_RE = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT|M):(\d+)-(\d+)", re.I)
REDIRECT_PAGE = """<!doctype html>
<meta charset="utf-8">
<meta http-equiv="refresh" content="0; url={url}">
<title>gnomad-toolbox</title>
<p>Opening the gnomad-toolbox page. If nothing happens, <a href="{url}">open it</a>.</p>
"""


def _flag(payload: Dict[str, Any], key: str, default: bool = False) -> bool:
    """
    Read a boolean field.

    :param payload: Request JSON.
    :param key: Field name.
    :param default: Value when the field is missing.
    :return: Value.
    :raises ValueError: If the field is not a boolean.
    """
    value = payload.get(key, default)
    if not isinstance(value, bool):
        raise ValueError(f"{key} must be true or false")
    return value


def _limit(payload: Dict[str, Any]) -> int:
    """
    Read the row limit (1-1000, default 50).

    :param payload: Request JSON.
    :return: Limit.
    :raises ValueError: If it is not an integer in range.
    """
    limit = payload.get("limit", 50)
    if not isinstance(limit, int) or isinstance(limit, bool) or not 1 <= limit <= 1000:
        raise ValueError("limit must be a whole number from 1 to 1000")
    return limit


def _max_af(payload: Dict[str, Any]) -> Optional[float]:
    """
    Read the optional maximum allele frequency.

    :param payload: Request JSON.
    :return: Value, or None.
    :raises ValueError: If it is not a number from 0 to 1.
    """
    value = payload.get("max_af")
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("max_af must be a number")
    if not 0 <= value <= 1:
        raise ValueError("max_af must be between 0 and 1")
    return float(value)


def _columns(payload: Dict[str, Any]) -> Optional[List[str]]:
    """
    Read the optional list of column IDs to show.

    :param payload: Request JSON.
    :return: Column IDs, or None for the recipe's default columns.
    :raises ValueError: If it is not a list of strings.
    """
    value = payload.get("columns")
    if value is None:
        return None
    if not isinstance(value, list) or not all(isinstance(c, str) for c in value):
        raise ValueError("columns must be a list of column IDs")
    return value


def _group_by(payload: Dict[str, Any]) -> Optional[List[str]]:
    """
    Read the optional columns to group variants by.

    :param payload: Request JSON.
    :return: Column IDs (one ID is a list of one), or None (also for "" and []) to
        not group the variants.
    :raises ValueError: If it is neither a column ID nor a list of them.
    """
    value = payload.get("group_by")
    if value in (None, "", []):
        return None
    if isinstance(value, str):
        return [value]
    if not isinstance(value, list) or not all(isinstance(c, str) for c in value):
        raise ValueError("group_by must be a column ID or a list of column IDs")
    return value


def _aggregates(payload: Dict[str, Any]) -> Optional[List[str]]:
    """
    Read the optional aggregations of each group, or of all the variants.

    :param payload: Request JSON.
    :return: Aggregations, e.g. ["sum:freq[adj].AF"], or None (also for []).
    :raises ValueError: If it is not a list of strings.
    """
    value = payload.get("aggregates")
    if value in (None, []):
        return None
    if not isinstance(value, list) or not all(isinstance(a, str) for a in value):
        raise ValueError(
            "aggregates must be a list of NAME:COLUMN strings, e.g. 'sum:freq[adj].AF'"
        )
    return value


def _items(payload: Dict[str, Any], key: str, kind: str) -> List[str]:
    """
    Read a list of variants, genes, or regions.

    :param payload: Request JSON.
    :param key: Field name, e.g. "variants".
    :param kind: "variant", "gene", or "region".
    :return: Entries: the list as given, or text read with recipes.read_list (one per
        line; VCF, BED, TSV, and CSV lines are read as from a file).
    :raises ValueError: If it is neither a list of strings nor text.
    """
    value = payload.get(key)
    if isinstance(value, str):
        return read_list(value, kind)["items"]
    if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
        raise ValueError(f"{key} must be a list of strings, or text with one per line")
    return value


def _transcript_options(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Read which transcripts give consequences, and the VEP version, of a variant list.

    :param payload: Request JSON (``mane_select_only`` and ``canonical_only`` flags,
        and ``vep_version``: "105", the default, or "115").
    :return: Keyword arguments of the variant list recipes.
    :raises ValueError: If vep_version is not a string or a number.
    """
    vep_version = payload.get("vep_version", "105")
    if isinstance(vep_version, bool) or not isinstance(vep_version, (str, int)):
        raise ValueError("vep_version must be '105' or '115'")
    return {
        "mane_select_only": _flag(payload, "mane_select_only"),
        "canonical_only": _flag(payload, "canonical_only"),
        "vep_version": vep_version,
    }


def _recipe_response(build: Callable[[], Any], payload: Dict[str, Any]):
    """
    Build a recipe and run it, or return only its code and explanation.

    :param build: Function returning the recipe.
    :param payload: Request JSON (``code_only``, ``limit``, ``no_cache``).
    :return: Recipe dict or answer dict.
    """
    recipe = build()
    pages = browser_pages(recipe.code)
    if _flag(payload, "code_only"):
        return {**recipe_dict(recipe), "browser_pages": pages}
    out = answer(
        recipe, limit=_limit(payload), use_cache=not _flag(payload, "no_cache")
    )
    gene = recipe.query.get("gene")
    if isinstance(gene, str) and _gene_not_found(out):
        out["suggestions"] = similar_gene_symbols(gene)
    return {**out, "browser_pages": pages}


def _gene_not_found(out: Dict[str, Any]) -> bool:
    """
    Tell whether an answer found no gene by its symbol.

    :param out: Answer dict.
    :return: True if the summary says "Not found", or the error is that GENCODE has
        no gene by that symbol.
    """
    summary = out.get("summary") or {}
    return summary.get("value") == "Not found" or "No interval found for gene" in str(
        out.get("error", "")
    )


def _variant(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a variant lookup.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: lookup_variant(
            str(payload.get("variant", "")),
            data_types=_data_types(payload, DATA_TYPES),
            ancestry=_flag(payload, "ancestry"),
            transcripts=_flag(payload, "transcripts"),
            plot=_flag(payload, "plot"),
            columns=_columns(payload),
        ),
        payload,
    )


def _gene(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a gene variant list.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: gene_variants(
            str(payload.get("gene", "")),
            plof=_flag(payload, "plof"),
            missense=_flag(payload, "missense"),
            synonymous=_flag(payload, "synonymous"),
            other=_flag(payload, "other"),
            lof_hc=_flag(payload, "lof_hc"),
            **_transcript_options(payload),
            max_af=_max_af(payload),
            pass_only=_flag(payload, "pass_only", True),
            data_type=_data_type(payload),
            columns=_columns(payload),
            group_by=_group_by(payload),
            aggregates=_aggregates(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _constraint(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a gene constraint lookup.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: gene_constraint(
            str(payload.get("gene", "")),
            columns=_columns(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _variant_list(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a lookup of a list of variants.

    :param payload: Request JSON (``variants``: a list or text, see _items).
    :return: Response.
    """
    return _recipe_response(
        lambda: lookup_variants(
            _items(payload, "variants", "variant"),
            data_types=_data_types(payload, DATA_TYPES),
            ancestry=_flag(payload, "ancestry"),
            transcripts=_flag(payload, "transcripts"),
            plot=_flag(payload, "plot"),
            columns=_columns(payload),
        ),
        payload,
    )


def _gene_list(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle the variants of a list of genes.

    :param payload: Request JSON (``genes``: a list or text, see _items).
    :return: Response.
    """
    return _recipe_response(
        lambda: gene_list_variants(
            _items(payload, "genes", "gene"),
            plof=_flag(payload, "plof"),
            missense=_flag(payload, "missense"),
            synonymous=_flag(payload, "synonymous"),
            other=_flag(payload, "other"),
            lof_hc=_flag(payload, "lof_hc"),
            **_transcript_options(payload),
            max_af=_max_af(payload),
            pass_only=_flag(payload, "pass_only", True),
            data_type=_data_type(payload),
            columns=_columns(payload),
            group_by=_group_by(payload),
            aggregates=_aggregates(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _region_list(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle the variants in a list of regions.

    :param payload: Request JSON (``regions``: a list or text, see _items).
    :return: Response.
    """
    return _recipe_response(
        lambda: region_list_variants(
            _items(payload, "regions", "region"),
            plof=_flag(payload, "plof"),
            missense=_flag(payload, "missense"),
            synonymous=_flag(payload, "synonymous"),
            other=_flag(payload, "other"),
            **_transcript_options(payload),
            max_af=_max_af(payload),
            pass_only=_flag(payload, "pass_only", True),
            data_type=_data_type(payload),
            columns=_columns(payload),
            group_by=_group_by(payload),
            aggregates=_aggregates(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _constraint_list(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle the constraint metrics of a list of genes.

    :param payload: Request JSON (``genes``: a list or text, see _items).
    :return: Response.
    """
    return _recipe_response(
        lambda: gene_list_constraint(
            _items(payload, "genes", "gene"),
            columns=_columns(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _read_list(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Read an uploaded file's variants, genes, or regions, for a list form.

    :param payload: Request JSON (``text``, ``kind``, and optional ``filename``).
    :return: See recipes.read_list.
    :raises ValueError: If text or filename is not a string.
    """
    text, filename = payload.get("text"), payload.get("filename", "")
    if not isinstance(text, str) or not isinstance(filename, str):
        raise ValueError("text and filename must be strings")
    return read_list(text, str(payload.get("kind", "")), filename)


def _data_type(payload: Dict[str, Any]) -> str:
    """
    Read the data type, exomes or genomes (default exomes).

    :param payload: Request JSON.
    :return: Data type.
    :raises ValueError: If it is neither.
    """
    data_type = payload.get("data_type", "exomes")
    if data_type not in ("exomes", "genomes"):
        raise ValueError("data_type must be exomes or genomes")
    return data_type


def _data_types(
    payload: Dict[str, Any], default: Sequence[str], key: str = "data_types"
) -> List[str]:
    """
    Read a list of data types.

    :param payload: Request JSON.
    :param default: Value when the field is missing.
    :param key: Field name.
    :return: Data types.
    :raises ValueError: If it is not a list of names.
    """
    data_types = payload.get(key, list(default))
    if not isinstance(data_types, list) or not all(
        isinstance(d, str) for d in data_types
    ):
        raise ValueError(f"{key} must be a list of names")
    return data_types


def _af_cutoffs(payload: Dict[str, Any]) -> List[float]:
    """
    Read the allele frequency bin edges.

    :param payload: Request JSON.
    :return: Edges.
    :raises ValueError: If they are not a list of numbers.
    """
    cutoffs = payload.get("af_cutoffs", [0.0001, 0.001, 0.01])
    if not isinstance(cutoffs, list) or not all(
        isinstance(c, (int, float)) and not isinstance(c, bool) for c in cutoffs
    ):
        raise ValueError("af_cutoffs must be a list of numbers")
    return [float(c) for c in cutoffs]


def _region(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a region's variant list.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: region_variants(
            str(payload.get("region", "")),
            plof=_flag(payload, "plof"),
            missense=_flag(payload, "missense"),
            synonymous=_flag(payload, "synonymous"),
            other=_flag(payload, "other"),
            **_transcript_options(payload),
            max_af=_max_af(payload),
            pass_only=_flag(payload, "pass_only", True),
            data_type=_data_type(payload),
            columns=_columns(payload),
            group_by=_group_by(payload),
            aggregates=_aggregates(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _constraint_plofs(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle the pLoF variants counted in a gene's constraint.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: constraint_plofs(str(payload.get("gene", ""))), payload
    )


def _age(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle the age distribution of a variant's carriers.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: age_distribution(
            str(payload.get("variant", "")),
            data_types=_data_types(payload, ("exomes", "genomes")),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _freq_bins(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle variant counts by frequency bin in a gene or region.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: freq_bin_counts(
            str(payload.get("where", "")),
            af_cutoffs=_af_cutoffs(payload),
            singletons=_flag(payload, "singletons", True),
            doubletons=_flag(payload, "doubletons", True),
            pass_only=_flag(payload, "pass_only", True),
            data_type=_data_type(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _pext(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a variant's pext score.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: variant_pext(
            str(payload.get("variant", "")),
            tissues=_flag(payload, "tissues", True),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _pext_region(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle base-level pext scores across a gene or region.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: region_pext(str(payload.get("where", "")), plot=_flag(payload, "plot")),
        payload,
    )


def _coverage(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle read depth across a gene or region.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: region_coverage(
            str(payload.get("where", "")),
            data_type=_data_type(payload),
            plot=_flag(payload, "plot"),
        ),
        payload,
    )


def _allele_number(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle the allele number at each base of a gene or region.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: region_allele_number(
            str(payload.get("where", "")), data_type=_data_type(payload)
        ),
        payload,
    )


def _contig(contig: str) -> str:
    """
    Write a contig as the gnomAD browser does.

    :param contig: Contig, with or without "chr".
    :return: Contig without "chr", e.g. "1", "X", or "M".
    """
    contig = re.sub(r"^chr", "", contig, flags=re.I).upper()
    return "M" if contig == "MT" else contig


def browser_pages(code: str) -> List[Dict[str, str]]:
    """
    Find gnomAD browser pages for the variants, genes, and regions code asks about.

    Reads the arguments of toolbox calls that are literals, or names assigned a
    literal: variant IDs (``variant`` or ``variants``), or ``contig``, ``position``,
    ``ref``, and ``alt``; gene symbols (``gene_symbol``, ``gene``, or ``genes``);
    ``intervals`` such as "chr11:113409605-113475692", which Hail reads as ending
    before 113475692; and ``regions`` (filter_by_regions), which include their end.

    :param code: Python code.
    :return: Pages, variants first, then genes, then regions, each with a ``path``
        (e.g. "variant/1-55051215-G-GA") and a ``label``.
    """
    try:
        tree = ast.parse(code)
    except SyntaxError:
        return []
    names = {
        node.targets[0].id: node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        and len(node.targets) == 1
        and isinstance(node.targets[0], ast.Name)
        and isinstance(node.value, (ast.Constant, ast.List, ast.Tuple))
    }

    def literal(node: Any) -> Any:
        """Return a literal argument (resolving assigned names), else None."""
        node = names.get(node.id, node) if isinstance(node, ast.Name) else node
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, (ast.List, ast.Tuple)):
            return [literal(e) for e in node.elts]
        return None

    funcs = public_functions()
    found: Dict[str, List[Tuple[str, ...]]] = {"variant": [], "gene": [], "region": []}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        name = func.id if isinstance(func, ast.Name) else getattr(func, "attr", "")
        if name not in funcs:
            continue
        sig = inspect.signature(funcs[name])
        try:
            bound = sig.bind_partial(
                *node.args, **{k.arg: k.value for k in node.keywords if k.arg}
            )
        except TypeError:
            continue
        nodes = dict(bound.arguments)
        for param in sig.parameters.values():
            if param.kind == param.VAR_KEYWORD:
                nodes.update(nodes.pop(param.name, {}))
        args = {k: literal(v) for k, v in nodes.items()}
        listed = args.get("variants")
        variants = [
            m.groups()
            for v in (listed if isinstance(listed, list) else [args.get("variant")])
            for m in [VARIANT_RE.fullmatch(str(v or "").strip())]
            if m
        ]
        if not variants and all(
            args.get(k) is not None for k in ("contig", "position", "ref", "alt")
        ):
            variants = [tuple(args[k] for k in ("contig", "position", "ref", "alt"))]
        for variant in variants:
            contig, position, ref, alt = (str(x) for x in variant)
            found["variant"].append(
                (_contig(contig), position, ref.upper(), alt.upper())
            )
        for key in ("gene_symbol", "gene", "genes"):
            value = args.get(key)
            for g in value if isinstance(value, list) else [value]:
                if isinstance(g, str) and GENE_RE.fullmatch(g):
                    found["gene"].append((g.upper(),))
        intervals = args.get("intervals")
        for v in intervals if isinstance(intervals, list) else [intervals]:
            m = INTERVAL_RE.fullmatch(str(v or "").strip())
            if m:
                # Hail intervals exclude their end; browser regions include it.
                end = max(int(m[2]), int(m[3]) - 1)
                found["region"].append((_contig(m[1]), m[2], str(end)))
        # filter_by_regions' regions include both ends, as browser regions do.
        regions = args.get("regions")
        for v in regions if isinstance(regions, list) else []:
            m = INTERVAL_RE.fullmatch(str(v or "").strip())
            if m:
                found["region"].append((_contig(m[1]), m[2], m[3]))
    pages: List[Dict[str, str]] = []
    for kind, items in found.items():
        for item in items:
            page_id = "-".join(item)
            path = f"{kind}/{page_id}"
            if all(p["path"] != path for p in pages):
                pages.append({"path": path, "label": f"{kind} {page_id}"})
    return pages


def _table_columns(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    List the columns of a release table, for the column picker.

    :param payload: Request JSON: ``table`` (exomes, genomes, joint, or constraint),
        or ``tables`` (those a variant lookup reads: the columns it can add).
    :return: See columns.describe_columns and columns.describe_variant_columns.
    """
    if "tables" in payload:
        return describe_variant_columns(_data_types(payload, [], "tables"))
    return describe_columns(str(payload.get("table", "")))


def _run(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Run the user's own toolbox code.

    :param payload: Request JSON (``code``, ``limit``, ``no_cache``).
    :return: Runner output, with the gnomAD browser pages the code asks about.
    """
    code = payload.get("code")
    if not isinstance(code, str) or not code.strip():
        raise ValueError("code must be Python that assigns `result`")
    out = run_code(
        code, limit=_limit(payload), use_cache=not _flag(payload, "no_cache")
    )
    return {**out, "browser_pages": browser_pages(code)}


def _rows(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Run an answer's code again keeping every row of its tables, for a download.

    :param payload: Request JSON: ``code`` (the code that gave the answer) and
        ``rows`` (the most rows of any of its tables, from the answer's n_rows).
    :return: Runner output (see runner.run_code), with every row of each table.
    :raises ValueError: If code is missing, or rows is not a whole number from 1 to
        MAX_DOWNLOAD_ROWS.
    """
    code = payload.get("code")
    if not isinstance(code, str) or not code.strip():
        raise ValueError("code must be the code that gave the answer")
    rows = payload.get("rows")
    if not isinstance(rows, int) or isinstance(rows, bool) or rows < 1:
        raise ValueError("rows must be a whole number of rows")
    if rows > MAX_DOWNLOAD_ROWS:
        raise ValueError(
            f"The table has {rows:,} rows; the page downloads at most "
            f"{MAX_DOWNLOAD_ROWS:,}. Write it to a file in your own Hail session "
            "instead, e.g. ht.export('rows.tsv.bgz')."
        )
    return run_code(code, limit=rows, use_cache=not _flag(payload, "no_cache"))


def _figure(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Draw an answer's figure in an image format, to save it.

    :param payload: Request JSON: ``code`` (the code that drew the figure) and
        ``format`` ("png", "svg", or "pdf").
    :return: See runner.redraw_figure.
    :raises ValueError: If code is missing or the format is not known.
    """
    code = payload.get("code")
    if not isinstance(code, str) or not code.strip():
        raise ValueError("code must be the code that drew the figure")
    return redraw_figure(code, str(payload.get("format", "")))


def _function_docs(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Give the docs of the toolbox functions a piece of code calls, for "Run it yourself".

    :param payload: Request JSON (``code``).
    :return: ``functions``: see functions.function_docs.
    :raises ValueError: If code is not a string.
    """
    code = payload.get("code")
    if not isinstance(code, str):
        raise ValueError("code must be a string")
    return {"functions": function_docs(code)}


def _shown_dir(path: str) -> str:
    """
    Shorten a path in the home directory to start with ~.

    :param path: Absolute path.
    :return: The path, e.g. "~/.cache/gnomad-toolbox".
    """
    home = os.path.expanduser("~")
    if path == home or path.startswith(home + os.sep):
        return "~" + path[len(home) :]
    return path


def _cache(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Measure the cache, for the page's Options.

    :param payload: Request JSON (unused).
    :return: See runner.cache_usage; 'dir' starts with ~ when in the home directory.
    """
    usage = cache_usage()
    return {**usage, "dir": _shown_dir(usage["dir"])}


def _clear_cache(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Clear the cache, from the page's Options.

    :param payload: Request JSON (unused).
    :return: See runner.clear_cache, with 'usage': the cache afterwards (see _cache).
    """
    return {**clear_cache(), "usage": _cache(payload)}


def _progress(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Report the progress of the run in Hail, for the page's progress bar.

    :param payload: Request JSON (unused).
    :return: See runner.progress.
    """
    return progress()


def _cancel(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Cancel the run in Hail (and any waiting for it).

    :param payload: Request JSON (unused).
    :return: See runner.cancel.
    """
    return cancel()


ROUTES = {
    "/api/variant": _variant,
    "/api/gene": _gene,
    "/api/region": _region,
    "/api/variant_list": _variant_list,
    "/api/gene_list": _gene_list,
    "/api/region_list": _region_list,
    "/api/constraint": _constraint,
    "/api/constraint_list": _constraint_list,
    "/api/constraint_plofs": _constraint_plofs,
    "/api/age": _age,
    "/api/freq_bins": _freq_bins,
    "/api/pext": _pext,
    "/api/pext_region": _pext_region,
    "/api/coverage": _coverage,
    "/api/allele_number": _allele_number,
    "/api/run": _run,
    "/api/columns": _table_columns,
    "/api/read_list": _read_list,
    "/api/function_docs": _function_docs,
    "/api/figure": _figure,
    "/api/rows": _rows,
    "/api/cache": _cache,
    "/api/clear_cache": _clear_cache,
    "/api/progress": _progress,
    "/api/cancel": _cancel,
}


def handle_api(path: str, payload: Any) -> Tuple[int, Dict[str, Any]]:
    """
    Answer one API request.

    :param path: Request path, e.g. ``/api/variant``.
    :param payload: Parsed request JSON.
    :return: HTTP status and response JSON. Invalid input is a 400 with ``error``;
        a failed run is a 200 with ``ok`` false, as from the CLI.
    """
    route = ROUTES.get(path)
    if route is None:
        return HTTPStatus.NOT_FOUND, {"error": f"no API endpoint {path}"}
    if not isinstance(payload, dict):
        return HTTPStatus.BAD_REQUEST, {"error": "send a JSON object"}
    try:
        return HTTPStatus.OK, route(payload)
    except ValueError as e:
        return HTTPStatus.BAD_REQUEST, {"error": str(e)}


def make_handler(token: str, page: str, bind_host: str = "") -> type:
    """
    Build the request handler for one server.

    :param token: Token required in the page URL and in every API request.
    :param page: HTML of the page.
    :param bind_host: Address the server listens on; accepted as a ``Host`` too.
    :return: Handler class.
    """
    hosts = LOCAL_HOSTS | (
        {bind_host} if bind_host not in ("", "0.0.0.0", "::") else set()
    )

    class Handler(BaseHTTPRequestHandler):
        """Serve the page and the JSON API."""

        server_version = "gnomad-toolbox-ui"

        def _host_ok(self) -> bool:
            """Refuse other host names, so DNS rebinding cannot reach the API."""
            host = urlparse(f"//{self.headers.get('Host', '')}").hostname or ""
            return host in hosts

        def _token_ok(self, given: str) -> bool:
            """Compare a token in constant time."""
            return hmac.compare_digest(given.encode(), token.encode())

        def _send(
            self, status: int, body: bytes, content_type: str, nonce: str = ""
        ) -> None:
            """Send a response with headers that keep the page to itself."""
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header(
                "Content-Security-Policy",
                f"default-src 'none'; script-src 'nonce-{nonce}'; style-src "
                f"'unsafe-inline'; connect-src 'self'; img-src data:; "
                f"frame-src {BROWSER_URL}; "
                "frame-ancestors 'none'",
            )
            self.end_headers()
            self.wfile.write(body)

        def _json(self, status: int, data: Dict[str, Any]) -> None:
            """Send JSON."""
            self._send(status, json.dumps(data).encode(), "application/json")

        def do_GET(self) -> None:  # noqa: N802 (http.server's method name)
            """Serve the page when the URL has the token."""
            url = urlparse(self.path)
            if url.path not in ("/", "/readme"):
                self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
                return
            given = parse_qs(url.query).get("token", [""])[0]
            if not self._host_ok() or not self._token_ok(given):
                self._send(
                    HTTPStatus.FORBIDDEN,
                    b"Open the URL that `gnomad-toolbox ui` printed (it has the token).",
                    "text/plain; charset=utf-8",
                )
                return
            if url.path == "/readme":
                section = readme_section()
                if section is None:
                    self._send(
                        HTTPStatus.NOT_FOUND,
                        b"This installation has no README.md; see "
                        b"https://github.com/broadinstitute/gnomad-toolbox",
                        "text/plain; charset=utf-8",
                    )
                    return
                self._send(HTTPStatus.OK, section.encode(), "text/plain; charset=utf-8")
                return
            nonce = secrets.token_urlsafe(16)
            html = page.replace("__TOKEN__", token).replace("__NONCE__", nonce)
            self._send(HTTPStatus.OK, html.encode(), "text/html; charset=utf-8", nonce)

        def do_POST(self) -> None:  # noqa: N802 (http.server's method name)
            """Answer an API request that has the token, a local Host, and JSON."""
            if not self._host_ok() or not self._token_ok(
                self.headers.get("X-Toolbox-Token", "")
            ):
                self._json(HTTPStatus.FORBIDDEN, {"error": "missing or wrong token"})
                return
            if self.headers.get_content_type() != "application/json":
                self._json(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, {"error": "send JSON"})
                return
            length = int(self.headers.get("Content-Length") or 0)
            if length > MAX_BODY:
                self._json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"error": "too large"})
                return
            try:
                payload = json.loads(self.rfile.read(length) or b"null")
            except ValueError:
                self._json(HTTPStatus.BAD_REQUEST, {"error": "invalid JSON"})
                return
            self._json(*handle_api(urlparse(self.path).path, payload))

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            """Log requests without the query string, which holds the token."""
            path = urlparse(getattr(self, "path", "")).path
            status = args[1] if len(args) > 1 else ""
            line = f"{getattr(self, 'command', '-')} {path} {status}"
            print(line.translate(CONTROL_CHARS), flush=True)

    return Handler


def readme_section(
    path: str = README_PATH, heading: str = README_SECTION
) -> Optional[str]:
    """
    Read one section of the README, for the page's setup link.

    :param path: README file.
    :param heading: The section's heading line, e.g. "### Getting started".
    :return: The section, from its heading to the next heading of the same or a
        higher level (lines in code blocks are not headings), or None if the README
        or the section is missing.
    """
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except OSError:
        return None
    if heading not in lines:
        return None
    start = lines.index(heading)
    level = len(heading.split(" ")[0])
    end, fenced = len(lines), False
    for i in range(start + 1, len(lines)):
        if lines[i].startswith("```"):
            fenced = not fenced
        marks = re.match(r"(#+) ", lines[i])
        if not fenced and marks and len(marks.group(1)) <= level:
            end = i
            break

    return "\n".join(lines[start:end]).rstrip() + "\n"


def load_page() -> str:
    """
    Read the page and put the notebook examples in it.

    :return: HTML, with the token and nonce still to be filled in per request.
    """
    with open(PAGE_PATH, encoding="utf-8") as f:
        page = f.read()
    # Escaping "<" keeps any text in the examples from closing the script element.
    examples = json.dumps(notebook_examples()).replace("<", "\\u003c")
    versions = json.dumps(release_versions())
    return page.replace("__EXAMPLES__", examples).replace("__VERSIONS__", versions)


def open_in_browser(url: str) -> str:
    """
    Open the page through a redirect file that only the current user can read.

    Browsers are started with the address they open as a command-line argument,
    which other users of the computer can read from the process list. Opening a
    private file that redirects to the address keeps the token off command lines,
    as Jupyter does.

    :param url: Page address, with its token.
    :return: Path of the redirect file, to delete when the server stops.
    """
    fd, path = tempfile.mkstemp(prefix="gnomad-toolbox-ui-", suffix=".html")
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.write(REDIRECT_PAGE.format(url=html.escape(url)))
    webbrowser.open(Path(path).as_uri())
    return path


def serve(
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
    token: Optional[str] = None,
) -> None:
    """
    Serve the page until interrupted.

    :param host: Address to listen on. Keep the default unless running in a
        container, where 0.0.0.0 is needed for a published port.
    :param port: Port.
    :param open_browser: Open the page in the default browser.
    :param token: URL token (default: ``$GNOMAD_TOOLBOX_UI_TOKEN``, else random).
    :return: None.
    """
    token = token or os.environ.get(TOKEN_ENV) or secrets.token_urlsafe(16)
    try:
        server = ThreadingHTTPServer(
            (host, port), make_handler(token, load_page(), host)
        )
    except OSError as e:
        if e.errno != errno.EADDRINUSE:
            raise
        raise SystemExit(
            f"Port {port} is in use (is the page already open?). "
            "Use --port to pick another."
        ) from e
    shown = "127.0.0.1" if host in ("0.0.0.0", "::") else host
    url = f"http://{shown}:{server.server_address[1]}/?token={token}"
    print(f"gnomad-toolbox UI: {url}\nStop it with Ctrl-C.", flush=True)
    redirect = open_in_browser(url) if open_browser else None
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        if redirect:
            with contextlib.suppress(OSError):
                os.remove(redirect)
