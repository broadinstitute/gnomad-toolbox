"""Offline tests of `gnomad-toolbox ui`: input checks, the token, and the page."""

import http.client
import json
import os
import re
import socket
import stat
import subprocess
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from gnomad_toolbox.assistant import examples, web
from gnomad_toolbox.assistant.recipes import (
    MAX_CONSTRAINT_GENES,
    MAX_GENES,
    MAX_REGIONS,
    MAX_VARIANTS,
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOKEN = "test-token"


def refuse(*args, **kwargs):
    """Stand in for anything that would start Hail."""
    raise AssertionError("must not run Hail")


@pytest.fixture
def no_hail(monkeypatch):
    """Make any call that would run Hail fail the test."""
    monkeypatch.setattr(web, "answer", refuse)
    monkeypatch.setattr(web, "run_code", refuse)


@pytest.mark.parametrize(
    "path,payload",
    [
        ("/api/variant", {"variant": "1-55051215-G-GA", "code_only": True}),
        ("/api/gene", {"gene": "PCSK9", "plof": True, "code_only": True}),
        ("/api/constraint", {"gene": "PCSK9", "code_only": True}),
        ("/api/region", {"region": "1-55039447-55064852", "code_only": True}),
        ("/api/constraint_plofs", {"gene": "PCSK9", "code_only": True}),
        ("/api/age", {"variant": "1-55051215-G-GA", "code_only": True}),
        ("/api/freq_bins", {"where": "PCSK9", "code_only": True}),
        ("/api/pext", {"variant": "1-55039870-G-A", "code_only": True}),
        ("/api/pext_region", {"where": "1-55039447-55064852", "code_only": True}),
        ("/api/coverage", {"where": "PCSK9", "code_only": True}),
        ("/api/allele_number", {"where": "PCSK9", "code_only": True}),
        (
            "/api/variant_list",
            {"variants": ["1-55051215-G-GA", "X-31241164-C-T"], "code_only": True},
        ),
        ("/api/gene_list", {"genes": "PCSK9\nLDLR", "plof": True, "code_only": True}),
        (
            "/api/region_list",
            {"regions": ["1-55039447-55064852"], "code_only": True},
        ),
        ("/api/constraint_list", {"genes": ["PCSK9", "LDLR"], "code_only": True}),
    ],
)
def test_code_only_does_not_run(no_hail, path, payload) -> None:
    """`code_only` returns the code, filters, and browser pages without Hail."""
    status, data = web.handle_api(path, payload)
    assert status == 200
    assert "gnomad_toolbox" in data["code"]
    assert data["steps"] and "filters_applied" in data
    assert data["browser_pages"]


def test_recipe_browser_pages(no_hail) -> None:
    """Recipe answers link the variant, gene, or region they are about."""
    cases = [
        ("/api/variant", {"variant": "chr1:55051215:G:GA"}, "variant/1-55051215-G-GA"),
        ("/api/gene", {"gene": "PCSK9", "lof_hc": True}, "gene/PCSK9"),
        ("/api/region", {"region": "1-100-200"}, "region/1-100-200"),
        ("/api/coverage", {"where": "X-5-5"}, "region/X-5-5"),
        ("/api/pext", {"variant": "1-55039870-G-A"}, "variant/1-55039870-G-A"),
    ]
    for path, payload, page in cases:
        status, data = web.handle_api(path, {**payload, "code_only": True})
        assert status == 200
        assert [p["path"] for p in data["browser_pages"]] == [page]


@pytest.mark.parametrize(
    "path,payload,message",
    [
        ("/api/variant", {"variant": "nope"}, "not a variant ID"),
        ("/api/variant", {"variant": "1-1-A-T", "data_types": "exomes"}, "list"),
        ("/api/variant", {"variant": "1-1-A-T", "ancestry": "yes"}, "true or false"),
        (
            "/api/gene",
            {"gene": "PCSK9", "mane_select_only": True, "canonical_only": True},
            "not both",
        ),
        ("/api/region", {"region": "1-1-2000", "vep_version": "110"}, "'115'"),
        ("/api/gene_list", {"genes": ["PCSK9"], "vep_version": [115]}, "'115'"),
        ("/api/gene", {"gene": "PCSK9", "data_type": "joint"}, "exomes or genomes"),
        ("/api/gene", {"gene": "PCSK9", "max_af": 2}, "between 0 and 1"),
        ("/api/gene", {"gene": "PCSK9", "max_af": "0.1"}, "number"),
        ("/api/constraint", {"gene": "bad gene!"}, "not a gene symbol"),
        ("/api/constraint", {"gene": "PCSK9", "limit": 0}, "limit"),
        ("/api/constraint", {"gene": "PCSK9", "limit": True}, "limit"),
        ("/api/region", {"region": "PCSK9"}, "not a region"),
        ("/api/region", {"region": "1-1-2000000"}, "limited to"),
        ("/api/region", {"region": "1-200-100"}, "start"),
        ("/api/freq_bins", {"where": "PCSK9", "af_cutoffs": "0.01"}, "list of numbers"),
        ("/api/freq_bins", {"where": "PCSK9", "af_cutoffs": [2]}, "between 0 and 1"),
        ("/api/freq_bins", {"where": "bad gene!"}, "gene symbol or a region"),
        ("/api/age", {"variant": "1-1-A-T", "data_types": ["joint"]}, "exomes"),
        (
            "/api/coverage",
            {"where": "PCSK9", "data_type": "joint"},
            "exomes or genomes",
        ),
        ("/api/pext", {"variant": "1-1-A-T", "tissues": 1}, "true or false"),
        ("/api/gene", {"gene": "PCSK9", "columns": "filters"}, "list of column IDs"),
        ("/api/gene", {"gene": "PCSK9", "group_by": 3}, "column ID"),
        (
            "/api/gene",
            {"gene": "PCSK9", "columns": ["filters"], "group_by": "filters"},
            "not both",
        ),
        ("/api/region", {"region": "1-1-2", "group_by": "freq[adj]"}, "cannot group"),
        ("/api/gene", {"gene": "PCSK9", "group_by": ["filters", 3]}, "column ID"),
        (
            "/api/gene",
            {"gene": "PCSK9", "aggregates": "sum:freq[adj].AF"},
            "list of NAME:COLUMN strings",
        ),
        (
            "/api/region",
            {"region": "1-1-2", "aggregates": ["sum:filters"]},
            "cannot be aggregated",
        ),
        (
            "/api/gene_list",
            {"genes": ["PCSK9"], "aggregates": ["mean:region_flags.lcr"]},
            "mean does not apply",
        ),
        ("/api/constraint", {"gene": "PCSK9", "columns": ["filters"]}, "not a column"),
        ("/api/columns", {"table": "nope"}, "table must be one of"),
        ("/api/columns", {"tables": "exomes"}, "tables must be a list of names"),
        ("/api/columns", {"tables": []}, "Choose at least one of exomes"),
        ("/api/variant", {"variant": "1-1-A-T", "columns": "cadd"}, "list of column"),
        ("/api/variant", {"variant": "1-1-A-T", "columns": ["filters"]}, "shown already"),
        (
            "/api/variant_list",
            {
                "variants": ["1-1-A-T"],
                "data_types": ["exomes"],
                "columns": ["joint.freq[adj]"],
            },
            "not a column of the exomes table",
        ),
        ("/api/figure", {"format": "svg"}, "code must be the code that drew"),
        ("/api/figure", {"code": "result = 1", "format": "jpg"}, "png, svg, pdf"),
        ("/api/rows", {"rows": 10}, "code must be the code that gave"),
        ("/api/rows", {"code": "result = 1", "rows": 0}, "whole number of rows"),
        ("/api/rows", {"code": "result = 1", "rows": "10"}, "whole number of rows"),
        ("/api/rows", {"code": "result = 1", "rows": True}, "whole number of rows"),
        ("/api/rows", {"code": "result = 1", "rows": 100_001}, "at most 100,000"),
        ("/api/run", {"code": "  "}, "result"),
        ("/api/run", {"code": 1}, "result"),
        ("/api/variant_list", {"variants": [1, 2]}, "list of strings"),
        ("/api/variant_list", {"variants": "rs1\n1-1-A-T"}, "1 of 2 entries"),
        ("/api/gene_list", {"genes": ""}, "The list has no genes"),
        (
            "/api/gene_list",
            {"genes": ["PCSK9"], "group_by": "regions"},
            "or gene_symbols",
        ),
        ("/api/region_list", {"regions": {"a": 1}}, "list of strings"),
        ("/api/constraint_list", {}, "list of strings"),
        ("/api/read_list", {"text": 1, "kind": "gene"}, "must be strings"),
        ("/api/read_list", {"text": "PCSK9", "kind": "nope"}, "kind must be"),
        ("/api/function_docs", {"code": None}, "code must be a string"),
    ],
)
def test_bad_input_is_400(no_hail, path, payload, message) -> None:
    """Invalid input is refused with a message, before anything runs."""
    status, data = web.handle_api(path, payload)
    assert status == 400
    assert message in data["error"]


def test_function_docs_for_the_code(no_hail) -> None:
    """Run it yourself gets the docs of each toolbox function the code calls."""
    code = (
        "from gnomad_toolbox.filtering.variant import get_single_variant\n"
        "result = get_single_variant('1-55051215-G-GA')\n"
    )
    status, data = web.handle_api("/api/function_docs", {"code": code})
    assert status == 200
    (f,) = data["functions"]
    assert f["name"] == "get_single_variant"
    assert f["import"] == code.split("\n")[0]
    assert "Get a single variant" in f["docstring"]


def test_cache_routes(no_hail, monkeypatch, tmp_path) -> None:
    """Options measure the cache, from ~ when it is in the home directory, and clear it."""
    monkeypatch.setenv("HOME", str(tmp_path))
    cache = tmp_path / ".cache" / "gnomad-toolbox"
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(cache))
    (cache / "outputs").mkdir(parents=True)
    (cache / "outputs" / "a.json").write_text("{}")
    status, data = web.handle_api("/api/cache", {})
    assert status == 200 and data["dir"] == "~/.cache/gnomad-toolbox"
    assert data["answers"]["files"] == 1 and data["hail_tmp"]["files"] == 0
    status, data = web.handle_api("/api/clear_cache", {})
    assert status == 200 and data["ok"] and data["answers"]["files"] == 1
    assert data["usage"]["answers"] == {"bytes": 0, "files": 0}
    assert data["usage"]["dir"] == "~/.cache/gnomad-toolbox"


def test_columns_catalog_and_choices(no_hail) -> None:
    """The picker's catalog loads without Hail, and choices reach the code."""
    status, data = web.handle_api("/api/columns", {"table": "genomes"})
    assert status == 200
    assert data["defaults"] == ["freq[adj]", "filters", "vep.most_severe_consequence"]
    assert any(c["id"] == "freq[ami_adj]" for c in data["columns"])
    chosen = {"columns": ["filters", "in_silico_predictors.cadd.phred"]}
    status, data = web.handle_api(
        "/api/gene", {"gene": "PCSK9", **chosen, "code_only": True}
    )
    assert status == 200
    assert "cadd_phred=ht.in_silico_predictors.cadd.phred" in data["code"]
    status, data = web.handle_api(
        "/api/region", {"region": "1-100-200", "group_by": "filters", "code_only": True}
    )
    assert "grouped = ht.group_by(filters=ht.filters)" in data["code"]
    status, data = web.handle_api(
        "/api/gene", {"gene": "PCSK9", "group_by": "", "code_only": True}
    )
    assert status == 200 and "group_by" not in data["code"]
    status, data = web.handle_api(
        "/api/gene",
        {
            "gene": "PCSK9",
            "group_by": ["vep.most_severe_consequence", "filters"],
            "aggregates": ["sum:freq[adj].AF", "counts:vep.variant_class"],
            "code_only": True,
        },
    )
    assert status == 200, data
    assert "filters=ht.filters" in data["code"]
    assert "    counts_variant_class=hl.agg.counter(ht.vep.variant_class)," in (
        data["code"]
    )
    status, data = web.handle_api(
        "/api/region_list",
        {"regions": ["1-100-200"], "aggregates": ["max:freq[adj].AF"], "code_only": True},
    )
    assert status == 200 and "result = ht.aggregate(totals)" in data["code"]
    status, data = web.handle_api(
        "/api/gene", {"gene": "PCSK9", "aggregates": [], "code_only": True}
    )
    assert status == 200 and "aggregate" not in data["code"]


@pytest.mark.parametrize(
    "path,payload",
    [
        ("/api/gene", {"gene": "PCSK9"}),
        ("/api/region", {"region": "1-100-200"}),
        ("/api/gene_list", {"genes": ["PCSK9", "LDLR"]}),
        ("/api/region_list", {"regions": ["1-100-200"]}),
    ],
)
def test_transcripts_and_vep_version(no_hail, path, payload) -> None:
    """The variant lists take the transcripts and VEP version the page sends."""
    status, data = web.handle_api(
        path,
        {**payload, "canonical_only": True, "vep_version": "115", "code_only": True},
    )
    assert status == 200, data
    assert "canonical_only=True" in data["code"]
    assert "ht.vep115.most_severe_consequence" in data["code"]
    assert data["query"]["vep_version"] == "115"
    assert data["query"]["canonical_only"] is True
    status, data = web.handle_api(path, {**payload, "code_only": True})
    assert "use_latest" not in data["code"] and "canonical_only" not in data["code"]
    assert data["query"]["vep_version"] == "105"


def test_progress_and_cancel_endpoints(no_hail) -> None:
    """With nothing running, progress is idle and cancel stops nothing."""
    status, data = web.handle_api("/api/progress", {})
    assert status == 200
    assert (data["running"], data["waiting"], data["job"]) == (False, 0, None)
    assert web.handle_api("/api/cancel", {}) == (200, {"cancelled": False})


def test_list_endpoints(no_hail) -> None:
    """Lists come as JSON lists or text, link each entry, and files are read."""
    status, data = web.handle_api(
        "/api/region_list",
        {"regions": "region\n1-100-200\n2-5-5", "group_by": "regions",
         "code_only": True},
    )
    assert status == 200
    assert data["query"]["regions"] == ["chr1:100-200", "chr2:5-5"]
    assert [p["path"] for p in data["browser_pages"]] == [
        "region/1-100-200", "region/2-5-5",
    ]
    status, data = web.handle_api(
        "/api/read_list",
        {"text": "gene\nPCSK9\nLDLR", "kind": "gene", "filename": "genes.txt"},
    )
    assert (status, data) == (200, {"items": ["PCSK9", "LDLR"], "skipped": 1})


def test_list_limits_match_the_recipes() -> None:
    """The page counts list entries against the limits the recipes enforce."""
    html = Path(web.PAGE_PATH).read_text()
    form = r'<form id="form-(\w+)"(?:(?!</form>).)*?data-max="(\d+)"'
    limits = dict(re.findall(form, html, re.S))
    assert limits == {
        "variant_list": str(MAX_VARIANTS),
        "gene_list": str(MAX_GENES),
        "region_list": str(MAX_REGIONS),
        "constraint_list": str(MAX_CONSTRAINT_GENES),
    }


def test_unknown_path_and_non_object(no_hail) -> None:
    """Unknown endpoints are 404; a JSON array or string is 400."""
    assert web.handle_api("/api/nope", {})[0] == 404
    assert web.handle_api("/api/run", ["code"])[0] == 400


def test_run_and_recipe_options(monkeypatch) -> None:
    """The row limit and the cache switch reach the runner and the recipes."""
    calls = []
    monkeypatch.setattr(
        web, "run_code", lambda code, **kw: calls.append((code, kw)) or {"ok": True}
    )
    monkeypatch.setattr(
        web, "answer", lambda recipe, **kw: calls.append((recipe.name, kw)) or {}
    )
    web.handle_api("/api/run", {"code": "result = 1", "limit": 5, "no_cache": True})
    web.handle_api("/api/constraint", {"gene": "PCSK9"})
    assert calls[0] == ("result = 1", {"limit": 5, "use_cache": False})
    assert calls[1][1] == {"limit": 50, "use_cache": True}


@pytest.mark.parametrize(
    "path,payload,call",
    [
        ("/api/variant", {"variant": "1-55051215-G-GA"}, "plot_frequencies_by_group("),
        ("/api/gene", {"gene": "PCSK9", "plof": True}, "plot_variants(ht, gene="),
        ("/api/constraint", {"gene": "PCSK9"}, "plot_gene_constraint(ht)"),
        ("/api/coverage", {"where": "PCSK9"}, "plot_coverage(ht, gene="),
        ("/api/region", {"region": "1-55039447-55045000"}, "plot_variants("),
        (
            "/api/variant_list",
            {"variants": "1-55051215-G-GA\nX-31241164-C-T"},
            "plot_variant_frequencies(",
        ),
        ("/api/gene_list", {"genes": "PCSK9\nLDLR"}, "plot_variant_counts("),
        (
            "/api/region_list",
            {"regions": "1-55039447-55045000\n19-11089462-11133820"},
            "plot_variant_counts(",
        ),
        ("/api/constraint_list", {"genes": "PCSK9\nLDLR"}, "plot_gene_constraint(ht)"),
        ("/api/age", {"variant": "1-55051215-G-GA"}, "plot_age_distribution("),
        ("/api/freq_bins", {"where": "PCSK9"}, "plot_variant_count_by_freq_bin("),
        ("/api/pext", {"variant": "1-55039870-G-A"}, "plot_pext_by_tissue(ht"),
        ("/api/pext_region", {"where": "PCSK9"}, 'plot_pext(ht, gene="PCSK9"'),
    ],
)
def test_plot_checkbox_adds_the_figure(no_hail, path, payload, call) -> None:
    """The plot checkbox adds the plot call to the code; unchecked, there is none."""
    status, data = web.handle_api(path, {**payload, "plot": True, "code_only": True})
    assert status == 200 and f"figure = {call}" in data["code"]
    status, data = web.handle_api(path, {**payload, "code_only": True})
    assert status == 200 and "figure" not in data["code"]


@pytest.mark.parametrize(
    "code,paths",
    [
        (
            'ht = get_single_variant("1-55051215-G-GA", data_type="exomes")',
            ["variant/1-55051215-G-GA"],
        ),
        (
            "get_pext_for_variant(contig='chrM', position=8602, ref='t', alt='c')",
            ["variant/M-8602-T-C"],
        ),
        (
            # Keyword arguments passed through **kwargs, and a name holding a literal.
            "g = 'drd2'\nx = filter_by_gene_symbol(g)\n"
            "y = get_single_variant_ancestry_callstats(gen_ancs='AFR', "
            "contig='chr22', position=15528692, ref='C', alt='G')",
            ["variant/22-15528692-C-G", "gene/DRD2"],
        ),
        (
            'filter_by_intervals(["chrX:100-200", "chr11:5-6"], padding_bp=10)',
            ["region/X-100-199", "region/11-5-5"],
        ),
        ("get_gene_constraint('CHRNA7')", ["gene/CHRNA7"]),
        (
            # Listed variants, genes, and regions (which include their end).
            "variants = ['1-55051215-G-GA', 'bad']\nget_variants(variants)\n"
            "filter_by_gene_symbols(['PCSK9', 'ldlr'])\n"
            "filter_by_regions(['chr1:100-200'])",
            ["variant/1-55051215-G-GA", "gene/PCSK9", "gene/LDLR", "region/1-100-200"],
        ),
        # Not literals, not toolbox calls, a symbol that is not a gene, or no code.
        ("v = input()\nget_single_variant(v)", []),
        ("print('chr1-55051215-G-GA')", []),
        ("filter_by_gene_symbol('../x?y=1')", []),
        ("get_gnomad_release(data_type='exomes', version='4.1.1')", []),
        ("result = ((", []),
    ],
)
def test_browser_pages_from_code(code, paths) -> None:
    """The browser pages of a code run come from literal toolbox arguments."""
    assert [p["path"] for p in web.browser_pages(code)] == paths


def test_run_returns_browser_pages(monkeypatch) -> None:
    """A code run's response lists the browser pages its code asks about."""
    monkeypatch.setattr(web, "run_code", lambda code, **kw: {"ok": True})
    code = "result = get_gene_constraint('PCSK9')"
    status, out = web.handle_api("/api/run", {"code": code})
    assert status == 200
    assert out["browser_pages"] == [{"path": "gene/PCSK9", "label": "gene PCSK9"}]


@pytest.fixture
def server(no_hail):
    """Serve the real page on a free port."""
    httpd = ThreadingHTTPServer(
        ("127.0.0.1", 0), web.make_handler(TOKEN, web.load_page(), "127.0.0.1")
    )
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield httpd.server_address[1]
    httpd.shutdown()
    httpd.server_close()


def request(port, method, path, body=None, headers=None):
    """Send one request and return the status, headers, and body."""
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
    conn.request(method, path, body=body, headers=headers or {})
    res = conn.getresponse()
    data = res.read()
    conn.close()
    return res.status, res, data


API = {"Content-Type": "application/json", "X-Toolbox-Token": TOKEN}


def test_page_needs_token_and_local_host(server) -> None:
    """The page is served only with the token and a local Host header."""
    assert request(server, "GET", "/")[0] == 403
    assert request(server, "GET", "/?token=wrong")[0] == 403
    evil = {"Host": f"evil.example:{server}"}
    assert request(server, "GET", f"/?token={TOKEN}", headers=evil)[0] == 403
    assert request(server, "GET", "/other")[0] == 404


def test_readme_section(server, tmp_path) -> None:
    """The setup link serves the README's section, with the token, to the next heading."""
    assert request(server, "GET", "/readme")[0] == 403
    status, res, body = request(server, "GET", f"/readme?token={TOKEN}")
    assert status == 200 and res.getheader("Content-Type").startswith("text/plain")
    assert body.decode().startswith("### Getting started\n")
    readme = tmp_path / "README.md"
    readme.write_text(
        "# Top\n### Getting started\nInstall.\n```bash\n# a comment\n```\n"
        "#### Detail\nMore.\n## Next\nNo.\n"
    )
    assert web.readme_section(str(readme)) == (
        "### Getting started\nInstall.\n```bash\n# a comment\n```\n#### Detail\nMore.\n"
    )
    assert web.readme_section(str(tmp_path / "missing.md")) is None
    assert web.readme_section(str(readme), "### Absent") is None


def test_page_has_token_and_nonce(server) -> None:
    """The page gets the token and a fresh script nonce that matches the CSP."""
    status, res, body = request(server, "GET", f"/?token={TOKEN}")
    html = body.decode()
    assert status == 200
    csp = res.getheader("Content-Security-Policy")
    nonce = re.search(r"'nonce-([^']+)'", csp).group(1)
    assert f'<script nonce="{nonce}">' in html
    assert f'const TOKEN = "{TOKEN}";' in html
    assert "__TOKEN__" not in html and "__NONCE__" not in html
    assert "Starting Hail, if it is not running yet, adds 10-30 s." in html
    assert "__VERSIONS__" not in html
    versions = json.loads(re.search(r"const VERSIONS = (.*);\n", html).group(1))
    assert versions["constraint"] == "4.1.2" and versions["joint"] == "4.1"
    assert 'id="hist-list"' in html and "localStorage" in html
    assert 'const BROWSER = "https://gnomad.broadinstitute.org";' in html
    assert "frame-ancestors 'none'" in csp
    # Figures are shown as data: images; nothing else may load images.
    assert "img-src data:;" in csp
    assert 'name="plot"' in html and "function figureView(" in html
    assert res.getheader("Cache-Control") == "no-store"
    second = request(server, "GET", f"/?token={TOKEN}")[1]
    assert second.getheader("Content-Security-Policy") != csp


def test_page_has_examples_and_browser_frame(server) -> None:
    """The page embeds every notebook example and may frame only the gnomAD browser."""
    status, res, body = request(server, "GET", f"/?token={TOKEN}")
    html = body.decode()
    assert status == 200 and "__EXAMPLES__" not in html
    data = re.search(r"const NOTEBOOK_EXAMPLES = (.*);\n", html).group(1)
    assert json.loads(data) == json.loads(json.dumps(examples.notebook_examples()))
    csp = res.getheader("Content-Security-Policy")
    assert "frame-src https://gnomad.broadinstitute.org;" in csp
    assert 'id="gb-frame"' in html and "allow-top-navigation" not in html


def test_examples_cannot_end_the_script(monkeypatch) -> None:
    """Text in an example is escaped so it cannot close the page's script."""
    sneaky = [{"file": "x", "title": "</script><script>alert(1)</script>"}]
    monkeypatch.setattr(web, "notebook_examples", lambda: sneaky)
    page = web.load_page()
    assert "</script><script>alert(1)" not in page
    data = re.search(r"const NOTEBOOK_EXAMPLES = (.*);\n", page).group(1)
    assert json.loads(data) == sneaky


def test_api_checks(server) -> None:
    """The API needs the token, a local Host, JSON, and a modest body."""
    body = json.dumps({"gene": "PCSK9", "code_only": True}).encode()
    no_token = {"Content-Type": "application/json"}
    assert request(server, "POST", "/api/constraint", body, no_token)[0] == 403
    evil = {**API, "Host": "evil.example"}
    assert request(server, "POST", "/api/constraint", body, evil)[0] == 403
    text = {**API, "Content-Type": "text/plain"}
    assert request(server, "POST", "/api/constraint", body, text)[0] == 415
    assert request(server, "POST", "/api/constraint", b"{", API)[0] == 400
    big = {**API, "Content-Length": str(web.MAX_BODY + 1)}
    assert request(server, "POST", "/api/constraint", b"{}", big)[0] == 413
    status, _, data = request(server, "POST", "/api/constraint", body, API)
    assert status == 200
    assert "get_gene_constraint" in json.loads(data)["code"]


def test_token_not_logged(server, capsys) -> None:
    """Request logs leave out the query string, which holds the token."""
    request(server, "GET", f"/?token={TOKEN}")
    out = capsys.readouterr().out
    assert "GET / 200" in out
    assert TOKEN not in out


def test_log_escapes_control_characters(server, capsys) -> None:
    """A request line with terminal escape codes is logged with them escaped."""
    with socket.create_connection(("127.0.0.1", server), timeout=10) as conn:
        conn.sendall(b"GET /\x1b[2K\x1b[1Afake\x07 HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
        conn.recv(1024)
    out = capsys.readouterr().out
    assert "\x1b" not in out and "\x07" not in out
    assert "GET /\\x1b[2K\\x1b[1Afake\\x07 404" in out


def test_browser_opens_private_redirect(monkeypatch) -> None:
    """The browser gets a file only the user can read, not the URL with the token."""
    opened = []
    monkeypatch.setattr(web.webbrowser, "open", opened.append)
    url = f"http://127.0.0.1:8765/?token={TOKEN}"
    path = web.open_in_browser(url)
    try:
        assert opened == [Path(path).as_uri()] and TOKEN not in opened[0]
        assert stat.S_IMODE(os.stat(path).st_mode) == 0o600
        with open(path, encoding="utf-8") as f:
            assert f'url={url}"' in f.read()
    finally:
        os.remove(path)


def test_port_in_use(server) -> None:
    """A second server on the same port stops with a message, not a traceback."""
    with pytest.raises(SystemExit, match="--port"):
        web.serve(port=server, open_browser=False, token=TOKEN)


FAKE_TOOL = """#!/bin/sh
# Stands in for podman: records its calls, and plays a container that exits at once,
# as one from an image without the `ui` command does.
echo "$*" >>"$LOG"
case "$1" in
    run) echo "token=$GNOMAD_TOOLBOX_UI_TOKEN" >>"$LOG" ;;
    inspect) echo false ;;
    logs) echo "Error: No such command 'ui'." ;;
esac
"""


def test_open_ui_shows_why_the_container_stopped(tmp_path) -> None:
    """If the container stops, the script prints its output and how to rebuild."""
    tool = tmp_path / "fake-podman"
    tool.write_text(FAKE_TOOL)
    tool.chmod(0o755)
    log = tmp_path / "calls.log"
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    env = {
        **os.environ,
        "CONTAINER_TOOL": str(tool),
        "PORT": str(port),
        "LOG": str(log),
    }
    script = os.path.join(ROOT, "docker", "open-ui.sh")
    out = subprocess.run(
        ["sh", script], env=env, capture_output=True, text=True, timeout=30
    )
    assert out.returncode == 1
    assert "No such command 'ui'" in out.stderr
    assert "build -t gnomad-toolbox ." in out.stderr
    lines = log.read_text().splitlines()
    run = next(line for line in lines if line.startswith("run "))
    token = next(line for line in lines if line.startswith("token="))[len("token=") :]
    # The token reaches the tool through its environment, not its arguments.
    assert len(token) == 32 and token not in run
    assert f"-e {web.TOKEN_ENV} " in run and "--rm" not in run


def test_container_ui_files() -> None:
    """The image exposes the page's port and the start script is valid shell."""
    with open(os.path.join(ROOT, "Dockerfile")) as f:
        assert "EXPOSE 8765" in f.read()
    script = os.path.join(ROOT, "docker", "open-ui.sh")
    assert os.access(script, os.X_OK)
    subprocess.run(["sh", "-n", script], check=True)
    with open(script) as f:
        text = f.read()
    assert "127.0.0.1:$port:8765" in text
    assert "GNOMAD_TOOLBOX_UI_TOKEN" in text and web.TOKEN_ENV in text
    # The token stays off command lines: copied from the environment by name, and
    # the browser opens a private redirect file rather than the token URL.
    assert f"-e {web.TOKEN_ENV} " in text and f'-e {web.TOKEN_ENV}="' not in text
    assert 'open "$page"' in text and 'open "$url"' not in text


def test_variant_columns(no_hail) -> None:
    """The variant picker lists what a lookup can add, and the choices reach the code."""
    status, data = web.handle_api("/api/columns", {"tables": ["joint", "exomes"]})
    assert status == 200
    assert data["table"] == "variant" and data["tables"] == ["exomes", "joint"]
    assert data["defaults"] == [] and "freq[adj]" not in {c["id"] for c in data["columns"]}
    chosen = ["in_silico_predictors.cadd.phred", "joint.freq[nfe_adj]"]
    for path, subject in (
        ("/api/variant", {"variant": "1-55051215-G-GA"}),
        ("/api/variant_list", {"variants": ["1-55051215-G-GA", "X-31241164-C-T"]}),
    ):
        status, data = web.handle_api(
            path, {**subject, "columns": chosen, "code_only": True}
        )
        assert status == 200, data
        assert data["query"]["columns"] == chosen
        assert "cadd_phred=ht.in_silico_predictors.cadd.phred" in data["code"]
        assert "joint_AC_nfe=joint_nfe.AC" in data["code"]


def test_download_routes(monkeypatch) -> None:
    """Every row of an answer's tables is read again; figures are redrawn."""
    runs, redraws = [], []
    monkeypatch.setattr(
        web, "run_code", lambda code, **k: runs.append((code, k)) or {"ok": True}
    )
    monkeypatch.setattr(
        web, "redraw_figure", lambda code, fmt: redraws.append((code, fmt)) or {}
    )
    status, _ = web.handle_api("/api/rows", {"code": "result = 1", "rows": 1234})
    assert status == 200 and runs == [("result = 1", {"limit": 1234, "use_cache": True})]
    status, _ = web.handle_api("/api/figure", {"code": "result = 1", "format": "pdf"})
    assert status == 200 and redraws == [("result = 1", "pdf")]
    page = Path(web.PAGE_PATH).read_text()
    limit = re.search(r"const DOWNLOAD_MAX = (\d+);", page)
    assert limit and int(limit.group(1)) == web.MAX_DOWNLOAD_ROWS


def test_gene_not_found_gets_suggestions(monkeypatch) -> None:
    """A gene that is not found gets close symbols; a found one is not looked up."""
    asked = []
    monkeypatch.setattr(
        web, "similar_gene_symbols", lambda gene: asked.append(gene) or ["PCSK9"]
    )
    monkeypatch.setattr(
        web, "answer", lambda recipe, **k: {"ok": True, "summary": {"value": "Not found"}}
    )
    status, body = web.handle_api("/api/constraint", {"gene": "PCSK99"})
    assert status == 200 and body["suggestions"] == ["PCSK9"] and asked == ["PCSK99"]
    monkeypatch.setattr(
        web,
        "answer",
        lambda recipe, **k: {"ok": False, "error": "No interval found for gene: X"},
    )
    status, body = web.handle_api("/api/gene", {"gene": "PCSK99", "plof": True})
    assert body["suggestions"] == ["PCSK9"]
    monkeypatch.setattr(
        web, "answer", lambda recipe, **k: {"ok": True, "summary": {"value": "0.31"}}
    )
    status, body = web.handle_api("/api/constraint", {"gene": "PCSK9"})
    assert "suggestions" not in body and asked == ["PCSK99", "PCSK99"]
