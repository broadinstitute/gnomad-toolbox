"""Offline tests for the gnomad-toolbox CLI."""

import base64
import json

import pytest
from click.testing import CliRunner

import gnomad_toolbox.cli as cli
from gnomad_toolbox.assistant.environment import FAIL, OK, Check


@pytest.fixture
def no_hail(monkeypatch):
    """Fail the test if anything tries to run code in Hail."""

    def refuse(*args, **kwargs):
        raise AssertionError("Hail was started")

    monkeypatch.setattr(cli, "answer", refuse)
    monkeypatch.setattr("gnomad_toolbox.assistant.runner.init_hail", refuse)


def invoke(*args: str):
    """
    Run the CLI.

    :param args: Command-line arguments.
    :return: Click result.
    """
    return CliRunner().invoke(cli.main, list(args))


def test_code_only_prints_code_and_filters_without_hail(no_hail) -> None:
    """--code-only shows the code, steps, and filters without starting Java."""
    out = invoke(
        "gene", "PCSK9", "--plof", "--lof-hc", "--max-af", "0.001", "--code-only"
    )
    assert out.exit_code == 0, out.output
    assert "ht = filter_by_gene_symbol(" in out.output
    assert "What the code does:" in out.output
    assert "Filters applied:" in out.output and "Filters not applied:" in out.output
    assert "Answer:" not in out.output


def test_columns_and_group_by(no_hail) -> None:
    """`columns` lists a table's columns; --column and --group-by reach the code."""
    out = invoke("columns", "exomes", "cadd")
    assert out.exit_code == 0, out.output
    assert "  in_silico_predictors.cadd.phred  (float32, --aggregate)" in out.output
    assert "--aggregate NAME:COLUMN, with NAME sum, mean" in out.output
    assert "  vep.most_severe_consequence  (" not in out.output
    out = invoke("columns", "constraint", "--json")
    assert json.loads(out.output)["defaults"][0] == "lof.oe_ci.upper"
    out = invoke(
        "gene",
        "PCSK9",
        "--column",
        "freq[nfe_adj]",
        "--column",
        "in_silico_predictors.revel_max",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert "revel_max=ht.in_silico_predictors.revel_max" in out.output
    out = invoke("gene", "PCSK9", "--group-by", "filters", "--code-only")
    assert "grouped = ht.group_by(filters=ht.filters)" in out.output
    out = invoke("constraint", "PCSK9", "--column", "mis.z_score", "--code-only")
    assert "result = ht.select(mis_z=ht.mis.z_score)" in out.output
    out = invoke("gene", "PCSK9", "--group-by", "freq[adj]")
    assert out.exit_code == 2 and "cannot group" in out.output


def test_group_by_several_and_aggregate(no_hail) -> None:
    """--group-by repeats; --aggregate adds aggregations, grouped or over all."""
    out = invoke(
        "gene", "PCSK9", "--group-by", "vep.most_severe_consequence",
        "--group-by", "filters", "--aggregate", "sum:freq[adj].AF",
        "--aggregate", "mean:in_silico_predictors.cadd.phred", "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert (
        "    most_severe_consequence=ht.vep.most_severe_consequence, filters=ht.filters"
        in out.output
    )
    assert "    sum_AF=hl.agg.sum(adj.AF)," in out.output
    assert "    mean_cadd_phred=hl.agg.mean(ht.in_silico_predictors.cadd.phred)," in (
        out.output
    )
    out = invoke(
        "region", "1-55039447-55064852", "--aggregate", "count_true:region_flags.lcr",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert "result = ht.aggregate(totals)" in out.output
    out = invoke("gene", "PCSK9", "--aggregate", "sum:filters")
    assert out.exit_code == 2 and "cannot be aggregated" in out.output
    out = invoke(
        "gene", "PCSK9", "--column", "filters", "--aggregate", "sum:freq[adj].AF"
    )
    assert out.exit_code == 2 and "not both" in out.output


def test_bad_input_is_a_usage_error(no_hail) -> None:
    """Invalid variants and genes fail before any code is built."""
    out = invoke("variant", "rs527413419")
    assert out.exit_code == 2 and "not a variant ID" in out.output
    out = invoke("gene", "PCSK9", "--mane-select-only", "--canonical-only")
    assert out.exit_code == 2 and "not both" in out.output
    out = invoke("region", "1-55039447-55064852", "--vep", "110")
    assert out.exit_code == 2 and "'110' is not one of" in out.output


def test_transcripts_and_vep_version(no_hail) -> None:
    """--mane-select-only, --canonical-only, and --vep reach the toolbox calls."""
    out = invoke(
        "gene", "PCSK9", "--plof", "--lof-hc", "--mane-select-only", "--vep", "115",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert 'ht = filter_by_gene_symbol(\n    "PCSK9", use_latest=True,' in out.output
    assert "mane_select_only=True,\n    use_latest=True," in out.output
    assert (
        'gene_symbol="PCSK9", mane_select_only=True, use_latest=True, '
        'version="4.1.1", ht=ht'
    ) in out.output
    assert "most_severe_consequence=ht.vep115.most_severe_consequence" in out.output
    out = invoke(
        "region", "1-55039447-55064852", "2-1000-2000", "--canonical-only",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert "other=True,\n    canonical_only=True," in out.output
    assert "groups=regions" not in out.output


def test_answer_is_printed_with_code_and_source(monkeypatch) -> None:
    """A run prints the summary and answer, then the code, explanation, and source."""

    def fake_answer(recipe, limit, use_cache, figure_format):
        return {
            **recipe.__dict__,
            "ok": True,
            "answer": {"n_rows": 1, "rows": [{"loeuf": 1.14}], "truncated": False},
            "summary": {"text": "PCSK9: LOEUF 1.14."},
            "source": {
                "tables_read": ["gs://gcp-public-data--gnomad/x.ht"],
                "hail_version": "0.2.135",
                "runtime_s": 5.0,
                "cache": "miss",
            },
        }

    monkeypatch.setattr(cli, "answer", fake_answer)
    out = invoke("constraint", "PCSK9")
    assert out.exit_code == 0, out.output
    text = out.output
    assert (
        text.index("PCSK9: LOEUF 1.14.")
        < text.index("Answer:")
        < text.index("get_gene_constraint(")
        < text.index("Source:")
    )
    assert '"loeuf": 1.14' in text and "read gs://gcp-public-data--gnomad/x.ht" in text


def test_failed_run_exits_nonzero(monkeypatch) -> None:
    """Errors are shown with the code, and the exit code is 1."""

    def fake_answer(recipe, limit, use_cache, figure_format):
        return {**recipe.__dict__, "ok": False, "error": "HailException: boom"}

    monkeypatch.setattr(cli, "answer", fake_answer)
    out = invoke("variant", "1-55051215-G-GA", "--data-type", "exomes")
    assert out.exit_code == 1
    assert "Error: HailException: boom" in out.output
    assert 'get_single_variant(variant, data_type="exomes"' in out.output


PNG = b"\x89PNG\r\n\x1a\nfake"


def test_plot_writes_the_figure(monkeypatch, tmp_path) -> None:
    """--plot asks for the figure in the file's format and writes it there."""
    asked = {}

    def fake_answer(recipe, limit, use_cache, figure_format):
        asked.update(code=recipe.code, figure_format=figure_format)
        return {
            **recipe.__dict__,
            "ok": True,
            "answer": {"n_rows": 1, "rows": [], "truncated": False},
            "figure": {"format": figure_format, "data": base64.b64encode(PNG).decode()},
        }

    monkeypatch.setattr(cli, "answer", fake_answer)
    path = tmp_path / "pcsk9.png"
    out = invoke("constraint", "PCSK9", "--plot", str(path))
    assert out.exit_code == 0, out.output
    assert asked["figure_format"] == "png"
    assert "figure = plot_gene_constraint(ht)" in asked["code"]
    assert path.read_bytes() == PNG
    assert f"Figure: wrote {path}" in out.output
    path = tmp_path / "pcsk9.svg"
    out = invoke("coverage", "PCSK9", "--plot", str(path), "--json")
    assert asked["figure_format"] == "svg" and "plot_coverage(" in asked["code"]
    assert json.loads(out.output)["figure"] == {"format": "svg", "path": str(path)}


def test_plot_input_errors(no_hail, tmp_path) -> None:
    """--plot needs .png, .svg, or .pdf, and at most 40 listed variants."""
    out = invoke("gene", "PCSK9", "--plot", "x.jpg")
    assert out.exit_code == 2 and "must end in .png, .svg, or .pdf" in out.output
    many = [f"1-{55051215 + i}-G-A" for i in range(41)]
    out = invoke("variant", *many, "--plot", "x.png")
    assert out.exit_code == 2 and "plot draws up to 40 variants" in out.output
    path = tmp_path / "x.pdf"
    out = invoke("variant", "1-55051215-G-GA", "--plot", str(path), "--code-only")
    assert out.exit_code == 0, out.output
    assert "figure = plot_frequencies_by_group(" in out.output
    assert not path.exists()


@pytest.mark.parametrize(
    "args,call",
    [
        (["variant", "1-55051215-G-GA", "X-31241164-C-T"], "plot_variant_frequencies("),
        (["gene", "PCSK9", "LDLR", "--plof"], 'by="gene_symbols", groups=genes'),
        (["region", "1-55039447-55045000"], 'region="chr1:55039447-55045000"'),
        (
            ["region", "1-55039447-55045000", "19-11089462-11133820"],
            'by="regions", groups=regions',
        ),
        (["constraint", "PCSK9", "LDLR"], "figure = plot_gene_constraint(ht)"),
        (["pext", "1-55039870-G-A"], "figure = plot_pext_by_tissue(ht"),
        (["pext", "PCSK9"], 'figure = plot_pext(ht, gene="PCSK9"'),
        (["pext", "1-55039447-55045000"], 'region="chr1:55039447-55045000"'),
        (
            ["ages", "1-55051215-G-GA", "--data-type", "genomes"],
            '{"genomes": genomes}, title="Ages of 1-55051215-G-GA',
        ),
        (
            ["freq-bins", "PCSK9", "--af-cutoff", "0.01", "--af-cutoff", "0.001"],
            "    result,\n    af_cutoffs=[0.001, 0.01],\n",
        ),
    ],
)
def test_list_and_region_plots(no_hail, args, call) -> None:
    """--plot draws lists and regions too."""
    out = invoke(*args, "--plot", "x.png", "--code-only")
    assert out.exit_code == 0, out.output
    assert call in out.output


def test_pext_ages_and_freq_bins(no_hail) -> None:
    """The pext command takes a variant, gene, or region; ages and freq-bins too."""
    out = invoke("pext", "1-55039870-G-A", "--no-tissues", "--code-only")
    assert out.exit_code == 0, out.output
    assert "get_pext_for_variant(" in out.output and "tissues =" not in out.output
    out = invoke("pext", "PCSK9", "--code-only")
    assert 'ht.filter(ht.gene_symbol.upper() == "PCSK9")' in out.output
    assert "figure" not in out.output
    out = invoke("ages", "1-55051215-G-GA", "--code-only")
    assert 'data_type="exomes"' in out.output and 'data_type="genomes"' in out.output
    out = invoke(
        "freq-bins",
        "1-55039447-55064852",
        "--no-doubletons",
        "--include-failing",
        "--data-type",
        "genomes",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert "doubletons=False" in out.output and "pass_only=False" in out.output
    assert "filter_by_intervals(" in out.output
    out = invoke("ages", "PCSK9", "--code-only")
    assert out.exit_code == 2


def test_run_writes_the_figure(monkeypatch, tmp_path) -> None:
    """`run --plot` writes the figure the code assigned, or says it assigned none."""
    path = tmp_path / "q.py"
    path.write_text("result = 1\n")
    ran = {"ok": True, "result": 1, "toolbox_functions": [], "tables_read": []}
    figure = {"format": "pdf", "data": base64.b64encode(b"%PDF-1.4").decode()}
    monkeypatch.setattr(cli, "run_code", lambda *a, **k: {**ran, "figure": figure})
    plot = tmp_path / "fig.pdf"
    out = CliRunner(mix_stderr=False).invoke(
        cli.main, ["run", str(path), "--plot", str(plot)]
    )
    assert out.exit_code == 0, out.output
    assert plot.read_bytes() == b"%PDF-1.4"
    assert f"Figure: wrote {plot}" in out.stdout
    out = CliRunner(mix_stderr=False).invoke(cli.main, ["run", str(path)])
    assert "pass --plot FILE to write it" in out.stderr
    monkeypatch.setattr(cli, "run_code", lambda *a, **k: dict(ran))
    out = CliRunner(mix_stderr=False).invoke(
        cli.main, ["run", str(path), "--plot", str(tmp_path / "none.png")]
    )
    assert "assigned no `figure`" in out.stderr
    assert not (tmp_path / "none.png").exists()


def test_run_rejects_disallowed_code(no_hail, tmp_path) -> None:
    """`run` refuses code the guard rejects, without starting Hail."""
    path = tmp_path / "q.py"
    path.write_text("import os\nresult = os.listdir('.')\n")
    out = invoke("run", str(path))
    assert out.exit_code == 1 and "rejected: import of 'os'" in out.output
    assert "Line 1: import os" in out.output


def test_run_says_where_it_failed(monkeypatch, tmp_path) -> None:
    """A failed run prints the line that failed and the fix, or that it was lazy."""
    path = tmp_path / "q.py"
    path.write_text("x = 1\n    result = get_single_variant(x)\n")
    failed = {
        "ok": False,
        "error": "NameError: name 'get_single_variant' is not defined",
    }
    hint = "get_single_variant is a toolbox function: import it first"
    monkeypatch.setattr(
        cli, "run_code", lambda *a, **k: {**failed, "line": 2, "hint": hint}
    )
    out = CliRunner(mix_stderr=False).invoke(cli.main, ["run", str(path)])
    assert out.exit_code == 1
    assert "Line 2: result = get_single_variant(x)\n" + hint in out.stderr
    monkeypatch.setattr(cli, "run_code", lambda *a, **k: {**failed, "during": "result"})
    out = CliRunner(mix_stderr=False).invoke(cli.main, ["run", str(path)])
    assert "Line" not in out.stderr
    assert "Hail raised this while computing `result`" in out.stderr


def test_run_cluster_script(no_hail, tmp_path) -> None:
    """--cluster-script prints the code as a cluster script, and the steps on stderr."""
    path = tmp_path / "q.py"
    code = (
        "from gnomad_toolbox.filtering.vep import filter_by_consequence_category\n"
        "result = filter_by_consequence_category(plof=True)\n"
    )
    path.write_text(code)
    out = CliRunner(mix_stderr=False).invoke(
        cli.main, ["run", str(path), "--cluster-script"]
    )
    assert out.exit_code == 0, out.output
    assert code.strip() in out.stdout and "hl.init()" in out.stdout
    assert "On Dataproc:" not in out.stdout
    assert "On Dataproc:" in out.stderr and "hailctl dataproc start" in out.stderr
    assert "https://hail.is/docs/0.2/cloud/query_on_batch.html" in out.stderr
    path.write_text("import os\nresult = os.listdir('.')\n")
    out = invoke("run", str(path), "--cluster-script")
    assert out.exit_code == 1 and "rejected: import of 'os'" in out.output


def test_run_stopped_as_too_big(monkeypatch, tmp_path) -> None:
    """A run stopped as too big for this machine prints how to run it on a cluster."""
    path = tmp_path / "q.py"
    path.write_text("result = 1\n")
    stopped = {
        "ok": False,
        "error": "Stopped: this code would take about 90 more minutes",
        "at_scale": cli.at_scale("result = 1\n"),
    }
    monkeypatch.setattr(cli, "run_code", lambda *a, **k: stopped)
    out = invoke("run", str(path))
    assert out.exit_code == 1
    assert "Error: Stopped: this code would take about 90 more minutes" in out.output
    assert "Cluster script:" in out.output and "On Dataproc:" in out.output


def test_functions_explain_and_datasets(no_hail) -> None:
    """The reference commands work offline."""
    out = invoke("functions", "get_gene_constraint")
    assert out.exit_code == 0 and "ensembl_only" in out.output
    assert invoke("functions", "nope").exit_code == 1
    out = invoke("explain", "faf95")
    assert out.exit_code == 0 and "hail:" in out.output
    assert invoke("explain", "not_a_field_xyz").exit_code == 1
    out = invoke("datasets")
    assert out.exit_code == 0 and not out.output.startswith("{")
    assert "  exomes   v4.1.1    730,947 samples" in out.output
    assert "gnomad-toolbox datasets --json" in out.output
    assert "Running at scale (gnomad-toolbox run FILE --cluster-script):" in out.output
    assert "Cluster script:" not in out.output
    out = invoke("datasets", "--json")
    assert out.exit_code == 0 and json.loads(out.output)["setup"]["check"]


def test_doctor_exit_code_follows_failures(monkeypatch) -> None:
    """`doctor` prints each check and exits 1 only when one fails."""
    checks = [Check("Java", OK, "Java 11")]
    monkeypatch.setattr(cli, "run_checks", lambda offline, live: checks)
    out = invoke("doctor", "--offline")
    assert out.exit_code == 0 and "ok    Java: Java 11" in out.output
    checks.append(Check("GCS connector", FAIL, "missing", "install it"))
    out = invoke("doctor")
    assert out.exit_code == 1 and "      fix: install it" in out.output


def test_lists_from_arguments_and_files(no_hail, tmp_path) -> None:
    """Several arguments, or --file, use the list recipes; one argument does not."""
    out = invoke("variant", "1-55051215-G-GA", "X-31241164-C-T", "--code-only")
    assert out.exit_code == 0, out.output
    assert "ht = get_variants(variants, " in out.output
    vcf = tmp_path / "x.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n1\t55051215\t.\tG\tGA\n"
    )
    out = invoke("variant", "--file", str(vcf), "--code-only")
    assert 'variants = ["chr1-55051215-G-GA"]' in out.output
    genes = tmp_path / "genes.csv"
    genes.write_text("symbol,score\nPCSK9,1\nLDLR,2\n")
    out = invoke(
        "gene", "APOB", "--file", str(genes), "--plof", "--group-by", "gene_symbols",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert 'genes = ["APOB", "PCSK9", "LDLR"]' in out.output
    assert 'ht = ht.explode(ht.gene_symbols, name="gene")' in out.output
    assert "grouped = ht.group_by(gene=ht.gene)" in out.output
    out = invoke("constraint", "PCSK9", "LDLR", "--code-only")
    assert 'ht = get_gene_constraint(genes, version="4.1.1")' in out.output
    out = CliRunner().invoke(
        cli.main, ["region", "--file", "-", "--code-only"], input="chr1\t99\t200\n"
    )
    assert out.exit_code == 0, out.output
    assert 'regions = ["chr1:100-200"]' in out.output
    out = invoke("region", "1-100-200", "--code-only")
    assert 'filter_by_intervals("chr1:100-201", ' in out.output


def test_list_errors_are_usage_errors(no_hail) -> None:
    """No entries, or bad ones, fail before any code is built."""
    out = invoke("gene")
    assert out.exit_code == 2 and "Give a gene, or --file" in out.output
    out = invoke("region", "1-100-200", "PCSK9")
    assert out.exit_code == 2 and "1 of 2 entries are not valid" in out.output


def test_variant_columns(no_hail) -> None:
    """--column adds columns to a variant lookup, in each table that has them."""
    out = invoke(
        "variant", "1-55051215-G-GA", "X-31241164-C-T", "--data-type", "genomes",
        "--column", "in_silico_predictors.cadd.phred", "--column", "freq[ami_adj]",
        "--code-only",
    )
    assert out.exit_code == 0, out.output
    assert "    cadd_phred=ht.in_silico_predictors.cadd.phred,\n    AC_ami=ami.AC," in (
        out.output
    )
    out = invoke("variant", "1-55051215-G-GA", "--column", "filters", "--code-only")
    assert out.exit_code == 2 and "shown already" in out.output
