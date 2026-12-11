# gnomad-toolbox for the AI era: prototype demo

This prototype lets people and AI assistants ask gnomAD questions and get answers
computed by gnomad-toolbox itself. It runs the toolbox's own functions (`load_data`,
`filtering.*`, `analysis.*`) on the public release Hail Tables in a local Hail
session. Nothing calls the gnomAD browser or its API.

Every answer comes with:

- the exact code that ran, which runs as-is in any Hail session that can read
  `gs://gcp-public-data--gnomad`;
- what each step does;
- the filters applied and the filters **not** applied (e.g. "no PASS filter");
- the tables read, the gnomAD versions, and caveats.

It lives on the local branch `jg/ai-toolbox-prototype`, which merges PR 34 (v4.1.1).
Nothing has been pushed or published. The earlier browser-API version is kept on
`jg/ai-lite-prototype` (`498476d`) for reference.

## What is in it

| Piece | Where | What it does |
|---|---|---|
| Recipes | `gnomad_toolbox/assistant/recipes.py` | Render toolbox code, with steps, filters applied/not applied, and caveats, for: a variant lookup; a gene's or region's variants; lists of variants, genes, or regions (with `read_list` for pasted text, TSV/CSV, VCF, and BED); gene constraint, for one gene or a list, and the pLoFs it counts; carrier ages; variant counts by frequency bin; pext for a variant or across a gene or region; read depth and allele number across a gene or region |
| Code runner | `gnomad_toolbox/assistant/runner.py` | Runs code exactly as shown and returns the result, tables read, and each toolbox function's default filters; caches outputs on disk. Reports the step and the running Spark job's partitions and time left, and cancels the run's Spark jobs on request. Stops a run whose Spark job would need more than 20 more minutes (`GNOMAD_TOOLBOX_MAX_MINUTES`) and returns its code as a script for a Hail cluster (`at_scale`) |
| Session | `gnomad_toolbox/assistant/session.py` | One local Hail session reading the public bucket UNAUTHENTICATED |
| Function catalogue | `gnomad_toolbox/assistant/functions.py` | Signature, docstring, and "applies / does not apply" notes for every public toolbox function |
| Field docs | `gnomad_toolbox/assistant/fields.py` | `explain_field` and `describe_datasets` (versions taken from `load_data`) |
| Column catalog | `gnomad_toolbox/assistant/columns.py`, `data/table_schemas.json` | Every column of the exomes, genomes, joint, and constraint tables, read from their row schemas and the release index dicts (1,228 in all, with descriptions). Gene and region variant lists and gene constraint can show chosen columns (an explicit `ht.select`); variant lists can count variants per combination of up to 5 columns (`group_by`) and compute up to 20 Hail aggregations per group or over all the variants (`aggregates`: sum, mean, approximate median, min, max, stdev, count/fraction true, counter) |
| CLI | `gnomad-toolbox` | `variant`, `gene`, `region`, `constraint` (each takes several entries or `--file`), `coverage`, `pext`, `ages`, `freq-bins`, `columns TABLE [SEARCH]`, `run FILE`, `functions`, `explain`, `datasets` (text, or `--json`), `doctor`, `ui`; `--column`, `--group-by` (repeatable), and `--aggregate NAME:COLUMN` choose what `gene`, `region`, and `constraint` show; `--plot FILE` on `variant`, `gene`, `region`, `constraint`, `coverage`, `pext`, `ages`, `freq-bins`, and `run` writes a figure (`.png`, `.svg`, `.pdf`); `--code-only` prints the code without Java |
| Web page | `gnomad_toolbox/assistant/web.py`, `data/ui.html`; `docker/open-ui.sh` | `gnomad-toolbox ui` serves a local page (standard library only) with a form for each recipe (grouped in Variants, Frequency, Constraint, pext, and Coverage menus), a box for your own code, and every notebook example ready to run (`assistant/examples.py`). Each answer shows a table, the code, the steps, the filters applied and not applied, caveats, and the tables read, with links that show the gnomAD browser in a panel docked at the bottom of the page. A History panel keeps each question and its code in the browser (`localStorage`), with "Download .py". Loopback only, a random token in the URL and on every API call, local `Host` only (no DNS rebinding), JSON only, and a per-page script nonce in the CSP. `docker/open-ui.sh` starts it in the image and opens the browser |
| Setup checks | `gnomad_toolbox/assistant/environment.py`, `doctor.py` | Find the Java Spark will start and its version, and the Java each connector jar needs (from its class files). `init_hail` runs them first, so a missing Java fails with the fix instead of `JAVA_GATEWAY_EXITED`. `gnomad-toolbox doctor` adds the bucket, the cache, `spark-defaults.conf`, and an optional live read |
| Container image | `Dockerfile`, `docker/` | Java 11, Hail 0.2.135, gcs-connector 3.1.24 (checksum-checked), anonymous reads, non-root user; all 146 Python dependencies pinned to the versions the tests ran with (`docker/lock.py`); `mcp` runs the server, anything else is a CLI command. Builds with Podman, Colima, Apple's `container`, or Docker (no BuildKit-only syntax), for the host CPU. Built here with Podman 6.2.1 (linux/arm64); `doctor --live` passes in the container |
| MCP server | `gnomad-toolbox-mcp` | 9 tools: `lookup_variant`, `gene_variants`, `region_variants`, `gene_constraint`, `run_toolbox_code`, `list_toolbox_functions`, `list_table_columns`, `explain_field`, `describe_datasets`. `run_toolbox_code(for_cluster=True)` returns the code as a cluster script without running it. Its instructions require the code and filters in every answer and list the core Hail pitfalls |
| Skill | `.claude/skills/gnomad-data/SKILL.md` | Tool choice, required answer format, dataset table, 16 pitfalls, and a cheat-sheet of each function's default filters |
| New toolbox functions | `filtering/constraint.py`, `filtering/frequency.py`, `filtering/variant.py`, `filtering/vep.py` | `get_gene_constraint` (MANE Select/canonical Ensembl rows; one gene or a list) and `filter_by_max_af`; for lists, `get_variants`, `filter_by_gene_symbols` (adds `gene_symbols`, the listed genes each variant is in), `filter_by_regions` (both ends included; adds `regions`), and a list for `filter_to_high_confidence_loftee` and `get_gene_intervals` |
| Plots | `gnomad_toolbox/plotting.py` | `plot_frequencies_by_group` (AF per genetic ancestry group, exomes/genomes/joint), `plot_variant_frequencies` (AF of up to 40 listed variants), `plot_gene_constraint` (o/e with 95% CIs and LOEUF, one gene or a list; past 40 transcripts, pLoF o/e ranked by LOEUF), `plot_variants` (AF by position along the gene's exons, introns shortened, or across a region to scale, coloured by consequence), `plot_variant_counts` (variants per listed gene or region, split by consequence, one aggregation), `plot_coverage` (depth per base, bases below a cutoff shaded), `plot_pext` (pext per base along a gene's coding exons or across a region, one line per gene), `plot_pext_by_tissue` (a variant's pext in each GTEx tissue, highest first), `plot_age_distribution` (carriers per age bin against the number expected from all samples' ages), `plot_variant_count_by_freq_bin` (variants per AC and AF bin, from the counts alone). Each reads only the fields it draws, refuses more than `max_rows` rows, and returns a matplotlib Figure; `figure_bytes` renders it in memory. Recipes take `plot` and the code then assigns `figure`; the runner returns it as an image (the guard refuses `savefig` and matplotlib imports), the MCP tools as a PNG after the JSON, the web page inline |
| Cluster scripts | `gnomad_toolbox/at_scale/`, `docs/running_at_scale.md` | Scripts for whole-table questions (`plof_frequency_bins`, `knockout_genes`, `common_clinvar_pathogenic`) with `--test` (chr22) and `--local`; `common.save_result` writes any `result`. The docs page covers when a question needs a cluster (table sizes), Dataproc with `hailctl`, Query-on-Batch, and Hail's general advice |
| Evals | `evals/` | 15 lookup questions (answers re-derived with the toolbox), 14 Hail code-writing tasks, and 17 held-out Hail tasks |

## Setup (what this machine needed)

1. **Java 11.** There is no system JDK here, and `~/.zshrc` points `JAVA_HOME` at a
   missing `/opt/homebrew/opt/openjdk@11`. The prototype uses the JDK in the
   `hail-134` conda env:

   ```bash
   export JAVA_HOME=$HOME/miniconda3/envs/hail-134/lib/jvm   # OpenJDK 11.0.23
   ```

2. **GCS connector.** The README's `curl -sSL https://broad.io/install-gcs-connector |
   python3 - --auth-type UNAUTHENTICATED` now installs connector 4.0.12, which is
   built for Java 17 (class file version 61) and fails on Java 11 (issue #36).
   - Connector 3.1.24 works on Java 11. It is installed in
     `.venv/lib/python3.11/site-packages/pyspark/jars`.
   - `pyspark/conf/spark-defaults.conf` sets `spark.hadoop.fs.gs.auth.type
     UNAUTHENTICATED`.
   - `session.py` sets the same, so no Google credentials or projects are used.

3. **Install.** `pip install -e '.[mcp]'` (already done in the worktree `.venv`).

4. **Check.** `gnomad-toolbox doctor --live` passes here (live read of the exomes
   globals in about 8 s). With `JAVA_HOME` unset it fails with "`/usr/bin/java
   -version` failed: ... Unable to locate a Java Runtime" and the fix; with the
   `~/.zshrc` value it says that `JAVA_HOME` has no `bin/java`.

5. **Container image.** Podman 6.2.1 from Homebrew. The VM left from a 2025 install had
   lost its disk (`vfkit exited unexpectedly`), so it was recreated with `podman
   machine rm -f` and `podman machine init --memory 4096`. `podman build -t
   gnomad-toolbox .` succeeded (annoy and hdbscan compiled for arm64), and `podman run
   --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox doctor --live` passes: it read
   the exomes globals from the bucket in 7.2 s, with only the expected arm64 warning
   about Hail's native library. In the container the three recipes (variant,
   gene, constraint) returned answers identical to the local ones, all 485 values,
   in 28, 65, and 9 s (locally 24, 49, and 9 s). `claude -p` with an MCP config
   that starts the server through `podman run -i` answered a LOEUF question with
   the code, steps, and filters. It was served from the cache that the CLI run had
   left in the `gnomad-toolbox-cache` volume, which confirms that the volume persists
   between containers. The Claude Code sandbox cannot drive Podman (it blocks
   `~/.ssh/known_hosts` and writes to `~/.config/containers`), so these ran in a normal
   terminal.

For anyone else, the README's "Getting started" puts the container image first, then a
local install checked by `gnomad-toolbox doctor`.

## 5-minute demo script

```bash
cd gnomad-toolbox   # a checkout of this branch, installed in .venv
export JAVA_HOME=$HOME/miniconda3/envs/hail-134/lib/jvm   # any Java 11; see Setup
```

**1. Code first, no Java.** Show what will run before running it:

```bash
.venv/bin/gnomad-toolbox constraint PCSK9 --code-only
```

```python
from gnomad_toolbox.filtering.constraint import get_gene_constraint

ht = get_gene_constraint("PCSK9", version="4.1.1")
result = ht.select(
    loeuf=ht.lof.oe_ci.upper,
    loeuf_percentile=ht.lof.oe_ci.upper_bin_percentile,
    pli=ht.lof.pLI,
    ...
)
```

It is followed by "What the code does", "Filters applied", "Filters not applied", and
"Caveats".

**2. A variant in all three tables** (about 50 s cold, instant when cached):

```bash
.venv/bin/gnomad-toolbox variant 1-55051215-G-GA --ancestry
```

| Table | AC / AN | AF | Hom | Filters | grpmax FAF95 |
|---|---|---|---|---|---|
| exomes v4.1.1 | 192 / 303,936 | 0.000632 | 2 | PASS | 0.0144 (afr) |
| genomes v4.1.1 | 727 / 152,324 | 0.00477 | 9 | PASS | 0.0154 (afr) |
| joint v4.1 | 919 / 456,260 | 0.00201 | 11 | PASS / PASS | 0.0155 (afr) |

Things to point out:
- The exome AN is low because the site is `outside_ukb_capture_region`; the region
  flags are in the output.
- The joint CMH p-value is 0.32.
- The printed code reads `ht.joint.freq` with `ht.joint_globals.freq_index_dict`, so
  the joint-table nesting is visible to the user.

**3. A filtered gene list** (about 40 s):

```bash
.venv/bin/gnomad-toolbox gene PCSK9 --plof --lof-hc --max-af 0.001 --limit 3
```

This finds 127 variants:
- the code is `filter_by_gene_symbol`, then `filter_by_consequence_category(plof=True,
  gene_symbol="PCSK9", pass_filters=True)`, then
  `filter_to_high_confidence_loftee(gene_symbol="PCSK9")`, then
  `filter_by_max_af(0.001)`;
- "Filters not applied" says LOFTEE flags exclude nothing and only exomes are checked.

**4. Your own toolbox code** (`run`, or `run_toolbox_code` over MCP). The query
below (saved as `demo_query.py`) asks for PCSK9 missense variants that PASS and have afr
AF > 1% in exomes:

```python
ht = filter_by_gene_symbol("PCSK9", data_type="exomes", version="4.1.1")
ht = filter_by_consequence_category(missense=True, pass_filters=True, ht=ht)
afr = ht.freq[ht.freq_index_dict["afr_adj"]]
ht = ht.filter(afr.AF > 0.01)
...
```

- It returns 9 variants, and the output lists each toolbox function's default filters.
- One of them, 1-55051412-T-C, has no protein change in the MANE PCSK9 transcript. It
  is kept because `filter_by_consequence_category` uses the most severe consequence in
  any transcript: here missense in ENST00000673726, an NMD transcript of PCSK9.

**5. Lists.** Several entries, or `--file`, answer for a whole list in one run:

```bash
.venv/bin/gnomad-toolbox gene PCSK9 LDLR APOB NOTAGENE --plof --lof-hc --max-af 0.001 \
    --group-by gene_symbols
.venv/bin/gnomad-toolbox region --file regions.bed --plof --group-by regions
.venv/bin/gnomad-toolbox constraint PCSK9 LDLR APOB NOTAGENE
```

- Genes (96 s cold): APOB 334, LDLR 209, PCSK9 127 (the same 127 as step 3), and the
  summary names NOTAGENE as having no variants. The code is one
  `filter_by_gene_symbols(genes, ...)`, then the same filters as step 3 with
  `gene_symbol=genes`, then `ht.explode(ht.gene_symbols, name="gene")` and a count per
  gene.
- Regions from a BED file (PCSK9 and LDLR, 0-based starts read as +1; 9 s): 238 and
  153 pLoFs; 153 matches `gnomad-toolbox region 1-55039447-55064852 --plof`.
- Constraint (11 s): one row per gene, lowest LOEUF APOB 0.56, NOTAGENE "no row (check
  aliases and case)".
- A variant list from a VCF looks up each ALT allele in all three tables (5 variants:
  40 s) and names the ones in no table.

**6. In Claude Code.** `.mcp.json` in the checkout starts the server, which inherits
`JAVA_HOME` from the shell above, so start `claude` there. Ask:

> What is the allele frequency of 1-55051215-G-GA in gnomAD exomes?

In the smoke test, Haiku called `lookup_variant` once ($0.003, 17 s). Its reply had:
- "Exomes (gnomAD v4.1.1): AF = 0.000632 (AC 192 / AN 303,936)";
- the exact code in a python block;
- the steps, the filters applied and not applied ("no PASS filter (the variant's QC
  filters are empty anyway)"), and a caveat to use faf95 grpmax rather than AF for
  BA1/BS1.

**7. In a browser** (for people who do not use a terminal or an assistant):

```bash
.venv/bin/gnomad-toolbox ui          # or docker/open-ui.sh with the image
```

The page's menus group the questions: Variants (single, in a gene, in a region),
Frequency (counts by frequency bin, carrier ages), Constraint (gene metrics, the pLoFs
it counts), pext (a variant, a gene or region), and Coverage (read depth, allele
number); then Your code and Examples.
Rerun steps 2-5 there (answers come from the cache). The variant answer leads with
its summary sentence and the joint AF on a log scale, then a bar for the data type,
one for each table's QC status, and a hollow red one naming the filters not applied
("No PASS filter"). Below are one table with exomes, genomes, and joint side by side,
the filters applied and not applied in full, the caveats, the code with a Copy button,
and the steps. "Show code only" builds the code without running it; changing the
question stamps the answer "Out of date".

- The History panel on the left lists each question; clicking one shows its answer
  again and fills in the form. "Download .py" saves the code of every question in one
  file, which is the hand-off to a notebook or a cluster.
- Variant IDs, loci, genes, and transcripts link to the gnomAD browser. A click shows
  the browser page in a panel docked at the bottom (minimize, drag to resize, full
  window, close), for a side by side check against the numbers the toolbox computed.
  Each answer also links to the page it is about; for code, the server reads the
  literal arguments of its toolbox calls (a variant ID or contig/position/ref/alt, a
  gene symbol, intervals). While the panel is open, it follows each answer.
- Variants › In a gene, In a region, and Constraint › Gene metrics have a "Columns
  and grouping" section. Open it on the PCSK9 pLoF question, search "nfe", tick
  `freq[nfe_adj]`, then search "cadd" and tick `in_silico_predictors.cadd.phred`: the
  code gains `nfe = ht.freq[ht.freq_index_dict["nfe_adj"]]` and the columns. Then
  pick "Group the variants by" `vep.most_severe_consequence`: the answer is one row
  per consequence with its count (PCSK9 exomes, pLoF, LOFTEE HC, AF ≤ 0.001: 127
  variants, 67 frameshift).
- Still in that section, "Group by another column" adds `filters`, and "Add an
  aggregation" adds sum of `freq[adj].AF` and mean of
  `in_silico_predictors.cadd.phred` (the column list for each aggregation holds only
  the values it applies to). Tick "rerun even if cached" and run it: while it runs,
  the page names the step ("Running the code", "Reading the rows") and shows a
  bar of the Spark job's partitions with the time left. The answer (39-56 s) has 4
  rows, e.g. frameshift_variant / PASS: 67 variants, sum_AF 0.0002207, mean CADD
  26.29. Set "Group by" back to "Nothing" with the aggregations kept: one row over
  all 127 variants (sum_AF 0.0007126, the cumulative AF of rare HC pLoFs). Run it
  again and press Cancel: Spark stops the job in under a second, and the next
  question starts right away.
- Variants › From a list (List of variants, In a list of genes, In a list of
  regions) and Constraint › For a list of genes take pasted entries or an uploaded
  text, TSV, CSV, VCF, or BED file, and count them against the limit as you type.
  Upload `regions.bed`: the box fills with the regions (header skipped), and the
  answer has a "Listed regions" column, a missing-entries list, and "Download .tsv".
- Examples lists all 31 examples from the four notebooks. Run "Exomes
  v4.1.1": it prints the schema (`ht.describe()`, shown under "Printed output") and
  shows 5 variants as columns.

## Eval results (2026-12-07)

**How the evals run.** Each question goes to `claude -p` (headless Claude Code) with a
project-scoped MCP config, in four modes:

- **closed:** no tools; the model answers from what it knows.
- **mcp:** the 7 MCP tools only.
- **mcp_skill:** the MCP tools plus the Skill tool, so the model can load the
  gnomad-data skill if it decides to.
- **forced:** the MCP tools, with the skill's text added to the system prompt.

In the two Hail sets, the four tools that run code on the data are turned off, so the
tasks measure the code the model writes. The reference tools (`list_toolbox_functions`,
`explain_field`, `describe_datasets`) stay on.

Grading:
- Lookup answers are compared with values verified with the toolbox or from public
  files.
- Hail code is graded offline by `evals/hail_grade.py`, without Java. The code is built
  against stand-in tables with the real v4.1.1/v4.1 schemas and globals, then run on
  synthetic rows from each task's test cases, so the grade depends on what the code
  computes.

"Code" counts replies that include, verbatim, the code a tool ran. "Filters" counts
replies that name the filters applied and not applied.

**Lookup questions (15).**

| Mode | Haiku correct | Haiku code / filters | Opus correct | Opus code / filters |
|---|---|---|---|---|
| closed | 4 | - | 5 | - |
| mcp | 15 | 11 / 11 | 15 | 13 / 13 |
| mcp_skill | 15 | 11 / 11 | 15 | 14 / 14 |
| forced | 15 | 11 / 13 | 15 | 14 / 14 |

All 10 variant and gene questions show the exact code in every tool mode, for both
models. The replies without code are dataset questions (sample counts, VEP/GENCODE
version, joint release version, FAF groups), answered from `describe_datasets` or
`explain_field` without running code.

**Hail code-writing tasks (14 tuned, 17 held-out).** Sonnet was run on these two
sets only.

| Mode | Haiku tuned | Haiku held-out | Sonnet tuned | Sonnet held-out | Opus tuned | Opus held-out |
|---|---|---|---|---|---|---|
| closed | 3 | 5 | 12 | 13 | 14 | 17 |
| mcp | 12 | 8 | 14 | 12 | 14 | 17 |
| mcp_skill | 11 | 8 | 14 | 11 | 14 | 16 |
| forced | 13 | 13 | 14 | 14 | 14 | 17 |

Each task ran once, so a difference of one or two tasks between modes is within the
noise.

**Cost (USD, all four modes of one set).**

| Set | Haiku | Sonnet | Opus |
|---|---|---|---|
| Lookup | 0.13 | not run | 6.08 |
| Hail, tuned | 0.12 | 1.67 | 5.17 |
| Hail, held-out | 0.19 | 2.94 | 10.87 |

**What the results show.**

1. **Tools fix lookups.** Without tools, both models get 4-5 of 15 lookups right. With
   the MCP tools, both get 15/15 in every mode.
2. **The over-fitting check.** Haiku does worse on the held-out tasks: 86% → 47% with
   the tools alone, and 93% → 76% with the skill in the prompt. Part of the gain on the
   tuned set comes from the skill's pitfalls having been written with those 14 tasks in
   view. The skill in the prompt still helps most on held-out tasks (8 → 13 of 17).
   - Sonnet shows the same pattern. The tools take it from 12 to 14 of 14 on the tuned
     tasks, but on held-out tasks they do not beat its no-tools score (13 without
     tools, 11-12 with them, 14 with the skill in the prompt).
   - Opus gets every task right even with no tools, so these tasks do not separate its
     modes. Its one miss (held-out, skill loaded) is the "expressions from different
     tables" error that skill pitfall 16 warns about.
3. **Only Opus loads the skill on its own.** In mcp_skill mode, Haiku called the Skill
   tool in 1 of 15, 0 of 14 and 0 of 17 runs, and Sonnet in 2 of 14 and 0 of 17. So for
   both, mcp_skill scores like mcp. Opus loaded it in every run, at 1.6-2.5 times the
   cost of mcp. For Haiku and Sonnet, the skill only counts when it is in the prompt (or
   in the MCP server's instructions).
4. **Most of Haiku's held-out errors are ones Hail reports itself.** Of its 9 failures
   with the tools alone, 6 are errors Hail raises: field names that do not exist
   (`hemizygote_count`, `af`), `faf_index_dict` on the wrong struct, indexing a float,
   and index keys that do not exist (`tgp_YRI`). The model could not run code in these
   sets. With `run_toolbox_code` it would see each error at once. A no-Java "check this
   code" tool built on the grader's stand-in tables could also catch them in under a
   second (an idea; not built).
5. **Sonnet's most common error is one the skill already covers.** 12 of its 18
   held-out failures are "Cannot combine expressions from different source objects".
   - The pattern is a global such as `fi = ht.freq_index_dict`, taken before
     `ht = ht.filter(...)` and used after it. Real Hail raises the same error (checked
     on the real exomes table).
   - Skill pitfall 16 covers it. With the skill in the prompt, Sonnet made this error
     once.
   - Since neither Haiku nor Sonnet loads the skill on its own, the core pitfalls now
     also sit in the MCP server's instructions, which every client sees.
     - Eight of the skill's pitfalls are condensed there; nothing new was added.
     - The results above were measured before this change.
     - The held-out results prompted the change, so judging it fairly needs new
       held-out tasks.
6. **One tool doc made Sonnet worse: a question for the team.** On the genome grpmax
   task, Sonnet was right with no tools and wrong in all three tool modes.
   - Each time it called `explain_field("grpmax")`. That doc gives gnomad_methods' list
     of excluded groups, which keeps `mid`, as the definition. It flags the docs' "genome
     grpmax also excludes mid" as TODO(verify).
   - The task's answer follows the docs. Haiku also failed this task, in all four modes.
   - **Does genome grpmax exclude `mid`, and exome grpmax not?** The doc is unchanged
     because the held-out set exposed this. If it is fixed, drop this task from
     held-out comparisons.
7. **A grader gap, fixed.** Opus's held-out failures on the two X-chromosome tasks were
   the grader's fault, not the model's: the grader could not interpret
   `hl.filter_intervals` with `hl.parse_locus_interval`.
   - The grader now supports locus intervals, `filter_intervals`, interval `contains`,
     and `nanmax`/`nanmin`, checked against real Hail 0.2.135 on the JVM.
   - The saved replies were re-graded with no new runs. Opus held-out went from 14-15 to
     16-17 (8 X-chromosome replies, plus one `nanmax` reply that had been ungradable). No
     Haiku score changed.
   - This changed only the evaluation code, not the skill or tools, so the held-out set
     is still unused for tuning.

Results: `evals/results/` (one JSON and one Markdown report per model and set).

## Config snippets (printed here, not installed)

**Claude Code, this repo.** `.mcp.json` is already in the checkout; the server
inherits `JAVA_HOME` from the shell that starts `claude`:

```json
{
  "mcpServers": {
    "gnomad-toolbox": {
      "type": "stdio",
      "command": ".venv/bin/gnomad-toolbox-mcp",
      "env": {
        "GNOMAD_TOOLBOX_CACHE_DIR": ".cache/gnomad-toolbox"
      }
    }
  }
}
```

**Claude Code, another project:**

```bash
claude mcp add --scope project gnomad-toolbox \
  -e JAVA_HOME=/path/to/java-11 \
  -- /path/to/gnomad-toolbox/.venv/bin/gnomad-toolbox-mcp
```

**Claude Desktop** (Settings > Developer > Edit Config opens
`claude_desktop_config.json`; add `mcpServers` next to the keys already there, then
restart Claude Desktop):

```json
{
  "mcpServers": {
    "gnomad-toolbox": {
      "command": "/path/to/gnomad-toolbox/.venv/bin/gnomad-toolbox-mcp",
      "env": {"JAVA_HOME": "/path/to/java-11"}
    }
  }
}
```

**Container image** (after `podman build -t gnomad-toolbox .`; Docker Desktop needs a
paid subscription in larger organizations, and Podman, Colima, and Apple's `container`
are free):

```bash
claude mcp add gnomad-toolbox -- podman run -i --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox mcp
```

```json
{
  "mcpServers": {
    "gnomad-toolbox": {
      "command": "/opt/homebrew/bin/podman",
      "args": ["run", "-i", "--rm", "-v", "gnomad-toolbox-cache:/cache", "gnomad-toolbox", "mcp"]
    }
  }
}
```

**Skill.** Claude Code picks it up automatically in this repo from
`.claude/skills/gnomad-data/`. To use it elsewhere, copy that directory to
`~/.claude/skills/`.

## Findings for the team

These turned up while mapping questions to toolbox functions. Items 1-8 are on PR 34 /
main and are not fixed here unless noted.

1. **Connector vs Java (#36).** The documented installer now fetches connector 4.0.12
   (Java 17), so the README setup fails on Java 11. 3.1.24 works. The installer has no
   version option. `gnomad-toolbox doctor` detects the mismatch from the jar's class
   files and prints the command for 3.1.24; the container image installs 3.1.24.
2. **Fixed on this branch: `get_single_variant` needed `chr`-prefixed IDs on
   GRCh38.** `"1-55051215-G-GA"`, as the browser writes it, raised "Contig '1' is not
   in the reference genome 'GRCh38'". On GRCh38 tables it now adds the prefix (and
   reads `MT` as `chrM`). It also ran `ht.count()` only to log a warning, an extra
   pass over the data; that count is removed on this branch (see 14).
3. **Fixed on this branch: `get_gnomad_release("coverage")` without a version**
   raised `TypeError: unhashable type: 'dict'`, because the compatible coverage version
   is a per-data-type dict. It now picks the data type's version (exomes 4.0, genomes
   3.0.1). `get_gnomad_release("pext")` without a `data_type` now says which data types
   exist, and `data_type="joint"` alone loads v4.1 (it used to fail on the session's
   4.1.1).
4. **Fixed on this branch: gene symbols in any case.** `get_gene_intervals` and
   gnomad_methods' `filter_gencode_ht` upper-case symbols, so `filter_by_gene_symbol`
   and the LOFTEE filter could not find mixed-case symbols such as `C1orf112`, and
   `get_gene_constraint("pcsk9")` returned no rows. GENCODE is now matched in any case
   and gives the gene's own symbol, which the LOFTEE filter matches in VEP.
   `get_gene_constraint` writes symbols as the constraint table does (upper case, with
   "orf" in lower case), which gives every one of its 19,637 genes and keeps the read
   to the gene's rows. Live: C1orf112 pLoF HC variants 147 (before: "No intervals
   match").
5. **Fixed on this branch: `filter_by_consequence_category` matched any transcript of
   any gene**, so gene lists included variants whose consequence is in another gene.
   With the new `gene_symbol=` argument, the category is the most severe consequence
   in that gene's transcripts, as on the browser gene page, and the gene recipes pass
   it. Live (exomes, PASS): PCSK9, DRD2, SCN2A, and GNAS are unchanged; COMT, which
   overlaps other genes, goes from 93 to 84 pLoF, 540 to 501 missense, 215 to 220
   synonymous, and 506 to 549 other.
6. **The joint table and several functions.** `filter_by_consequence_category`,
   `get_variant_count_by_freq_bin`, and `filter_by_max_af` need a top-level `freq` or
   `vep`; they now say so and suggest exomes or genomes instead of an AttributeError.
   `get_ancestry_callstats` now works on joint (`ht.joint.freq`, with
   `exomes_filters` and `genomes_filters`), and `get_age_distribution` adds the joint
   histograms. Checked live on PCSK9 (4,544 joint variants): `ht.exomes.filters` is
   missing for the 189 variants not in the exomes and `ht.genomes.filters` for the
   3,415 not in the genomes, so `hl.len(ht.exomes.filters) == 0` drops genome-only
   variants; the MCP instructions and field notes now say so.
7. **Smaller issues:**
   - Fixed on this branch: `get_observed_plofs_for_gene_constraint` did not pass
     `version` to `filter_to_high_confidence_loftee`, so the GENCODE version followed
     the session.
   - Fixed on this branch: `get_pext_for_variant(..., data_type=...)` raised "multiple
     values for keyword argument".
   - Fixed on this branch: the `get_variant_count_by_freq_bin` docstring said the
     default bins are "AF < 0.01%, 0.01% - 0.1%", but the defaults are 0.1% and 1%. It
     now also warns that without `ht` it reads the whole release table.
   - `dive_into_secondary_analyses.ipynb` calls `filter_by_consequence_category(['coding'],
     ...)`, which passes the list as `plof`. Left as is: the notebook's outputs come
     from that call.
   - `get_ancestry_callstats` could not reach the hgdp, tgp, or non_ukb groups; it now
     takes `subset=`. Its docstring listed `oth`, which v4 calls `remaining`.
   - Coverage, allele number, and pext summaries averaged over the bases with a row
     and did not say how many requested bases had none; region summaries now give
     `bases_requested`, medians are exact, NaN pext scores (genes not expressed) no
     longer make the mean NaN, and each recipe reads its rows once (`ht.persist`).
8. **Fixed on this branch:** `filter_to_high_confidence_loftee()` without a gene passed
   `genes=[None]` (still on main and PR 34).
9. **Release metadata.** The `frequency_README` in the v4.1.1 exome HT globals uses
   `freq_index_dict['afr-XX-adj']`, which raises KeyError; the real key is
   `afr_XX_adj`.
10. **Fixed on this branch: `get_observed_plofs_for_gene_constraint` failed on
    v4.1.1.** Constraint v4.1.1 measures exome coverage as `AN_percent`, but the
    function read that field from the v4.0 exome coverage table, which does not have
    it (`KeyError`), so the notebook example failed too. It now computes `AN_percent`
    from the v4.1 exome all sites allele number table, as the constraint pipeline
    does: adj AN over the possible alleles (2 per sample; XX and XY counts outside
    the PARs on X and Y), times 100, truncated. The cutoff in `CONSTRAINT_DATA` was
    also wrong: 90 is the release's high coverage cutoff, which only picks the
    coverage model; the sites counted are those above its low coverage cutoff
    (`AN_percent > 19`, `apply_models_params.low_cov_cutoff` in the release
    globals). With 20, the rebuilt pLoFs equal `lof.obs` for the canonical
    transcript of DRD2 (8), PCSK9 (57), SCN2A (20), MYH7 (129), and DMD (63, on X).
    With 90, PCSK9 gives 56.
11. **Installing `gnomad` needs a C++ compiler on Linux.** gnomad_methods requires
    `annoy`, which has no Linux wheels on PyPI (1.17.3), and `hdbscan`, which has none
    for arm64 (0.8.44). The image installs g++ for them.
12. **Constraint version: now 4.1.2 on this branch.** gnomad_methods 0.9.1 sets
    `CURRENT_CONSTRAINT_RELEASE = "4.1.2"`, and the browser's v4 dataset is labeled
    v4.1.2, but PR 34's `load_data` used v4.1.1. A full comparison of the two tables
    (221,898 rows each) found the same metrics in every row (obs, exp, o/e, LOEUF,
    pLI, Z scores), except `lof.oe_ci.upper_rank` in 24 rows and the LOEUF percentile,
    decile, and sextile bins in 17,627 rows (by 13 percentile points on average, up to
    27). In v4.1.1 those bins disagree with the release's `loeuf_percentile_thresholds`
    (PCSK9: 52, against 71 in v4.1.2). `load_data` now pairs exomes and genomes v4.1.1
    with constraint 4.1.2 and still loads 4.1.1 with `version="4.1.1"`.
13. **`jupyter-server<2.0.0` (on main, from a security scan).** `requirements.txt` keeps
    users of `gnomad-toolbox-jupyter` on jupyter-server 1.x. Fixes for its later
    advisories, such as CVE-2023-39968 (open redirect) and CVE-2023-40170 (cross-site
    inclusion of files), shipped only in 2.7.2+. The pin was added in `306daf7` to avoid
    a notebook 403 error, and the launcher uses classic notebook extensions, so lifting
    it needs a test of the launcher. Left as is on this branch.
14. **Fixed on this branch: reads that cost more than the data.** On a laptop, time
    goes to requests to the bucket and to Hail jobs, not to bytes. Measured on PCSK9
    and nearby genes (same rows before and after):
    - `filter_by_gene_symbol` read all of GENCODE (3 million rows) five times per gene:
      gnomad_methods' `filter_by_intervals` counts and collects an interval
      expression, twice, plus a count per feature type. GENCODE rows are now read
      once per gene for every function (`get_gencode_features`) and kept in
      `<cache dir>/gencode/<version>.json`. PCSK9: 32.5 s before, 5.5-6.9 s after.
    - `hl.filter_intervals` looks up each interval in the index separately (about 3
      requests each, one after another). Nearby ranges (under 20 kb apart) are now
      read as one span and then filtered exactly with a binary search, which Hail
      cannot split back into one lookup per range. 21 variants in one gene: 15.4 s
      before, 2.4-2.8 s after; 3 genes: 22.5 s before, 6.6-8.0 s after; HC LOFTEE in
      2 genes: 8.3 s before, 3.8-4.0 s after.
    - `get_single_variant` no longer counts the row before returning it, and
      `get_ancestry_callstats` and `annotate_an_percent` evaluate their globals once
      (they ran 3 and 2 Hail jobs).
    - The code runner counts and reads a keyed table of up to 100 fields in one
      aggregation (`hl.agg.take` ordered by key, as `take()` returns rows), where it
      ran `take()` and then `count()`; it reads each release table's metadata once per
      process; and the session's Java heap is half the memory, from 1 to 4 GB
      (Spark's default 1 GB made collecting a gene's full rows about 3 times slower;
      set `GNOMAD_TOOLBOX_DRIVER_MEMORY` to change it).

15. **New toolbox functions (step 3, frequency and clinical).** All take `ht=` or
    narrow by key first, and were checked live on v4.1.1 / v4.1:
    - `get_frequencies_by_group`: one row per ancestry group (and XX/XY), like the
      browser's population table. Checked: on chrX outside the PARs, gnomAD does not
      count hemizygous XY carriers in `homozygote_count` (adj hom = XX hom + XY hom,
      and XY hom is 0 in all 832 GLA exome variants), so the function reports them
      as `hemizygote_count` (the XY AC). Example: X-101398121-G-A has 17,790
      homozygotes and 67,641 hemizygotes in exomes.
    - `get_joint_frequencies`: exome, genome, and joint callstats side by side, with
      `found_in`, the CMH and stat_union tests, and the region flags.
    - `filter_by_faf`: fafmax cutoffs (BA1/BS1). Checked: `fafmax` is missing exactly
      when every group's faf95 is 0 (2,924 of 4,355 PCSK9 exome rows; a group with
      AC 1 has faf95 = 0), so missing counts as 0. 37 PCSK9 exome variants have
      faf95 max >= 0.05.
    - `filter_by_homozygote_count` (GLA HC pLoF: 0 with homozygotes only, 4 with
      hemizygotes), `filter_by_in_silico_predictors` (Pangolin is compared as an
      absolute value: 971 PCSK9 rows have a negative score), and `get_variant_qc`
      (the AS_VQSR, InbreedingCoeff, and AC0 filters match their evidence in all
      4,355 PCSK9 exome rows).
    - `annotate_clinvar`: the ClinVar 20250504 Table that gnomAD hosts (2 GB, 100
      partitions). It collects the table's positions and reads only those ClinVar
      rows: 977 PCSK9 exome variants are in ClinVar, 6 P/LP, in about 4 s.
16. **New toolbox functions (step 3, coverage).** In `filtering/coverage.py`,
    which was empty; checked live:
    - `get_allele_number_at_sites`: AN, AN_XX, AN_XY, possible alleles, AN_percent,
      and the exome capture and calling flags at loci or variant IDs, for all
      samples or one ancestry group. 1-55051215-G-GA: exome AN 303,936, AN_percent
      20 (outside the UKB calling region).
    - `summarize_variant_absence`: whether gnomAD has each variant, its AC and AN
      (the site's AN when absent), and the highest AF consistent with seeing no
      alternate allele, 1 - 0.05^(1/AN) at 95%.
    - `summarize_gene_coverage` (read depth) and `summarize_gene_allele_number`
      (AN_percent), one row per gene over its coding bases, divided by the requested
      bases. PCSK9 exomes: 2,193 of 2,251 coding bases have a coverage row but all
      2,251 have an allele number; 2,162 (96%) have AN_percent >= 20. TTN (114,586
      bases) takes about 19 s.
    - `find_low_coverage_regions`: stretches of low or missing bases. PCSK9 exomes:
      chr1:55051343-55051431 (89 bases, mean AN_percent 13).
    - `annotate_an_percent` (constraint) now shares this code; its values are
      unchanged (live test).
    - Finding: the v4.0 exome coverage table has no rows for some coding bases that
      the v4.1 all sites AN table covers (58 PCSK9 bases at chr1:55061265-55061322).
      Depth on chrX outside the PARs is about half for XY samples, so the default
      "90% of samples at 20x" is never met on GLA in genomes, while AN_percent is
      98.
17. **Fixed on this branch: the code runner's guard could reach its own state.**
    `import gnomad_toolbox` and then `gnomad_toolbox.assistant.runner.ALLOWED_IMPORTS`
    passed the check, so code could widen the allowlist for later runs. The guard now
    refuses the `assistant`, `cli`, and `mcp_server` modules, setting or deleting
    attributes, and underscore names unless the code itself creates them as fields
    (and no toolbox, gnomad, or Hail module uses the name); its lists are frozensets.
    It is still a guard against accidents, not a sandbox.
18. **New toolbox functions (step 3, constraint).** In `filtering/constraint.py`;
    checked live on constraint v4.1.2:
    - `get_all_gene_constraint`: one row per gene, the Ensembl MANE Select transcript
      else the canonical one (20,076 genes; every gene ID has exactly one such row,
      also in v4.1). It drops the per-ancestry downsampling arrays. The first call
      reads the release (27 s) and writes a 6 MB local copy under the cache
      directory. Later calls filter it in 0.1-0.4 s.
    - `filter_by_constraint`: LOEUF, LOEUF decile, pLI, and missense Z cutoffs. It
      drops flagged genes by default. Decile 0 has 1,733 genes (1,826 with flagged
      genes kept). pLI >= 0.9 keeps 3,537 genes.
    - `summarize_gene_list_constraint`: a gene list's pooled obs/exp with a 90%
      interval for pLoF, missense, and synonymous variants. It also compares the
      list's LOEUF and decile-0 share with other genes (Fisher's exact and
      Mann-Whitney U). Six developmental epilepsy genes plus PCSK9 have a pooled
      LoF o/e of 0.16 (interval 0.13-0.18). 6 of the 7 are in decile 0, against
      9.7% of other genes (Fisher p 5e-6).
    - Finding: LOEUF is the 95th percentile of a Gamma(obs + 1, rate = exp)
      distribution for all 18,256 genes with a LOEUF (to 1e-14). The two
      descriptions in constraint.md, a 90% CI bound and a Gamma posterior
      percentile, are the same number, so that TODO(verify) is closed. The pooled
      interval uses the same formula.
    - Finding: the v4.1.2 LOEUF bins come from the ranks: bin = upper_rank x bins //
      18,256. The `loeuf_percentile_thresholds` global does not reproduce them: its
      decile cutoffs put 869 genes one decile off (decile 0 would have 1,859 genes,
      not 1,826). Finding 12 implied the v4.1.2 bins match that global. Use the
      `upper_bin_*` fields.
19. **New toolbox functions (step 3, pext).** In `filtering/pext.py`; checked live on
    pext v10:
    - `get_pext_regions`: a gene's coding bases as stretches of equal pext, with
      the mean over GTEx tissues and any requested tissues. PCSK9 gives the same 13
      regions, bounds, and means as the browser's gene table (`pext.regions`);
      SCN2A gives the same 30. TTN (114,586 bases, 397 regions) takes 3.5 s. NaN
      (the gene is not expressed, e.g. OR4F5) becomes 0, as in the browser's data
      pipeline.
    - `get_pext_for_variants`: one row per variant and gene annotation. A variant
      with two consequences in a gene has two rows (1-55044011-A-C: missense 0.50
      and start_lost 0.39, at another transcript's start codon). Indels get the
      base-level score of their position, and variants outside coding bases get an
      empty row.
    - `annotate_pext`: adds `pext` and `pext_level` to a variant table, reading only
      the pext rows at its positions. Of PCSK9's 181 HC pLoFs, 55 get an
      annotation-level score, 83 (frameshifts) a base-level one, and 43 none (41
      intronic splice sites and 2 insertions just outside an exon). 4.9 s.
    - Finding: the annotation-level table has only missense, synonymous,
      stop-gained, start-lost, and incomplete-terminal-codon SNVs in coding bases. It
      has no splice-site rows, so intronic splice variants have no pext. Its scores
      are never above the base-level score of the same position (checked on PCSK9
      and SCN2A).
    - Finding: no gene in the browser's gene table
      (`gnomad.genes.GRCh38.GENCODEv39.pext.flags.ht`, 61,487 genes) has a pext
      flag, so that table gives no gene the browser's `low_max_pext` warning. The
      toolbox therefore does not read it.

20. **Running at scale (step 4).** Whole-table questions now end in a cluster
    script instead of a run that never finishes.
    - The runner stops a run once its Spark job, half a minute in, is estimated to
      need more than 20 more minutes. Counting every exome pLoF by frequency bin was
      stopped after 36 s: 32 of 9,588 partitions read, about 155 minutes left. The
      run's answer is the same code in a script that starts the cluster's session
      (`hl.init()`) and writes `result` with `save_result`, plus the Dataproc and
      Query-on-Batch commands and Hail's docs. Runs waiting for the session are not
      stopped. A partition count would have been the wrong test: the pext base-level
      table also has 4,663 partitions but is 0.4 GB and reads whole in seconds.
    - `gnomad-toolbox run FILE --cluster-script` and `run_toolbox_code(for_cluster=True)`
      give the script without running anything; the web page shows it under the
      error, with the commands and links.
    - The three scripts in `gnomad_toolbox/at_scale/` were checked locally on
      chr6:25.5-27 Mb of exomes and genomes: the only common P/LP variant is HFE
      C282Y (fafmax 7.1% nfe in exomes, ClinVar 2 stars), and 19 genes have a
      homozygous HC pLoF in exomes. `knockout_genes --test --local` read chr22 of the
      exome table in 313 s on this 10-core laptop (151 genes), so the whole table
      would take hours.
    - `hailctl dataproc start/submit/stop` were checked with `--dry-run` and a no-op
      `gcloud` only: `--packages gnomad-toolbox` lands in the cluster's pip install
      list. No cluster was started (no shared GCP), so installing the toolbox on
      Dataproc and Query-on-Batch is untested.
    - Fixed: the constraint functions' local cache wrote a Hail table to a path
      without a scheme, which on Dataproc is HDFS, not the driver's disk. The cache is
      now used only with a local Spark session.
    - The docs build (`sphinx -W`, with `docs/requirements.docs.txt` in a scratch
      directory) passes with the new page, which includes `knockout_genes`' code from
      the source file.

## Known limitations

- **Speed.** Each MCP server or CLI process starts its own JVM (about 10 s). A variant
  takes 10-20 s per table, a gene list about 40 s, and constraint about 10 s. Identical
  runs are cached on disk.
- **Scope.** Whole-table scans (e.g. every PASS variant genome-wide) are too slow on a
  laptop. The tools stop them about 35 s in and give the code as a cluster script
  (finding 20); the stop relies on the running Spark job's rate, so code that runs
  many short jobs in a row is not stopped.
- **Recipes** cover eleven question types on the web page, but the MCP server
  exposes only four of them as tools (variants, genes, regions, constraint);
  everything else goes through `run_toolbox_code`, whose answers depend on the model
  writing correct Hail.
- **Progress and cancel.** The bar follows one Spark job at a time, so it starts
  again for each job of a question, and the time left is the rate so far (it cannot
  see jobs still to come). Work outside Spark jobs (starting Hail, reading table
  metadata) has no bar and finishes before a cancel takes effect. There is one Hail
  session per server, so Cancel stops whatever question it is running, from any tab.
- **Aggregations** are the ones listed (no `hl.agg.collect`, `filter`, or
  `explode`-style nesting); a value inside an array, such as a transcript's
  `lof`, cannot be aggregated. Your code can do any of them.
- **Regions** are capped at 1 Mb on the web page and in `region_variants` so a
  question stays quick on a laptop; larger ones go through Your code or
  `run_toolbox_code`.
- **Lists** are capped at 1,000 variants, 100 genes or regions (10 Mb in all) for
  variant lists, and 1,000 genes for constraint. The MCP tools take lists of
  variants, genes, and regions. Gene and region lists show 50 rows by default;
  "Download .tsv" and the CLI's `--json` have the rows returned, so raise the row
  limit for all of them.
- **The runner's guard is not a sandbox.** It refuses writes, exports, shell-outs,
  non-toolbox imports, and the known routes into the JVM (`spark_context`, `_gateway`,
  `Env`), but it is an AST check, built to catch mistakes. So
  `run_toolbox_code` is marked as not read-only and destructive, and clients should ask
  before each run. Run the MCP server only where you would run the code yourself (the
  container image keeps it away from your files). A real sandbox would be a separate
  process with no file writes or network beyond the bucket.
- **Container image coverage.** Built and checked (`doctor --live`, all three recipes,
  MCP through `podman run -i`) only with Podman on Apple silicon (arm64). Not yet built for amd64, or with Colima, Apple's `container`,
  or Docker. The build runs `gnomad-toolbox doctor --offline`, so a wrong Java or
  connector fails the build.
- **arm64 image.** The image builds for the host CPU, so on Apple silicon it is
  linux/arm64. Hail 0.2.135 ships its own native library (`libhail.so`) only for
  x86-64 Linux. Logging the JVM's class loading during all three recipes showed Hail's
  native code is never loaded; the native libraries that are loaded (zstd-jni,
  lz4-java) have aarch64 builds in Hail's jar. Hail methods that need `libhail` would
  fail on arm64, and `doctor` warns about it. `--platform linux/amd64` gives Hail's
  supported platform, emulated on Apple silicon.
- **Versions.** Only GRCh38 v4 is wired into the recipes (exomes/genomes v4.1.1, joint
  v4.1, constraint v4.1.2).

## Verified vs TODO(verify)

**Verified.**
- **Lookup answers.** Every lookup eval answer that came from the browser API before
  (v1-v5, g4) was re-derived by running toolbox code live. v4 now asks for the CMH
  p-value, and g4 for the toolbox-defined count (127; the browser-defined count was
  128).
- **Constraint values** for PCSK9 and DRD2 also equal the released v4.1.1 TSV rows
  (v4.1.2 has the same values; only the LOEUF bins and 24 ranks differ).
- **Hail grader.** Its handling of locus intervals and NaN in max/min matches what
  `hl.eval` gives in Hail 0.2.135 on the JVM, case by case.
- **Security scan** (Claude Security, whole repository, medium effort, 2026-12-08):
  5 findings, all fixed on this branch except the last.
  - The web page's token stays off command lines. `gnomad-toolbox ui` and
    `docker/open-ui.sh` open the browser through a redirect file only the user can
    read, and the script passes the token to the container by variable name.
    Opening the file in Chrome lands on the page with its token accepted.
  - The request log escapes control characters.
  - The Hail session runs with no Spark web UI, and Spark's driver listens on
    127.0.0.1 only (checked live).
  - The `jupyter-server<2.0.0` pin is finding 13.
- **Offline tests (488).**
  - Every recipe's code is black-formatted, passes the runner's guard, and calls
    toolbox functions with arguments that fit their signatures.
  - The variant, gene, and constraint recipes build against stand-in tables with the
    real v4.1.1/v4.1 schemas, so every field path exists. (There are no stand-ins for
    the coverage, allele number, and pext tables; those recipes are checked live.)
  - `hemizygote_count` is checked for X, Y, PAR, and autosomes.
  - The setup checks run against fake `java` executables and synthetic jars; the
    image's entrypoint runs with fake commands; the connector install step is run
    against a local file with a right and a wrong checksum; the Dockerfile's connector
    URL and checksum match the ones `doctor` recommends.
  - The web page's server refuses requests without the token, with another `Host`,
    or with a non-JSON body; the page gets a fresh nonce that matches its CSP; the
    token never reaches the log; `code_only` and bad input never start Hail.
  - Every notebook code cell is in some notebook example, and every example passes
    the runner's guard, assigns `result`, imports names that exist, and calls the
    toolbox functions its notebook cells call. The page embeds the examples so that no
    text in them can close its script, and its CSP allows frames only from the gnomAD
    browser. Browser pages for code come only from literal toolbox arguments, and
    gene symbols must look like one before they go into a URL.
- **Live tests** (`pytest -m live`) run every recipe against the public bucket,
  check `AN_percent` on chr1, the X PAR, and X and Y outside the PARs, and check that
  the rebuilt constraint pLoFs equal `lof.obs` for PCSK9 and DMD.
- **Container image (Podman, arm64).** The recipes give the same answers as the local
  install, value for value, and the MCP server works through `podman run -i`.
- **Web page (local install, Chrome).** All four tabs ran real lookups: variant (three
  tables side by side), PCSK9 HC pLoF at AF <= 0.001 (127 rows, as in the eval),
  constraint, and the example code (10.8 s from a cold start). Refused code shows the
  runner's error. No console errors. Also started with `docker/open-ui.sh` on macOS
  (2026-12-09).
  History survives a reload, reopening an entry restores its form and answer, and the
  downloaded code has one commented block per question. Variant, gene (symbol and
  Ensembl ID), transcript, and single-base region links open the right browser pages;
  for 1-55052386-AGGACGGGACCC-A the browser's exome AC/AN (13 / 1,461,654) equal the
  toolbox's.
- **Notebook examples (live, 2026-12-09).** All 31 examples ran against the public
  bucket. The constraint pLoF example gives answers after the finding 10 fix (DRD2:
  8 variants, its `lof.obs`); before it, it failed as in its notebook. The largest
  printed schema is the browser table's (25,000 characters). In Chrome, Run fills in
  Your code and runs the example, the history names the example, and a failed run
  shows Hail's error. The gnomAD browser loads in the docked panel (the site sends no
  `X-Frame-Options` or `frame-ancestors`), and minimize, restore, full window, close,
  and drag-to-resize work. With the panel open, it moved to each example's page
  (variant, gene, or region) and stayed put for examples without one; opening it
  after an answer starts on that answer's page.
- **Menus and the new questions (live and in Chrome, 2026-12-09).** Each new recipe
  ran on the public bucket: pLoFs in the PCSK9 region (153 exome variants), the pLoFs
  PCSK9 constraint counts (57, its `lof_obs`, all in ENST00000302118), carrier ages of
  1-55051215-G-GA, frequency bins in the PCSK9 region (genomes), pext of the PCSK9
  stop-gain 1-55039870-G-A (0.50 mean, by tissue), base-level pext across PCSK9 (2,076
  bases), read depth and allele number across PCSK9 (exomes: 3,724 and 4,192 bases;
  94% of the latter have AN_percent >= 20), and allele number on chrX (AN = AN_XX +
  AN_XY). The annotation-level pext table has no indels (the PCSK9 frameshift has no
  row), so the pext form defaults to an SNV. In Chrome the menus open by click or
  ArrowDown, move with the arrow keys, close on Escape or an outside click, and draw
  over the browser panel; the panel followed each answer, and reopening a history entry
  refilled its form.

**TODO(verify)** (skill section 7):
- Does grpmax exclude `mid`? The docs say yes; gnomad_methods says no.
- AS_VQSR cutoffs differ between the docs and the HT globals.
- The discrepant-frequency threshold: the browser flags CMH p < 0.001, while the docs
  say stat_union p < 1e-4. 1-55052214-G-T has CMH p 2.8e-5 but stat_union p 0.0033.
