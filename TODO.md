# TODO: what is left on `jg/ai-toolbox-prototype`

Open items after step 4 (`c1f7985`, 2026-12-10). "Finding N" refers to
[DEMO.md](DEMO.md), "Findings for the team".

## Needs you (the sandbox could not do these)

- [ ] **Edit the skill** ([.claude/skills/gnomad-data/SKILL.md](.claude/skills/gnomad-data/SKILL.md)):
  - [ ] Pitfall 9: mention `gene_symbol=` (filter_by_consequence_category and
        filter_to_high_confidence_loftee take it).
  - [ ] Remove the LOEUF TODO(verify) item: LOEUF is gamma.ppf(0.95, obs + 1,
        scale = 1/exp), checked for all 18,256 genes (finding 18).
  - [ ] Add `run_toolbox_code(for_cluster=True)` for questions that read a whole
        release table.
- [ ] **Run on a real cluster.** Only `hailctl ... --dry-run` with a stand-in `gcloud`
      was checked; no cluster was started (finding 20). In a project you may use:
  - [ ] Dataproc: does `--packages gnomad-toolbox` install cleanly next to Hail's
        pinned packages? Try the GitHub URL and the `--pyfiles` zip routes too.
  - [ ] Run each `gnomad_toolbox/at_scale/` script with `--test`, then one in full;
        note the time and cost for the docs page.
  - [ ] Submit one script made by `--cluster-script`.
  - [ ] Query-on-Batch (needs a Hail Batch account).
- [ ] **Container image on other platforms.** Built and checked only with Podman on
      Apple silicon (arm64). Not yet built for amd64 or with Colima, Apple's
      `container`, or Docker.

## Decisions for you

- [ ] **Stop limit for big runs:** 20 more minutes by the running Spark job's
      estimate, 30 s in (`GNOMAD_TOOLBOX_MAX_MINUTES`). Keep, change, or drop?
- [ ] **`gnomad_toolbox/at_scale/` package** (three cluster scripts): keep, or keep
      only the docs page and the scripts the tools generate?
- [ ] **pext cutoff:** `get_pext_for_variants` and `annotate_pext` apply none; the
      tool notes tell the model to choose one and say which. Add a default?
- [ ] **A real sandbox for the code runner.** The runner's check is an AST check
      that catches mistakes, not a sandbox (e.g. `hl.import_table` can read local
      files). A separate process with no writes and no network beyond the bucket
      would be one.

## Questions for the gnomAD team

- [ ] **Does genome grpmax exclude `mid`?** The docs say yes; gnomad_methods'
      `GEN_ANC_GROUPS_TO_REMOVE_FOR_GRPMAX['v4']` keeps it. `explain_field("grpmax")`
      follows gnomad_methods, and Sonnet failed the held-out genome grpmax task only
      with tools (DEMO eval result 6). If the doc changes, drop
      `x_pop_genome_bottleneck_grpmax` from held-out comparisons.
- [ ] **AS_VQSR cutoffs** differ between the docs and the HT globals.
- [ ] **Discrepant frequencies:** the browser flags CMH p < 0.001; the docs say
      stat_union p < 1e-4. 1-55052214-G-T has CMH p 2.8e-5 and stat_union p 0.0033.
- [ ] **Release metadata:** the exome HT's `frequency_README` uses
      `freq_index_dict['afr-XX-adj']`, which raises KeyError; the key is `afr_XX_adj`
      (finding 9).
- [ ] **`jupyter-server<2.0.0` pin** (from main): fixes for later advisories are only
      in 2.7.2+; lifting the pin needs a test of the notebook launcher (finding 13).
- [ ] **Notebook call:** `dive_into_secondary_analyses.ipynb` calls
      `filter_by_consequence_category(['coding'], ...)`, which passes the list as
      `plof`. Left as is, because the notebook's outputs come from that call.

## Toolbox functions not written yet

- [ ] From the frequency batch: maximum credible allele frequency
      (`annotate_acmg_frequency`), cumulative allele frequency and carrier frequency,
      `get_transcript_consequences`, genome regulatory-region filters.
- [ ] From the constraint batch: `get_constraint_by_gen_anc`,
      `annotate_gene_constraint`, `resolve_gene_symbols`.
- [ ] No functions at all yet: structural, copy-number, and mitochondrial variants;
      regional missense constraint.
- [ ] Only GRCh38 v4 is wired into the recipes (exomes and genomes v4.1.1, joint v4.1,
      constraint v4.1.2).

## Tools and runner

- [ ] The MCP server has tools for 4 of the web page's 11 recipes (variants, genes,
      regions, constraint); the rest go through `run_toolbox_code`.
- [ ] The big-run stop follows the running Spark job, so code that runs many short
      jobs in a row is never stopped.
- [ ] The progress bar follows one Spark job at a time and cannot see jobs still to
      come; work outside Spark jobs (starting Hail, reading metadata) has no bar and
      finishes before a cancel takes effect.
- [ ] Cluster scripts put the code's imports after `hl.init()`. It runs, but linters
      flag it (E402); the imports could be moved to the top.
- [ ] The `get_variant_count_by_freq_bin` note says "see running_at_scale in
      describe_datasets", which reads oddly on the web page.
- [ ] The runner's guard refuses `savefig` and matplotlib imports, but not pandas
      writers: `ht.to_pandas().to_csv("x.csv")` (or `to_parquet`, `to_pickle`, ...)
      passes the check.
- [ ] A list of more than 40 variants has no figure (one row per variant). The MCP
      server has no coverage, pext, age, or frequency-bin tool, so those figures there
      go through `run_toolbox_code`.
- [ ] `plot_variant_count_by_freq_bin` draws empty bins as 0 only when given the same
      cutoffs: `get_variant_count_by_freq_bin` leaves empty bins out of its counts.
      Returning every bin (with 0) from the toolbox function would make the cutoffs
      unnecessary in the plot call.
- [ ] A gene or region list with a figure reads its variants twice (the counts, then
      the answer): about 4 s more for three genes. Persisting would read them once but
      keeps full rows, VEP included, in memory, which could be gigabytes for 100 genes;
      persisting only the fields both need would fix it.

## Evals

- [ ] Rerun the evals. The MCP instructions changed after the last run (8 core
      pitfalls, then `for_cluster`).
- [ ] Write new held-out tasks. The held-out results prompted the instruction
      change, so they can't judge it fairly.

## Before a pull request

- [ ] The branch merged PR 34 (`origin/kc/v4.1.1`) instead of rebasing on it. Rebase
      onto main once PR 34 lands, then clean up the history.
- [ ] The prototype is not on PyPI; the README says to start from a clone of the
      branch.
