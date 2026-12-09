# Product

<!-- impeccable:product-schema 1 -->

## Platform

web

## Users

**Primary: researchers new to Hail.** They know gnomAD from the gnomAD browser, but they
do not write Hail. They come with a specific question: a variant's frequencies, a gene's
rare pLoF variants, or a gene's constraint. They want a number they can trust. Over time
the page should move them on to the toolbox itself.

**Evaluating audience: the gnomAD team.** The page is a prototype shown to the team in a
demo (DEMO.md, "5-minute demo script"). It reaches anyone else only if the team adopts
it.

Other surfaces of the same product (the `gnomad-toolbox` CLI, the `gnomad-toolbox-mcp`
server for Claude and other MCP clients, and the agent skill) serve Hail users and AI
assistants. This record is about the web page.

## Product Purpose

The page answers gnomAD questions with values that gnomad-toolbox functions compute on the
public release Hail Tables (`gs://gcp-public-data--gnomad`), in a Hail session on the
user's own computer. Every answer shows:

- the exact code that ran, which runs as-is in any Hail session that can read the bucket;
- what each step does;
- the filters applied and the filters not applied (e.g. "no PASS filter");
- the tables read, the data type (exomes, genomes, or joint), the gnomAD version, and
  caveats.

**Success:** the answer comes first, and the code backs it up. A researcher gets a
trustworthy answer quickly. The code, steps, and filters are there so they can check
how the answer was produced, and so they can take the code into their own Hail work
later.

## Positioning

The gnomAD browser shows numbers. This page shows numbers together with the toolbox code
that produced them and everything that code did and did not filter. Answers are always
computed by the toolbox, never taken from the gnomAD browser or its API. The browser
appears only as context: links in an answer open its pages in a panel docked at the bottom
of the page.

It runs locally and needs no Google account: the public bucket is read anonymously.

## Operating Context

- Started with `gnomad-toolbox ui` (local install) or `docker/open-ui.sh` (Podman
  container image; README quickstart for macOS and Linux). It opens at `127.0.0.1` with a
  random token in the URL.
- Tabs: Variant, Gene variants, Gene constraint, Your code (free-form toolbox code that
  assigns `result`), and Notebook examples (all 31 examples from the toolbox notebooks,
  ready to run).
- "Show code only" prints a recipe's code without running it. "Edit in Your code" copies
  a recipe's code into the code tab.
- The History panel lists every question with its code, in the browser only
  (`localStorage`). "Copy all code" and "Download .py" collect all of it in one file.
- Variants, genes, transcripts, and loci in answers link to their gnomAD browser (v4)
  pages, which open in the docked panel (minimize, resize, full window, close).
- The gnomAD team sees it in a live demo, following DEMO.md's demo script.

## Capabilities and Constraints

**Data.** GRCh38 only: exomes and genomes v4.1.1, joint v4.1, constraint v4.1.1.
Frequencies are adj (high-quality genotypes). Recipes cover three question types (variant
lookup, gene variants, gene constraint). Everything else goes through Your code.

**Speed.** The first question starts Hail (10-30 s). A variant takes 10-20 s per table, a
gene variant list about a minute, and constraint about 10 s. Identical runs are cached on
disk ("rerun even if cached" skips the cache). Whole-genome scans are too slow for a laptop.
The tools say so and give the code to run on a cluster instead.

**Security (fixed by the server, `assistant/web.py`).**
- Loopback only. Every API call needs the token, and only a local `Host` is accepted.
- The page is one self-contained file (`assistant/data/ui.html`), read once when the
  server starts.
- The CSP is `default-src 'none'`. Scripts need the per-page nonce, inline styles are
  allowed, `connect-src` is `'self'`, and the only frame source is the gnomAD browser.
- So the page can use no external fonts, images, stylesheets, scripts, or CDNs.

**Your code runs as the user.** The runner's AST check catches mistakes, but it is not a
sandbox. Whether to build a real sandbox (a separate process) is undecided.

**Terminology** (gnomAD's own; keep it): adj, PASS, data type (exomes / genomes / joint),
genetic ancestry group (not "population"), grpmax, FAF / faf95, LOEUF, pLI, missense Z,
obs/exp, pLoF, LOFTEE HC/LC, MANE Select, canonical transcript.

**Undecided:**
- Whether constraint moves from v4.1.1 to v4.1.2 (DEMO.md finding 12).
- Windows support (not covered).
- Whether the page goes beyond a prototype.

## Brand Commitments

- **Name:** "gnomAD toolbox" (page title and heading); the package is `gnomad-toolbox`.
- **Unofficial prototype.** The page uses the gnomAD name, but no gnomAD logo or branding
  until the gnomAD team adopts it. It must not look like the gnomAD browser or be
  mistaken for an official gnomAD product.
- **Voice** (inferred from the existing copy, not separately confirmed): plain, exact,
  and factual. It says what ran, where, and with what limits ("Runs exactly as written,
  as you, on this computer.").

## Evidence on Hand

- DEMO.md:
  - the demo script;
  - eval results: 15 lookup questions, 14 tuned and 17 held-out Hail code-writing tasks,
    across Haiku, Sonnet, and Opus;
  - "Findings for the team" and "Known limitations".
- `evals/`: the questions, held-out tasks, grader, and results.
- `gnomad_toolbox/notebooks/` and `assistant/examples.py`: the 31 notebook examples on the
  Notebook examples tab.
- README quickstart (container on macOS and Linux) and setup docs.

What does not exist, and must not be invented:
- user testimonials, usage metrics, or published adoption;
- endorsement or adoption by the gnomAD team;
- a PyPI release of the prototype;
- support for GRCh37 or gnomAD v2/v3 in the recipes.

## Product Principles

1. **The answer leads; the code proves it.** Every number arrives with the exact code,
   its steps, and its filters. None of these is hidden or optional.
2. **Computed, never borrowed.** Answers come from toolbox functions on the release
   tables. The gnomAD browser is context, never a source.
3. **Say what was not done.** Filters not applied, data type, version, and caveats matter
   as much as the number. No silent defaults.
4. **No Hail needed to start.** A researcher without Hail gets an answer and leaves with
   code that runs as-is: the way into the toolbox.
5. **Honest about cost and limits.** Slow first runs, local-only scope, and code that is
   not sandboxed are stated where they apply, not buried.
