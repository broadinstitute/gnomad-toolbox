---
name: gnomAD toolbox
description: A local page that answers gnomAD questions by running gnomad-toolbox code in Hail, and shows the code.
colors:
  stock: "#ffffff"
  panel: "#f1f4f7"
  raised: "#ffffff"
  tint: "#e6edf5"
  ink: "#16191d"
  ink-2: "#4c5764"
  rule: "#d9dfe6"
  field: "#737f8c"
  head: "#13396b"
  head-text: "#ffffff"
  head-2: "#b8c8dd"
  head-line: "#46679a"
  heading: "#13396b"
  band: "#edf2f9"
  qbar: "#78899e"
  base-a: "#11783f"
  base-c: "#3d34a8"
  base-g: "#16191d"
  base-t: "#c42f29"
  pass: "#11783f"
  fail: "#c42f29"
  stale: "#8a5300"
  caution: "#8a3a8f"
  bad-soft: "#fbeceb"
  link: "#2160c4"
  focus: "#2160c4"
  action: "#2160c4"
  action-text: "#ffffff"
  action-hover: "#1a4f9f"
  code-bg: "#16191d"
  code-text: "#e8ecf0"
  code-select: "#3a5a8c"
  code-fail: "#4a2326"
  code-fail-mark: "#f08a83"
typography:
  call:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "52px"
    fontWeight: 600
    lineHeight: 1.05
    letterSpacing: "-0.02em"
    fontFeature: "tnum, lnum"
  call-small:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "40px"
    fontWeight: 600
    lineHeight: 1.05
    letterSpacing: "-0.02em"
    fontFeature: "tnum, lnum"
  brand:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "22px"
    fontWeight: 700
    lineHeight: 1.2
    letterSpacing: "-0.01em"
  title:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "18px"
    fontWeight: 700
    lineHeight: 1.3
  sentence:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "18px"
    fontWeight: 400
    lineHeight: 1.5
  body:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "16px"
    fontWeight: 400
    lineHeight: 1.5
  label:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "14px"
    fontWeight: 400
    lineHeight: 1.5
    fontFeature: "tnum, lnum"
  micro:
    fontFamily: "Helvetica Neue, Helvetica, Arial, sans-serif"
    fontSize: "12px"
    fontWeight: 400
    lineHeight: 1.5
  id:
    fontFamily: "ui-monospace, SF Mono, Menlo, Consolas, monospace"
    fontSize: "14px"
    fontWeight: 600
    lineHeight: 1.35
  code:
    fontFamily: "ui-monospace, SF Mono, Menlo, Consolas, monospace"
    fontSize: "13px"
    fontWeight: 400
    lineHeight: 1.55
rounded:
  tag: "3px"
  control: "4px"
  menu: "6px"
spacing:
  xs: "4px"
  sm: "8px"
  md: "12px"
  lg: "16px"
  xl: "24px"
  page: "32px"
  gutter: "40px"
components:
  button-primary:
    backgroundColor: "{colors.action}"
    textColor: "{colors.action-text}"
    typography: "{typography.body}"
    rounded: "{rounded.control}"
    padding: "9px 20px"
  button-primary-hover:
    backgroundColor: "{colors.action-hover}"
  button-secondary:
    backgroundColor: "{colors.raised}"
    textColor: "{colors.ink}"
    rounded: "{rounded.control}"
    padding: "9px 20px"
  button-secondary-hover:
    backgroundColor: "{colors.tint}"
  button-small:
    backgroundColor: "{colors.raised}"
    textColor: "{colors.ink}"
    typography: "{typography.label}"
    rounded: "{rounded.control}"
    padding: "4px 10px"
  button-example-run:
    backgroundColor: "{colors.raised}"
    textColor: "{colors.action}"
    typography: "{typography.label}"
    rounded: "{rounded.control}"
    padding: "4px 12px"
  input-text:
    backgroundColor: "{colors.raised}"
    textColor: "{colors.ink}"
    rounded: "{rounded.control}"
    padding: "8px 10px"
    width: "300px"
  menu-button:
    textColor: "{colors.head-2}"
    typography: "{typography.body}"
    padding: "10px 12px 11px"
  menu-button-active:
    textColor: "{colors.head-text}"
  quality-bar:
    backgroundColor: "{colors.qbar}"
    width: "7px"
    height: "36px"
  quality-bar-pass:
    backgroundColor: "{colors.pass}"
  quality-bar-fail:
    backgroundColor: "{colors.fail}"
  stamp-stale:
    textColor: "{colors.stale}"
    typography: "{typography.micro}"
    rounded: "{rounded.tag}"
    padding: "4px 10px"
  code-block:
    backgroundColor: "{colors.code-bg}"
    textColor: "{colors.code-text}"
    typography: "{typography.code}"
    rounded: "{rounded.control}"
    padding: "14px 16px"
---

# Design System: gnomAD toolbox

## Overview

**Creative North Star: "The Trace Print"**

Each answer is a base call printed over its evidence, as on a Sanger chromatogram printout: the number leads, and its quality sits directly beneath it. The page is white trace stock under one solid deep blue header field, with the same blue on headings and a pale blue band behind each answer's call. Otherwise colour is kept for data, state and action; everything else is ink, grey rules and blue-grey.

This is an Operate page: a local, single-user tool served by `gnomad-toolbox ui`, tuned for a 1440 px screen share, and usable at 800 and 390 px. The page is light only: it sets `color-scheme: light` and has no dark theme, whatever the system setting. The CSP allows no external fonts or images, so the page uses the system Helvetica Neue stack, a mono stack, and inline SVG icons. It has no raster assets.

It rejects the category default: a grey page with white cards and one blue, and answers shown as raw field dumps.

**Key Characteristics:**
- A headline call at display size and weight 600, with tabular figures.
- A strip of quality bars under the call: provenance, QC per table, and the filters not applied.
- The four base colours appear only on alleles, wherever an allele is shown: headings, History, tables.
- Stamped states ("Out of date", "Code only, not run", "Cancelled") replace an answer rather than hiding it.
- AF uses one fixed log ramp, from 1e-6 to 1; LOEUF one linear scale, from 0 to 2.
- Numbers below 0.0001 read as 6.401 × 10⁻⁷ wherever they are prose or the call (the exponent a superscript on the type scale: 22px in the call, 12px in a sentence or detail line), and as 6.401e-7 in tables, which are data to sort and copy.

## Colors

Ink and blue-grey on white stock. Each saturated colour has exactly one meaning.

| Role | Token | Value |
|---|---|---|
| Page ground | `--stock` | #ffffff |
| History rail, table heads, ramp track | `--panel` | #f1f4f7 |
| Inputs, menus, small buttons | `--raised` | #ffffff |
| Hover, selection, open state | `--tint` | #e6edf5 |
| Text, heavy rules | `--ink` | #16191d |
| Secondary text | `--ink-2` | #4c5764 |
| Hairlines | `--rule` | #d9dfe6 |
| Control borders; hollow bar rings | `--field` | #737f8c |
| Header field | `--head` / `--head-text` / `--head-2` / `--head-line` | #13396b / #fff / #b8c8dd / #46679a |
| Headings (form title, History, answer sections) | `--heading` | #13396b |
| Answer band behind the call and quality strip | `--band` | #edf2f9 |
| Provenance bars, AF ramp fill, LOEUF scale, reading bars | `--qbar` | #78899e |
| Allele A / C / G / T | `--base-a` / `-c` / `-g` / `-t` | #11783f / #3d34a8 / #16191d / #c42f29 |
| QC pass / fail | `--pass` / `--fail` | #11783f / #c42f29 |
| Out of date (only) | `--stale` | #8a5300 |
| Low coverage (caution) | `--caution` | #8a3a8f |
| Error box ground | `--bad-soft` | #fbeceb |
| Links, focus ring | `--link` / `--focus` | #2160c4 |
| Primary action | `--action` / `--action-text` / `--action-hover` | #2160c4 / #fff / #1a4f9f |
| Code block | `--code-bg` / `--code-text` / `--code-line` | #16191d / #e8ecf0 / #16191d |
| Selected text in a code block (page text selects in `--tint`) | `--code-select` | #3a5a8c |
| The line of code that failed, and the wavy underline under its failing part | `--code-fail` / `--code-fail-mark` | #4a2326 / #f08a83 |

### Named Rules

**The Colour Carries Data Rule.** Colour may mark only data (base colours on alleles, pass and fail on QC, in both the bars and their words, low coverage in `--caution`), state (stale, failed, error) or action and interaction (the blue primary button, link, focus, tint). A column that says the same thing on every row carries no data: a table where every variant passes shows PASS in ink. The header field and headings are deep blue (`--head`, `--heading`), and the call sits on the pale blue `--band`. Other panels, secondary buttons and decoration stay ink, grey or blue-grey.

**The Base Call Rule.** A green, C indigo, G ink and T red appear only on the letters of an allele, set by `baseSpans()` (through `variantTitle()` for IDs) as `.b-A` to `.b-T`: in answer headings, History, the "Also for" line, table column heads named by a variant, and every `alleles` cell. Never reuse a base colour for a non-allele meaning, except that pass shares green and fail shares red. C is indigo, not the link blue, so an allele inside a linked ID never reads as more link (7.9:1 or more on every surface; ΔE 8 or more from the link blue under each colour-vision simulation).

**The One Amber Rule.** `--stale` amber means only "out of date". Low coverage is a caution about the data, so it has its own colour, `--caution` plum, which sits at least 15 OKLab units from amber, red and the link blue.

**The Blue-Grey Provenance Rule.** Blue-grey (`--qbar`) means "where this number came from" or "being read": the data-type bar, the AF ramp fill, the LOEUF scale, and the waiting bars. It never means pass or fail. A hollow bar (a 2px `--field` ring, 3.6:1 on the band) means "nothing here": a table the variant is absent from, or filters not applied.

## Typography

**Sans:** `--sans` ("Helvetica Neue", Helvetica, Arial, sans-serif), the only text family. **Mono:** `--mono` (ui-monospace, "SF Mono", Menlo, Consolas, monospace), for variant IDs, field names, the question input and code. Figures in tables, the call and counts use `tabular-nums lining-nums`.

### Hierarchy
- **Call** (600, `--t-call` 52px, 1.05, -0.02em; `--t-call-s` 40px under 560px): the headline value only, after a 22px `--ink-2` label.
- **Brand** (700, 22px, 1.2, -0.01em): the page name in the header. The waiting time also uses 22px.
- **Title** (700, 18px, 1.3): the form title and the answer heading. The variant ID in the heading is mono at 18px.
- **Sentence** (400, 18px, 1.5): the summary sentence beside the call.
- **Body** (400, 16px, 1.5): text, menus, buttons, inputs and section headings (h3, 700).
- **Label** (400, 14px): field labels, hints, tables, the detail line, small buttons.
- **Micro** (400, 12px): history metadata, ramp ends, quality-bar labels, stamps (700, 0.08em, uppercase).
- **ID** (mono 600, 14px, 1.35): history entry titles. **Code** (mono 400, 13px, 1.55): code blocks, and the code named in "What the code does".

**The Six Sizes Rule.** Text uses only `--t-xs` 12, `--t-s` 14, `--t-m` 16, `--t-l` 18, `--t-xl` 22 and `--t-call` 52, plus `--t-code` 13 for code and `--t-call-s` 40 for the call on a phone. Add a size to the scale before using it anywhere.

## Layout

- The `.wrap` container is at most 1440px wide with 32px side padding (20px at 980px and below).
- `.layout` is a two-column grid: a 280px history rail and the main column, with a 40px gap. The rail is sticky, fills the viewport height, uses `--panel`, and bleeds to the window edge.
- The answer `.call` grid puts the call column (at least 200px) beside the sentence column (up to 62ch), with a 40px gap.
- The question block ends with a 2px ink rule. The answer starts 24px below it.
- Spacing is in steps of 4: 4, 8, 12, 16, 24, 32 and 40px, with 6, 10, 20 and 28 for small adjustments. The main column ends with 64px of padding.
- Breakpoints:
  - **1100px:** the call stacks over the sentence, and the tagline aligns left.
  - **980px:** one column. History moves below the answer behind a 2px ink rule, and the filter lists stack.
  - **560px:** the tagline is hidden and the gnomAD browser button sits on the brand row, 18px above the menus. The four menus sit in one row (it scrolls, scrollbar hidden, if it ever overflows) and their lists span the header, the question input is full width, the call drops to `--t-call-s`, and table field names stack under their labels.
  - **Touch** (560px and below, or wherever `pointer: coarse`, so a tablet keeps its layout but gets finger-sized controls): every control is at least 44px tall, and small buttons, checkboxes and summaries 44px including their labels, with 8px between neighbours. Inputs and selects are 44px. A small standalone link (History, Back to examples, the Also links, the examples index) keeps its look and gets a larger invisible hit area; a link in a table cell gets the whole cell. Links inside a sentence keep their size.
  - **Small screen** (560px and below, or a window under 500px tall and under 1280px wide): the gnomAD browser panel covers the window (see Docked gnomAD browser).

## Elevation & Depth

The page is flat. Depth comes from tonal layers (stock, panel, raised) and rules. Only two surfaces float, and both use soft ambient shadows:
- `0 10px 28px rgba(10, 14, 20, 0.22)` on menu lists.
- `0 -8px 24px rgba(10, 14, 20, 0.2)` on the docked gnomAD browser panel, which also has a 3px ink top edge (beside the page from 1280px: `-8px 0 24px` and a 3px ink left edge).

The hollow quality bars use `inset 0 0 0 2px` rings, and the ramp's per-table ticks `inset 0 0 0 1.5px`. These outline data marks; they are not elevation.

## Shapes

Edges are square or nearly square: 3px for the tag and stamps, 4px for controls, the error box and code blocks, and 6px for menu lists. Tables, the quality strip, history entries and the AF ramp have square corners. Rules come in two weights: 1px `--rule` hairlines between items, and 2px `--ink` rules for structure (under the question, under table heads, above totals, above history on narrow screens).

## Components

**Header.** A solid `--head` field holding the brand, the right-aligned tagline (hidden under 560px), and the navigation row. The menu buttons are `--head-2`. The active one turns `--head-text` with a 3px underline; its weight does not change, so the menus beside it never shift. The dropdowns are `--raised` lists, 280 to 380px wide, with a two-line entry (bold name, then a 14px description) and an SVG check on the current entry. A description says what the tool gives in plain words and names a term only beside its meaning ("the highest group AF (grpmax)", not "grpmax"). A list taller than the room under its button (to 12px above the window's bottom) scrolls inside itself, so its last entry is always in reach; it fits itself again when the window changes size. The gnomAD browser button is outlined in `--head-2`, white on hover; while the panel is open (docked or full window) it is filled with `--head-line` and outlined in white.

The four menus are by subject: **Variant** (frequencies and annotations, carrier ages, pext), **Gene or region** (variants in a gene or region and counts by frequency bin; then "Constraint"; then "Expression and coverage"), **Lists** (the list versions; the list version of Gene constraint is "Constraint of genes", so History tells the two apart), and **Code** (Your code, Examples). A group caption inside a list is 12px `--ink-2` over a 1px `--rule`. The form title is "Menu › Entry", and History names a question by its entry. Picking an entry moves focus to the question's section (no ring of its own), so Tab goes on to its fields. Each tool is a step in the browser's history (`#kind` in the URL), so Back returns to the tool before; in-page links ("details below", the skip link) scroll or move focus without changing the URL.

**Buttons.**
- **Primary:** an `--action` fill, weight 600, padding 9px 20px. The label names the task ("Look up", "List variants", "Get constraint"; "Run" only for code).
- **Example Run:** in a list of examples, Run is the row's main action without a fill: `--raised`, an `--action` border and `--action` text at weight 600. A column of filled buttons would outshout the titles.
- **Secondary:** `--raised` with a `--field` border.
- **Small:** 14px, padding 4px 10px, `--field` border. Used in the history, code, examples and browser bars.
- **Text:** an underlined link-colour button, for Clear in history and in-sentence actions ("Examples" in the Your code starter, "Show every example"). In a line of links (the examples index, Also for) it drops the underline until hovered.
- Hover moves to `--tint` (to `--action-hover` for primary). Disabled is 50% opacity.

**Inputs.** `--raised`, a 1px `--field` border, 4px radius, padding 8px 10px. The question input is mono at 300px wide (full width under 560px). Checkboxes use `accent-color: var(--ink)`. Selects are at least 42px tall, the height of the text inputs beside them, so their labels line up. An invalid input gets a `--fail` border, and its message in 14px `--fail` under it says how to fix the value; an rsID in a variant field is named as one, with a link to its variant IDs on the gnomAD browser (it opens the browser panel). A label sits above its control in 14px `--ink-2`. Run options sit right after the buttons they change, in a closed "Options" disclosure (14px `--ink-2`, SVG chevron); its summary names any option not at its default ("Options: 200 rows, rerun even if cached"). Rows shown per table appears only where an answer can have more than one row per table: not for carrier ages, gene constraint or frequency bins, nor a variant lookup without its genetic ancestry groups or transcripts. An option group (Also show, Consequences, Transcripts) is a row with its name in 14px `--ink-2` before its options; when the options wrap, the name takes a line of its own above them all. On the gene and gene-list forms, LOFTEE high-confidence pLoF keeps pLoF variants only, so while a consequence other than pLoF is ticked (or none is) it is unticked and disabled, with a 14px note saying why ("Off while missense / inframe is ticked: it keeps pLoF variants only."); it comes back as it was when pLoF alone is ticked again. Gene and region forms pick the VEP version in a select after Table ("VEP 105, GENCODE v39", the default, or "VEP 115, GENCODE v49"), and the transcripts that count for the consequence categories and LOFTEE in a row of radios styled like the checkboxes (all of the gene's, MANE Select only, canonical only).

**Terms.** A term a choice depends on (adj, pLoF, LOFTEE, MANE Select, canonical, QC, VEP) is a button inside its label: the label's own text, with a dotted `--field` underline (solid ink on hover and while open) and a help cursor. Pressing it opens a one-line definition under its row (or paragraph): a `--tint` tile, 14px, padded 8px 12px, 3px radius, at most 75ch, the term in 600. Pressing it again, or Esc, closes it; another term in the same row replaces it. It never ticks the checkbox it sits in, and the checkbox keeps the label's words as its name. Definitions say what the term means here (the thresholds of adj, the consequences counted as pLoF).

**Column picker.** A closed `<details>` below a form's options (variants in a gene or region; a variant or variant list, where it adds columns; gene metrics), in a 1px `--rule` box on `--raised`, 4px radius. The summary is "Columns and grouping" ("Columns" for constraint and variants), weight 600 at 14px, with a rotating SVG chevron. After it comes the state in 12px mono `--ink-2`: "default columns", "N columns", "grouped by X, Y · N aggregations" or "N aggregations over all variants" (on variant forms, "no extra columns" or "N extra columns"). Opened, it shows:
- **Group and aggregate** (variant lists only), a `--heading` 600 legend over two label-and-control lines (one column under 560px):
  - **Group by:** a select whose first option is "Nothing: one row per variant" (choosing it ends all grouping), then one "Also group by" select per extra column with an SVG cross, and a small "Group by another column" button (up to 5). Each select and its cross stay on one line, the select shrinking to fit.
  - **Aggregate:** one row per aggregation: a select of the aggregation, "of", a mono input listing only the values it applies to, and a cross; then "Add an aggregation" / "Add another" (up to 20) and a 14px `--ink-2` hint that n_variants is always counted.
- **Controls:** a "Find a column" search, and small "Default columns" and "Clear" buttons. Variant forms have no defaults to return to: Clear goes back to no extra columns, and a 14px hint above the search says the usual fields are always shown and chosen columns come after them, in each table that has them.
- **Chosen columns:** chips on `--tint` with an SVG cross that removes the column, in output order. A chip names the column as the answer's table headers do ("Filters", "Most severe consequence"; "Frequency, afr XX" for a group's frequencies), in 12px sans, then its column ID in 12px mono `--ink-2`; a column whose headers use the field's own name shows that name. A chip never grows wider than the picker: its ID wraps.
- **Column list:** part of the page, never a box that scrolls inside it. While the picker is open, the form's button row sticks to the bottom of the window (above a docked or minimized browser), on `--stock` under a 1px `--rule`, so the run button is always in reach. Each table category is a closed `<details>` in `--heading` 600, with "N of M chosen". The two VEP categories say which is the toolbox's default (VEP 105, GENCODE v39) and which is newer (VEP 115, GENCODE v49). Its rows sit in a grid of columns at least 340px wide. Each row has a checkbox, the mono column ID and its type in `--ink-2`, then a 12px `--ink-2` description. On variant forms the list covers the Tables ticked: a column of exomes or genomes that the other lacks adds a 12px `--ink-2` "exomes only" or "genomes only" after its type, and the joint table's columns sit under its own headings. Unticking a table drops its chosen columns with a note; with no table ticked, the list says to tick one.

While the variants are grouped or aggregated, the list is disabled at 45% opacity and a note says what the answer will hold. Defaults are never sent: only a changed choice reaches the code. A change stamps the answer "Out of date".

**Answer (signature component).** The parts come in this order:
1. **Heading:** the variant ID in mono with base-coloured alleles, followed by the 16px `--ink-2` tables and settings. The form title just above already names the question, so the heading does not repeat it (an example's answer names the example). IDs wrap only between items, never inside one.
2. **Call:** a label and the value at `--t-call`, weight 600. The call's column is as wide as its value or scale (200px at least), and the summary sentence starts 40px after it, at most 62ch wide; where the answer column is under 760px (a container query on `main`), the sentence goes under the call.
3. **Scale under the call.**
   - **AF ramp:** a 200px log scale from 1e-6 to 1, with a `--qbar` fill and a 2px ink mark for the call. An AF below 10⁻⁶ is off the scale: a hollow 6px ink box at the left end, with "< 10⁻⁶" under it. An AF of 0 gets no ramp. Under a joint call, the exome and genome AFs are hollow 6px ticks (1.5px `--ink-2` ring), each named above it in 12px `--ink-2`; of two, the left name ends at its tick and the right one starts there, so they never overlap.
   - **LOEUF scale:** a 200px linear scale from 0 to 2, shaded `--qbar` to `--tint` (darker is more constrained), ticks at 0.5, 1 and 1.5, "more constrained" and "less" under its ends, and a 2px ink mark. A LOEUF over 2 is a hollow ink box at the end. A gene with constraint flags gets no scale, since its metrics should not be read.
4. **Summary sentence:** from `recipes.summarize()`, shared with the CLI and MCP; never rewritten in the page.
5. **Detail line:** 14px `--ink-2`, adding only what the sentence lacks.
6. **Quality strip:** 7px bars under a 1px rule, each with a 12px label over a 16px value; PASS words are `--pass`, failing words `--fail`, and not-applied words ink ("No PASS filter" alone turns `--fail` when some variant in the answer fails QC). Low coverage is a 12px 600 `--caution` line with a hollow `--caution` square ("Low coverage: AN 21% of possible"), and a list's low-coverage count is `--caution` too, also beside a table whose variants all pass. The ramp track has a 1px `--field` edge, so its empty part shows on the band. The call and the strip share one `--band` panel (6px radius, 20px 24px padding; 16px under 560px), where the ramp track turns white. The band frames a call: an answer without one shows the strip on the page ground. While the answer is out of date, its data (heading, band, strip, figure, tables, links, filter lists) is greyscale, and the band is also at 70% opacity.
   - A blue-grey bar for the data type.
   - A green or red bar per table for PASS or failing QC.
   - A hollow `--field` bar for a table the variant is absent from.
   - A hollow "Not applied" bar naming the filters not applied, linking to the full list: `--field`, or `--fail` when the answer includes variants that fail QC.
   - For a variant list, one bar per table, split 2px apart by the share of its variants that pass (green, at the foot) and fail QC (red, above), with the fail count in `--fail`. Counts come from the rows returned and say so when the table was cut ("of the 50 shown").
7. **Browser link.**
8. **Details table.**
9. **Filter lists:** applied (filled `--pass` discs) and not applied (hollow `--ink-2` circles, matching the hollow bar).
10. **Caveats, code and steps.** The steps set the code they name (calls, indexes, dotted and snake_case names) in 13px mono, so each reads as a line of the code above it. A step the same for each table is said once.

Columns chosen in a variant's picker are shown with the key fields, never folded under "All fields". A group's frequencies are named in words ("Allele count, nfe", "Joint allele frequency, nfe"), and an array of structs (VEP fields per transcript) reads as one struct per line, or as a comma list when each has one field.

A variant list asked of more than one table is one table: a row per variant in genome order, then for each of AF, AC, AN, Filters, grpmax FAF95 and Homozygotes (and each chosen column) a 14px centred group head over one 12px `--ink-2` column per table (exomes, genomes, joint), groups split by 1px `--rule` lines; then the consequence and rsID once. A variant missing from a table reads "not found" (12px `--ink-2`) in its AF column. One Download holds every field of every table; each table's own full view stays under "All fields, table by table".

Some answers have their own table in place of the raw fields: counts by frequency bin (bin, variants, share, total) and carrier ages (one row per age bin, from "Under 30" to "Over 80", with heterozygous and homozygous columns under each table's centred name, and a total row).

On a fresh answer the bars grow upward over 700ms, staggered by 60ms. A fresh answer whose top lands in the lower half of the window (or under the docked browser) scrolls up to 12px under the window's top, so the call is in sight; one whose place was scrolled out of sight while it ran stays put.

**Quality bar states.** The base bar is `--qbar`. `.pass` and `.fail` fill it with colour. `.absent` and `.notapplied` are hollow 2px `--field` rings; `.notapplied.risky` is a hollow 2px `--fail` ring. Under `forced-colors`, every bar, ramp tick and row mark gets a CanvasText border.

**Beta notice.** A `--tint` strip above the header on every view, with a `--rule` bottom hairline and 14px `--ink` text: a "Beta" stamp (the stamp style below, in `--ink`) and one sentence saying this is an unofficial prototype for testing, that answers can be wrong or change, and to check anything relied on. It is not dismissible and carries no colour of its own, so it never competes with data or state. Under 560px the stamp runs inline at the start of the sentence, so the strip is two lines at 390px.

**Stamps.** An inline box with a 2px `currentColor` border: 12px, 700, 0.08em tracking, uppercase, 3px radius. A 14px note follows it. "Out of date" uses `--stale`. "Code only, not run" and "Cancelled" use `--ink-2`. A stamp sits on top of the answer and never removes it. The "Out of date" stamp comes off when the form asks the answer's question again (a change undone), and the status line says so. A failed answer is never stamped out of date: editing the form is how it gets fixed. An out-of-date answer repeats the stamp, smaller (1.5px border, 0 6px padding), after each section heading (Details, Code that ran, What the code does), so the state is in sight wherever it is read. A saved answer that goes out of date gets one note, naming when it was saved, in place of the "Saved answer" line. An answer whose form changed while it ran arrives stamped, with a note saying it answers the question as asked. A cancelled question brings back the answer shown before it, with a one-line note; with no answer before it, the "Cancelled" stamp stands over the question's heading.

**First view of a tool.** The first time a tool is opened on the page, if the last question about a variant, gene or region it takes is newer than its own last answer, its field takes that value, and the starter says so ("The form holds 1-55051215-G-GA, from your last question (Variant › Carrier ages)."). Otherwise its last answer comes back from History as a saved answer, with the form filled in. A form you have typed in keeps what you typed. A gene symbol carries to gene and gene-or-region fields, a region to region and gene-or-region fields.

**Starter.** Before a question's first answer, the answer area says in 14px `--ink-2` that the form holds an example and which button runs it (or, after you have typed in it, that the button asks the question as the form has it), then "Or try" and one or two small buttons that fill in another example and run it. Your code points to Examples instead. pext's examples are single-nucleotide variants (a stop-gain in PCSK9 with the tissue figure, and one in LDLR), since pext has no indels; an indel in its field is refused before it is asked, with an SNV to try.

**Also for.** Under the browser links, an answer about a variant, gene or region names the other tools that take it, as link-styled buttons in the `.links` line ("Also for PCSK9: Gene constraint · Read depth · …"). Each fills that tool's field and asks. pext is offered only for a single-nucleotide variant.

**Examples.** Each notebook has an h2, a 16px line saying what its examples give, then its file in 12px mono. Each example is a row: its bold title, Run (the Example Run button) and Open in Your code, then a "Code" disclosure 8px below the buttons. The example run or opened last is tinted `--tint` (padded 10px, its text kept in line), and Examples scrolls back to it. An answer from an example has a "Back to examples" text button under its heading. How the examples differ from the notebooks sits in one disclosure under the intro.

Under it, "Find an example": a 320px search field (full width under 560px) that filters on every word typed, across each example's notebook, section, title, note and code, so a function name finds the examples that call it. Beside it, a 14px `--ink-2` tabular count ("31 examples in 4 notebooks", "4 of 31 examples", "No example matches"), read out as it changes. Under that, the notebooks as one wrapping line of link-coloured text buttons without underline, each followed by its count in `--ink-2` ("2 of 13" while filtering); each scrolls to its notebook's heading and focuses it. A notebook, section or example with no match is hidden, and its index entry turns `--ink-2` and is disabled. With no match at all, a 14px line names the words and offers "Show every example", which clears the field.

**Waiting state.** Five 7px `--qbar` "reading" bars, 44px tall, rise in turn (1.4s loop, staggered by 0.15s). Beside them, in a column that may shrink to the screen:
- "Running in Hail… N s" at 22px tabular ("Stopping… N s" after Cancel);
- the step Hail is on, 16px `--ink` ("Sending the question to Hail" until Hail names one; e.g. "Starting Hail", "Reading the rows", "Table 2 of 3 (genomes): reading the rows"; "Spark is cancelling the job." after Cancel);
- while a Spark job runs, a progress bar: an 8px track, 360px wide at most, `--panel` with a 1px `--rule` border, filled with `--qbar` (width eased over 450ms, still with reduced motion), and beside it in 14px tabular `--ink-2` "Reading the tables: N% · about T left" ("estimating the time left" until a partition is done, "almost done" under a second), with the partitions in its tooltip. The bar is a `role="progressbar"` with `aria-valuenow`, and it starts again for each job;
- if the form changes during the run, a `--stale` 600 line saying the run answers the question as asked;
- a note, and a Cancel button ("Stopping…" and disabled once pressed).

Under the notice, the answer shown before the question stays, greyscale at 50% opacity and inert, after a 14px `--ink-2` line saying what it is.

With reduced motion the bars stand still.

**Tables.** A 1px `--rule` box. The head is sticky, on `--panel`, with a 2px ink underline. Rows have 1px hairlines. Cells are padded 6px 12px. Numeric columns are tabular and right-aligned (left-aligned in single-record tables). Field labels carry their raw field name in 12px mono `--ink-2`; in a record, a long label may wrap so the values keep their width. Cells never break an ID, rsID, consequence or number; a table too wide for the page scrolls sideways. A variant is one ID everywhere on the page, `1-55051215-G-GA` ("chr" only in code): in a table its locus and alleles are one Variant cell, 13px mono 600, linked to the browser in `--link` with its alleles in the base colours, and in a table of many rows it is the first column and stays in view (sticky, with a 1px `--rule` edge) while the table scrolls sideways. A struct of true/false flags (region_flags) is one cell naming the flags that are true, or "none". A joint record's exome and genome filters share one Filters row ("exomes PASS · genomes AC0", or "not in genomes"). Alleles are 13px mono 600 in the base colours ("G>GA"), each allele cut after 12 bases with an ellipsis and given in full in the tooltip. QC filters are coloured only when some row of the table fails: then every filters cell starts with a 4px by 14px mark, `--pass` or `--fail`, and failing filter names are `--fail`; a table where every row passes shows PASS in plain ink. A total row has a 2px ink top rule. Every table has a small Download button at its top right (a narrow table's head is only as wide as the table, so the button sits at the table's edge), and a download holds every row: for a table cut to the rows shown it says so ("Download all 127 rows (.tsv)"), and pressing it runs the code again for all of them (up to 100,000 rows; past that it names the rows it holds, "Download 50 of 250,000 rows", and its tooltip points to ht.export). While it reads, the button says "Reading all 127 rows" and is disabled; a failure is a 12px `--fail` note beside it. A record holds one row per table, named in data_type; frequency bins, carrier ages and totals download as they are shown, and an answer the page can only show as JSON downloads as .json. Above a table of many rows, the row count sits at the left, and "Show all N rows" asks the question again with that many rows shown (1,000 at most). A table or code box that scrolls takes keyboard focus as a named region; one that fits stays out of the tab order. A table wider than its box has a 12px shadow on each side with more columns, and above it, right-aligned, a 14px text button counting the columns out of sight ("7 more columns →") that scrolls 80% of the box; at the far end it reads "← Back to the first column". A record's Filters cell wraps between its parts, never inside one.

**History rail.** Each entry has two lines: a mono 600 ID (with base-coloured alleles), on one line and cut with an ellipsis rather than broken inside an ID, then one 12px line: what was asked (kind · tables · settings), cut with an ellipsis and given in full in its tooltip, then the time (an earlier day short, "Dec 11 04:06 PM") and status, which are never cut; a failed status is `--fail`. Your code is named by its first call and that call's first argument (`get_single_variant("chr1-55051215-G-GA", …)`). A list's title is its count ("3 variants"), then its first items on one 12px `--ink-2` line, cut with an ellipsis. The `·` separator ends a line, never starts one. The active entry is `--stock` with a 1px ink outline. A 32px SVG close button sits on the right. Asking the same question again replaces its entry and moves it to the top. A "Hide failed (N)" checkbox appears once anything has failed. Removing an entry leaves a line with Undo in its place, as tall as the entry, so the entries under it do not move; Clear history leaves one at the top. Either lasts 8 seconds (longer while it has focus). Clear history asks nothing first; the figures saved with the entries go when the line closes. While a question runs, a row at the top names it in `--ink-2` with "running…" and shows its waiting notice when clicked. The active entry and the active menu carry `aria-current`.

**Cache.** The top of the side bar, above History and split from it by a 1px `--rule` line, says what the server's cache holds, with the History head's pattern: a "Cache" h2 and a text "Clear cache". It stays at the top of the side bar, where it was asked for, and keeps to three lines. Under it, one 14px `--ink-2` line gives the saved answers and the size Clear cache frees ("24 saved answers (3.7 MB): a question asked again comes back from the cache at once."), then a closed "What Clear cache deletes" disclosure: the saved answers and Hail's temporary files, what it keeps (copies of reference tables, Hail's log), the directory, and that Clear history leaves the cache as it is. Clear cache asks nothing first but waits 8 seconds with an Undo ("Clearing the saved answers in 8 s. Undo", with focus on Undo), as removing from History does: the saved answers make a demo's starters instant. A status line under it then says what went ("Cleared 137 saved answers and 154 MB of Hail's temporary files."), and that Hail's files from the last hour were kept, as another process sharing the cache may be using them. While a question runs, Clear cache says to wait. Sizes are bytes on disk, as Finder and `du` count them (1 MB = 1,000,000 bytes), measured when the page opens and after each answer.

**Code block.** A `--code-bg` block, 13px mono, padding 14px 16px, 4px radius, up to 480px tall, under an h3 header row whose small buttons are Copy and, outside Your code, "Edit in Your code". The heading is short: "Code that ran", "Code" (code only) or "Code that failed".

**Run it yourself.** Between the heading and the code of an answer that did not fail, a closed disclosure, "Run it as-is in your own Hail session", in the disclosure style. Open, it is a numbered list in 14px, its text at most 75ch, each item led by a bold phrase:
1. **Set up once:** Java 11 and the toolbox as the README's "Getting started" says (the prototype is not on PyPI), then `gnomad-toolbox doctor`, which prints the fix for each problem; the environment the page runs in is set up already.
2. **Run it:** `gnomad-toolbox run answer.py` (with `--plot figure.png` when the code draws a figure), the container command, or in Python the `hl.init` line that reads the bucket anonymously, then what `result` holds.
3. **Read the docs** of each toolbox function the code calls, fetched when the disclosure first opens (POST /api/function_docs, from the toolbox installed here): one disclosure per function, named in 13px mono, holding its import line, signature and docstring in a code block, as `help()` prints them. A long signature wraps at the block, continuing 4ch in under its name; the rest scrolls sideways.

Commands sit in code blocks as wide as their text (the page's width at most), so a one-line command is not a full-width slab. Your code's editor is the same block, editable: `--code-bg`, `--code-text` with a `--code-text` caret, 13px/1.55 mono, padding 14px 16px, and `--code-select` selection, so code looks the same before and after it runs.

**Error box.** A `--bad-soft` ground with a 1px `--fail` border. The label "Failed." is in `--fail`, and the message text stays ink. When code fails at one line (a syntax error, a refused name, or the line that raised), the box says "Line N" (600), shows that line in mono on `--stock` in a 1px `--rule` box with the part Python points at under a wavy `--fail` line, and, for Your code, a small "Show line N in Your code" button that selects the line in the editor (keeping any edits). The fix follows: the import a toolbox function needs, or the close name meant. An error Hail raises while computing `result` says so, since Hail is lazy and the line is unknown. Below, "Code that failed" tints that line `--code-fail` across the block, with the same part under a wavy `--code-fail-mark` line. After a failed run the editor gets the invalid border until it is edited, and the status line says "Failed on line N".

**Docked gnomAD browser.** A fixed panel holding an iframe. Under 1280px it sits at the bottom, 40vh by default (`--gb-height`), resizable from its top edge, and opening it scrolls the answer up so the call is in sight above it. From 1280px it sits beside the page, full height, `min(44vw, 820px)` wide by default (`--gb-width`), with a 3px ink left edge and the soft shadow turned to the left, resizable from its left edge; the page keeps the rest of the width, and below 1920px History moves under the answer (with the "History" jump link) so the answer keeps room. On a small screen (560px and below, or a window under 500px tall and under 1280px wide) the docked panel covers the whole window, as full window does, under one row: the name and a short note ("external site: its numbers can differ"), then New tab and Close. It has docked, full-window and minimized states (Minimize/Restore, Full window/Dock, New tab, Close); minimized is a bar along the bottom, as tall as its bar. The bar is one row: the name and the page loaded (mono `--ink-2`, cut with an ellipsis), the note that the external site can differ from these tables under them, then the buttons as one group; in a panel too narrow for both, the buttons move under the name together, never split. While the panel covers the page, the page under it is inert and does not scroll, focus moves into the panel, and Close returns focus to the link or button that opened it, without scrolling. The page's padding and the rail height follow its state.

## Figures

The figures (`gnomad_toolbox/plotting.py`, shown in answers and saved as PNG) keep the team's report figure style, not the page palette. A figure is shown at most 80% of the window high, with a "Full height" button, unless that would shrink a 10 pt label below 11px (pext's tissues): then it is shown at the column's width, and the page scrolls. On a phone it is 720px wide and scrolls sideways. The base colours never appear in a figure. Under each figure, "Save the figure as PNG, SVG or PDF" in 14px `--ink-2` with link-styled formats: PNG saves the image shown, and SVG or PDF are drawn by the server from the same code (at once for a figure it drew since it started; otherwise the code runs again, and after 2 s a note says so). A saved answer whose figure this browser did not keep still offers all three.

- **Text and frame:** ink #0b0b0b; secondary #52514e; muted #898781 (the "other" category); axes and ticks #c3c2b7; grid #e1e0d9; white surface.
- **Series, in fixed order:** blue #2a78d6, orange #eb6834, aqua #1baf7a, red #e34948, violet #4a3aa7 (gene colours follow this order).
- **Consequences:** synonymous blue circles, missense / inframe orange triangles, pLoF aqua diamonds, other muted circles drawn first, under the rest. Constraint's syn, mis and lof take the same colours and markers.
- **Data types:** exomes blue circles, genomes orange diamonds, joint ink squares.
- **Type:** the default sans at 14pt; titles 15pt bold, left-aligned; ticks and legend 12pt; tick labels ink on light grey ticks.
- **Marks:** open axes (no top or right spine), a hairline grid behind the marks, 2pt lines, 8pt markers, and legends without a frame.

**The Report Figure Rule.** A figure matches the report figures, so it can go straight into a report. Change a figure's colours in `plotting.py`'s constants, never in the page.

## Do's and Don'ts

### Do:
- **Do** use colour only for data, state or selection.
- **Do** colour a QC column only when one of its rows fails.
- **Do** keep A, C, G and T colours (`--base-a`, `--base-c`, `--base-g`, `--base-t`) on allele letters only.
- **Do** put every new size, colour and radius on `:root`. The page is light only; do not add a dark theme.
- **Do** set figures with `tabular-nums lining-nums` and right-align numeric table columns.
- **Do** mark a replaced or unrun answer with a stamp, and keep the answer visible below it.
- **Do** wrap every animation in `prefers-reduced-motion: no-preference`, using `--ease` (cubic-bezier(0.16, 1, 0.3, 1)).
- **Do** draw icons as inline SVG with `currentColor` and `aria-hidden="true"`.
- **Do** name the task on a primary button.
- **Do** size controls for a finger under 560px and on any coarse pointer: 44px targets, 8px apart.
- **Do** define a term where it is chosen, with a term button, rather than in a glossary elsewhere.
- **Do** say where code failed and what to change, not only the exception.

### Don't:
- **Don't** load external fonts, images or icon packages; the CSP forbids them.
- **Don't** put a kicker or eyebrow label above a heading.
- **Don't** add a coloured one-sided border stripe to cards, callouts or list items. The quality bars are separate data marks, not borders.
- **Don't** use unicode glyphs as icons.
- **Don't** use gradient text.
- **Don't** use hard offset shadows. The only shadows are the two soft ones in Elevation & Depth.
- **Don't** wrap answers in white cards on a grey page, or show an answer as a raw field dump.
- **Don't** rewrite the summary sentence in the page; change `recipes.summarize()` instead. (The page only sets its × 10⁻⁷ exponents as superscripts.)
