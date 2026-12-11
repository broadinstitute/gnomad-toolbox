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
  qbar: "#7d8fa4"
  base-a: "#11783f"
  base-c: "#2160c4"
  base-g: "#16191d"
  base-t: "#c42f29"
  pass: "#11783f"
  fail: "#c42f29"
  stale: "#8a5300"
  bad-soft: "#fbeceb"
  link: "#2160c4"
  focus: "#2160c4"
  action: "#2160c4"
  action-text: "#ffffff"
  action-hover: "#1a4f9f"
  code-bg: "#16191d"
  code-text: "#e8ecf0"
  code-select: "#3a5a8c"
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
- The four base colours appear only on alleles.
- Stamped states ("Out of date", "Code only, not run", "Cancelled") replace an answer rather than hiding it.
- AF uses one fixed log ramp, from 1e-6 to 1.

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
| Control borders | `--field` | #737f8c |
| Header field | `--head` / `--head-text` / `--head-2` / `--head-line` | #13396b / #fff / #b8c8dd / #46679a |
| Headings (form title, History, answer sections) | `--heading` | #13396b |
| Answer band behind the call and quality strip | `--band` | #edf2f9 |
| Provenance bars, AF ramp fill, reading bars | `--qbar` | #7d8fa4 |
| Allele A / C / G / T | `--base-a` / `-c` / `-g` / `-t` | #11783f / #2160c4 / #16191d / #c42f29 |
| QC pass / fail and not applied | `--pass` / `--fail` | #11783f / #c42f29 |
| Out of date | `--stale` | #8a5300 |
| Error box ground | `--bad-soft` | #fbeceb |
| Links, focus ring | `--link` / `--focus` | #2160c4 |
| Primary action | `--action` / `--action-text` / `--action-hover` | #2160c4 / #fff / #1a4f9f |
| Code block | `--code-bg` / `--code-text` / `--code-line` | #16191d / #e8ecf0 / #16191d |
| Selected text in a code block (page text selects in `--tint`) | `--code-select` | #3a5a8c |

### Named Rules

**The Colour Carries Data Rule.** Colour may mark only data (base colours on alleles, pass and fail on QC, in both the bars and their words), state (stale, failed, error) or action and interaction (the blue primary button, link, focus, tint). The header field and headings are deep blue (`--head`, `--heading`), and the call sits on the pale blue `--band`. Other panels, secondary buttons and decoration stay ink, grey or blue-grey.

**The Base Call Rule.** A green, C blue, G ink and T red appear only on the letters of an allele, set by `variantTitle()` as `.b-A` to `.b-T`. Never reuse a base colour for a non-allele meaning, except that pass shares green and fail shares red.

**The Blue-Grey Provenance Rule.** Blue-grey (`--qbar`) means "where this number came from" or "being read": the data-type bar, the AF ramp fill, absent tables, and the waiting bars. It never means pass or fail.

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
  - **560px:** the tagline is hidden and the gnomAD browser button sits on the brand row. The four menus sit in one row (it scrolls, scrollbar hidden, if it ever overflows) and their lists span the header, the question input is full width, the call drops to `--t-call-s`, checkbox labels and small buttons get 40px touch heights, and table field names stack under their labels.

## Elevation & Depth

The page is flat. Depth comes from tonal layers (stock, panel, raised) and rules. Only two surfaces float, and both use soft ambient shadows:
- `0 10px 28px rgba(10, 14, 20, 0.22)` on menu lists.
- `0 -8px 24px rgba(10, 14, 20, 0.2)` on the docked gnomAD browser panel, which also has a 3px ink top edge.

The hollow quality bars use `inset 0 0 0 1.5px` rings. These outline data marks; they are not elevation.

## Shapes

Edges are square or nearly square: 3px for the tag and stamps, 4px for controls, the error box and code blocks, and 6px for menu lists. Tables, the quality strip, history entries and the AF ramp have square corners. Rules come in two weights: 1px `--rule` hairlines between items, and 2px `--ink` rules for structure (under the question, under table heads, above totals, above history on narrow screens).

## Components

**Header.** A solid `--head` field holding the brand, the right-aligned tagline (hidden under 560px), and the navigation row. The menu buttons are `--head-2`. The active one turns `--head-text`, weight 600, with a 3px underline. The dropdowns are `--raised` lists, 280 to 380px wide, with a two-line entry (bold name, then a 14px description) and an SVG check on the current entry. The gnomAD browser button is outlined in `--head-line`.

The four menus are by subject: **Variant** (frequencies and annotations, carrier ages, pext), **Gene or region** (variants in a gene or region and counts by frequency bin; then "Constraint"; then "Expression and coverage"), **Lists** (the list versions), and **Code** (Your code, Examples). A group caption inside a list is 12px `--ink-2` over a 1px `--rule`. The form title is "Menu › Entry", and History names a question by its entry.

**Buttons.**
- **Primary:** an `--action` fill, weight 600, padding 9px 20px. The label names the task ("Look up", "List variants", "Get constraint"; "Run" only for code).
- **Example Run:** in a list of examples, Run is the row's main action without a fill: `--raised`, an `--action` border and `--action` text at weight 600. A column of filled buttons would outshout the titles.
- **Secondary:** `--raised` with a `--field` border.
- **Small:** 14px, padding 4px 10px, `--field` border. Used in the history, code, examples and browser bars.
- **Text:** an underlined link-colour button, for Clear in history and in-sentence actions ("Examples" in the Your code starter).
- Hover moves to `--tint` (to `--action-hover` for primary). Disabled is 50% opacity.

**Inputs.** `--raised`, a 1px `--field` border, 4px radius, padding 8px 10px. The question input is mono at 300px wide (full width under 560px). Checkboxes use `accent-color: var(--ink)`. An invalid input gets a `--fail` border. A label sits above its control in 14px `--ink-2`. Run options sit on the button row, pushed to the right. An option that only narrows another (MANE Select under the LOFTEE filter) sits under it, indented 24px to the parent's label, and is disabled with `--ink-2` text while the parent is off.

**Column picker.** A closed `<details>` below a form's options (variants in a gene or region; gene metrics), in a 1px `--rule` box on `--raised`, 4px radius. The summary is "Columns and grouping" ("Columns" for constraint), weight 600 at 14px, with a rotating SVG chevron. After it comes the state in 12px mono `--ink-2`: "default columns", "N columns", "grouped by X, Y · N aggregations" or "N aggregations over all variants". Opened, it shows:
- **Group and aggregate** (variant lists only), a `--heading` 600 legend over two label-and-control lines (one column under 560px):
  - **Group by:** a select whose first option is "Nothing: one row per variant" (choosing it ends all grouping), then one "Also group by" select per extra column with an SVG cross, and a small "Group by another column" button (up to 5). Each select and its cross stay on one line, the select shrinking to fit.
  - **Aggregate:** one row per aggregation: a select of the aggregation, "of", a mono input listing only the values it applies to, and a cross; then "Add an aggregation" / "Add another" (up to 20) and a 14px `--ink-2` hint that n_variants is always counted.
- **Controls:** a "Find a column" search, and small "Default columns" and "Clear" buttons.
- **Chosen columns:** chips in 12px mono on `--tint` with an SVG cross that removes the column, in output order.
- **Column list:** up to 440px tall and scrolling. Each table category is a closed `<details>` in `--heading` 600, with "N of M chosen". Its rows sit in a grid of columns at least 340px wide. Each row has a checkbox, the mono column ID and its type in `--ink-2`, then a 12px `--ink-2` description.

While the variants are grouped or aggregated, the list is disabled at 45% opacity and a note says what the answer will hold. Defaults are never sent: only a changed choice reaches the code. A change stamps the answer "Out of date".

**Answer (signature component).** The parts come in this order:
1. **Heading:** the variant ID in mono with base-coloured alleles, followed by the 16px `--ink-2` question kind and tables.
2. **Call:** a label and the value at `--t-call`, weight 600.
3. **AF ramp:** a 200px log scale from 1e-6 to 1, with a `--qbar` fill and a 2px ink mark.
4. **Summary sentence:** from `recipes.summarize()`, shared with the CLI and MCP; never rewritten in the page.
5. **Detail line:** 14px `--ink-2`, adding only what the sentence lacks.
6. **Quality strip:** 7px bars under a 1px rule, each with a 12px label over a 16px value; PASS words are `--pass`, failing and not-applied words `--fail`. The call and the strip share one `--band` panel (6px radius, 20px 24px padding; 16px under 560px), where the ramp track turns white. The band frames a call: an answer without one shows the strip on the page ground. While the answer is out of date, the band is greyscale at 70% opacity.
   - A blue-grey bar for the data type.
   - A green or red bar per table for PASS or failing QC.
   - A hollow blue-grey bar for a table the variant is absent from.
   - A hollow red "Not applied" bar naming the filters not applied, linking to the full list.
7. **Browser link.**
8. **Details table.**
9. **Filter lists:** applied (green markers) and not applied (red markers).
10. **Caveats, code and steps.** The steps set the code they name (calls, indexes, dotted and snake_case names) in 13px mono, so each reads as a line of the code above it. A step the same for each table is said once.

Some answers have their own table in place of the raw fields: counts by frequency bin (bin, variants, share, total) and carrier ages (one row per age bin, from "Under 30" to "Over 80", with heterozygous and homozygous columns under each table's centred name, and a total row).

On a fresh answer the bars grow upward over 700ms, staggered by 60ms.

**Quality bar states.** The base bar is `--qbar`. `.pass` and `.fail` fill it with colour. `.absent` is a hollow `--qbar` ring. `.notapplied` is a hollow `--fail` ring. Under `forced-colors`, every bar gets a CanvasText border.

**Beta notice.** A `--tint` strip above the header on every view, with a `--rule` bottom hairline and 14px `--ink` text: a "Beta" stamp (the stamp style below, in `--ink`) and one sentence saying this is an unofficial prototype for testing, that answers can be wrong or change, and to check anything relied on. It is not dismissible and carries no colour of its own, so it never competes with data or state.

**Stamps.** An inline box with a 2px `currentColor` border: 12px, 700, 0.08em tracking, uppercase, 3px radius. A 14px note follows it. "Out of date" uses `--stale`. "Code only, not run" and "Cancelled" use `--ink-2`. A stamp sits on top of the answer and never removes it. A saved answer that goes out of date gets one note, naming when it was saved, in place of the "Saved answer" line.

**Starter.** Before a question's first answer, the answer area says in 14px `--ink-2` that the form holds an example and which button runs it, then "Or try" and one or two small buttons that fill in another example and run it. Your code points to Examples instead.

**Examples.** Each notebook has an h2, a 16px line saying what its examples give, then its file in 12px mono. Each example is a row: its bold title, Run (the Example Run button) and Open in Your code, then a "Code" disclosure. How the examples differ from the notebooks sits in one disclosure under the intro.

**Waiting state.** Five 7px `--qbar` "reading" bars, 44px tall, rise in turn (1.4s loop, staggered by 0.15s). Beside them, in a column that may shrink to the screen:
- "Running in Hail… N s" at 22px tabular ("Stopping… N s" after Cancel);
- the step Hail is on, 16px `--ink` (e.g. "Starting Hail", "Reading the rows", "Table 2 of 3 (genomes): reading the rows"; "Spark is cancelling the job." after Cancel);
- while a Spark job runs, a progress bar: an 8px track, 360px wide at most, `--panel` with a 1px `--rule` border, filled with `--qbar` (width eased over 450ms, still with reduced motion), and beside it in 14px tabular `--ink-2` "Spark job: N of M partitions · about T left" ("estimating the time left" until a partition is done, "almost done" under a second). The bar is a `role="progressbar"` with `aria-valuenow`, and it starts again for each job;
- a note, and a Cancel button ("Stopping…" and disabled once pressed).

With reduced motion the bars stand still.

**Tables.** A 1px `--rule` box. The head is sticky, on `--panel`, with a 2px ink underline. Rows have 1px hairlines. Cells are padded 6px 12px. Numeric columns are tabular and right-aligned (left-aligned in single-record tables). Field labels carry their raw field name in 12px mono `--ink-2`. A PASS cell is `--pass`, weight 600. A total row has a 2px ink top rule.

**History rail.** Each entry has two lines: a mono 600 ID (with base-coloured alleles), then 12px metadata (kind · tables · time · status), where a failed status is `--fail`. The `·` separator ends a line, never starts one. The active entry is `--stock` with a 1px ink outline. A 32px SVG close button sits on the right. Asking the same question again replaces its entry and moves it to the top. A "Hide failed (N)" checkbox appears once anything has failed, and a removed entry leaves an undo line.

**Code block.** A `--code-bg` block, 13px mono, padding 14px 16px, 4px radius, up to 480px tall, under an h3 header row whose small buttons are Copy and, outside Your code, "Edit in Your code".

**Error box.** A `--bad-soft` ground with a 1px `--fail` border. The label "Failed." is in `--fail`, and the message text stays ink.

**Docked gnomAD browser.** A fixed bottom panel holding an iframe, 40vh by default (`--gb-height`) and resizable from a drag grip. It has docked, full-window and minimized states (Minimize/Restore, Full window/Dock, New tab, Close). Its bar notes that the external site can differ from these tables. The page's bottom padding and the rail height follow its state.

## Figures

The figures (`gnomad_toolbox/plotting.py`, shown in answers and saved as PNG) keep the team's report figure style, not the page palette. The base colours never appear in a figure.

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
- **Do** keep A, C, G and T colours (`--base-a`, `--base-c`, `--base-g`, `--base-t`) on allele letters only.
- **Do** put every new size, colour and radius on `:root`. The page is light only; do not add a dark theme.
- **Do** set figures with `tabular-nums lining-nums` and right-align numeric table columns.
- **Do** mark a replaced or unrun answer with a stamp, and keep the answer visible below it.
- **Do** wrap every animation in `prefers-reduced-motion: no-preference`, using `--ease` (cubic-bezier(0.16, 1, 0.3, 1)).
- **Do** draw icons as inline SVG with `currentColor` and `aria-hidden="true"`.
- **Do** name the task on a primary button.

### Don't:
- **Don't** load external fonts, images or icon packages; the CSP forbids them.
- **Don't** put a kicker or eyebrow label above a heading.
- **Don't** add a coloured one-sided border stripe to cards, callouts or list items. The quality bars are separate data marks, not borders.
- **Don't** use unicode glyphs as icons.
- **Don't** use gradient text.
- **Don't** use hard offset shadows. The only shadows are the two soft ones in Elevation & Depth.
- **Don't** wrap answers in white cards on a grey page, or show an answer as a raw field dump.
- **Don't** rewrite the summary sentence in the page; change `recipes.summarize()` instead.
