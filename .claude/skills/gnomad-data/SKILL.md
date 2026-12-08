---
name: gnomad-data
description: Use for any question about gnomAD data (variant allele frequencies, frequencies by genetic ancestry group, filters/flags, grpmax/FAF, gene constraint such as pLI/LOEUF, pLoF/missense variants in a gene, LOFTEE, VEP/GENCODE versions) or when writing Hail code against gnomAD release tables. Answers by running gnomad-toolbox functions on the public gnomAD release Hail Tables and showing the exact code, what it does, and the filters it applied and did not apply.
---

# gnomAD data with gnomad-toolbox

Answer gnomAD questions by running gnomad-toolbox functions (`load_data`,
`filtering.*`, `analysis.*`) on the public release Hail Tables in
`gs://gcp-public-data--gnomad`, through the gnomad-toolbox MCP tools or CLI. They run
in a local Hail session. Never quote gnomAD numbers from memory, and do not use the
gnomAD browser or its API.

## 1. Pick the tool

| Question | MCP tool | CLI |
|---|---|---|
| One variant: AF (exomes/genomes/joint), filters, grpmax, FAF, region flags, consequence; per-ancestry AF; per-transcript VEP/LOFTEE/MANE | `lookup_variant` (`ancestry=True`, `transcripts=True`) | `gnomad-toolbox variant 1-55051215-G-GA --ancestry --transcripts` |
| A gene's variants by consequence category, LOFTEE HC, PASS, max AF | `gene_variants` | `gnomad-toolbox gene PCSK9 --plof --lof-hc --max-af 0.001` |
| Gene constraint: LOEUF, pLI, missense Z, obs/exp, flags | `gene_constraint` | `gnomad-toolbox constraint PCSK9` |
| Anything else: other fields, ancestry-specific AF filters, age histograms, pext, frequency bins of a filtered table, custom Hail | `run_toolbox_code` (after `list_toolbox_functions` and `explain_field`) | `gnomad-toolbox run query.py` |
| Signature and default filters of a toolbox function | `list_toolbox_functions` | `gnomad-toolbox functions get_single_variant` |
| What a field means and its exact Hail expression | `explain_field` | `gnomad-toolbox explain faf95` |
| Versions, setup (Java, GCS connector), local limits | `describe_datasets` | `gnomad-toolbox datasets` |

- `code_only=True` (CLI `--code-only`) returns the code and its explanation without
  running it.
- Each data call reads the public bucket. The first call starts Java (about 10 s). A
  variant takes 10-20 s per table, a gene about 40 s, and constraint about 10 s.
- Scans of a whole release table (e.g. every PASS variant genome-wide) are too slow
  for a laptop. Say so, and give the code instead of running it.

## 2. Answer format (every answer)

1. **Answer** with its data type and gnomAD version, e.g. "Exomes v4.1.1: AF
   0.000632 (AC 192 / AN 303,936), 2 homozygotes."
2. **Code**: the tool's `code`, verbatim, in a ```python block.
   - Do not shorten, edit, or retype it. It is the code that ran.
   - It runs as-is in any Hail session that can read the public bucket.
3. **What it does**: one line per step, from `steps`.
4. **Filters applied** (`filters_applied`) and **filters not applied**
   (`filters_not_applied`). Say plainly, e.g. "no PASS filter".
5. **Caveats** that change the interpretation, e.g. a QC failure, low AN, region
   flags, constraint flags, or discrepant exome/genome frequencies.

For your own code in `run_toolbox_code` the same rules apply:
- Show the code you ran.
- Explain each step.
- List the filters from each `toolbox_functions` entry (`applies` /
  `does_not_apply`), plus any filters you added.
- If a run fails, show the code and the error. Do not guess the answer.

## 3. Datasets and versions (`gnomad_toolbox.load_data`)

| Table | Version | Build | Path under `gs://gcp-public-data--gnomad/` | Samples |
|---|---|---|---|---|
| exomes | v4.1.1 | GRCh38 | `release/4.1.1/ht/exomes/gnomad.exomes.v4.1.1.sites.ht` | 730,947 |
| genomes | v4.1.1 | GRCh38 | `release/4.1.1/ht/genomes/gnomad.genomes.v4.1.1.sites.ht` | 76,215 |
| joint | v4.1 | GRCh38 | `release/4.1/ht/joint/gnomad.joint.v4.1.sites.ht` | 807,162 |
| constraint | v4.1.1 | GRCh38 | `release/4.1.1/constraint/gnomad.v4.1.1.constraint_metrics.ht` | - |

**Annotation versions**
- Default annotations are VEP 105, GENCODE v39, and MANE Select v0.95 (`ht.vep`).
- The latest annotations are VEP 115 and GENCODE v49 (`ht.vep115`, or
  `use_latest=True`).
- The joint table has no VEP.

**Calling the toolbox**
- Pass `version` explicitly: `"4.1.1"` for exomes and genomes, `"4.1"` for joint. The
  session default is v4.1.1 exomes, which has no joint table.
- GRCh38 variant IDs need the `chr` prefix: `get_single_variant("chr1-55051215-G-GA",
  ...)`. The recipes add it for you.

## 4. Pitfalls checklist (check before answering)

1. **Data type.** State whether an AF is exome, genome, or joint. The browser's
   headline v4 AF is the joint AF.
2. **adj, not raw.** Never quote raw counts as frequencies.
3. **QC status per data type.**
   - `get_single_variant` and `filter_by_gene_symbol` do not filter on PASS.
   - `filter_by_consequence_category` keeps PASS only by default
     (`pass_filters=True`).
   - A variant can PASS in genomes and fail (AS_VQSR, AC0) in exomes, and the joint
     AF still includes the failing data type.
   - Joint has no filters of its own: use `ht.exomes.filters` and
     `ht.genomes.filters`.
4. **Rarity = grpmax FAF, not AF.** The grpmax FAF group can differ from the group with
   the highest AF, and bottlenecked groups (asj, fin) never set it.
5. **Absence is not zero.** Zero rows can mean:
   - the variant was not observed;
   - it lies in a region that is not called there;
   - the coordinates are on the wrong build (v4 is GRCh38);
   - the ID is not normalized.

   Check AN, and the `outside_*_region` and `not_called_in_*` flags.
6. **LOFTEE is transcript-specific.** `filter_to_high_confidence_loftee` keeps HC in
   any Ensembl transcript of the gene.
   - Use `mane_select_only=True` or `canonical_only=True` to require that transcript.
   - LOFTEE flags exclude nothing unless `no_lof_flags=True`.
7. **Gene lists cover CDS +/- 75 bp.** `filter_by_gene_symbol` uses CDS, else UTR,
   else exons. Other UTR and intronic variants are not included.
8. **Constraint counts are not list counts.** Constraint obs counts are rare (AF <
   0.1%) PASS exome SNVs in the constraint transcript (pLoF: LOFTEE HC). Rebuild them
   with `get_observed_plofs_for_gene_constraint`.
9. **Category filters match any transcript.** `filter_by_consequence_category` keeps a
   variant if any transcript consequence, in any gene (Ensembl or RefSeq), is in the
   category.
   - Its counts can exceed the browser's, which uses the most severe consequence in
     the gene.
   - Add `filter_to_high_confidence_loftee(gene_symbol=...)` to restrict pLoF calls
     to the gene.
10. **freq_index_dict keys use underscores** (`afr_XX_adj`).
    - These forms raise KeyError: `afr-XX-adj` (the README stored in the v4.1.1 exome
      HT globals), and `non_ukb-raw` and `10_adj_eas` (listed in the browser docs).
    - `ami` exists only in genomes and joint.
11. **Joint index dicts.** The joint table has no top-level `freq_index_dict`. Use the
    dict that matches the struct:

    | Frequencies | Index dict |
    |---|---|
    | `ht.joint.freq` | `ht.joint_globals.freq_index_dict` |
    | `ht.exomes.freq` | `ht.exomes_globals.freq_index_dict` |
    | `ht.genomes.freq` | `ht.genomes_globals.freq_index_dict` |

    - The three differ: e.g. `afr_adj` is 8 in joint_globals and 2 in
      exomes_globals. The same holds for `faf_index_dict`.
    - These toolbox functions need a top-level `freq` or `vep` and fail on joint:
      `get_ancestry_callstats`, `filter_by_max_af`, `filter_by_consequence_category`,
      and `get_variant_count_by_freq_bin`.
12. **Struct nesting differs.**
    - Exomes nest grpmax and fafmax by subset: `ht.grpmax.gnomad`,
      `ht.fafmax.gnomad.faf95_max` (`non_ukb` is the subset without UK Biobank).
    - Genomes and joint have no subset key: `ht.fafmax.faf95_max`,
      `ht.joint.fafmax.faf95_max`.
13. **VEP types.** In `vep.transcript_consequences`:
    - `mane_select` is a string, missing unless the transcript is MANE Select. Test
      it with `hl.is_defined(tc.mane_select)`.
    - `canonical` is an int (1).
    - `lof` is "HC", "LC", "OS", or missing.
14. **Discrepant exome/genome frequencies.** The joint table has
    `freq_comparison_stats.cochran_mantel_haenszel_test.p_value` and
    `freq_comparison_stats.stat_union.p_value`.
    - The browser flags `discrepant_frequencies` when CMH p < 0.001.
    - The docs describe stat_union p < 1e-4.
    - They disagree for 1-55052214-G-T. TODO(verify) which rule is intended.
15. **Gene symbols are case-sensitive in constraint.** `get_gene_constraint` matches
    exactly. `filter_by_gene_symbol` and the LOFTEE filter upper-case the symbol, which
    fails for symbols such as `C1orf112`.
16. **Expressions belong to one table.** After `ht = ht.filter(...)` (or `annotate`,
    `select`), rebuild expressions such as `adj = ht.freq[...]` from the new `ht`.
    Otherwise Hail raises "Cannot combine expressions from different source objects".

## 5. Toolbox functions: what they keep and what they do not filter

All variant functions take `data_type=`, `version=`, and `ht=`. Use `ht=` to chain
them on an already filtered table.

| Function | Keeps | Does not filter |
|---|---|---|
| `filtering.variant.get_single_variant(variant, ...)` | One locus and allele pair | PASS, AF |
| `filtering.variant.filter_by_gene_symbol(gene, ...)` | Gene interval, CDS (else UTR, else exons) +/- 75 bp | PASS, AF, consequence |
| `filtering.variant.filter_by_intervals(intervals, padding_bp=0, ...)` | Variants in the intervals | PASS, AF |
| `filtering.vep.filter_by_consequence_category(plof=, missense=, synonymous=, other=, pass_filters=True, ...)` | Any transcript consequence in the categories; PASS by default | AF, gene |
| `filtering.vep.filter_to_high_confidence_loftee(gene_symbol=, no_lof_flags=, mane_select_only=, canonical_only=, ...)` | LOFTEE HC in an Ensembl transcript of the gene. Rewrites `vep.transcript_consequences` | PASS, AF, LOFTEE flags |
| `filtering.frequency.filter_by_max_af(max_af, freq_key="adj", include_missing=False, ...)` | AF <= max_af; drops AN = 0 | PASS |
| `filtering.frequency.get_ancestry_callstats(gen_ancs, ...)` | adj AC/AF/AN/hom per group, as one struct per group | PASS |
| `filtering.constraint.get_gene_constraint(gene_symbol, ...)` | Ensembl MANE Select or canonical rows (`ensembl_only=False` keeps RefSeq) | - |
| `filtering.constraint.get_observed_plofs_for_gene_constraint(gene_symbol, ...)` | The pLoFs counted in constraint | - |
| `analysis.general.get_variant_count_by_freq_bin(af_cutoffs, pass_only=True, ...)` | Counts by adj AF bin; PASS by default | Scans the table, so pass a filtered `ht=` |
| `load_data.get_gnomad_release(dataset, data_type, version)` | Loads a release table | Everything |

## 6. Hail snippets (for `run_toolbox_code`)

```python
import hail as hl
from gnomad_toolbox.filtering.variant import filter_by_gene_symbol

ht = filter_by_gene_symbol("PCSK9", data_type="exomes", version="4.1.1")
afr = ht.freq[ht.freq_index_dict["afr_adj"]]       # never hard-code indices
ht = ht.filter((hl.len(ht.filters) == 0) & (afr.AF > 0.01))
adj = ht.freq[ht.freq_index_dict["adj"]]           # rebuild after every filter
afr = ht.freq[ht.freq_index_dict["afr_adj"]]
result = ht.select(
    af=adj.AF,
    afr_af=afr.AF,
    faf95_grpmax=ht.fafmax.gnomad.faf95_max,           # exomes: keyed by subset
    faf95_grpmax_gen_anc=ht.fafmax.gnomad.faf95_max_gen_anc,
)
```

Joint (`get_single_variant(..., data_type="joint", version="4.1")`):
- Frequencies are `ht.joint.freq[ht.joint_globals.freq_index_dict["adj"]]`.
- The grpmax FAF is `ht.joint.fafmax.faf95_max`.
- Per-data-type QC is in `ht.exomes.filters` and `ht.genomes.filters`.
- Exome and genome frequencies are `ht.exomes.freq` and `ht.genomes.freq`, each
  indexed with its own `*_globals.freq_index_dict`.

## 7. Open questions (TODO(verify))

- Does `grpmax` exclude `mid`? The docs (v4-hts.md) say yes; gnomad_methods
  `GEN_ANC_GROUPS_TO_REMOVE_FOR_GRPMAX["v4"]` says no.
- AS_VQSR cutoffs: the docs say -4.0598 (SNV) / 0.1078 (indel). The v4.1.1 globals
  record:

  | Table | SNV | Indel |
  |---|---|---|
  | exomes | -1.4521 | 0.073 |
  | genomes | -2.502 | -0.7156 |
- LOEUF definition: constraint.md calls it both a 90% CI upper bound and the 95th
  percentile of a Bayesian posterior.
- Discrepant-frequency threshold (pitfall 14).
