# Running at scale

The toolbox's functions read the public gnomAD release Hail Tables in place, and
only the partitions a question needs. A variant, a gene, or a region reads a few
megabytes and takes seconds on a laptop. A question about every variant (a
genome-wide count, every gene, a whole chromosome) reads the whole Table, which
takes hours on a laptop and minutes on a cluster. The toolbox code is the same in
both places: only starting Hail and saving the result differ.

## When a question needs a cluster

| Table | Size | Partitions |
|-------|-----:|-----------:|
| Exomes v4.1.1 | 257 GB | 9,588 |
| Genomes v4.1.1 | 703 GB | 9,800 |
| Joint v4.1 | 349 GB | 9,797 |
| All-sites allele numbers, exomes | 69 GB | 9,557 |
| All-sites allele numbers, genomes | 108 GB | 9,546 |
| Coverage, genomes v3.0.1 | 106 GB | 5,277 |
| Coverage, exomes v4.0 | 7.7 GB | 4,838 |
| pext annotation level v10 | 1.6 GB | 4,663 |
| pext base level v10 | 0.4 GB | 4,663 |
| Constraint v4.1.2 | 0.4 GB | 974 |

Code that reads most of one of the first six Tables is work for a cluster.
Constraint and pext are small enough to read whole on a laptop.

The local tools say so. A run whose Spark job would need more than 20 more minutes
is stopped (about 35 seconds in, once its rate is known), and the answer is the code
as a cluster script, with the steps below and links to Hail's docs. Set
`GNOMAD_TOOLBOX_MAX_MINUTES` to change the limit, or to `0` to turn the check off.
To get the script without running anything:

- the CLI: `gnomad-toolbox run my_query.py --cluster-script > script.py` (the steps
  go to stderr);
- the MCP server: `run_toolbox_code(code, for_cluster=True)`.

## Turn toolbox code into a cluster script

The code that the local tools run assigns its answer to `result`. The cluster
script starts the cluster's Hail session with `hl.init()`, runs the code unchanged,
and writes `result` under `--output` with
{func}`gnomad_toolbox.at_scale.common.save_result`: a Table as `OUTPUT.tsv.bgz`, anything
else as `OUTPUT.json`. For example, counting every exome pLoF variant by frequency:

```python
"""
Run toolbox code on a Hail cluster and write its `result` under --output.
...
"""

import argparse

import hail as hl

from gnomad_toolbox.at_scale.common import save_result

parser = argparse.ArgumentParser()
parser.add_argument("--output", required=True, help="...")
args = parser.parse_args()
# The cluster's Hail session: Dataproc's, or Query-on-Batch's after
# `hailctl config set query/backend batch`.
hl.init()

# The toolbox code, unchanged.
from gnomad_toolbox.analysis.general import get_variant_count_by_freq_bin
from gnomad_toolbox.filtering.vep import filter_by_consequence_category

ht = filter_by_consequence_category(plof=True, data_type="exomes")
result = get_variant_count_by_freq_bin(ht=ht, singletons=True)

# A Table is written as a TSV (OUTPUT.tsv.bgz), anything else as JSON (OUTPUT.json).
save_result(result, args.output)
```

On a laptop, this code was stopped after 36 seconds: its Spark job had read 32 of
the exome Table's 9,588 partitions, so it would have taken about 2.5 more hours.

Try a script on a small part of the genome first, for example by adding
`ht = hl.filter_intervals(ht, [hl.parse_locus_interval("chr22", reference_genome="GRCh38")])`
after the Table is read.

## Run it on Google Cloud Dataproc

You need a Google Cloud project with billing and the
[gcloud CLI](https://cloud.google.com/sdk/docs/install). `hailctl` comes with Hail
(`pip install hail`), and starts a cluster with the same Hail version.

```bash
hailctl dataproc start my-cluster --region us-central1 \
    --packages gnomad-toolbox --max-idle 30m
hailctl dataproc submit my-cluster script.py --region us-central1 \
    -- --output gs://my-bucket/plof_bins
hailctl dataproc stop my-cluster --region us-central1
```

- `--packages gnomad-toolbox` installs the release on PyPI on the cluster. To run
  functions that are not released yet, install from GitHub
  (`--packages git+https://github.com/broadinstitute/gnomad-toolbox@BRANCH`), or
  zip a local checkout and pass the zip to `submit`, with only the toolbox's
  dependency `gnomad` installed on the cluster:

  ```bash
  zip -r /tmp/toolbox.zip gnomad_toolbox -x '*__pycache__*'
  hailctl dataproc start my-cluster --region us-central1 --packages gnomad --max-idle 30m
  hailctl dataproc submit my-cluster /absolute/path/to/script.py --region us-central1 \
      --pyfiles /tmp/toolbox.zip -- --output gs://my-bucket/plof_bins
  ```

  Pass one prebuilt `.zip`: `hailctl` passes it on as it is, but zips directories
  itself, under their own names, which breaks the package's imports.
- `hailctl dataproc start` makes 2 workers by default. For a whole-Table scan, add
  preemptible workers with `--num-secondary-workers` (`-p`), which cost less.
- `--max-idle 30m` deletes the cluster after 30 idle minutes, if `stop` is
  forgotten.
- The public bucket (`gs://gcp-public-data--gnomad`) needs no credentials or
  requester-pays settings. The output needs a bucket you can write to.

See [Hail on the cloud: Google Cloud](https://hail.is/docs/0.2/cloud/google_cloud.html)
for more, such as notebooks on the cluster (`hailctl dataproc connect`).

## Or run it with Hail Query-on-Batch

[Query-on-Batch](https://hail.is/docs/0.2/cloud/query_on_batch.html) runs Hail
queries on Hail Batch, with no cluster to start or stop. It is in beta and needs a
Hail Batch account (Broad Institute). The Python driver is your own machine, so the
toolbox installed there is the one used.

```bash
hailctl auth login
hailctl config set batch/billing_project my-billing-project
hailctl config set batch/remote_tmpdir gs://my-bucket/tmp
hailctl config set query/backend batch
python script.py --output gs://my-bucket/plof_bins
```

## Start small

[Hail's general advice](https://hail.is/docs/0.2/cloud/general_advice.html) for the
cloud:

- Start with a small cluster and a small part of the data, such as chr22, and time
  it. Scale that time up to estimate the full run's time and cost before running it.
- Stop clusters when they are done, or give them `--max-idle`.

## Example scripts

`gnomad_toolbox.at_scale` has scripts for common whole-Table questions. Each takes
`--output` (a path without an extension), `--data-type` (`exomes`, the default, or
`genomes`), `--test` (read only chr22), and `--local` (run on this machine instead
of a cluster).

| Script | Question | Output |
|--------|----------|--------|
| {mod}`~gnomad_toolbox.at_scale.plof_frequency_bins` | How many pLoF variants are there in each allele frequency bin? (`--lof-hc` keeps only high-confidence LOFTEE pLoFs.) | JSON |
| {mod}`~gnomad_toolbox.at_scale.knockout_genes` | Which genes have high-confidence pLoF variants seen homozygous (possible human knockouts)? | TSV, one row per gene |
| {mod}`~gnomad_toolbox.at_scale.common_clinvar_pathogenic` | Which common variants (fafmax at least 5%, ACMG BA1) does ClinVar call pathogenic or likely pathogenic? | TSV, one row per variant |

For example, the toolbox code of `knockout_genes`:

```{literalinclude} ../gnomad_toolbox/at_scale/knockout_genes.py
:language: python
:pyobject: knockout_genes
```

To run a script, pass its file to `hailctl dataproc submit`:

```bash
hailctl dataproc submit my-cluster \
    "$(python -c 'import gnomad_toolbox.at_scale.knockout_genes as m; print(m.__file__)')" \
    --region us-central1 -- --output gs://my-bucket/knockouts --test
```

On a laptop with 10 cores, `knockout_genes --test --local` read chr22 of the exome
Table in about 5 minutes and found 151 genes.
