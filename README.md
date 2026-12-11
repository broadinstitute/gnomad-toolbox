# gnomad-toolbox: Simplifying Access and Analysis of gnomAD Data

![License](https://img.shields.io/github/license/broadinstitute/gnomad-toolbox)

The Genome Aggregation Database ([gnomAD](https://gnomad.broadinstitute.org/)) is a widely used resource for understanding genetic variation, offering large-scale data on millions of variants across diverse populations. This toolbox is a Python package designed to streamline use of gnomAD data, simplifying tasks like loading, filtering, and analysis, to make it more accessible to researchers.

> **Disclaimer:** This package is in its early stages of development, and we are actively working on improving it.
> There may be bugs, and the API is subject to change. Feedback and contributions are highly encouraged.

## Quickstart: the web page in a container (macOS and Linux)

The quickest way to try the toolbox is the prototype on this branch. You run a
container image that has Java, Hail, and the toolbox set up, and open a local web page
for variant, gene, and constraint lookups. Every answer shows the toolbox code that
produced it. You need no Google account: the data is read from gnomAD's public
bucket. These steps are for macOS and Linux; Windows is not covered yet.

These steps start from a Mac with nothing installed. On Linux, see the note after
step 3.

1. **Open Terminal.** Press Cmd+Space, type `Terminal`, and press Return. Paste each
   block of commands below into Terminal and press Return.

2. **Install [Homebrew](https://brew.sh)**, which installs the other tools. It asks
   for your Mac password, and it may offer to install Apple's Command Line Tools;
   accept. Your Mac account must be an administrator; if it is not, ask your IT team
   to install Git and Podman for you, then go on to step 3's `podman machine`
   commands.

   ```commandline
   /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
   ```

   On a Mac with Apple silicon (M1 or later), also run these so Terminal can find
   `brew`:

   ```commandline
   echo 'eval "$(/opt/homebrew/bin/brew shellenv)"' >> ~/.zprofile
   eval "$(/opt/homebrew/bin/brew shellenv)"
   ```

   `brew --version` should now print a version number.

3. **Install Git and [Podman](https://podman.io)**, then start Podman's virtual
   machine, which runs the container. The first `init` downloads the machine.

   ```commandline
   brew install git podman
   podman machine init --memory 4096
   podman machine start
   ```

   > **Linux:** skip steps 2 and 3. Install Git, Podman, and curl with your package
   > manager, for example `sudo apt install git podman curl` (Ubuntu, Debian) or
   > `sudo dnf install git podman curl` (Fedora). Podman needs no machine on Linux.
   > The page opens in your browser by itself only on a Linux desktop; otherwise,
   > open the address that step 6 prints.

4. **Download this branch** into a `gnomad-toolbox` folder in your home folder:

   ```commandline
   cd ~
   git clone -b jg/ai-toolbox-prototype https://github.com/broadinstitute/gnomad-toolbox.git
   cd gnomad-toolbox
   ```

5. **Build the image.** The first build downloads and compiles dependencies, so it
   takes a while. You only need to build again after you get updates.

   ```commandline
   podman build -t gnomad-toolbox .
   ```

6. **Open the page.**

   ```commandline
   docker/open-ui.sh
   ```

   This starts the container in the background, opens the page in your browser, and
   prints the page's address (open that address if no browser window appears). The
   first question starts Hail, which takes 10-30 s; later ones are faster. When you
   are done, stop it with `podman stop gnomad-toolbox-ui`.

**Next time**, for example after restarting your computer:

```commandline
podman machine start      # macOS only; "already running" is fine
cd ~/gnomad-toolbox
docker/open-ui.sh
```

**To get updates:**

```commandline
cd ~/gnomad-toolbox
git pull
podman build -t gnomad-toolbox .
```

For the command line, Claude and other MCP clients, or an install without the
container, see
[Ask gnomAD Questions from the Command Line or an AI Assistant](#ask-gnomad-questions-from-the-command-line-or-an-ai-assistant-prototype).

---

## Repository Structure

The package is organized as follows:

```
gnomad_toolbox/
│
├── load_data.py         # Functions to load gnomAD release Hail Tables.
│
├── filtering/           # Modules for filtering gnomAD data.
│   ├── constraint.py    # Filter by constraint metrics (e.g., observed/expected ratios).
│   ├── coverage.py      # Filter by coverage thresholds.
│   ├── frequency.py     # Filter by allele frequency thresholds.
│   ├── pext.py          # Filter by predicted expression (pext) scores.
│   ├── variant.py       # Filter specific variants or sets of variants.
│   ├── vep.py           # Filter by VEP (Variant Effect Predictor) annotations.
│
├── analysis/            # Analysis functions.
│   ├── general.py       # General-purpose analyses, such as summarizing variant statistics.
│
├── notebooks/           # Example Jupyter notebooks.
│   ├── explore_release_data.ipynb               # Guide to loading gnomAD release data.
│   ├── intro_to_filtering_variant_data.ipynb    # Introduction to filtering gnomAD variants.
│   ├── dive_into_secondary_analyses.ipynb       # Secondary analyses using gnomAD data.
│
├── at_scale/            # Scripts for whole-table questions, to run on a Hail cluster.
│
├── plotting.py          # Figures of toolbox results (matplotlib).
│
├── assistant/           # Shared by the CLI and the MCP server (prototype).
│   ├── recipes.py       # Toolbox code for common questions, with steps and filters.
│   ├── runner.py        # Runs toolbox code in the local Hail session.
│   ├── session.py       # Local Hail session reading the public bucket.
│   ├── environment.py   # Java and GCS connector checks, run before Hail starts.
│   ├── doctor.py        # `gnomad-toolbox doctor` setup checks.
│   ├── functions.py     # Catalogue of toolbox functions and their default filters.
│   ├── fields.py        # Field documentation and dataset description.
│
├── cli.py               # `gnomad-toolbox` command.
├── mcp_server.py        # `gnomad-toolbox-mcp` MCP server.
```

---

## Set Up Your Environment for Hail and gnomAD Toolbox

This section provides step-by-step instructions to set up a working environment for using [Hail](https://hail.is/) and the gnomAD Toolbox.

> We provide this guide to help you set up your environment, but we cannot guarantee that it will work on all systems.
> If you encounter any issues, you can reach out to us on the [gnomAD Forum](https://discuss.gnomad.broadinstitute.org),
> and if it is something that we have come across before, we will try to help you out.

### Prerequisites

Before installing the toolbox, ensure the following:
- Administrator access to install software.
- A working internet connection.
- Java **11**.
  - Check your Java version:
    ```commandline
    java -version
    ```
  - If you do not have Java 11 installed:
    - For Linux, use `apt-get` or `yum` to install OpenJDK 11.
    - For macOS, [Hail recommends](https://hail.is/docs/0.2/install/macosx.html) using [Homebrew](https://brew.sh/):
      ```commandline
      brew install temurin@11
      ```
      or using a packaged installation from [Temurin](https://adoptium.net/temurin/releases/?os=mac&arch=arm&version=11).
      > Ensure you choose a Java installation that matches your system architecture (found in **Apple Menu > About This Mac**).
      > - For Apple M1/M2 chips, select an **arm64** Java package.
      > - For Intel-based Macs, choose an **x86_64** Java package.
      >
- You may also need to set the `JAVA_HOME` environment variable to the path of the installed Java version. For example:
   ```commandline
      export JAVA_HOME=/Library/Java/JavaVirtualMachines/zulu-11.jdk/Contents/Home
      export PATH=$JAVA_HOME/bin:$PATH
   ```

### Install Miniconda

Miniconda is a lightweight distribution of Conda.

1. Download Miniconda from the [official website](https://docs.anaconda.com/miniconda/install/).
2. Follow the installation instructions described on the download page for your operating system.
3. Verify installation:
   ```commandline
   conda --version
   ```

### Set Up a Conda Environment

Create and activate a new environment with a specified Python version for the gnomAD Toolbox:
```commandline
conda create -n gnomad-toolbox python=3.11
conda activate gnomad-toolbox
```

### Install gnomAD Toolbox
- To install from PyPI:
  ```commandline
  pip install gnomad-toolbox
  ```
- To install the latest development version from GitHub:
  ```commandline
  pip install git+https://github.com/broadinstitute/gnomad-toolbox@main
  ```

> **Troubleshooting:** If you encounter an error such as `Error: pg_config executable not found`, install the
> `postgresql` package:
> ```commandline
> conda install postgresql
> ```


### Verify the Installation

Start a Python shell (`python`) or Juypter environment (lab or notebook) and ensure that Hail and the gnomAD Toolbox are set up correctly:
```python
import hail as hl
import gnomad_toolbox
hl.init()
print("Hail and gnomad_toolbox setup is complete!")
```

---

## Available Example Notebooks

The gnomAD Toolbox includes Jupyter notebooks to help you get started with gnomAD data:

- **Explore Release Data:**
   - Learn how to load and inspect gnomAD release data.
   - Notebook: `explore_release_data.ipynb`

- **Filter Variants:**
   - Understand how to filter variants using different criteria.
   - Notebook: `intro_to_filtering_variant_data.ipynb`

- **Perform Secondary Analyses:**
   - Explore more advanced analyses using gnomAD data.
   - Notebook: `dive_into_secondary_analyses.ipynb`

---

## Run the Example Notebooks Locally
> If you already have experience with Google Cloud and using Jupyter notebooks, you can skip this section and use the
> notebooks in your preferred environment.

Hail can be [initialized](https://hail.is/docs/0.2/api.html#hail.init) with different backends depending on
where you want to run your analysis. For analyses that require a lot of computational resources, a cloud-based
environment will be most suitable.

However, running the gnomaAD Toolbox example notebooks can be done locally using the
`local` backend. At the beginning of each notebook, Hail is initialized with the `local` backend using:
   ```python
   hl.init(backend="local")
   ```

To run the example notebooks locally, there are a few additional steps needed to set up your environment:

### Install the Cloud Storage Connector
The gnomAD Hail tables are stored in Google Cloud Storage, and in order to avoid downloading the entire dataset to your local machine,
we recommend using the [Google Cloud Storage Connector](https://cloud.google.com/dataproc/docs/concepts/connectors/cloud-storage)
to access the data.

The easiest way to install the connector is to use the `install-gcs-connector` script provided by the Broad Institute:
```commandline
curl -sSL https://broad.io/install-gcs-connector | python3 - --auth-type UNAUTHENTICATED
```

### Copy and Open the Notebooks

1. Copy the notebooks to a directory of your choice:
   ```commandline
   copy-gnomad-toolbox-notebooks /path/to/your/notebooks
   ```
   > If the specified directory already exists, you will need to provide a different path, or if you want to overwrite
   > the existing directory, you will need to add the `--overwrite` flag:
   >   ```commandline
   >   copy-gnomad-toolbox-notebooks /path/to/your/notebooks --overwrite
   >   ```

2. Start Jupyter with gnomad-toolbox specific configurations:
   - For Jupyter Notebook:
     ```commandline
     gnomad-toolbox-jupyter notebook
     ```
   - For Jupyter Lab:
     ```commandline
     gnomad-toolbox-jupyter lab
     ```

   > These commands will start a Jupyter notebook/lab server and open a new tab in your default web browser. The
   > notebook directory containing the example notebooks will be displayed.

3. Open the `explore_release_data.ipynb` notebook to learn how to load gnomAD release data:
   - Run all cells by clicking on the >> button in the toolbar (shown in the image below) or by selecting "Run All"
   - from the "Cell" menu.
      ![jupyter notebook -- run all cells](images/jupyter_run_all.png)

4. Explore the other notebooks described above.

5. Try adding your own queries to the notebooks to explore the data further.
   > **WARNING:** Avoid running queries on the full dataset as it may take a long time.

## Ask gnomAD Questions from the Command Line or an AI Assistant (prototype)

The `gnomad-toolbox` command and the `gnomad-toolbox-mcp` server (for Claude and other
MCP clients) answer common gnomAD questions by running this package's functions on the
public release Hail Tables in a local Hail session. Every answer comes with:

- the exact code that ran (it runs as-is in your own Hail session);
- what each step does;
- the filters applied and the filters not applied.

### Getting started

The prototype is not on PyPI yet, so start from a clone of this branch. Then use the
container image (nothing else to install) or a local Python install with Java 11.

**Option 1: container image.** The image has Java 11, Hail, and the Cloud Storage
Connector set up to read the public bucket without a Google account. Any tool that
runs Docker images works; Docker Desktop itself needs a paid subscription in larger
organizations, and these are free:

| Tool | Runs on | Set up once |
|---|---|---|
| [Podman](https://podman.io) | macOS, Linux, Windows | `brew install podman`, `podman machine init`, `podman machine start` (or install Podman Desktop) |
| [Apple container](https://github.com/apple/container) | macOS 26+, Apple silicon | install the package from its releases page, then `container system start` |
| [Colima](https://github.com/abiosoft/colima) | macOS, Linux | `brew install colima docker`, `colima start` |

The commands below use `podman`. With Colima use `docker`, and with Apple's tool use
`container`; the arguments are the same.

```commandline
podman build -t gnomad-toolbox .
podman run --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox doctor
podman run --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox variant 1-55051215-G-GA
```

- The `gnomad-toolbox-cache` volume keeps Hail's log and cached answers between runs.
- The image is built for your CPU (arm64 on Apple silicon). Hail ships its native
  library only for x86-64 Linux; the toolbox's lookups do not use it, and `doctor`
  shows a warning. For Hail's supported platform, add `--platform linux/amd64` to
  `build` and `run`, which is slower on Apple silicon (emulated).
- To run your own code, mount its directory at `/work`:
  `podman run --rm -v "$PWD":/work -v gnomad-toolbox-cache:/cache gnomad-toolbox run my_query.py`.

**Option 2: local install.**

1. Install Java 11 and the Cloud Storage Connector (see
   [Set Up Your Environment](#set-up-your-environment-for-hail-and-gnomad-toolbox) and
   [Install the Cloud Storage Connector](#install-the-cloud-storage-connector)).
2. Install the package with the MCP server: `pip install -e '.[mcp]'`.
3. Run `gnomad-toolbox doctor`. It checks Java, the connector, and access to the
   bucket, and prints the fix for anything wrong. `gnomad-toolbox doctor --live` also
   starts Hail and reads a release table.

> **Note:** The connector install script fetches connector 4.x, which needs Java 17.
> With Java 11, `gnomad-toolbox doctor` prints the command to install a 3.1.x jar.

Both options keep Hail's log, cached answers, and the GENCODE rows of genes already
looked up in a cache directory: `$GNOMAD_TOOLBOX_CACHE_DIR`, else
`~/.cache/gnomad-toolbox` (`/cache` in the image). The local Hail session's Java heap
is half the computer's (or container machine's) memory, from 1 to 4 GB; set
`GNOMAD_TOOLBOX_DRIVER_MEMORY` (e.g. `8g`) to change it.

### Ask questions

```commandline
gnomad-toolbox variant 1-55051215-G-GA                # exomes, genomes, and joint
gnomad-toolbox gene PCSK9 --plof --lof-hc --max-af 0.001
gnomad-toolbox columns exomes cadd                    # find column IDs to show
gnomad-toolbox gene PCSK9 --missense --column 'freq[nfe_adj]' \
    --column in_silico_predictors.cadd.phred           # choose the columns
gnomad-toolbox gene PCSK9 --plof --group-by vep.most_severe_consequence
gnomad-toolbox gene PCSK9 --plof --group-by vep.most_severe_consequence \
    --group-by filters --aggregate 'sum:freq[adj].AF'  # several groups, and a sum
gnomad-toolbox gene PCSK9 --plof --lof-hc --max-af 0.001 \
    --aggregate 'sum:freq[adj].AF'                     # one row over all the variants
gnomad-toolbox constraint PCSK9 --code-only           # print the code, no Java needed
gnomad-toolbox constraint PCSK9 --plot pcsk9.pdf      # and draw a figure
gnomad-toolbox coverage PCSK9 --plot pcsk9_depth.png  # read depth along the gene
gnomad-toolbox region 1-55039447-55064852 --plof      # both ends included
gnomad-toolbox region 1-55039447-55045000 --plot region.png  # variants to scale
gnomad-toolbox gene PCSK9 LDLR APOB --plof --plot counts.png  # bars per gene
gnomad-toolbox pext 1-55039870-G-A --plot tissues.png # pext in each GTEx tissue
gnomad-toolbox pext PCSK9 --plot pext.png             # pext along the gene
gnomad-toolbox ages 1-55051215-G-GA --plot ages.png   # carriers' ages
gnomad-toolbox freq-bins PCSK9 --plot bins.png        # variants by AC and AF bin
gnomad-toolbox variant 1-55051215-G-GA X-31241164-C-T # several at once
gnomad-toolbox variant --file my_variants.vcf         # or a list from a file
gnomad-toolbox gene --file genes.txt --plof --group-by gene_symbols
gnomad-toolbox region --file regions.bed --group-by regions
gnomad-toolbox constraint PCSK9 LDLR APOB
gnomad-toolbox run my_query.py                        # your own toolbox code
gnomad-toolbox run my_query.py --cluster-script       # as a script for a Hail cluster
gnomad-toolbox datasets                               # versions, groups, setup, limits
```

Each recipe answer starts with a one-sentence summary (the MCP tools return it as
`summary`), then the answer, the exact code, and the filters applied and not applied.

Gene and region variant lists and gene constraint show a few columns by default.
`gnomad-toolbox columns TABLE [SEARCH]` lists every column of the exomes, genomes,
joint, or constraint table, read from its schema: frequencies per genetic ancestry
group (`freq[afr_adj]`), FAF, grpmax, filters, VEP and per-transcript fields, in silico
scores, region flags, site metrics, and constraint metrics. `--column` (repeatable)
shows those instead, and `--group-by` counts the variants per value of a string or
true/false column (for example `filters` or `vep.most_severe_consequence`); repeat it
(up to 5) to count per combination of values. `--aggregate NAME:COLUMN` (repeatable,
up to 20) adds a value per group, or, without `--group-by`, one row over all the
variants:

| NAME | Column type | Hail |
|------|-------------|------|
| `sum`, `mean`, `median`, `min`, `max`, `stdev` | number | `hl.agg.sum`, `mean`, `approx_median`, `min`, `max`, `stats(...).stdev` |
| `count_true`, `fraction_true` | true/false | `hl.agg.count_where`, `hl.agg.fraction` |
| `counts` | text | `hl.agg.counter` |

For a frequency entry, name a field: `sum:freq[adj].AF` or `max:freq[nfe_adj].AC`.
`gnomad-toolbox columns TABLE` marks the columns `--aggregate` takes. The code stays
explicit: the chosen columns become an `ht.select(...)`, grouping becomes
`group_by(...).aggregate(n_variants=hl.agg.count(), ...)`, and totals become
`ht.aggregate(hl.struct(...))`. The caveats say how each aggregation treats missing
values, and that a sum of AF is a cumulative allele frequency, not a carrier rate.

Several variants, genes, or regions, or `--file` (`-` for stdin), answer for the whole
list in one run with the toolbox's list functions: `get_variants`,
`filter_by_gene_symbols`, `filter_by_regions`, and `get_gene_constraint` with a list.
A file has one entry per line or in the first column of a TSV or CSV; a VCF gives one
variant per ALT allele and a BED file one region per line. Lines starting with `#` and
a header line are skipped. Each variant row of a gene or region list names the listed
genes (`gene_symbols`) or regions (`regions`) it is in, `--group-by gene_symbols` or
`--group-by regions` counts the variants of each, and the summary names the listed
variants, genes, or regions with no rows.

| List | Limit | Time on a laptop |
|------|-------|------------------|
| Variants | 1,000 | about 15 s per 100 variants spread over the genome, per table |
| Genes (variants) | 100 | about 1-2 minutes for a few genes, cold |
| Regions (variants) | 100, 1 Mb each, 10 Mb in all | seconds per region |
| Genes (constraint) | 1,000 | about 10 s |

Larger lists can be split, or run as your own code (`gnomad-toolbox run`).

With the image, use `podman run --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox` in
place of `gnomad-toolbox`.

### Plots

`gnomad_toolbox.plotting` draws ten figures from what toolbox functions return.
Each reads only the fields it draws, refuses to collect more than `max_rows` rows (so
it never reads a whole release table), and returns a matplotlib `Figure` without
writing anything:

| Function | Takes | Draws |
|----------|-------|-------|
| `plot_frequencies_by_group` | `get_frequencies_by_group` for one variant, or a dict of up to three (exomes, genomes, joint) | adj AF in each genetic ancestry group, log scale, one marker per table |
| `plot_variant_frequencies` | up to 40 variants (e.g. `get_variants`), or a dict of up to three tables | each variant's adj AF, log scale, in genome order, one marker per table |
| `plot_gene_constraint` | `get_gene_constraint` (one gene or a list) | synonymous, missense, and pLoF o/e with 95% CIs, and LOEUF; past 40 transcripts, each pLoF o/e and CI ranked by LOEUF |
| `plot_variants` | a variant Table narrowed to a gene or region, with any filters | each variant's adj AF by position, coloured by consequence: along the gene's exons with introns shortened (`gene=`), or across the region to scale (`region=`) |
| `plot_variant_counts` | a variant Table of several genes (`filter_by_gene_symbols`) or regions (`filter_by_regions`), with any filters | each gene's or region's variant count as a bar split by consequence, counted in one pass |
| `plot_coverage` | the coverage Table narrowed to a gene or region | mean depth (or `median_approx`, `over_N`) at each base, shading bases below a cutoff |
| `plot_pext` | base-level pext narrowed to a gene or region, or `get_pext_regions` | `exp_prop_mean` at each base, one line per gene: along the gene's coding exons (`gene=`) or across the region (`region=`); unexpressed bases at 0 |
| `plot_pext_by_tissue` | `get_pext_for_variant` (one SNV) | the variant's pext in each GTEx tissue, highest first, with a dashed line at the mean; tissues left out of the mean in grey |
| `plot_age_distribution` | `get_age_distribution` for one variant, or a dict of exomes and genomes | carriers (heterozygous, homozygous stacked) in each age bin, against the number expected from all samples' ages |
| `plot_variant_count_by_freq_bin` | the counts `get_variant_count_by_freq_bin` returns (nothing more is read) | variants in each AC and AF bin, rarest first; given the same cutoffs, empty bins as 0 |

```python
from gnomad_toolbox.filtering.variant import filter_by_gene_symbol
from gnomad_toolbox.plotting import plot_variants

ht = filter_by_gene_symbol("PCSK9", data_type="exomes")
fig = plot_variants(ht, gene="PCSK9")  # shown inline in a notebook
fig.savefig("pcsk9_variants.png", dpi=200, bbox_inches="tight")
```

`--plot FILE` on `variant`, `gene`, `region`, `constraint`, `coverage`, `pext`, `ages`,
and `freq-bins` adds the plot
call to the code shown and writes the figure (`.png`, `.svg`, or `.pdf`), for one entry
or a list (a list of variants up to 40); `run FILE --plot FILE` writes the figure your
code assigns to `figure`. The MCP recipe tools take `plot=True` and return the figure
as a PNG image after the JSON, and the web page has a "figure of" checkbox on the same
questions. A figure adds about 1 to 5 s: lookups and constraint keep their rows in
memory (`ht.persist`) so the figure and the answer read them once; variant lists of
genes and regions read them a second time (persisting their full rows could take
gigabytes for 100 genes).

### Use it in a browser

A local web page has a form for each common question, grouped in menus, and a box for
your own toolbox code. Each answer leads with a one-sentence summary and its main
number, with bars for the data type, each table's QC status, and the filters not
applied, then the full table, the filters applied and not applied, and the code.

| Menu | Questions |
|------|-----------|
| Variants | Single variant; variants in a gene; variants in a region (up to 1 Mb); a list of variants, or the variants in a list of genes or regions |
| Frequency | Variant counts by frequency bin in a gene or region; carrier ages of a variant |
| Constraint | Gene metrics (LOEUF, pLI, missense Z) for one gene or a list; the pLoF variants constraint counts |
| pext | Annotation-level pext of a variant; base-level pext across a gene or region |
| Coverage | Read depth, or allele number and percent of possible alleles, across a gene or region |

Regions are GRCh38 and include both ends, as on the gnomAD browser
(`1-55039447-55064852`); the code passes Hail an interval one base longer, since Hail
intervals exclude their end.

```commandline
gnomad-toolbox ui          # local install: starts the server and opens the page
docker/open-ui.sh          # image: starts it in Podman and opens the page
```

- The page is only on your computer (127.0.0.1). Its URL has a random token, and the
  server refuses requests without it, so other websites cannot run code through it.
  The browser opens the page through a file only you can read, so the token never
  appears on a command line that other users of the computer could see.
- With the image, rebuild after pulling changes (`podman build -t gnomad-toolbox .`).
  Stop it with `podman stop gnomad-toolbox-ui`. For another tool or port:
  `CONTAINER_TOOL=docker PORT=9000 docker/open-ui.sh`.
- Variants in a gene or region, and gene metrics, have a "Columns and grouping"
  section: search the table's columns by name or description, tick the ones to show,
  or pick up to 5 columns to count the variants by and up to 20 aggregations (sum,
  mean, approximate median, min, max, standard deviation, count or fraction true,
  count of each value) to compute per group, or over all the variants when nothing
  is grouped. The aggregation's column list holds only the values it applies to.
  The chosen columns go into the code.
- The list questions take pasted entries or an uploaded file (text, TSV, CSV, VCF,
  or BED; read as for `--file`), count the entries against the limit as you type, and
  name the ones the answer did not find. "Download .tsv" saves the rows shown, and a
  variant or constraint list shows a row for every entry.
- Each question keeps its last answer. "Show code only" prints the code without
  running it, and "Edit in Your code" copies a recipe's code to Your code to change it.
  Changing the question marks the answer shown as out of date.
- While a question runs, the page shows what Hail is doing (starting Hail, running
  the code, reading the rows) and, for each Spark job, a bar
  of the partitions done with an estimate of the time left. A long question runs
  several jobs, so the bar starts again for each. Cancel stops the Spark job (and any
  question waiting for it), so the next question starts right away.
- The History panel lists every question with its code; click one to see its answer
  again with the form filled in. "Copy all code" and "Download .py" collect the code
  of every question in one file. History is kept in your browser only.
- Examples has every example from the toolbox's notebooks, ready to
  run: "Run" opens one in Your code and runs it, and "Code" shows it first. What the
  code prints (such as `ht.describe()`) is shown below the answer.
- Variants, genes, transcripts, and loci in answers link to their gnomAD browser
  pages (v4). A click shows the page in a panel at the bottom of this page, which you
  can minimize, resize by dragging its top edge, expand to the full window, or close
  (Cmd- or Ctrl-click opens a new tab instead). Each answer also links to the page it
  is about: the variants, genes, and regions named in the toolbox calls of its code. While the
  panel is open, it moves to that page with each answer. The answers themselves come
  from the toolbox, not the browser.

### Use the tools from Claude or another MCP client

Claude Code, with a local install or with the image:

```commandline
claude mcp add gnomad-toolbox -e JAVA_HOME="$JAVA_HOME" -- gnomad-toolbox-mcp
claude mcp add gnomad-toolbox -- podman run -i --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox mcp
```

Claude Desktop, with the image: open Settings > Developer > Edit Config, add the
`mcpServers` entry below to `claude_desktop_config.json` (keep any keys already there),
and restart Claude Desktop. Claude Desktop does not use your shell's `PATH`, so give the
full path that `which podman` prints:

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

The first question starts Hail, which takes 10-30 s (longer when emulated), and a gene
variant list takes about a minute. If your client times out, raise its tool timeout
(Claude Code: `MCP_TOOL_TIMEOUT=600000`) or ask again: the second try is answered from
the cache once the first run finishes.

The MCP server's tools:

- **Recipes:** `lookup_variant`, `gene_variants` and `region_variants` (each with
  `columns`, or `group_by` and `aggregates`), and `gene_constraint` (with
  `columns`). Each takes one entry or a list. (The web page's other questions are
  recipes too, in `assistant/recipes.py`, but are not MCP tools yet; an assistant can
  run the same code with `run_toolbox_code`.)
- **Your own code:** `run_toolbox_code` (with `for_cluster=True`, the code as a script
  for a Hail cluster instead of a run).
- **Reference:** `list_toolbox_functions`, `list_table_columns`, `explain_field`,
  `describe_datasets`.

The agent skill in `.claude/skills/gnomad-data/` tells an assistant which tool to use,
how to present answers, and the pitfalls to check.

### Questions about every variant: run them on a cluster

A question about a variant, gene, or region reads a few megabytes of the release
tables. A question about every variant (a genome-wide count, every gene) reads the
whole exome (257 GB) or genome (703 GB) table, which takes hours on a laptop. The CLI,
the web page, and the MCP server stop a run whose Spark job would need more than 20
more minutes (`GNOMAD_TOOLBOX_MAX_MINUTES` changes the limit; `0` turns the check off)
and answer with the same code as a script for a Hail cluster, the commands to run it
on [Dataproc](https://hail.is/docs/0.2/cloud/google_cloud.html) or with
[Query-on-Batch](https://hail.is/docs/0.2/cloud/query_on_batch.html), and Hail's
[general advice](https://hail.is/docs/0.2/cloud/general_advice.html). To get the
script without running anything, use `gnomad-toolbox run my_query.py --cluster-script`
or, from an MCP client, `run_toolbox_code` with `for_cluster=True`.

`gnomad_toolbox/at_scale/` has scripts for common whole-table questions: pLoF variants
by frequency bin, genes with homozygous high-confidence pLoF variants, and common
variants that ClinVar calls pathogenic. Each takes `--test` (chr22 only) and `--local`.
See [Running at scale](docs/running_at_scale.md).

---

## Resources

### gnomAD:
- [gnomAD Toolbox Documentation](https://broadinstitute.github.io/gnomad-toolbox/)
- [gnomAD Browser](https://gnomad.broadinstitute.org/)
- [gnomAD Download Page](https://gnomad.broadinstitute.org/downloads)
- [gnomAD Forum](https://discuss.gnomad.broadinstitute.org)

### Hail:
- [Hail Documentation](https://hail.is/docs/0.2/index.html)
- [Hail Discussion Forum](https://discuss.hail.is/)
- [Hail Zulip Chat](https://hail.zulipchat.com/)

---

## Contributing

We welcome contributions to the gnomAD Toolbox! See the [CONTRIBUTING.md](CONTRIBUTING.md) file for more information.

---

## License

This project is licensed under the BSD 3-Clause License. See the [LICENSE](LICENSE) file for details.
