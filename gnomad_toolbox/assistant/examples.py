"""
Every example from the gnomad-toolbox notebooks, as code the runner accepts.

The code is the notebook's, with the changes the runner needs: the session is
already started (no ``hl.init``), each example imports what it uses and repeats the
earlier cells it depends on, and the answer is assigned to ``result``
(``ht.show(5)`` becomes ``result = ht.head(5)``). ``ht.describe()`` and ``print``
are kept; the web page shows what they print below the answer. Any other change
is described in the example's ``note``.
"""

from dataclasses import asdict, dataclass
from textwrap import dedent
from typing import Any, Dict, List, Tuple

NOTEBOOKS = (
    ("explore_release_data.ipynb", "Explore the gnomAD release tables"),
    ("intro_to_filtering_variant_data.ipynb", "Filter the variant data"),
    ("dive_into_secondary_analyses.ipynb", "Secondary analyses"),
    ("lookup_variant_scores.ipynb", "Look up scores for specific variants"),
)
# What each notebook's examples give you.
NOTEBOOK_OUTCOMES = {
    "explore_release_data.ipynb": (
        "Each example loads one release table, prints its schema, and shows its "
        "first 5 rows."
    ),
    "intro_to_filtering_variant_data.ipynb": (
        "DRD2's variants by region or gene and by consequence, frequencies by "
        "genetic ancestry group, and one variant's carrier ages."
    ),
    "dive_into_secondary_analyses.ipynb": (
        "DRD2's variants counted by allele frequency bin, and the pLoF variants "
        "counted in its constraint."
    ),
    "lookup_variant_scores.ipynb": (
        "The pext score of one variant, and of one whose score is NaN."
    ),
}


@dataclass(frozen=True)
class Example:
    """
    One notebook example, rewritten to run in the code runner.

    :param notebook: Notebook file name in ``gnomad_toolbox/notebooks``.
    :param section: Notebook heading the example is under.
    :param title: Short name of the example.
    :param cells: Indices (in the notebook's list of cells) of the code cells the
        example comes from.
    :param code: Python code that assigns ``result``.
    :param note: How the code differs from the notebook, beyond the changes every
        example has.
    """

    notebook: str
    section: str
    title: str
    cells: Tuple[int, ...]
    code: str
    note: str = ""


def _release(args: str) -> str:
    """
    Render the explore notebook's three steps for one release table.

    :param args: Arguments to ``get_gnomad_release``, as in the notebook.
    :return: Code that loads the table, prints its schema, and returns 5 rows.
    """
    return (
        "from gnomad_toolbox.load_data import get_gnomad_release\n\n"
        f"ht = get_gnomad_release({args})\n"
        "ht.describe()\n"
        "result = ht.head(5)\n"
    )


def _code(text: str) -> str:
    """
    Remove the indentation the code has in this file.

    :param text: Indented code.
    :return: Code.
    """
    return dedent(text).lstrip("\n")


EXPLORE = "explore_release_data.ipynb"
FILTERING = "intro_to_filtering_variant_data.ipynb"
SECONDARY = "dive_into_secondary_analyses.ipynb"
SCORES = "lookup_variant_scores.ipynb"

DRD2_GENE = """
    from gnomad_toolbox.filtering.variant import filter_by_gene_symbol
    from gnomad_toolbox.filtering.vep import filter_by_consequence_category

    drd2_ht = filter_by_gene_symbol('drd2')
    var_ht = filter_by_consequence_category({args}, ht=drd2_ht)
    print(
        "The total number of {name} variants passing filters in DRD2 is: ",
        var_ht.count(),
    )
    result = var_ht.head(5)
"""
DRD2_SYNONYMOUS = """
    from gnomad_toolbox.filtering.frequency import get_ancestry_callstats
    from gnomad_toolbox.filtering.variant import filter_by_intervals
    from gnomad_toolbox.filtering.vep import filter_by_consequence_category

    drd2_interval_ht = filter_by_intervals("chr11:113409605-113475691")
    drd2_synonymous_ht = filter_by_consequence_category(
        synonymous=True, ht=drd2_interval_ht
    )
"""
FREQ_BINS = """
    from gnomad_toolbox.analysis.general import get_variant_count_by_freq_bin
    from gnomad_toolbox.filtering.variant import filter_by_intervals
    {extra_import}
    drd_interval_ht = filter_by_intervals("chr11:113409605-113475691")
    result = get_variant_count_by_freq_bin(
        af_cutoffs=[0.0005, 0.001, 0.01],
        singletons=True,
        doubletons=True,
        ht={ht},
    )
"""

EXAMPLES = [
    # explore_release_data.ipynb: load each table, print its schema, show 5 rows.
    Example(
        EXPLORE,
        "Variant data",
        "Exomes v4.1.1",
        (13, 15, 17),
        _release("data_type='exomes', version='4.1.1'"),
    ),
    Example(
        EXPLORE,
        "Variant data",
        "Genomes v4.1.1",
        (20, 22, 24),
        _release("data_type='genomes', version='4.1.1'"),
    ),
    Example(
        EXPLORE,
        "Variant data",
        "Joint frequency v4.1",
        (28, 30, 32),
        _release("data_type='joint', version='4.1'"),
    ),
    Example(
        EXPLORE,
        "All sites allele numbers",
        "Exomes v4.1",
        (36, 38, 40),
        _release("data_type='exomes', version='4.1', dataset=\"all_sites_an\""),
    ),
    Example(
        EXPLORE,
        "All sites allele numbers",
        "Genomes v4.1",
        (43, 45, 47),
        _release("data_type='genomes', version='4.1', dataset=\"all_sites_an\""),
    ),
    Example(
        EXPLORE,
        "Browser variant data",
        "Browser table v4.1.1",
        (50, 52, 54),
        _release("version='4.1.1', dataset=\"browser\""),
    ),
    Example(
        EXPLORE,
        "Coverage",
        "Exomes v4.0",
        (58, 60, 62),
        _release("data_type='exomes', version='4.0', dataset=\"coverage\""),
    ),
    Example(
        EXPLORE,
        "Coverage",
        "Genomes v3.0.1",
        (65, 67, 69),
        _release("data_type='genomes', version='3.0.1', dataset=\"coverage\""),
    ),
    Example(
        EXPLORE,
        "Gene constraint",
        "Constraint v4.1.1",
        (72, 74, 76),
        _release("version='4.1.1', dataset=\"constraint\""),
    ),
    Example(
        EXPLORE,
        "pext",
        "Base level v10",
        (80, 82, 84),
        _release('version=\'v10\', data_type="base_level", dataset="pext"'),
    ),
    Example(
        EXPLORE,
        "pext",
        "Annotation level v10",
        (87, 89, 91),
        _release('version=\'v10\', data_type="annotation_level", dataset="pext"'),
    ),
    Example(
        EXPLORE,
        "Lifted-over variant data (GRCh37 to GRCh38)",
        "Exomes v2.1.1",
        (95, 97, 99),
        _release("data_type='exomes', version='2.1.1', dataset=\"liftover\""),
    ),
    Example(
        EXPLORE,
        "Lifted-over variant data (GRCh37 to GRCh38)",
        "Genomes v2.1.1",
        (102, 104, 106),
        _release("data_type='genomes', version='2.1.1', dataset=\"liftover\""),
    ),
    # intro_to_filtering_variant_data.ipynb
    Example(
        FILTERING,
        "Filter to variants in a specific gene",
        "DRD2 interval (region view)",
        (7,),
        _code("""
            from gnomad_toolbox.filtering.variant import filter_by_intervals

            drd2_interval = "chr11:113409605-113475691"
            drd2_interval_ht = filter_by_intervals(drd2_interval)
            result = drd2_interval_ht.count()
            """),
    ),
    Example(
        FILTERING,
        "Filter to variants in a specific gene",
        "DRD2 gene (gene page)",
        (9,),
        _code("""
            from gnomad_toolbox.filtering.variant import filter_by_gene_symbol

            drd2_ht = filter_by_gene_symbol('drd2')
            result = drd2_ht.count()
            """),
    ),
    Example(
        FILTERING,
        "Filter to variants by VEP consequence",
        "pLoF, missense, and synonymous",
        (9, 12),
        _code(
            DRD2_GENE.format(
                args="plof=True, missense=True, synonymous=True",
                name="lof, missense, and synonymous",
            )
        ),
    ),
    Example(
        FILTERING,
        "Filter to variants by VEP consequence",
        "pLoF",
        (9, 14),
        _code(DRD2_GENE.format(args="plof=True", name="lof")),
    ),
    Example(
        FILTERING,
        "Filter to variants by VEP consequence",
        "Missense",
        (9, 16),
        _code(DRD2_GENE.format(args="missense=True", name="missense")),
    ),
    Example(
        FILTERING,
        "Filter to variants by VEP consequence",
        "Synonymous",
        (9, 18),
        _code(DRD2_GENE.format(args="synonymous=True", name="synonymous")),
    ),
    Example(
        FILTERING,
        "Filter to variants by VEP consequence",
        "Other",
        (9, 20),
        _code(DRD2_GENE.format(args="other=True", name="other")),
    ),
    Example(
        FILTERING,
        "Frequencies for genetic ancestry groups (DRD2 synonymous variants)",
        "One group",
        (7, 22, 24),
        _code(DRD2_SYNONYMOUS + """
    var_ht = get_ancestry_callstats(gen_ancs='afr', ht=drd2_synonymous_ht)
    result = var_ht.head(5)
"""),
    ),
    Example(
        FILTERING,
        "Frequencies for genetic ancestry groups (DRD2 synonymous variants)",
        "Several groups",
        (7, 22, 26),
        _code(DRD2_SYNONYMOUS + """
    var_ht = get_ancestry_callstats(
        gen_ancs=['afr', 'amr', 'eas', 'mid', 'nfe', 'sas'], ht=drd2_synonymous_ht
    )
    result = var_ht
"""),
    ),
    Example(
        FILTERING,
        "Frequencies for a genetic ancestry group at one variant",
        "A variant that exists",
        (29,),
        _code("""
            from gnomad_toolbox.filtering.frequency import (
                get_single_variant_ancestry_callstats,
            )

            var_ht = get_single_variant_ancestry_callstats(
                gen_ancs='AFR', contig='chr22', position=15528692, ref='C', alt='G'
            )
            result = var_ht
            """),
    ),
    Example(
        FILTERING,
        "Frequencies for a genetic ancestry group at one variant",
        "A variant that does not exist",
        (31,),
        _code("""
            from gnomad_toolbox.filtering.frequency import (
                get_single_variant_ancestry_callstats,
            )

            var_ht = get_single_variant_ancestry_callstats(
                gen_ancs='AFR', contig='chr22', position=15528692, ref='C', alt='A'
            )
            result = var_ht
            """),
    ),
    Example(
        FILTERING,
        "Age distribution for one variant",
        "chr22-15528692-C-G",
        (33,),
        _code("""
            from gnomad_toolbox.filtering.variant import get_age_distribution

            var_ht = get_age_distribution(
                contig='chr22', position=15528692, ref='C', alt='G'
            )
            result = var_ht
            """),
    ),
    # dive_into_secondary_analyses.ipynb
    Example(
        SECONDARY,
        "Variant counts by allele frequency bin (DRD2)",
        "Default bins: 0.1% - 1% and > 1%",
        (6,),
        _code("""
            from gnomad_toolbox.analysis.general import get_variant_count_by_freq_bin
            from gnomad_toolbox.filtering.variant import filter_by_intervals

            drd_interval_ht = filter_by_intervals("chr11:113409605-113475691")
            result = get_variant_count_by_freq_bin(ht=drd_interval_ht)
            """),
    ),
    Example(
        SECONDARY,
        "Variant counts by allele frequency bin (DRD2)",
        "Singletons, doubletons, and four bins: all variants",
        (6, 9),
        _code(FREQ_BINS.format(extra_import="", ht="drd_interval_ht")),
    ),
    Example(
        SECONDARY,
        "Variant counts by allele frequency bin (DRD2)",
        "Singletons, doubletons, and four bins: coding variants",
        (6, 11),
        _code(
            FREQ_BINS.format(
                extra_import=(
                    "from gnomad_toolbox.filtering.vep import "
                    "filter_by_consequence_category\n"
                ),
                ht=(
                    "filter_by_consequence_category(\n"
                    "            plof=True, missense=True, synonymous=True, "
                    "ht=drd_interval_ht\n"
                    "        )"
                ),
            )
        ),
        note=(
            "The notebook calls filter_by_consequence_category(['coding'], ...), "
            "which passes the list as plof and so keeps pLoF variants only. Here "
            "coding means pLoF, missense or inframe indel, and synonymous."
        ),
    ),
    Example(
        SECONDARY,
        "pLoF variants used to compute constraint",
        "DRD2",
        (13,),
        _code("""
            from gnomad_toolbox.filtering.constraint import (
                get_observed_plofs_for_gene_constraint,
            )

            result = get_observed_plofs_for_gene_constraint('drd2')
            """),
        note=(
            "The notebook shows every row (show(-1)); here, raise Rows shown per "
            "table if there are more than are shown."
        ),
    ),
    # lookup_variant_scores.ipynb
    Example(
        SCORES,
        "pext score for a single variant",
        "A variant with a pext score",
        (5,),
        _code("""
            from gnomad_toolbox.filtering.pext import get_pext_for_variant

            var_ht = get_pext_for_variant(
                contig='chr15', position=74755085, ref='T', alt='C'
            )
            result = var_ht
            """),
    ),
    Example(
        SCORES,
        "pext score for a single variant",
        "A variant whose pext score is NaN",
        (7,),
        _code("""
            from gnomad_toolbox.filtering.pext import get_pext_for_variant

            var_ht = get_pext_for_variant(variant='chr22-15528692-C-A')
            result = var_ht
            """),
    ),
]


def notebook_examples() -> List[Dict[str, Any]]:
    """
    Group the examples by notebook, in the order the notebooks are best read.

    :return: One dict per notebook with its ``file``, ``title``, ``outcome`` (what
        its examples give), and ``examples``.
    """
    return [
        {
            "file": file,
            "title": title,
            "outcome": NOTEBOOK_OUTCOMES[file],
            "examples": [asdict(e) for e in EXAMPLES if e.notebook == file],
        }
        for file, title in NOTEBOOKS
    ]
