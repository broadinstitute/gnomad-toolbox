"""Functions to import gnomAD data."""

import json
import os
import shutil
import uuid
from typing import Callable, Dict, List, Optional, Tuple, Union

import gnomad.resources.grch37 as grch37_res
import gnomad.resources.grch38 as grch38_res
import hail as hl
from gnomad.resources.resource_utils import VersionedTableResource

DATA_TYPES = ["exomes", "genomes", "joint"]
PEXT_DATA_TYPES = ["base_level", "annotation_level"]
RESOURCES_BY_BUILD = {
    "GRCh37": grch37_res,
    "GRCh38": grch38_res,
}
# In the toolbox, for each dataset, we only support loading the most recent versions
# for each reference genome build (GRCh37 and GRCh38) and data type (exomes, genomes,
# joint). Older versions are not supported because they are less complete datasets, and
# some may have errors that have been fixed in newer versions. If other versions are
# actually needed, they can be loaded using `gnomad_methods` or directly loading the
# Table with hl.read_table.
VARIANT_DATA = {
    "2.1.1": {
        "reference_genome": "GRCh37",
        "data_types": ["exomes", "genomes"],
        "dataset_versions": {
            "vep": "85",
            "gencode": "v19",
            "coverage": {
                "exomes": "2.1",
                "genomes": "2.1",
            },
            "constraint": "2.1.1",
            "pext": "v7",
            "liftover": "2.1.1",
        },
    },
    "4.1": {
        "reference_genome": "GRCh38",
        "data_types": ["joint"],
        "dataset_versions": {
            "vep": "105",
            "gencode": "v39",
            "coverage": {"exomes": "4.0", "genomes": "3.0.1"},
            "all_sites_an": "4.1",
            "constraint": "4.1",
            "pext": "v10",
            "browser": "4.1",
            "clinvar": "20250504",
        },
    },
    "4.1.1": {
        "reference_genome": "GRCh38",
        "data_types": ["exomes", "genomes"],
        "dataset_versions": {
            "vep": {"default": "105", "latest": "115"},
            "gencode": {"default": "v39", "latest": "v49"},
            "coverage": {"exomes": "4.0", "genomes": "3.0.1"},
            "all_sites_an": "4.1",
            "constraint": "4.1.2",
            "pext": "v10",
            "browser": "4.1.1",
            "clinvar": "20250504",
        },
    },
}
COVERAGE_DATA = {
    "2.1": {"reference_genome": "GRCh37", "data_types": ["exomes", "genomes"]},
    "3.0.1": {"reference_genome": "GRCh38", "data_types": ["genomes"]},
    "4.0": {
        "reference_genome": "GRCh38",
        "data_types": ["exomes"],
    },
}
ALL_SITES_AN_DATA = {
    "4.1": {
        "reference_genome": "GRCh38",
        "data_types": ["exomes", "genomes"],
    }
}
CONSTRAINT_DATA = {
    "2.1.1": {
        "reference_genome": "GRCh37",
        "exome_coverage_field": "median",
        "exome_coverage_cutoff": 30,
        "af_cutoff": 0.001,
    },
    "4.1": {
        "reference_genome": "GRCh38",
        "exome_coverage_field": "median_approx",
        "exome_coverage_cutoff": 30,
        "af_cutoff": 0.001,
    },
    "4.1.1": {
        "reference_genome": "GRCh38",
        # Percent of possible alleles called, from the all sites allele number Table.
        # Constraint was computed on sites above its low coverage cutoff (AN_percent >
        # 19, apply_models_params.low_cov_cutoff in the release globals); 90 is its
        # high coverage cutoff, which only picks the coverage model.
        "exome_coverage_field": "AN_percent",
        "exome_coverage_cutoff": 20,
        "af_cutoff": 0.001,
    },
    # The same metrics as v4.1.1, but the LOEUF percentile, decile, and sextile
    # (lof.oe_ci.upper_bin_percentile, _decile, _sextile) are recomputed, and 24 LOEUF
    # ranks changed. Each bin is upper_rank * bins // 18,256, the number of Ensembl
    # MANE Select or canonical transcripts with a LOEUF. The loeuf_percentile_thresholds
    # global does not give these bins: its deciles differ by one for 869 genes.
    "4.1.2": {
        "reference_genome": "GRCh38",
        "exome_coverage_field": "AN_percent",
        "exome_coverage_cutoff": 20,
        "af_cutoff": 0.001,
    },
}
LIFTOVER_DATA = {
    "2.1.1": {
        "reference_genome": "GRCh37",
        "data_types": ["exomes", "genomes"],
    }
}
PEXT_DATA = {
    "v7": {"reference_genome": "GRCh37", "data_types": PEXT_DATA_TYPES},
    "v10": {"reference_genome": "GRCh38", "data_types": PEXT_DATA_TYPES},
}
BROWSER_DATA = {
    "4.1": {"reference_genome": "GRCh38"},
    "4.1.1": {"reference_genome": "GRCh38"},
}
SUPPORTED_DATASETS = {
    "variant": {"resource": "public_release", "versions": VARIANT_DATA},
    "coverage": {"resource": "coverage", "versions": COVERAGE_DATA},
    "all_sites_an": {"resource": "all_sites_an", "versions": ALL_SITES_AN_DATA},
    "constraint": {"resource": "constraint", "versions": CONSTRAINT_DATA},
    "liftover": {"resource": "liftover", "versions": LIFTOVER_DATA},
    "pext": {"resource": "pext", "versions": PEXT_DATA},
    "browser": {"resource": "browser_variant", "versions": BROWSER_DATA},
}
SUPPORTED_REFERENCE_DATA = {
    "vep": {
        "resource": "vep_context",
        "versions": {
            "85": {"reference_genome": "GRCh37"},
            "105": {"reference_genome": "GRCh38"},
            "115": {"reference_genome": "GRCh38"},
        },
    },
    "gencode": {
        "resource": "gencode",
        "versions": {
            "v19": {"reference_genome": "GRCh37"},
            "v39": {"reference_genome": "GRCh38"},
            "v49": {"reference_genome": "GRCh38"},
        },
    },
    # ClinVar sites, with VEP, as gnomAD hosts them (see annotate_clinvar).
    "clinvar": {
        "resource": "clinvar",
        "versions": {"20250504": {"reference_genome": "GRCh38"}},
    },
}
# GENCODE features that locate a gene's variants (see filter_by_gene_symbol).
GENCODE_FEATURES = ["gene", "CDS", "UTR", "exon"]
# GENCODE rows already read, by GENCODE version and gene symbol, as
# [feature, contig, first, last] (both ends included); see get_gencode_features.
_GENCODE_ROWS: Dict[str, Dict[str, List[list]]] = {}


class GnomADSession:
    """Class to manage the default data type and version for a gnomAD session."""

    def __init__(self) -> None:
        """
        Initialize a gnomAD session.

        The default data type is exomes and the default version is the current exome
        release.

        :return: None.
        """
        self.data_type = "exomes"
        self.version = "4.1.1"
        self.set_default_data()

    def set_default_data(
        self,
        data_type: Optional[str] = None,
        version: Optional[str] = None,
    ) -> None:
        """
        Set default data type and version.

        :param data_type: Data type (exomes, genomes, or joint).
        :param version: gnomAD version.
        :return: None.
        """
        data_type = data_type or self.data_type
        version = version or self.version

        # Validate version.
        if version not in VARIANT_DATA:
            raise ValueError(
                f"Version {version} is not a supported gnomAD version in the Toolbox."
            )

        # Validate data type for the version.
        version_info = VARIANT_DATA[version]
        if data_type not in version_info["data_types"]:
            raise ValueError(f"Version {version} for {data_type} is not available.")

        self.data_type = data_type
        self.version = version
        self.reference_genome = version_info["reference_genome"]
        self.compatible_datasets = version_info["dataset_versions"]


# Global gnomad session object
gnomad_session = GnomADSession()


def _newest_version_with(data_type: str) -> Optional[str]:
    """
    Return the session's version, or the newest one of its build with a data type.

    The joint release is v4.1 while the exome and genome releases are v4.1.1, so
    `data_type="joint"` alone loads v4.1.

    :param data_type: Data type, e.g. "joint".
    :return: Version, or None if no version of the session's build has the data type.
    """
    if data_type in VARIANT_DATA[gnomad_session.version]["data_types"]:
        return gnomad_session.version
    versions = [
        v
        for v, info in VARIANT_DATA.items()
        if info["reference_genome"] == gnomad_session.reference_genome
        and data_type in info["data_types"]
    ]
    if not versions:
        return None
    return max(versions, key=lambda v: tuple(int(x) for x in v.split(".")))


def _get_dataset(
    ht: hl.Table = None,
    dataset: str = "variant",
    data_type: str = None,
    version: str = None,
    use_latest: bool = False,
) -> hl.Table:
    """
    Get gnomAD HT using a Hail Table, specific parameters, or session defaults.

    :param ht: Pre-loaded Hail Table. If provided, other parameters are ignored.
    :param dataset: Dataset type. One of "variant", "all_sites_an", "coverage",
        "gencode", "clinvar". Default is variant.
    :param data_type: Data type (exomes, genomes, or joint). Default is session value.
    :param version: gnomAD version. Default is session value.
    :param use_latest: If True, use the latest version of the dataset when multiple
        versions are available. Applies to VEP and GENCODE for versions starting at gnomAD
        v4.1.1, where setting this to True returns VEP 115 (instead of 105) and GENCODE
        v49 (instead of v39). Default is False (uses default version).
    :return: Hail Table for requested dataset, data type, and version.
    """
    # If a pre-loaded Hail Table is provided, return it directly.
    if ht is not None:
        return ht

    # Validate dataset.
    dataset_info = SUPPORTED_DATASETS.get(dataset) or SUPPORTED_REFERENCE_DATA.get(
        dataset
    )

    if dataset_info is None:
        raise ValueError(
            f"{dataset} is invalid. Choose from:\n"
            f"\tgnomAD datasets:{list(SUPPORTED_DATASETS.keys())}\n"
            f"\treference datasets: {list(SUPPORTED_REFERENCE_DATA.keys())}"
        )

    # If version is not provided, use the session information.
    if dataset == "variant":
        if version is None and data_type:
            version = _newest_version_with(data_type)
        version = version or gnomad_session.version
    else:
        compatible_version = gnomad_session.compatible_datasets.get(dataset)
        # Datasets with one version per data type, e.g. coverage.
        if (
            version is None
            and isinstance(compatible_version, dict)
            and "default" not in compatible_version
        ):
            data_type = data_type or gnomad_session.data_type
            if data_type not in compatible_version:
                raise ValueError(
                    f"{dataset} is not available for {data_type} in gnomAD "
                    f"{gnomad_session.version}. Available data types: "
                    f"{list(compatible_version)}."
                )
            compatible_version = compatible_version[data_type]
        # Handle datasets with default/latest versions.
        has_latest = (
            compatible_version is not None
            and isinstance(compatible_version, dict)
            and "default" in compatible_version
        )
        if use_latest:
            if not has_latest:
                raise ValueError(
                    f"use_latest=True is not supported for {dataset} in gnomAD "
                    f"{gnomad_session.version}. The use_latest option is only available "
                    f"for datasets with multiple versions (e.g., VEP and GENCODE in "
                    f"gnomAD v4.1.1 and later)."
                )
            version = version or compatible_version["latest"]
        elif has_latest:
            version = version or compatible_version["default"]
        elif compatible_version is not None:
            version = version or compatible_version

    # Validate version.
    versions = dataset_info["versions"]
    version_info = versions.get(version)
    if version_info is None:
        version_format = ", ".join(
            f"{v} ({versions[v]['reference_genome']})" for v in versions
        )
        raise ValueError(
            f"Version {version} is not in the supported versions for {dataset}. "
            f"Supported versions: {version_format}"
        )

    # Validate data type.
    data_types = version_info.get("data_types")
    if data_types:
        if data_type is None and gnomad_session.data_type not in data_types:
            raise ValueError(
                f"The {dataset} dataset needs a data_type: one of "
                f"{', '.join(data_types)}."
            )
        data_type = data_type or gnomad_session.data_type
        if data_type and data_type not in data_types:
            raise ValueError(
                f"Version {version} is not available for {data_type} in the {dataset} "
                f"dataset. Available data types: {data_types}."
            )

    # Get the resource for the given build.
    build = version_info["reference_genome"]
    res_build = RESOURCES_BY_BUILD[build]
    res_name = dataset_info["resource"]
    res = getattr(res_build.gnomad, res_name, None) or getattr(
        res_build.reference_data, res_name
    )

    if isinstance(res, Callable):
        res = res(data_type) if data_type else res()

    if isinstance(res, VersionedTableResource):
        res = res.versions[version]

    return res.ht()


def get_gnomad_release(
    dataset: str = "variant",
    data_type: Optional[str] = None,
    version: Optional[str] = None,
    use_latest: bool = False,
) -> hl.Table:
    """
    Get gnomAD HT by dataset, data type, and version.

    Not all combinations of dataset, data type, and version are available and/or
    supported by the toolbox. The table below shows what is supported.

    .. table:: Available versions for each dataset and data type are (as of 2026-1-22)
        :widths: auto

        +--------------+--------------+---------+------------------------------+
        | Genome Build | Dataset      | Version | Data Types                   |
        +==============+==============+=========+==============================+
        | GRCh37       | variant      | 2.1.1   | exomes, genomes              |
        |              +--------------+---------+------------------------------+
        |              | coverage     | 2.1     | exomes, genomes              |
        |              +--------------+---------+------------------------------+
        |              | constraint   | 2.1.1   | N/A                          |
        |              +--------------+---------+------------------------------+
        |              | pext         | v7      | base_level, annotation_level |
        |              +--------------+---------+------------------------------+
        |              | liftover     | 2.1.1   | exomes, genomes              |
        +--------------+--------------+---------+------------------------------+
        | GRCh38       | variant      | 4.1     | joint                        |
        |              +--------------+---------+------------------------------+
        |              | variant      | 4.1.1   | exomes, genomes              |
        |              +--------------+---------+------------------------------+
        |              | all_sites_an | 4.1     | exomes, genomes              |
        |              +--------------+---------+------------------------------+
        |              | browser      | 4.1.1   | N/A                          |
        |              +--------------+---------+------------------------------+
        |              | coverage     | 3.0.1   | genomes                      |
        |              +--------------+---------+------------------------------+
        |              | coverage     | 4.0     | exomes                       |
        |              +--------------+---------+------------------------------+
        |              | constraint   | 4.1.1   | N/A                          |
        |              +--------------+---------+------------------------------+
        |              | constraint   | 4.1.2   | N/A                          |
        |              +--------------+---------+------------------------------+
        |              | pext         | v10     | base_level, annotation_level |
        +--------------+--------------+---------+------------------------------+

    :param dataset: Dataset type. One of "variant", "coverage", "all_sites_an",
        "constraint", "liftover", "pext", "browser". Default is "variant".
    :param data_type: Data type. One of "exomes", "genomes", "joint" for all datasets
        except "pext" where it is one of "base_level", "annotation_level". Default is
        the current session data type.
    :param version: gnomAD dataset version. Default is the current session version.
    :param use_latest: If True, use the latest version of a reference dataset when
        multiple versions are available. Supported for VEP and GENCODE in gnomAD
        v4.1.1 and later, where setting this to True returns VEP 115 (instead of 105)
        and GENCODE v49 (instead of v39). Default is False (uses default version).
    :return: Hail Table for requested dataset, data type, and version.
    """
    return _get_dataset(
        dataset=dataset, data_type=data_type, version=version, use_latest=use_latest
    )


def get_compatible_dataset_versions(
    dataset: str,
    variant_version: Optional[str] = None,
    data_type: Optional[str] = None,
    use_latest: bool = False,
) -> Union[str, dict]:
    """
    Get the compatible version of another datasets for a given gnomAD variant data version.

    :param dataset: Dataset to get the compatible version for.
    :param variant_version: Optional gnomAD variant data version. If not provided, the
        current session version is used.
    :param data_type: Optional data type for the dataset if applicable.
    :param use_latest: If True and the dataset has default/latest versions, return the
        latest version. Supported for VEP and GENCODE in gnomAD v4.1.1 and later,
        where setting this to True returns VEP 115 (instead of 105) and GENCODE v49
        (instead of v39). Default is False (returns default version).
    :return: Compatible version of the dataset for the given variant version.
    """
    # Get the dictionary of compatible versions for the given variant version or
    # the current session version.
    variant_version = variant_version or gnomad_session.version
    if variant_version in VARIANT_DATA:
        versions = VARIANT_DATA[variant_version]["dataset_versions"]
    else:
        raise ValueError(
            f"Version {variant_version} is not a supported gnomAD version in the "
            f"Toolbox. Supported versions: {list(VARIANT_DATA.keys())}"
        )

    # Validate dataset.
    if dataset not in versions:
        raise ValueError(
            f"{dataset} is not available for {variant_version}."
            f"Available datasets: {list(versions.keys())}"
        )

    dataset_version = versions[dataset]

    # Handle datasets with default/latest versions.
    has_latest = isinstance(dataset_version, dict) and "default" in dataset_version
    if use_latest:
        if not has_latest:
            raise ValueError(
                f"use_latest=True is not supported for {dataset} in gnomAD "
                f"{variant_version}. The use_latest option is only available for "
                f"datasets with multiple versions (e.g., VEP and GENCODE in gnomAD "
                f"v4.1.1 and later)."
            )
        return dataset_version["latest"]

    if has_latest:
        return dataset_version["default"]

    # If the dataset has multiple data types and a data type is provided, return the
    # version for the data type.
    if data_type and isinstance(dataset_version, dict):
        if data_type not in dataset_version:
            raise ValueError(
                f"{data_type} is not available for {variant_version} {dataset}. "
                f"Available data types: {list(dataset_version.keys())}"
            )
        return dataset_version[data_type]

    return dataset_version


def cache_dir() -> str:
    """
    Return the directory for the toolbox's local caches, Hail's temporary files and log.

    :return: ``$GNOMAD_TOOLBOX_CACHE_DIR``, or ``~/.cache/gnomad-toolbox``.
    """
    path = os.environ.get("GNOMAD_TOOLBOX_CACHE_DIR") or os.path.join(
        os.path.expanduser("~"), ".cache", "gnomad-toolbox"
    )
    os.makedirs(path, exist_ok=True)
    return path


def _closed_range(interval: hl.Interval) -> Tuple[int, int]:
    """
    Return the first and last position an interval of loci contains.

    :param interval: Interval of loci.
    :return: First and last position.
    """
    first = interval.start.position + (0 if interval.includes_start else 1)
    last = interval.end.position - (0 if interval.includes_end else 1)
    return first, last


def _require_fields(ht: hl.Table, function: str, fields: List[str]) -> None:
    """
    Raise a clear error if a table lacks the top-level row fields a function needs.

    :param ht: Table passed to the function.
    :param function: Name of the function, for the message.
    :param fields: Row fields the function reads.
    :return: None.
    :raises ValueError: If a field is missing.
    """
    missing = [f for f in fields if f not in ht.row]
    if missing:
        hint = (
            " The joint table keeps them in its joint, exomes, and genomes structs; "
            'use data_type="exomes" or "genomes".'
            if "joint" in ht.row
            else ""
        )
        raise ValueError(
            f"{function} needs the row field(s) {', '.join(missing)}, which this "
            f"table does not have.{hint}"
        )


def _read_json(path: str) -> Dict[str, list]:
    """
    Read a JSON cache file.

    :param path: File path.
    :return: Its contents, or an empty dict if it is missing or unreadable.
    """
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def _write_json(path: str, data: Dict[str, list]) -> None:
    """
    Write a JSON cache file in one step, so readers never see half of it.

    A cache that cannot be written is skipped: it only saves time.

    :param path: File path.
    :param data: Contents.
    :return: None.
    """
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(data, f)
        os.replace(tmp, path)
    except OSError:
        pass


def _local_session() -> bool:
    """
    Return whether Hail runs Spark on this machine, so its writes reach this disk.

    :return: True for a local Spark session; False on a cluster (e.g. Dataproc, whose
        paths without a scheme are on HDFS) or another backend (e.g.
        Query-on-Batch).
    """
    try:
        return hl.spark_context().master.startswith("local")
    except NotImplementedError:
        return False


def _read_cached_table(name: str, make: Callable[[], hl.Table]) -> hl.Table:
    """
    Read a Table kept in the local cache, writing it there first if it is missing.

    This is for small Tables made from release Tables, which never change: the first
    call writes the Table from `make` to `name` under :func:`cache_dir`, and later
    calls read that local copy. The Table is written to a temporary path and then
    renamed, so a write that stops partway is never read. If the cache cannot be
    written, or Hail does not run on this machine (e.g. on a cluster), the Table from
    `make` is returned instead.

    :param name: Path of the Table under the cache directory, e.g.
        "constraint/4.1.2.genes.ht".
    :param make: Function that returns the Table to keep.
    :return: The cached Table.
    """
    if not _local_session():
        return make()
    path = os.path.join(cache_dir(), name)
    done = os.path.join(path, "_SUCCESS")
    if not os.path.exists(done):
        ht = make()
        # A name of its own, as other threads or processes may write the Table too.
        tmp = f"{path}.{uuid.uuid4().hex}.tmp"
        try:
            os.makedirs(os.path.dirname(path), exist_ok=True)
            # One partition per core, instead of one per release Table partition,
            # so reading the copy opens a few files.
            ht.naive_coalesce(os.cpu_count() or 1).write(tmp)
            os.replace(tmp, path)
        except OSError:
            # Another thread or process may have written the Table first.
            shutil.rmtree(tmp, ignore_errors=True)
            if not os.path.exists(done):
                return ht
    return hl.read_table(path)


def get_gencode_features(
    genes: Union[str, List[str]],
    version: Optional[str] = None,
    use_latest: bool = False,
) -> List[hl.Struct]:
    """
    Get the GENCODE gene, CDS, UTR, and exon rows of genes, reading GENCODE only once.

    Finding a gene in the GENCODE Table (about 3 million rows) takes seconds, so the
    rows found are kept for each GENCODE version, in memory and in
    ``gencode/<version>.json`` under :func:`cache_dir`. The first request for a gene
    reads GENCODE once for all the requested genes not yet kept; later requests read
    nothing. Genes with no rows are kept too, so they are not looked up again. A
    GENCODE version never changes, so the cache never needs refreshing.

    Gene symbols are matched in any case ("c1orf112" finds C1orf112), and the rows
    give each gene's GENCODE symbol.

    :param genes: GENCODE gene symbol, or a list of them.
    :param version: Optional GENCODE version, e.g. "v39". Default is the version
        paired with the session's gnomAD version.
    :param use_latest: If True and `version` is not given, use the latest GENCODE
        version paired with the session's gnomAD version (e.g. v49 instead of v39 for
        gnomAD v4.1.1). Default is False.
    :return: Rows with 'gene', 'feature', and 'interval' (both ends included).
    """
    symbols = sorted(
        {g.upper() for g in ([genes] if isinstance(genes, str) else genes)}
    )
    version = version or get_compatible_dataset_versions(
        "gencode", use_latest=use_latest
    )
    versions = SUPPORTED_REFERENCE_DATA["gencode"]["versions"]
    if version not in versions:
        raise ValueError(
            f"GENCODE version {version} is not supported. Supported versions: "
            f"{', '.join(versions)}"
        )
    build = versions[version]["reference_genome"]

    path = os.path.join(cache_dir(), "gencode", f"{version}.json")
    kept = _GENCODE_ROWS.get(version)
    if kept is None:
        # Each row is [symbol, feature, contig, first, last]; other rows are from an
        # older cache and are read again.
        kept = _GENCODE_ROWS[version] = {
            g: rows
            for g, rows in _read_json(path).items()
            if all(len(r) == 5 for r in rows)
        }
    missing = [g for g in symbols if g not in kept]
    if missing:
        ht = _get_dataset(dataset="gencode", version=version)
        ht = ht.filter(
            hl.literal(set(GENCODE_FEATURES)).contains(ht.feature)
            & hl.literal(set(missing)).contains(ht.gene_name.upper())
        )
        found: Dict[str, List[list]] = {g: [] for g in missing}
        for row in ht.select(gene=ht.gene_name, feature=ht.feature).collect():
            first, last = _closed_range(row.interval)
            found[row.gene.upper()].append(
                [row.gene, row.feature, row.interval.start.contig, first, last]
            )
        kept.update(found)
        # Add only the rows just read to the file, which may also have genes another
        # process added since it was read.
        _write_json(path, {**_read_json(path), **found})

    return [
        hl.Struct(
            gene=name,
            feature=feature,
            interval=hl.Interval(
                hl.Locus(contig, first, build),
                hl.Locus(contig, last, build),
                includes_end=True,
            ),
        )
        for gene in symbols
        for name, feature, contig, first, last in kept[gene]
    ]
