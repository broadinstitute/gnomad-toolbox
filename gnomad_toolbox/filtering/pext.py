"""Functions to filter the gnomAD pext HTs."""

from typing import Optional

import hail as hl

from gnomad_toolbox.filtering.variant import get_single_variant


def get_pext_for_variant(
    variant: Optional[str] = None,
    contig: Optional[str] = None,
    position: Optional[int] = None,
    ref: Optional[str] = None,
    alt: Optional[str] = None,
    **kwargs,
) -> hl.Table:
    """
    Get annotation-level pext score for a single variant from the gnomAD HT.

    .. note::

        The annotation-level pext score only sums the expression of transcripts on which a variant has a given annotation.
        For more information, please see https://gnomad.broadinstitute.org/help/pext.

    :param variant: Variant string in the format "chr12-235245-A-C" or
        "chr12:235245:A:C". If provided, `contig`, `position`, `ref`, and `alt` are
        ignored.
    :param contig: Chromosome of the variant. Required if `variant` is not provided.
    :param position: Variant position. Required if `variant` is not provided.
    :param ref: Reference allele. Required if `variant` is not provided.
    :param alt: Alternate allele. Required if `variant` is not provided.
    :param kwargs: Additional arguments to pass to `_get_dataset`. `data_type` can
        only be "annotation_level": the base-level Table has no alleles.
    :return: Table with the variant's rows (one per gene and annotation).
    """
    data_type = kwargs.pop("data_type", "annotation_level")
    if data_type != "annotation_level":
        raise ValueError(
            "get_pext_for_variant reads the annotation-level pext Table. For "
            'base-level pext, filter get_gnomad_release("pext", data_type='
            '"base_level") by locus.'
        )
    return get_single_variant(
        variant=variant,
        contig=contig,
        position=position,
        ref=ref,
        alt=alt,
        dataset="pext",
        data_type=data_type,
        **kwargs,
    )
