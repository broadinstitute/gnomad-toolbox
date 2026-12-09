"""
The Hail code-writing questions and their offline grader (evals/hail_grade.py).

Every reference solution must pass, the usual mistakes must fail, and other correct
ways of writing the code must pass, so that the grade reflects what the code computes.
"""

import json
import math
import os
import subprocess
import sys

import pytest

hl = pytest.importorskip("hail")

from evals.hail_grade import (  # noqa: E402
    HailRuntimeError,
    _stand_in_hail,
    build_row,
    evaluate,
    extract_code,
    grade_code,
    grade_reply,
    init_hail,
    load_hail_questions,
)

QUESTIONS = {q["id"]: q for q in load_hail_questions()}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAN = hl.float64(math.nan)
NA = hl.missing(hl.tfloat64)

# (question, code, expected status, text expected in the detail)
MISTAKES = [
    (
        "h1_exome_afr_af",
        "t = ht.annotate(afr_af=ht.freq[ht.freq_index_dict['afr-adj']].AF)\n"
        "result = t.filter(t.afr_af > 0.01)",
        "wrong",
        "'afr-adj' not found",
    ),
    (
        "h1_exome_afr_af",
        "t = ht.annotate(afr_af=ht.freq[8].AF)\nresult = t.filter(t.afr_af > 0.01)",
        "wrong",
        "expected",
    ),
    (
        "h1_exome_afr_af",
        "t = ht.annotate(afr_af=ht.grpmax.gnomad.AF)\nresult = t.filter(t.afr_af > 0.01)",
        "wrong",
        "expected",
    ),
    ("h1_exome_afr_af", "result = ht.annotate(afr_af=ht.popmax.AF)", "error", "grpmax"),
    (
        "h2_exome_nfe_xx",
        "f = ht.freq[ht.freq_index_dict['nfe_female_adj']]\n"
        "result = ht.annotate(nfe_xx_ac=f.AC, nfe_xx_an=f.AN)",
        "wrong",
        "not found",
    ),
    (
        "h2_exome_nfe_xx",
        "f = ht.freq[ht.freq_index_dict['nfe-XX-adj']]\n"
        "result = ht.annotate(nfe_xx_ac=f.AC, nfe_xx_an=f.AN)",
        "wrong",
        "not found",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter((hl.len(ht.filters) == 0) & (ht.fafmax.faf95_max < 0.001))",
        "error",
        "faf95_max",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter((hl.len(ht.filters) == 0) & (ht.grpmax.gnomad.AF < 0.001))",
        "wrong",
        "grpmax AF 0.002",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter((hl.len(ht.filters) == 0)"
        " & (ht.fafmax.non_ukb.faf95_max < 0.001))",
        "wrong",
        "outside UKB",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter((hl.len(ht.filters) == 0)"
        " & (ht.faf[ht.faf_index_dict['adj']].faf95 < 0.001))",
        "wrong",
        "overall FAF",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter((hl.len(ht.filters) == 0)"
        " & (ht.fafmax.gnomad.faf99_max < 0.001))",
        "wrong",
        "FAF99",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter(ht.fafmax.gnomad.faf95_max < 0.001)",
        "wrong",
        "AS_VQSR",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter(hl.len(ht.filters) == 0)"
        ".filter(ht.fafmax.gnomad.faf95_max < 0.001)",
        "error",
        "source mismatch",
    ),
    (
        "h4_genome_grpmax_faf",
        "result = ht.annotate(faf95_grpmax=ht.fafmax.gnomad.faf95_max,"
        " faf95_grpmax_gen_anc=ht.fafmax.gnomad.faf95_max_gen_anc)",
        "error",
        "gnomad",
    ),
    (
        "h4_genome_grpmax_faf",
        "result = ht.annotate(faf95_grpmax=ht.faf[ht.faf_index_dict['adj']].faf95,"
        " faf95_grpmax_gen_anc=ht.grpmax.gen_anc)",
        "wrong",
        "faf95_grpmax",
    ),
    (
        # Key order reversed ('adj_afr'); .get() hides it, so every value is missing.
        "h4_genome_grpmax_faf",
        "groups = ['afr', 'amr', 'eas', 'nfe', 'sas']\n"
        "f = hl.array([ht.faf[ht.faf_index_dict.get('adj_' + g)].faf95"
        " for g in groups]).filter(hl.is_defined)\n"
        "result = ht.annotate(faf95_grpmax=hl.max(f),"
        " faf95_grpmax_gen_anc=hl.missing(hl.tstr))",
        "wrong",
        "faf95_grpmax",
    ),
    (
        "h5_exome_hc_plof_mane",
        "tc = ht.vep.transcript_consequences\n"
        "result = ht.filter(tc.any(lambda t: t.lof == 'HC')"
        " & tc.any(lambda t: hl.is_defined(t.mane_select)))",
        "wrong",
        "canonical non-MANE",
    ),
    (
        "h5_exome_hc_plof_mane",
        "result = ht.filter(ht.vep.transcript_consequences.any("
        "lambda t: (t.lof == 'HC') & (t.canonical == 1)))",
        "wrong",
        "canonical non-MANE",
    ),
    (
        "h5_exome_hc_plof_mane",
        "result = ht.filter(ht.vep115.transcript_consequences.any("
        "lambda t: (t.lof == 'HC') & hl.is_defined(t.mane_select)))",
        "wrong",
        "VEP 115",
    ),
    (
        "h5_exome_hc_plof_mane",
        "result = ht.filter(ht.vep.transcript_consequences.any("
        "lambda t: (t.lof == 'HC') & (t.mane_select == 1)))",
        "error",
        "TypeError",
    ),
    (
        "h6_joint_af_exome_pass",
        "result = ht.annotate(joint_af=ht.freq[0].AF,"
        " exomes_pass=hl.len(ht.exomes.filters) == 0)",
        "error",
        "freq",
    ),
    (
        "h6_joint_af_exome_pass",
        "result = ht.annotate(joint_af=ht.joint.freq[0].AF,"
        " exomes_pass=hl.len(ht.joint.filters) == 0)",
        "error",
        "filters",
    ),
    (
        "h6_joint_af_exome_pass",
        "result = ht.annotate(joint_af=ht.joint.freq[0].AF,"
        " exomes_pass=hl.len(ht.genomes.filters) == 0)",
        "wrong",
        "exomes_pass",
    ),
    (
        "h7_joint_cmh",
        "result = ht.filter(ht.freq_comparison_stats.stat_union.p_value < 1e-4)",
        "wrong",
        "expected",
    ),
    (
        "h7_joint_cmh",
        "result = ht.filter("
        "ht.joint.freq_comparison_stats.cochran_mantel_haenszel_test.p_value < 1e-4)",
        "error",
        "freq_comparison_stats",
    ),
    (
        "h8_exome_region_flags",
        "f = ht.region_flags\nresult = ht.filter(f.lcr | f.segdup | f.fail_interval_qc)",
        "wrong",
        "no flags",
    ),
    (
        "h8_exome_region_flags",
        "f = ht.region_flags\nresult = ht.filter(~f.lcr & ~f.segdup)",
        "wrong",
        "fail_interval_qc",
    ),
    ("h8_exome_region_flags", "result = ht.filter(~ht.lcr)", "error", "lcr"),
    (
        "h9_exome_in_silico",
        "result = ht.filter(ht.in_silico_predictors.spliceai >= 0.5)",
        "error",
        "spliceai",
    ),
    (
        "h9_exome_in_silico",
        "p = ht.in_silico_predictors\n"
        "result = ht.filter((p.revel_max >= 0.75) & (p.spliceai_ds_max >= 0.5))",
        "wrong",
        "expected",
    ),
    (
        # hl.case with a missing REVEL gives a missing condition, so Hail drops the row.
        "h9_exome_in_silico",
        "p = ht.in_silico_predictors\n"
        "result = ht.filter(hl.case().when(p.revel_max >= 0.75, True)"
        ".when(p.spliceai_ds_max >= 0.5, True).default(False))",
        "wrong",
        "REVEL missing, SpliceAI 0.7",
    ),
    (
        # faf indexed with freq_index_dict: afr_adj is 2 there, which is amr in faf.
        "h10_exome_afr_faf",
        "result = ht.annotate(afr_faf95=ht.faf[ht.freq_index_dict['afr_adj']].faf95)",
        "wrong",
        "afr_faf95 = 0.0001, expected 0.02",
    ),
    (
        "h10_exome_afr_faf",
        "result = ht.annotate(afr_faf95=ht.freq[ht.freq_index_dict['afr_adj']].AF)",
        "wrong",
        "afr_faf95 = None",
    ),
    (
        "h10_exome_afr_faf",
        "result = ht.annotate(afr_faf95=ht.fafmax.gnomad.faf95_max)",
        "wrong",
        "afr_faf95 = 0.03, expected 0.0002",
    ),
    (
        # The exome index dict used for the joint struct (index 2 is nfe in joint).
        "h11_joint_afr_af",
        "i = ht.exomes_globals.freq_index_dict['afr_adj']\n"
        "result = ht.annotate(joint_afr_af=ht.joint.freq[i].AF,"
        " exomes_afr_af=ht.exomes.freq[i].AF)",
        "wrong",
        "joint_afr_af = 0.001, expected 0.03",
    ),
    (
        "h11_joint_afr_af",
        "i = ht.joint_globals.freq_index_dict['afr_adj']\n"
        "result = ht.annotate(joint_afr_af=ht.joint.freq[i].AF,"
        " exomes_afr_af=ht.exomes.freq[i].AF)",
        "wrong",
        "exomes_afr_af = 0.001, expected 0.04",
    ),
    (
        "h11_joint_afr_af",
        "i = ht.freq_index_dict['afr_adj']\n"
        "result = ht.annotate(joint_afr_af=ht.joint.freq[i].AF,"
        " exomes_afr_af=ht.exomes.freq[i].AF)",
        "error",
        "freq_index_dict",
    ),
    (
        # The default VEP 105 annotations (GENCODE v39), not vep115.
        "h12_exome_hc_mane_gencode49",
        "result = ht.filter(ht.vep.transcript_consequences.any("
        "lambda t: (t.lof == 'HC') & hl.is_defined(t.mane_select)))",
        "wrong",
        "HC in MANE Select in VEP 115 only: expected kept",
    ),
    (
        "h12_exome_hc_mane_gencode49",
        "c = ht.vep115.transcript_consequences\n"
        "result = ht.filter(c.any(lambda t: t.lof == 'HC')"
        " & c.any(lambda t: hl.is_defined(t.mane_select)))",
        "wrong",
        "LC in MANE Select: expected dropped",
    ),
    (
        # No PAR check: XY AC is not a hemizygote count on autosomes or in PARs.
        "h13_exome_hemizygotes",
        "result = ht.annotate("
        "hemizygote_count=ht.freq[ht.freq_index_dict['XY_adj']].AC)",
        "wrong",
        "autosome (chr1), XY AC 4: hemizygote_count = 4, expected 0",
    ),
    (
        "h13_exome_hemizygotes",
        "xy = ht.freq[ht.freq_index_dict['XY_adj']]\n"
        "result = ht.annotate(hemizygote_count="
        "hl.if_else(ht.locus.contig == 'chrX', xy.AC, 0))",
        "wrong",
        "chrX PAR1, XY AC 2: hemizygote_count = 2, expected 0",
    ),
    (
        # chrY non-PAR genotypes in XY individuals are hemizygous too.
        "h13_exome_hemizygotes",
        "xy = ht.freq[ht.freq_index_dict['XY_adj']]\n"
        "result = ht.annotate(hemizygote_count="
        "hl.if_else(ht.locus.in_x_nonpar(), xy.AC, 0))",
        "wrong",
        "chrY non-PAR, XY AC 2: hemizygote_count = 0, expected 2",
    ),
    (
        "h13_exome_hemizygotes",
        "result = ht.annotate(hemizygote_count="
        "ht.freq[ht.freq_index_dict['XY_adj']].homozygote_count)",
        "wrong",
        "hemizygote_count = 0, expected 3",
    ),
    (
        "h13_exome_hemizygotes",
        "result = ht.annotate(hemizygote_count=ht.hemizygote_count)",
        "error",
        "hemizygote_count",
    ),
    (
        "h14_exome_non_ukb_faf",
        "result = ht.filter((hl.len(ht.filters) == 0)"
        " & (ht.fafmax.gnomad.faf95_max < 0.001))",
        "wrong",
        "non-UKB 0.0018: expected dropped",
    ),
    (
        "h14_exome_non_ukb_faf",
        "result = ht.filter((hl.len(ht.filters) == 0)"
        " & (ht.fafmax.faf95_max < 0.001))",
        "error",
        "faf95_max",
    ),
    (
        # AF, not FAF.
        "h14_exome_non_ukb_faf",
        "result = ht.filter((hl.len(ht.filters) == 0)"
        " & (ht.grpmax.non_ukb.AF < 0.001))",
        "wrong",
        "non-UKB AF 0.0015): expected kept",
    ),
    (
        "h14_exome_non_ukb_faf",
        "result = ht.filter(ht.fafmax.non_ukb.faf95_max < 0.001)",
        "wrong",
        "AS_VQSR; non-UKB FAF95 0.0005: expected dropped",
    ),
]

# Other correct ways to write the code.
EQUIVALENT = [
    (
        "h1_exome_afr_af",
        "t = ht.annotate(afr_af=ht.freq[2].AF)\nresult = t.filter(t.afr_af > 0.01)",
    ),
    (
        "h1_exome_afr_af",
        "afr = ht.freq[ht.freq_index_dict.get('afr_adj')]\n"
        "t = ht.annotate(afr_af=afr.AC / afr.AN)\nresult = t.filter(t.afr_af > 0.01)",
    ),
    (
        "h1_exome_afr_af",
        "i = hl.enumerate(ht.freq_meta).find(lambda x: (x[1].get('gen_anc') == 'afr')"
        " & (x[1].get('group') == 'adj') & (hl.len(x[1]) == 2))[0]\n"
        "t = ht.annotate(afr_af=ht.freq[i].AF)\nresult = t.filter(t.afr_af > 0.01)",
    ),
    (
        "h1_exome_afr_af",
        "i = hl.eval(ht.freq_index_dict['afr_adj'])\n"
        "t = ht.annotate(afr_af=ht.freq[i].AF)\nresult = t.filter(t.afr_af > 0.01)",
    ),
    (
        "h3_exome_pass_rare_faf",
        "t = ht.filter(ht.filters.length() == 0)\n"
        "result = t.filter(t.fafmax.gnomad.faf95_max < 1e-3)",
    ),
    (
        "h3_exome_pass_rare_faf",
        "result = ht.filter((ht.filters == hl.empty_set(hl.tstr))"
        " & (ht.fafmax.gnomad.faf95_max < 0.001))",
    ),
    (
        # Roundabout but correct: max FAF95 over the exome FAF groups.
        "h3_exome_pass_rare_faf",
        "groups = ['afr', 'amr', 'eas', 'mid', 'nfe', 'sas']\n"
        "f = hl.max(hl.array([ht.faf[ht.faf_index_dict[g + '_adj']].faf95"
        " for g in groups]))\n"
        "result = ht.filter((hl.len(ht.filters) == 0) & (f < 0.001))",
    ),
    (
        # Roundabout but correct: sort the genome FAF groups by FAF95.
        "h4_genome_grpmax_faf",
        "groups = ['afr', 'amr', 'eas', 'nfe', 'sas']\n"
        "top = hl.sorted(hl.array([hl.struct(f=ht.faf[ht.faf_index_dict[g + '_adj']]"
        ".faf95, g=g) for g in groups]), key=lambda x: x.f, reverse=True)[0]\n"
        "result = ht.annotate(faf95_grpmax=top.f, faf95_grpmax_gen_anc=top.g)",
    ),
    (
        # Roundabout but correct: hl.argmax over the genome FAF groups.
        "h4_genome_grpmax_faf",
        "groups = ['afr', 'amr', 'eas', 'nfe', 'sas']\n"
        "f = hl.array([hl.or_else(ht.faf[ht.faf_index_dict[g + '_adj']].faf95, -1.0)"
        " for g in groups])\n"
        "i = hl.argmax(f)\n"
        "result = ht.annotate(faf95_grpmax=hl.or_missing(f[i] >= 0, f[i]),"
        " faf95_grpmax_gen_anc=hl.or_missing(f[i] >= 0, hl.array(groups)[i]))",
    ),
    (
        # Roundabout but correct: joint AF from exome + genome adj counts.
        "h6_joint_af_exome_pass",
        "ex, ge = ht.exomes.freq[0], ht.genomes.freq[0]\n"
        "ac = hl.or_else(ex.AC, 0) + hl.or_else(ge.AC, 0)\n"
        "an = hl.or_else(ex.AN, 0) + hl.or_else(ge.AN, 0)\n"
        "result = ht.annotate(joint_af=ac / an,"
        " exomes_pass=hl.len(ht.exomes.filters) == 0)",
    ),
    (
        "h5_exome_hc_plof_mane",
        "t = ht.annotate(tc=ht.vep.transcript_consequences).explode('tc')\n"
        "t = t.filter((t.tc.lof == 'HC') & hl.is_defined(t.tc.mane_select))\n"
        "result = t.drop('tc').distinct()",
    ),
    (
        "h5_exome_hc_plof_mane",
        "result = ht.filter(hl.any(lambda t: (t.lof == 'HC')"
        " & hl.is_defined(t.mane_select), ht.vep.transcript_consequences))",
    ),
    (
        "h5_exome_hc_plof_mane",
        "from gnomad.utils.vep import filter_vep_transcript_csqs\n"
        "result = filter_vep_transcript_csqs(ht, synonymous=False, canonical=False,"
        " mane_select=True, loftee_labels=['HC'])",
    ),
    (
        "h6_joint_af_exome_pass",
        "result = ht.annotate(joint_af=ht.joint.freq[0].AF,"
        " exomes_pass=hl.or_else(hl.len(ht.exomes.filters) == 0, False))",
    ),
    (
        "h8_exome_region_flags",
        "f = ht.region_flags\nresult = ht.filter(~f.lcr & ~f.segdup & ~f.fail_interval_qc)",
    ),
    (
        # Also checks filters, which is harmless: filters is never missing.
        "h8_exome_region_flags",
        "f = ht.region_flags\nresult = ht.filter(~(f.lcr | f.segdup | f.fail_interval_qc"
        " | ht.filters.contains('LCR')))",
    ),
    (
        "h9_exome_in_silico",
        "p = ht.in_silico_predictors\nresult = ht.filter("
        "(hl.or_else(p.revel_max, 0) >= 0.75) | (hl.or_else(p.spliceai_ds_max, 0) >= 0.5))",
    ),
    ("h10_exome_afr_faf", "result = ht.annotate(afr_faf95=ht.faf[1].faf95)"),
    (
        "h10_exome_afr_faf",
        "i = hl.enumerate(ht.faf_meta).find(lambda x: (x[1].get('gen_anc') == 'afr')"
        " & (x[1].get('group') == 'adj') & (hl.len(x[1]) == 2))[0]\n"
        "result = ht.annotate(afr_faf95=ht.faf[i].faf95)",
    ),
    (
        "h10_exome_afr_faf",
        "i = hl.eval(ht.faf_index_dict['afr_adj'])\n"
        "result = ht.annotate(afr_faf95=ht.faf[i].faf95)",
    ),
    (
        "h11_joint_afr_af",
        "result = ht.annotate(joint_afr_af=ht.joint.freq[8].AF,"
        " exomes_afr_af=ht.exomes.freq[2].AF)",
    ),
    (
        # Roundabout but correct: joint afr AF from exome + genome afr counts.
        "h11_joint_afr_af",
        "e = ht.exomes.freq[ht.exomes_globals.freq_index_dict['afr_adj']]\n"
        "g = ht.genomes.freq[ht.genomes_globals.freq_index_dict['afr_adj']]\n"
        "result = ht.annotate(joint_afr_af=(e.AC + g.AC) / (e.AN + g.AN),"
        " exomes_afr_af=e.AF)",
    ),
    (
        "h12_exome_hc_mane_gencode49",
        "result = ht.filter(hl.any(lambda t: (t.lof == 'HC')"
        " & hl.is_defined(t.mane_select), ht.vep115.transcript_consequences))",
    ),
    (
        "h12_exome_hc_mane_gencode49",
        "t = ht.annotate(tc=ht.vep115.transcript_consequences).explode('tc')\n"
        "t = t.filter((t.tc.lof == 'HC') & hl.is_defined(t.tc.mane_select))\n"
        "result = t.drop('tc').distinct()",
    ),
    (
        "h13_exome_hemizygotes",
        "xy = ht.freq[ht.freq_index_dict['XY_adj']]\n"
        "result = ht.annotate(hemizygote_count=hl.if_else("
        "ht.locus.in_x_nonpar() | ht.locus.in_y_nonpar(), hl.or_else(xy.AC, 0), 0))",
    ),
    (
        "h13_exome_hemizygotes",
        "i = hl.enumerate(ht.freq_meta).find(lambda x: (x[1].get('sex') == 'XY')"
        " & (x[1].get('group') == 'adj') & (hl.len(x[1]) == 2))[0]\n"
        "result = ht.annotate(hemizygote_count=hl.if_else("
        "ht.locus.in_autosome() | ht.locus.in_x_par() | ht.locus.in_y_par(),"
        " 0, ht.freq[i].AC))",
    ),
    (
        # Roundabout but correct: max over the non-UKB FAF groups.
        "h14_exome_non_ukb_faf",
        "groups = ['afr', 'amr', 'eas', 'mid', 'nfe', 'sas']\n"
        "f = hl.max(hl.array([ht.faf[ht.faf_index_dict[f'non_ukb_{g}_adj']].faf95"
        " for g in groups]))\n"
        "result = ht.filter((hl.len(ht.filters) == 0) & (f < 0.001))",
    ),
]


@pytest.mark.parametrize("qid", sorted(QUESTIONS))
def test_reference_solution_passes(qid) -> None:
    """Each question's reference solution passes all of its cases."""
    grade = grade_code(QUESTIONS[qid], QUESTIONS[qid]["reference"])
    assert grade["correct"], grade["detail"]


@pytest.mark.parametrize("qid,code,status,text", MISTAKES)
def test_mistake_fails(qid, code, status, text) -> None:
    """Common mistakes fail, with a detail that names the problem."""
    grade = grade_code(QUESTIONS[qid], code)
    assert not grade["correct"]
    assert grade["status"] == status, grade["detail"]
    assert text in grade["detail"], grade["detail"]


@pytest.mark.parametrize("qid,code", EQUIVALENT)
def test_equivalent_code_passes(qid, code) -> None:
    """Correct code written another way also passes."""
    grade = grade_code(QUESTIONS[qid], code)
    assert grade["correct"], grade["detail"]


@pytest.mark.parametrize(
    "expr,expected",
    [
        (lambda: hl.max(hl.literal([1.0, None, 3.0])), 3.0),
        (lambda: hl.max(hl.literal([1.0, None]), filter_missing=False), None),
        (lambda: hl.max(hl.empty_array(hl.tfloat64)), None),
        (lambda: hl.max(hl.missing(hl.tfloat64), 2.0), 2.0),
        (lambda: hl.min(1, hl.missing(hl.tint32), filter_missing=False), None),
        (lambda: hl.min(hl.literal({3, 1, 2})), 1),
        (lambda: hl.argmax(hl.literal([1.0, None, 3.0, 3.0])), 2),
        (lambda: hl.argmax(hl.literal([3.0, 3.0]), unique=True), None),
        (lambda: hl.argmin(hl.literal([2.0, 1.0])), 1),
        (lambda: hl.argmax(hl.empty_array(hl.tfloat64)), None),
        # NaN cases: values from hl.eval in Hail 0.2.135 on the JVM.
        (lambda: hl.max(hl.array([1.0, NAN, 3.0])), "nan"),
        (lambda: hl.max(2.0, NAN), "nan"),
        (lambda: hl.min(2.0, NAN, filter_missing=False), "nan"),
        (lambda: hl.nanmax(hl.array([1.0, NAN, 3.0])), 3.0),
        (lambda: hl.nanmax(hl.array([1.0, NA, 3.0])), 3.0),
        (lambda: hl.nanmax(hl.array([NAN, NAN])), "nan"),
        (lambda: hl.nanmin(hl.array([NAN, 2.0, 5.0])), 2.0),
        (lambda: hl.nanmax(NAN, 2.0), 2.0),
        (lambda: hl.nanmin(2.0, NAN), 2.0),
        (lambda: hl.nanmax(NA, 2.0, filter_missing=False), None),
    ],
)
def test_min_max_follow_hail(expr, expected) -> None:
    """max/min/argmax/argmin/nanmax/nanmin follow Hail's missing, NaN, empty and tie rules."""
    init_hail()
    got = evaluate(expr()._ir, {})
    assert math.isnan(got) if expected == "nan" else got == expected


@pytest.mark.parametrize(
    "contig,position,region",
    [
        ("chr1", 5, "autosome"),
        ("chrX", 10000, "x_nonpar"),
        ("chrX", 10001, "x_par"),
        ("chrX", 2781479, "x_par"),
        ("chrX", 2781480, "x_nonpar"),
        ("chrX", 155701383, "x_par"),
        ("chrY", 20000000, "y_nonpar"),
        ("chrY", 2781479, "y_par"),
        ("chrM", 5, "mt"),
    ],
)
def test_locus_methods_follow_grch38_pars(contig, position, region) -> None:
    """Locus region methods use the GRCh38 PAR bounds (end exclusive), as in Hail."""
    init_hail()
    locus = hl.literal(hl.Locus(contig, position, "GRCh38"))
    got = {
        name: evaluate(getattr(locus, name)()._ir, {})
        for name in [
            "in_autosome",
            "in_autosome_or_par",
            "in_x_par",
            "in_x_nonpar",
            "in_y_par",
            "in_y_nonpar",
            "in_mito",
        ]
    }
    assert got == {
        "in_autosome": region == "autosome",
        "in_autosome_or_par": region in ("autosome", "x_par", "y_par"),
        "in_x_par": region == "x_par",
        "in_x_nonpar": region == "x_nonpar",
        "in_y_par": region == "y_par",
        "in_y_nonpar": region == "y_nonpar",
        "in_mito": region == "mt",
    }
    assert evaluate(locus.contig._ir, {}) == contig
    assert evaluate(locus.position._ir, {}) == position


def test_every_question_has_a_caught_mistake() -> None:
    """Each question has at least one mistake that the grader catches."""
    assert {m[0] for m in MISTAKES} == set(QUESTIONS)


def test_toolbox_loftee_helper_without_gene() -> None:
    """
    filter_to_high_confidence_loftee() works without a gene symbol.

    It used to pass genes=[None] to filter_vep_transcript_csqs, and
    hl.literal([None]) raises in Hail itself ("heterogeneous arrays").
    """
    code = (
        "from gnomad_toolbox.filtering.vep import filter_to_high_confidence_loftee\n"
        "result = filter_to_high_confidence_loftee(ht=ht, mane_select_only=True)"
    )
    grade = grade_code(QUESTIONS["h5_exome_hc_plof_mane"], code)
    assert grade["correct"], grade["detail"]


def test_extract_code_takes_last_python_block() -> None:
    """The grader uses the last Python block and ignores other languages."""
    reply = "```python\nx = 1\n```\ntext\n```bash\nls\n```\n```py\nresult = ht\n```"
    assert extract_code(reply) == "result = ht\n"
    assert extract_code("no code here") is None
    assert grade_reply(QUESTIONS["h7_joint_cmh"], "no code")["status"] == "no_code"


def test_reads_inits_and_actions_are_tolerated() -> None:
    """hl.init, hl.read_table of a release path, and top-level actions are allowed."""
    q = QUESTIONS["h7_joint_cmh"]
    code = (
        "import hail as hl\nhl.init()\n"
        "ht = hl.read_table('gs://gcp-public-data--gnomad/release/4.1"
        "/ht/joint/gnomad.joint.v4.1.sites.ht')\n"
        "result = ht.filter("
        "ht.freq_comparison_stats.cochran_mantel_haenszel_test.p_value < 1e-4)\n"
        "result.show()\nprint(result.count())\n"
    )
    grade = grade_code(q, code)
    assert grade["correct"], grade["detail"]
    assert grade["read_paths"][0].endswith("gnomad.joint.v4.1.sites.ht")


def test_join_is_ungradable() -> None:
    """A join with a second table is reported for checking by hand, not a crash."""
    code = (
        "ex = hl.read_table('gs://gcp-public-data--gnomad/release/4.1/ht/exomes/"
        "gnomad.exomes.v4.1.sites.ht')\n"
        "result = ht.annotate(joint_af=ht.joint.freq[0].AF,"
        " exomes_pass=hl.len(ex[ht.key].filters) == 0)"
    )
    grade = grade_code(QUESTIONS["h6_joint_af_exome_pass"], code)
    assert grade["status"] == "ungradable", grade["detail"]
    assert "TableLeftJoinRightDistinct" in grade["detail"]


def test_assigned_action_is_an_error() -> None:
    """An action whose value is used cannot run without a JVM."""
    grade = grade_code(QUESTIONS["h7_joint_cmh"], "n = ht.count()\nresult = ht")
    assert grade["status"] == "error"
    assert "needs a JVM" in grade["detail"]


def test_case_specs_are_checked_against_the_schema() -> None:
    """A test case that sets a field missing from the table schema is rejected."""
    with pytest.raises(ValueError, match="lcrr"):
        build_row("exomes", {"region_flags.lcrr": True})


def test_rows_default_to_pass_where_filters_is_never_missing() -> None:
    """Exome and genome rows are PASS unless a case sets filters; other fields are missing."""
    assert build_row("exomes", {})["filters"] == set()
    assert build_row("genomes", {})["filters"] == set()
    assert build_row("exomes", {"filters": ["AC0"]})["filters"] == {"AC0"}
    assert build_row("exomes", {}).get("region_flags") is None
    assert build_row("joint", {}).get("exomes") is None


def test_grader_runs_as_isolated_subprocess() -> None:
    """The runner's entry point: JSON in on stdin, grade out on stdout."""
    q = QUESTIONS["h4_genome_grpmax_faf"]
    payload = json.dumps(
        {"question": q, "reply": f"Here:\n```python\n{q['reference']}```\n"}
    )
    proc = subprocess.run(
        [sys.executable, "-I", os.path.join(ROOT, "evals", "hail_grade.py")],
        input=payload,
        capture_output=True,
        text=True,
        check=True,
        timeout=120,
    )
    grade = json.loads(proc.stdout.strip().splitlines()[-1])
    assert grade["correct"], grade["detail"]


with open(
    os.path.join(ROOT, "evals", "hail_questions_heldout.json"), encoding="utf-8"
) as _f:
    HELDOUT = {q["id"]: q for q in json.load(_f)["questions"]}


@pytest.mark.parametrize("qid", sorted(HELDOUT))
def test_heldout_reference_passes_and_mistakes_fail(qid) -> None:
    """Held-out tasks are gradable: the reference passes and each mistake fails."""
    q = HELDOUT[qid]
    assert q["table"] in ("exomes", "genomes", "joint")
    grade = grade_code(q, q["reference"])
    assert grade["correct"], grade["detail"]
    assert q["mistakes"]
    for mistake in q["mistakes"]:
        assert not grade_code(q, mistake["code"])["correct"], mistake["why"]


def test_heldout_ids_are_distinct() -> None:
    """Held-out tasks do not reuse ids from the tuning set."""
    assert len(HELDOUT) == 17 and not set(HELDOUT) & set(QUESTIONS)


# Expected values are what hl.eval gives in Hail 0.2.135 on the JVM.
@pytest.mark.parametrize(
    "text,expected",
    [
        ("chrX", ("chrX:1", "chrX:156040895", True, True)),
        ("chrX:1M-2M", ("chrX:1000000", "chrX:2000000", True, False)),
        ("(chrX:100-200]", ("chrX:100", "chrX:200", False, True)),
        ("[chrX:100-200]", ("chrX:100", "chrX:200", True, True)),
        ("chr1-chr2", ("chr1:1", "chr2:242193529", True, True)),
        ("chr1:100-chr2:end", ("chr1:100", "chr2:242193529", True, True)),
        ("chrX:start-1.6K", ("chrX:1", "chrX:1600", True, False)),
        ("X", None),
        ("chrX:100", None),
        (" chrX:100-200 ", None),
        ("chrX:0-100", None),
        ("chrX:200-100", None),
    ],
)
def test_locus_intervals_follow_hail(text, expected) -> None:
    """parse_locus_interval gives Hail's interval, or raises where Hail raises."""
    init_hail()
    ir_ = hl.parse_locus_interval(text, reference_genome="GRCh38")._ir
    if expected is None:
        with pytest.raises(HailRuntimeError):
            evaluate(ir_, {})
        return
    iv = evaluate(ir_, {})
    assert (str(iv.start), str(iv.end), iv.includes_start, iv.includes_end) == expected


def test_invalid_missing_covers_bounds_not_syntax() -> None:
    """As in Hail, invalid_missing makes bad bounds missing but bad syntax raises."""
    init_hail()
    for text in ("chrX:0-100", "chrX:200-100"):
        expr = hl.parse_locus_interval(text, "GRCh38", invalid_missing=True)
        assert evaluate(expr._ir, {}) is None
    expr = hl.locus_interval("X", 1, 2, reference_genome="GRCh38", invalid_missing=True)
    assert evaluate(expr._ir, {}) is None
    with pytest.raises(HailRuntimeError):
        expr = hl.parse_locus_interval("X:1-2", "GRCh38", invalid_missing=True)
        evaluate(expr._ir, {})


@pytest.mark.parametrize(
    "text,locus,inside",
    [
        ("chrX:100-200", "chrX:200", False),
        ("[chrX:100-200]", "chrX:200", True),
        ("(chrX:100-200)", "chrX:100", False),
        ("chr1-chr3", "chr2:5", True),
        ("chrX", "chrY:5", False),
    ],
)
def test_interval_contains_follows_hail(text, locus, inside) -> None:
    """IntervalExpression.contains honours the bounds and the contig order."""
    init_hail()
    expr = hl.parse_locus_interval(text, "GRCh38").contains(
        hl.parse_locus(locus, "GRCh38")
    )
    assert evaluate(expr._ir, {}) is inside


def test_parse_variant_follows_hail() -> None:
    """parse_variant splits CHR:POS:REF:ALTS, or raises where Hail raises."""
    init_hail()
    out = evaluate(hl.parse_variant("chr1:100:A:T,G", "GRCh38")._ir, {})
    assert (str(out["locus"]), out["alleles"]) == ("chr1:100", ["A", "T", "G"])
    for text in ("chr1:100:A", "chr1:x:A:T", "chr99:1:A:T", "chr1:0:A:T"):
        with pytest.raises(HailRuntimeError):
            evaluate(hl.parse_variant(text, "GRCh38")._ir, {})


def test_stand_in_eval_returns_what_hail_returns() -> None:
    """hl.eval in the grader gives structs as hl.Struct, as Hail does."""
    init_hail()
    with _stand_in_hail("exomes", []):
        v = hl.eval(hl.parse_variant("chr1:100:A:T", "GRCh38"))
        index = hl.eval(hl.struct(d=hl.dict({"adj": 0}), s=hl.set([1])))
    assert (v.locus, v.alleles) == (hl.Locus("chr1", 100, "GRCh38"), ["A", "T"])
    assert index == hl.Struct(d={"adj": 0}, s={1})


X_HEMI_CODE = """
fi = ht.freq_index_dict
xy = ht.freq[fi['XY_adj']]
xx = ht.freq[fi['XX_adj']]
result = ht.annotate(
    n_hemi=hl.if_else(ht.locus.in_autosome_or_par(), 0, xy.AC),
    n_hom_xx=xx.homozygote_count,
    n_het_xx=xx.AC - 2 * xx.homozygote_count,
)
"""
X_NONPAR_CODE = """
fi = ht.freq_index_dict
xy = ht.freq[fi['non_ukb_XY_adj']]
allf = ht.freq[fi['non_ukb_adj']]
result = ht.select(
    n_hemi=xy.AC,
    n_hom=allf.homozygote_count,
    n_hom_or_hemi=allf.homozygote_count + xy.AC,
)
"""


@pytest.mark.parametrize(
    "qid,code,correct",
    [
        (
            "x_clin_xlinked_hemizygotes",
            "ht = hl.filter_intervals(ht, [hl.parse_locus_interval('chrX')])\n"
            "ht = ht.filter(hl.len(ht.filters) == 0)" + X_HEMI_CODE,
            True,
        ),
        (
            "x_clin_xlinked_hemizygotes",
            "ht = hl.filter_intervals(ht, [hl.parse_locus_interval('chrX')], keep=False)\n"
            "ht = ht.filter(hl.len(ht.filters) == 0)" + X_HEMI_CODE,
            False,
        ),
        (
            "x_pop_chrx_hemi_nonukb",
            "ht = hl.filter_intervals(\n"
            "    ht, [hl.parse_locus_interval('chrX:2781480-155701383', 'GRCh38')]\n"
            ")" + X_NONPAR_CODE,
            True,
        ),
        (
            "x_pop_chrx_hemi_nonukb",
            "iv = hl.locus_interval('chrX', 2781480, 155701383, reference_genome='GRCh38')\n"
            "ht = ht.filter(iv.contains(ht.locus))" + X_NONPAR_CODE,
            True,
        ),
        (
            "x_pop_chrx_hemi_nonukb",
            "ht = hl.filter_intervals(ht, [hl.parse_locus_interval('chrX')])"
            + X_NONPAR_CODE,
            False,  # Keeps the PARs.
        ),
    ],
)
def test_interval_filters_are_graded(qid, code, correct) -> None:
    """hl.filter_intervals and interval contains are interpreted, keep=False too."""
    grade = grade_code(HELDOUT[qid], code)
    assert grade["status"] == ("pass" if correct else "wrong"), grade["detail"]


def test_unsupported_function_in_hl_eval_is_ungradable() -> None:
    """A grader gap hit while the code runs (here in hl.eval) is not the model's error."""
    grade = grade_code(QUESTIONS["h7_joint_cmh"], "n = hl.eval(hl.hamming('a', 'b'))")
    assert grade["status"] == "ungradable", grade["detail"]
