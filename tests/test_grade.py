"""Tests of the lookup question set and its 'ANSWER:' grader."""

import pytest

from evals.grade import extract_answer, grade, load_questions, parse_numbers

QUESTIONS = {q["id"]: q for q in load_questions()}


def test_fifteen_questions_without_api_sources() -> None:
    """The set has 15 questions, each verified without the browser API."""
    assert len(QUESTIONS) == 15
    for q in QUESTIONS.values():
        assert q["how_verified"] and q["verification"]
        assert q["verification"] in {
            "toolbox_live",
            "public_release_file",
            "source_code",
        }
        assert " API" not in q["how_verified"]


def test_expected_display_matches_answer() -> None:
    """Each expected display value passes its own grade (guards typos)."""
    for qid, q in QUESTIONS.items():
        ok, detail = grade(q["answer"], q["expected_display"])
        assert ok, f"{qid}: {detail}"


def test_grader() -> None:
    """The grader parses typical model answers."""
    assert extract_answer("x\n**ANSWER:** 0.201%\n") == "0.201%"
    assert parse_numbers("0.201%") == [pytest.approx(0.00201)]
    assert parse_numbers("730,947 samples") == [730947]
    assert grade({"type": "yesno", "value": "no"}, "No, it fails AC0")[0]
    spec = {"type": "keywords", "all": ["afr"], "none": ["nfe"]}
    assert grade(spec, "afr (African/African-American)")[0]
    assert not grade(spec, "nfe")[0]
    assert grade(
        {"type": "numbers_in_order", "values": [105, 39]}, "VEP 105, GENCODE v39"
    )[0]
    assert not grade({"type": "number", "value": 1, "abs_tol": 0}, None)[0]


@pytest.mark.parametrize(
    "text", ["7.81e-6", "7.8131E-06", "0.00000781", "7.81 x 10^-6", "7.81×10⁻⁶"]
)
def test_scientific_notation(text) -> None:
    """P-values are graded in any common notation."""
    assert grade(QUESTIONS["v4_cmh_p_value"]["answer"], text)[0]
    assert not grade(QUESTIONS["v4_cmh_p_value"]["answer"], "1e-4")[0]
