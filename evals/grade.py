"""Grade 'ANSWER: ...' lines against the answer specs in evals/questions.json."""

import json
import math
import os
import re
from typing import Any, Dict, List, Optional, Tuple

QUESTIONS_PATH = os.path.join(os.path.dirname(__file__), "questions.json")
ANSWER_RE = re.compile(r"^\W*answer\W*:\s*(.+?)\s*$", re.IGNORECASE | re.MULTILINE)
NUMBER_RE = re.compile(
    r"-?\d[\d,]*\.?\d*(?:[eE][-+]?\d+)?\s*%?|-?\.\d+(?:[eE][-+]?\d+)?"
)
# "7.8 x 10^-6", "7.8×10⁻⁶" -> "7.8e-6"
SUPERSCRIPTS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻−", "0123456789--")
TIMES_TEN_RE = re.compile(r"(\d(?:\.\d+)?)\s*[x×*]\s*10\s*(?:\^|\*\*)?\s*\(?(-?\d+)\)?")


def load_questions() -> List[Dict[str, Any]]:
    """
    Load the question set.

    :return: List of question dictionaries.
    """
    with open(QUESTIONS_PATH, encoding="utf-8") as f:
        return json.load(f)["questions"]


def extract_answer(text: str) -> Optional[str]:
    """
    Return the last 'ANSWER: ...' line of a reply, without markdown decoration.

    :param text: Model reply.
    :return: Answer text, or None if there is no ANSWER line.
    """
    matches = ANSWER_RE.findall(text or "")
    if not matches:
        return None
    return matches[-1].strip().strip("*`_ ")


def parse_numbers(text: str) -> List[float]:
    """
    Parse numbers from text, handling separators, percentages, and "7.8 x 10^-6".

    :param text: Text.
    :return: Numbers in order of appearance.
    """
    text = TIMES_TEN_RE.sub(r"\1e\2", text.translate(SUPERSCRIPTS))
    out = []
    for raw in NUMBER_RE.findall(text):
        s = raw.strip()
        pct = s.endswith("%")
        s = s.rstrip("%").strip().replace(",", "")
        try:
            x = float(s)
        except ValueError:
            continue
        out.append(x / 100 if pct else x)
    return out


def _close(x: float, spec: Dict[str, Any], value: float) -> bool:
    """
    Compare a number with the expected value using the spec's tolerance.

    :param x: Parsed number.
    :param spec: Answer spec with ``rel_tol`` or ``abs_tol``.
    :param value: Expected value.
    :return: Whether they match.
    """
    return math.isclose(
        x, value, rel_tol=spec.get("rel_tol", 0.0), abs_tol=spec.get("abs_tol", 0.0)
    )


def grade(spec: Dict[str, Any], answer: Optional[str]) -> Tuple[bool, str]:
    """
    Grade one answer against its spec.

    :param spec: Answer spec from questions.json.
    :param answer: Text after 'ANSWER:' (None if missing).
    :return: Tuple of (correct, explanation).
    """
    if answer is None:
        return False, "no ANSWER line"
    kind = spec["type"]
    text = answer.lower()
    if kind == "number":
        nums = parse_numbers(answer)
        if not nums:
            return False, "no number"
        ok = _close(nums[0], spec, spec["value"])
        return ok, f"got {nums[0]:g}, expected {spec['value']:g}"
    if kind == "numbers_in_order":
        nums = iter(parse_numbers(answer))
        ok = all(any(n == v for n in nums) for v in spec["values"])
        return ok, f"expected {spec['values']} in order"
    if kind == "yesno":
        got = re.match(r"\W*(yes|no)\b", text)
        ok = bool(got) and got.group(1) == spec["value"]
        return ok, f"got {got.group(1) if got else None!r}, expected {spec['value']!r}"
    if kind == "keywords":
        words = set(re.findall(r"[a-z0-9_]+", text))
        missing = [k for k in spec["all"] if k not in words]
        extra = [k for k in spec["none"] if k in words]
        return not missing and not extra, f"missing {missing}, unexpected {extra}"
    raise ValueError(f"Unknown answer type {kind}")
