"""Shared pytest helpers."""

import json
import os

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")
PUBLIC = os.path.join(FIXTURES, "public")


def load_public(fname: str) -> dict:
    """
    Load a JSON fixture read from the public gnomAD bucket.

    :param fname: File name in tests/fixtures/public.
    :return: Parsed JSON.
    """
    with open(os.path.join(PUBLIC, fname), encoding="utf-8") as f:
        return json.load(f)
