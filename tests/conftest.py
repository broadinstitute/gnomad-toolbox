"""Shared pytest helpers."""

import json
import os

import pytest

from gnomad_toolbox import load_data
from gnomad_toolbox.assistant import runner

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


@pytest.fixture(autouse=True)
def isolated_caches(request, monkeypatch, tmp_path):
    """
    Give each offline test its own cache directory and empty in-process caches.

    Live tests keep the caller's cache directory, so they reuse its GENCODE rows.
    """
    if request.node.get_closest_marker("live"):
        return
    monkeypatch.setenv("GNOMAD_TOOLBOX_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(load_data, "_GENCODE_ROWS", {})
    monkeypatch.setattr(runner, "_TABLES", {})
