"""Offline tests of the notebook examples shown on the web page."""

import ast
import importlib
import json
import os

import pytest

from gnomad_toolbox.assistant.examples import EXAMPLES, NOTEBOOKS, notebook_examples
from gnomad_toolbox.assistant.runner import check_code

NOTEBOOK_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "gnomad_toolbox",
    "notebooks",
)


def code_cells(notebook):
    """Return {index: source} for a notebook's code cells, minus setup cells."""
    with open(os.path.join(NOTEBOOK_DIR, notebook), encoding="utf-8") as f:
        cells = json.load(f)["cells"]
    out = {}
    for i, cell in enumerate(cells):
        source = "".join(cell["source"]).strip()
        if cell["cell_type"] != "code" or not source:
            continue
        # Imports and hl.init are part of every example or done by the page.
        if source.startswith("import ") or "hl.init(" in source:
            continue
        out[i] = source
    return out


def test_every_notebook_has_its_examples() -> None:
    """Each notebook is listed, and every code cell is in some example."""
    files = sorted(f for f in os.listdir(NOTEBOOK_DIR) if f.endswith(".ipynb"))
    assert sorted(f for f, _ in NOTEBOOKS) == files
    for notebook in files:
        cells = code_cells(notebook)
        used = {c for e in EXAMPLES if e.notebook == notebook for c in e.cells}
        assert used == set(cells), notebook


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda e: e.title)
def test_example_runs_in_the_runner(example) -> None:
    """Each example passes the runner's check, assigns result, and imports real names."""
    check_code(example.code)
    tree = ast.parse(example.code)
    assigned = {
        t.id
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        for t in node.targets
        if isinstance(t, ast.Name)
    }
    assert "result" in assigned
    assert "hl.init" not in example.code and ".show(" not in example.code
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            module = importlib.import_module(node.module)
            for alias in node.names:
                assert hasattr(module, alias.name), f"{node.module}.{alias.name}"


def test_examples_keep_notebook_calls() -> None:
    """Each example calls the toolbox functions its notebook cells call."""
    for notebook, _ in NOTEBOOKS:
        cells = code_cells(notebook)
        for e in (e for e in EXAMPLES if e.notebook == notebook):
            for c in e.cells:
                calls = {
                    n.func.id
                    for n in ast.walk(ast.parse(cells[c]))
                    if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                }
                calls -= {"print"}
                missing = {f for f in calls if f"{f}(" not in e.code}
                assert not missing, (e.title, c, missing)


def test_grouping() -> None:
    """The page gets the notebooks in order, each with its examples."""
    groups = notebook_examples()
    assert [g["file"] for g in groups] == [f for f, _ in NOTEBOOKS]
    assert sum(len(g["examples"]) for g in groups) == len(EXAMPLES)
    assert all(g["examples"] for g in groups)
    # Each notebook says what its examples give.
    assert all(g["outcome"].endswith(".") for g in groups)
