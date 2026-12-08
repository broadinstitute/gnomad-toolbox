"""The claude -p command line built for each eval mode (evals/run_claude_eval.py)."""

import argparse
import json

import pytest

from evals.run_claude_eval import (
    DATA_TOOLS,
    MODES,
    code_shown,
    command,
    load_question_set,
    parse_stream,
    skill_prompt,
)

ARGS = argparse.Namespace(claude="claude", max_budget_usd=1.0, model=None)


def flags(mode: str) -> list:
    """
    Return the mode-specific part of the command.

    :param mode: Eval mode.
    :return: Arguments after --max-budget-usd.
    """
    cmd = command("question", mode, "/tmp/work", ARGS)
    return cmd[cmd.index("--max-budget-usd") + 2 :]


def test_modes() -> None:
    """Each mode gets exactly the tools and context it is meant to have."""
    assert flags("closed") == ["--tools", ""]
    assert flags("mcp") == ["--tools", "", "--allowedTools", "mcp__gnomad-toolbox"]
    assert flags("mcp_skill") == [
        "--tools",
        "Skill",
        "--allowedTools",
        "mcp__gnomad-toolbox",
        "Skill",
    ]
    forced = flags("mcp_skill_forced")
    assert forced[:4] == ["--tools", "", "--allowedTools", "mcp__gnomad-toolbox"]
    assert forced[4:] == ["--append-system-prompt", skill_prompt()]
    assert set(MODES) == {"closed", "mcp", "mcp_skill", "mcp_skill_forced"}


@pytest.mark.parametrize("mode", MODES)
def test_model_flag(mode) -> None:
    """--model is passed through in every mode."""
    cmd = command(
        "q", mode, "/tmp/work", argparse.Namespace(**{**vars(ARGS), "model": "haiku"})
    )
    assert cmd[-2:] == ["--model", "haiku"]


def test_skill_prompt_is_the_skill_body() -> None:
    """The forced prompt has the skill's text but not its YAML frontmatter."""
    text = skill_prompt()
    assert "name: gnomad-data" not in text
    assert "## 4. Pitfalls checklist" in text
    assert "freq_index_dict keys use underscores" in text


@pytest.mark.parametrize("question_set", ["hail", "hail_heldout"])
def test_hail_sets_get_only_reference_tools(question_set) -> None:
    """Hail code-writing runs cannot run code on the data."""
    args = argparse.Namespace(**{**vars(ARGS), "set": question_set})
    for mode in ("mcp", "mcp_skill", "mcp_skill_forced"):
        cmd = command("q", mode, "/tmp/work", args)
        i = cmd.index("--disallowedTools")
        assert cmd[i + 1 : i + 1 + len(DATA_TOOLS)] == DATA_TOOLS
    assert "--disallowedTools" not in command("q", "closed", "/tmp/work", args)
    assert "--disallowedTools" not in command("q", "mcp", "/tmp/work", ARGS)


def test_heldout_set_uses_the_hail_tables() -> None:
    """The held-out set has its own questions and the Hail set's table spec."""
    spec = load_question_set("hail_heldout")
    assert len(spec["questions"]) == 17
    assert spec["tables"] == load_question_set("hail")["tables"]


def test_parse_stream_keeps_tool_codes() -> None:
    """The code a tool reports running is kept for the code_shown check."""
    events = [
        {
            "type": "user",
            "message": {
                "content": [
                    {
                        "type": "tool_result",
                        "content": [{"type": "text", "text": json.dumps(TOOL_OUT)}],
                    },
                    # Claude Code passes MCP structured output as {"result": {...}}.
                    {
                        "type": "tool_result",
                        "content": json.dumps({"result": TOOL_OUT}),
                    },
                ]
            },
        },
        {"type": "user", "message": {"content": [{"type": "tool_result"}]}},
        {"type": "result", "result": "done"},
    ]
    parsed = parse_stream("\n".join(json.dumps(e) for e in events))
    assert parsed["tool_codes"] == [TOOL_OUT["code"]] * 2
    assert parsed["result"] == "done"


TOOL_OUT = {
    "code": 'from x import f\n\nht = f("PCSK9")\nresult = ht\n',
    "ok": True,
}


@pytest.mark.parametrize(
    "reply,shown,named",
    [
        (
            'Answer.\n```python\nfrom x import f\nht = f("PCSK9")\n'
            "result = ht\n```\nFilters applied: PASS.",
            "verbatim",
            True,
        ),
        (
            "```python\nfrom gnomad_toolbox.filtering.variant import g\n```\n"
            "No PASS filter.",
            "toolbox",
            True,
        ),
        ("ANSWER: 0.1", "none", False),
    ],
)
def test_code_shown(reply, shown, named) -> None:
    """Replies are checked for the exact code that ran and for naming filters."""
    assert code_shown(reply, [TOOL_OUT["code"]]) == {
        "code_shown": shown,
        "filters_named": named,
    }
