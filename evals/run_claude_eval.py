"""
Ask Claude the evaluation questions with and without the gnomad-toolbox MCP server.

Each question in evals/questions.json is sent to ``claude -p`` once per mode:

- ``closed``: no tools at all (closed book).
- ``mcp``: only the gnomad-toolbox MCP tools (no web, shell, or file tools).
- ``mcp_skill``: as ``mcp``, plus the gnomad-data skill in the working directory
  (Claude decides whether to load it with the Skill tool).
- ``mcp_skill_forced``: as ``mcp``, with the skill's text appended to the system
  prompt, so it is always in context. Compared with ``mcp`` this measures the skill's
  content; compared with ``mcp_skill`` it measures whether the skill gets loaded.

Runs happen in a fresh temporary directory so project files and skills do not leak
into the closed-book and plain MCP modes. Results are written to evals/results/ as
JSON and a Markdown table.

Three question sets:

- ``lookup`` (evals/questions.json): replies end with an 'ANSWER:' line, graded with
  evals/grade.py. Replies are also checked for showing the toolbox code a tool ran
  (verbatim, or any gnomad_toolbox code) and for naming the filters.
- ``hail`` (evals/hail_questions.json): replies contain Hail code, graded by running
  it in a separate ``python -I evals/hail_grade.py`` process against stand-in tables
  with the real release schemas and globals (no Java) and test rows.
- ``hail_heldout`` (evals/hail_questions_heldout.json): more Hail tasks, written by
  agents that never saw the skill or tools, graded the same way. Never used to
  tune the skill, the tools, or the field docs.

For the Hail sets, MCP modes get only the reference tools (explain_field,
list_toolbox_functions, describe_datasets), so the runs measure code writing.

The MCP server runs gnomad_toolbox code in a local Hail session on the public gnomAD
bucket. It needs Java (``JAVA_HOME``, passed through to the server) and caches tool
outputs in .cache/gnomad-eval, so repeated runs do not read the bucket again.

Usage::

    python evals/run_claude_eval.py                      # all questions, closed + mcp
    python evals/run_claude_eval.py --modes mcp --only g1_pcsk9_loeuf
    python evals/run_claude_eval.py --set hail --modes closed,mcp,mcp_skill
    python evals/run_claude_eval.py --regrade evals/results/<stamp>.json  # no new runs
"""

import argparse
import concurrent.futures
import datetime
import functools
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Dict, List, Optional

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from evals.grade import extract_answer, grade, load_questions  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "evals", "results")
SKILL = os.path.join(ROOT, ".claude", "skills", "gnomad-data", "SKILL.md")
HAIL_QUESTIONS = os.path.join(ROOT, "evals", "hail_questions.json")
HAIL_HELDOUT = os.path.join(ROOT, "evals", "hail_questions_heldout.json")
HAIL_GRADER = os.path.join(ROOT, "evals", "hail_grade.py")
MODES = ["closed", "mcp", "mcp_skill", "mcp_skill_forced"]
SETS = ["lookup", "hail", "hail_heldout"]
# Tools that run code on the data; Hail sets measure code writing, so they are off.
DATA_TOOLS = [
    "mcp__gnomad-toolbox__lookup_variant",
    "mcp__gnomad-toolbox__gene_variants",
    "mcp__gnomad-toolbox__region_variants",
    "mcp__gnomad-toolbox__gene_constraint",
    "mcp__gnomad-toolbox__run_toolbox_code",
]
MCP_TOOL_TIMEOUT_MS = "600000"
CODE_BLOCK_RE = re.compile(r"```(?:python|py)?[ \t]*\n(.*?)```", re.DOTALL)
FILTERS_RE = re.compile(
    r"filters?\s+(?:not\s+)?applied|not\s+applied|no\s+PASS\s+filter", re.IGNORECASE
)
FORMAT_HINTS = {
    "number": "a single number",
    "yesno": "yes or no",
    "keywords": "the value(s) asked for",
    "numbers_in_order": "the values in the requested format",
}
PROMPT = """Question about gnomAD: {question}

End your reply with a final line exactly in the form:
ANSWER: <{hint}>"""
HAIL_PROMPT = """Write Hail (Python) code for this gnomAD task.

Task: {task}

Setup: `import hail as hl` has run and `ht` is already loaded as the {label} Hail \
Table ({path}). Do not read data, call hl.init(), or run actions such as show(), \
count(), collect(), export(), or write(). Assign the final Hail Table to a variable \
named `result`.

Reply with a brief explanation and exactly one ```python code block containing the \
complete code."""


def load_question_set(name: str) -> Dict[str, Any]:
    """
    Load a question set.

    :param name: 'lookup', 'hail', or 'hail_heldout'.
    :return: Dict with 'questions' (and 'tables' for the Hail sets).
    """
    if name == "lookup":
        return {"questions": load_questions()}
    with open(HAIL_QUESTIONS, encoding="utf-8") as f:
        spec = json.load(f)
    if name == "hail_heldout":
        with open(HAIL_HELDOUT, encoding="utf-8") as f:
            spec = {**spec, "questions": json.load(f)["questions"]}
    return spec


def build_prompt(q: Dict[str, Any], spec: Dict[str, Any]) -> str:
    """
    Build the prompt for one question.

    :param q: Question dictionary.
    :param spec: Question set (hail questions use its 'tables').
    :return: Prompt text.
    """
    if "task" in q:
        table = spec["tables"][q["table"]]
        return HAIL_PROMPT.format(
            task=q["task"], label=table["label"], path=table["path"]
        )
    return PROMPT.format(question=q["question"], hint=FORMAT_HINTS[q["answer"]["type"]])


def grade_hail(q: Dict[str, Any], reply: str, timeout: int = 120) -> Dict[str, Any]:
    """
    Grade a Hail reply in a separate, isolated Python process.

    The reply's code is executed, so it runs in its own process (``python -I``, empty
    working directory) with a timeout rather than in the runner.

    :param q: Hail question.
    :param reply: Model reply.
    :param timeout: Seconds before the grader is stopped.
    :return: Grade from evals/hail_grade.py ('correct', 'status', 'detail', 'code').
    """
    payload = json.dumps({"question": q, "reply": reply or ""})
    with tempfile.TemporaryDirectory(prefix="hail-grade-") as tmp:
        try:
            proc = subprocess.run(
                [sys.executable, "-I", HAIL_GRADER],
                input=payload,
                capture_output=True,
                text=True,
                cwd=tmp,
                timeout=timeout,
                check=False,
            )
        except subprocess.TimeoutExpired:
            return {"correct": False, "status": "grader_error", "detail": "timeout"}
    try:
        return json.loads(proc.stdout.strip().splitlines()[-1])
    except (IndexError, json.JSONDecodeError):
        detail = proc.stderr.strip()[-300:]
        return {"correct": False, "status": "grader_error", "detail": detail}


def mcp_config(cache_dir: str) -> Dict[str, Any]:
    """
    Build an MCP config that runs the gnomad-toolbox server with absolute paths.

    :param cache_dir: Writable cache directory for the server's tool outputs.
    :return: MCP config dictionary.
    """
    env = {"GNOMAD_TOOLBOX_CACHE_DIR": cache_dir}
    for name in ("JAVA_HOME", "JAVA_TOOL_OPTIONS"):
        if os.environ.get(name):
            env[name] = os.environ[name]
    return {
        "mcpServers": {
            "gnomad-toolbox": {
                "type": "stdio",
                "command": os.path.join(ROOT, ".venv", "bin", "gnomad-toolbox-mcp"),
                "args": [],
                "env": env,
            }
        }
    }


def prepare_workdirs(base: str, cache_dir: str) -> Dict[str, str]:
    """
    Create one empty working directory per mode with its MCP config.

    :param base: Temporary base directory.
    :param cache_dir: Writable cache directory for the MCP server.
    :return: Mapping of mode to working directory.
    """
    dirs = {}
    for mode in MODES:
        d = os.path.join(base, mode)
        os.makedirs(d)
        config = mcp_config(cache_dir) if mode != "closed" else {}
        with open(os.path.join(d, "mcp.json"), "w", encoding="utf-8") as f:
            json.dump(config or {"mcpServers": {}}, f, indent=2)
        if mode == "mcp_skill":
            skill_dir = os.path.join(d, ".claude", "skills", "gnomad-data")
            os.makedirs(skill_dir)
            shutil.copy(SKILL, skill_dir)
        dirs[mode] = d
    return dirs


@functools.lru_cache(maxsize=None)
def skill_prompt() -> str:
    """
    Return the gnomad-data skill as system-prompt text (frontmatter removed).

    :return: Text appended to the system prompt in ``mcp_skill_forced`` mode.
    """
    with open(SKILL, encoding="utf-8") as f:
        body = re.sub(r"\A---\n.*?\n---\n", "", f.read(), flags=re.DOTALL)
    return (
        "The gnomad-data skill is loaded for this session. Follow it.\n\n"
        + body.strip()
    )


def command(
    prompt: str, mode: str, workdir: str, args: argparse.Namespace
) -> List[str]:
    """
    Build the ``claude -p`` command for one run.

    :param prompt: Prompt text.
    :param mode: Eval mode.
    :param workdir: Working directory holding mcp.json.
    :param args: Parsed CLI arguments.
    :return: Command list.
    """
    cmd = [
        args.claude,
        "-p",
        prompt,
        "--output-format",
        "stream-json",
        "--verbose",
        "--no-session-persistence",
        "--strict-mcp-config",
        "--mcp-config",
        os.path.join(workdir, "mcp.json"),
        "--max-budget-usd",
        str(args.max_budget_usd),
    ]
    if mode == "mcp_skill":
        cmd += ["--tools", "Skill", "--allowedTools", "mcp__gnomad-toolbox", "Skill"]
    elif mode in ("mcp", "mcp_skill_forced"):
        cmd += ["--tools", "", "--allowedTools", "mcp__gnomad-toolbox"]
        if mode == "mcp_skill_forced":
            cmd += ["--append-system-prompt", skill_prompt()]
    else:
        cmd += ["--tools", ""]
    if mode != "closed" and getattr(args, "set", "lookup") != "lookup":
        cmd += ["--disallowedTools", *DATA_TOOLS]
    if args.model:
        cmd += ["--model", args.model]
    return cmd


def parse_stream(stdout: str) -> Dict[str, Any]:
    """
    Extract the reply, tool calls, cost, and model from stream-json output.

    :param stdout: ``claude -p --output-format stream-json`` output.
    :return: Parsed run summary.
    """
    out: Dict[str, Any] = {"tool_calls": [], "tool_codes": [], "result": None}
    for line in stdout.splitlines():
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        if event.get("type") == "system" and event.get("subtype") == "init":
            # What the session could use: built-in tools, MCP servers, and skills.
            out["session"] = {
                k: event[k]
                for k in ("tools", "mcp_servers", "skills", "slash_commands")
                if k in event
            }
        elif event.get("type") == "assistant":
            for item in event.get("message", {}).get("content", []):
                if item.get("type") == "tool_use":
                    out["tool_calls"].append(
                        {"name": item["name"], "input": item.get("input")}
                    )
        elif event.get("type") == "user":
            for item in event.get("message", {}).get("content", []):
                if isinstance(item, dict) and item.get("type") == "tool_result":
                    code = _tool_result_code(item.get("content"))
                    if code:
                        out["tool_codes"].append(code)
        elif event.get("type") == "result":
            out["result"] = event.get("result")
            out["is_error"] = event.get("is_error")
            out["cost_usd"] = event.get("total_cost_usd")
            out["num_turns"] = event.get("num_turns")
            out["models"] = sorted(event.get("modelUsage", {}))
    return out


def _tool_result_code(content: Any) -> Optional[str]:
    """
    Return the toolbox code a tool reported running, if its result has any.

    :param content: Tool result content: a string or a list of content blocks.
    :return: The result's 'code', or None.
    """
    if isinstance(content, list):
        content = "".join(c.get("text", "") for c in content if isinstance(c, dict))
    try:
        data = json.loads(content or "")
    except (TypeError, json.JSONDecodeError):
        return None
    # MCP structured output arrives wrapped as {"result": {...}}.
    if isinstance(data, dict) and isinstance(data.get("result"), dict):
        data = data["result"] if "code" not in data else data
    code = data.get("code") if isinstance(data, dict) else None
    return code if isinstance(code, str) else None


def _lines(code: str) -> List[str]:
    """
    Normalize code for comparison: stripped, non-blank lines.

    :param code: Code.
    :return: Lines.
    """
    return [line.strip() for line in code.splitlines() if line.strip()]


def code_shown(reply: Optional[str], tool_codes: List[str]) -> Dict[str, Any]:
    """
    Check whether a reply shows the toolbox code that ran and names the filters.

    :param reply: Model reply.
    :param tool_codes: Code returned by the tools in the run.
    :return: Dict with 'code_shown' ('verbatim': a code block equals the code a tool
        ran; 'toolbox': a code block uses gnomad_toolbox; 'none') and
        'filters_named' (the reply says which filters were or were not applied).
    """
    blocks = CODE_BLOCK_RE.findall(reply or "")
    ran = [_lines(c) for c in tool_codes]
    if any(_lines(b) in ran for b in blocks):
        shown = "verbatim"
    elif any("gnomad_toolbox" in b for b in blocks):
        shown = "toolbox"
    else:
        shown = "none"
    return {
        "code_shown": shown,
        "filters_named": bool(FILTERS_RE.search(reply or "")),
    }


def run_one(
    q: Dict[str, Any],
    mode: str,
    workdir: str,
    args: argparse.Namespace,
    spec: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Ask one question in one mode and grade the reply.

    :param q: Question dictionary.
    :param mode: Eval mode.
    :param workdir: Working directory for the mode.
    :param args: Parsed CLI arguments.
    :param spec: Question set.
    :return: Run record.
    """
    prompt = build_prompt(q, spec)
    try:
        proc = subprocess.run(
            command(prompt, mode, workdir, args),
            cwd=workdir,
            capture_output=True,
            text=True,
            timeout=args.timeout,
            check=False,
            env={**os.environ, "MCP_TOOL_TIMEOUT": MCP_TOOL_TIMEOUT_MS},
        )
        parsed = parse_stream(proc.stdout)
        error = None if proc.returncode == 0 else proc.stderr[-500:]
    except subprocess.TimeoutExpired:
        parsed = {"tool_calls": [], "tool_codes": [], "result": None}
        error = "timeout"
    return {
        "id": q["id"],
        "mode": mode,
        **grade_record(q, parsed.get("result"), parsed["tool_codes"]),
        "reply": parsed.get("result"),
        "tool_calls": parsed["tool_calls"],
        "tool_codes": parsed["tool_codes"],
        "cost_usd": parsed.get("cost_usd"),
        "num_turns": parsed.get("num_turns"),
        "models": parsed.get("models"),
        "session": parsed.get("session"),
        "error": error,
    }


def grade_record(
    q: Dict[str, Any], reply: Optional[str], tool_codes: Optional[List[str]] = None
) -> Dict[str, Any]:
    """
    Grade one reply.

    :param q: Question dictionary.
    :param reply: Model reply (None if the run failed).
    :param tool_codes: Code the run's tools reported running (lookup questions).
    :return: Dict with 'correct', 'detail', 'answer'; for Hail 'status' and 'code';
        for lookup questions 'code_shown' and 'filters_named'.
    """
    if "task" in q:
        g = grade_hail(q, reply or "")
        return {
            "correct": g["correct"],
            "detail": g["detail"],
            "answer": g["detail"],
            "status": g["status"],
            "code": g.get("code"),
        }
    answer = extract_answer(reply or "")
    correct, detail = grade(q["answer"], answer)
    return {
        "correct": correct,
        "detail": detail,
        "answer": answer,
        **code_shown(reply, tool_codes or []),
    }


def regrade(path: str) -> str:
    """
    Re-grade saved replies with the current graders and test cases; no new runs.

    :param path: Results JSON written by this script.
    :return: Path of the rewritten Markdown report.
    """
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    meta = data["meta"]
    spec = load_question_set(meta.get("set", "lookup"))
    by_id = {q["id"]: q for q in spec["questions"]}
    for r in data["records"]:
        r.update(grade_record(by_id[r["id"]], r["reply"], r.get("tool_codes")))
    meta["regraded"] = datetime.datetime.now(datetime.timezone.utc).isoformat(
        timespec="seconds"
    )
    ids = {r["id"] for r in data["records"]}
    questions = [q for q in spec["questions"] if q["id"] in ids]
    return write_report(data["records"], questions, meta["modes"], meta)


def cell(r: Dict[str, Any]) -> str:
    """
    Format one run as a Markdown table cell.

    :param r: Run record.
    :return: Cell text.
    """
    mark = "correct" if r["correct"] else "WRONG"
    answer = (r["answer"] or "(no ANSWER line)").replace("|", "/")[:90]
    tools = f"; {len(r['tool_calls'])} tool calls" if r["tool_calls"] else ""
    code = f"; code {r['code_shown']}" if r.get("code_shown", "none") != "none" else ""
    return f"{mark}: {answer}{tools}{code}"


def write_report(
    records: List[Dict[str, Any]],
    questions: List[Dict[str, Any]],
    modes: List[str],
    meta: Dict[str, Any],
) -> str:
    """
    Write JSON results and a Markdown summary table.

    :param records: Run records.
    :param questions: Questions asked.
    :param modes: Modes run.
    :param meta: Run metadata.
    :return: Path of the Markdown report.
    """
    os.makedirs(RESULTS_DIR, exist_ok=True)
    stamp = meta["started"].replace(":", "").replace("-", "")[:15]
    if meta["set"] != "lookup":
        stamp += f"_{meta['set']}"
    with open(os.path.join(RESULTS_DIR, f"{stamp}.json"), "w", encoding="utf-8") as f:
        json.dump({"meta": meta, "records": records}, f, indent=2)
    by = {(r["id"], r["mode"]): r for r in records}
    lines = [
        f"# Claude gnomAD eval: {meta['set']} questions ({meta['started']})",
        "",
        f"Models: {', '.join(meta['models']) or 'unknown'}."
        + (f" Re-graded {meta['regraded']}." if meta.get("regraded") else ""),
        "",
        "| Mode | Correct | Accuracy | Cost (USD) | Mean tool calls | Shows code "
        "(verbatim / any toolbox) | Names filters |",
        "|---|---|---|---|---|---|---|",
    ]
    for mode in modes:
        runs = [r for r in records if r["mode"] == mode]
        n_ok = sum(r["correct"] for r in runs)
        cost = sum(r["cost_usd"] or 0 for r in runs)
        tools = sum(len(r["tool_calls"]) for r in runs) / max(len(runs), 1)
        if meta["set"] == "lookup":
            verbatim = sum(r.get("code_shown") == "verbatim" for r in runs)
            any_code = sum(r.get("code_shown") in ("verbatim", "toolbox") for r in runs)
            named = sum(bool(r.get("filters_named")) for r in runs)
            shows = f"{verbatim} / {any_code}"
            filters = f"{named}/{len(runs)}"
        else:
            shows = filters = "n/a"
        lines.append(
            f"| {mode} | {n_ok}/{len(runs)} | {n_ok / max(len(runs), 1):.0%} | "
            f"{cost:.2f} | {tools:.1f} | {shows} | {filters} |"
        )
    lines += [
        "",
        "| Question | Expected | " + " | ".join(modes) + " |",
        "|---|---|" + "---|" * len(modes),
    ]
    for q in questions:
        cells = [cell(by[(q["id"], m)]) for m in modes if (q["id"], m) in by]
        lines.append(
            f"| {q['id']} | {q['expected_display']} | " + " | ".join(cells) + " |"
        )
    path = os.path.join(RESULTS_DIR, f"{stamp}.md")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return path


def main() -> None:
    """Run the evaluation."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--set", default="lookup", choices=SETS)
    parser.add_argument("--modes", default="closed,mcp", help="Comma-separated modes.")
    parser.add_argument("--only", nargs="*", help="Question IDs to run.")
    parser.add_argument("--model", help="Model passed to claude --model.")
    parser.add_argument("--claude", default="claude", help="claude executable.")
    parser.add_argument("--parallel", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=900)
    parser.add_argument("--max-budget-usd", type=float, default=1.0)
    parser.add_argument(
        "--regrade", metavar="JSON", help="Re-grade a results file instead of running."
    )
    args = parser.parse_args()
    if args.regrade:
        print(f"Report: {regrade(args.regrade)}")
        return

    modes = args.modes.split(",")
    unknown = set(modes) - set(MODES)
    if unknown:
        parser.error(f"unknown modes {sorted(unknown)}; choose from {MODES}")
    spec = load_question_set(args.set)
    questions = [q for q in spec["questions"] if not args.only or q["id"] in args.only]
    cache_dir = os.path.join(ROOT, ".cache", "gnomad-eval")
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")

    base = tempfile.mkdtemp(prefix="gnomad-eval-")
    workdirs = prepare_workdirs(base, cache_dir)
    jobs = [(q, m) for q in questions for m in modes]
    records = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.parallel) as pool:
        futures = {
            pool.submit(run_one, q, m, workdirs[m], args, spec): (q["id"], m)
            for q, m in jobs
        }
        for fut in concurrent.futures.as_completed(futures):
            r = fut.result()
            records.append(r)
            print(f"{r['id']:24} {r['mode']:9} {cell(r)}", flush=True)
    shutil.rmtree(base, ignore_errors=True)

    meta = {
        "started": started,
        "set": args.set,
        "modes": modes,
        "n_questions": len(questions),
        "models": sorted({m for r in records for m in r["models"] or []}),
        "args": {k: v for k, v in vars(args).items() if k != "only"},
    }
    print(f"Report: {write_report(records, questions, modes, meta)}")


if __name__ == "__main__":
    main()
