"""Offline tests of `gnomad-toolbox ui`: input checks, the token, and the page."""

import http.client
import json
import os
import re
import socket
import stat
import subprocess
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from gnomad_toolbox.assistant import examples, web

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOKEN = "test-token"


def refuse(*args, **kwargs):
    """Stand in for anything that would start Hail."""
    raise AssertionError("must not run Hail")


@pytest.fixture
def no_hail(monkeypatch):
    """Make any call that would run Hail fail the test."""
    monkeypatch.setattr(web, "answer", refuse)
    monkeypatch.setattr(web, "run_code", refuse)


@pytest.mark.parametrize(
    "path,payload",
    [
        ("/api/variant", {"variant": "1-55051215-G-GA", "code_only": True}),
        ("/api/gene", {"gene": "PCSK9", "plof": True, "code_only": True}),
        ("/api/constraint", {"gene": "PCSK9", "code_only": True}),
    ],
)
def test_code_only_does_not_run(no_hail, path, payload) -> None:
    """`code_only` returns the code and filters without starting Hail."""
    status, data = web.handle_api(path, payload)
    assert status == 200
    assert "gnomad_toolbox" in data["code"]
    assert data["steps"] and "filters_applied" in data


@pytest.mark.parametrize(
    "path,payload,message",
    [
        ("/api/variant", {"variant": "nope"}, "not a variant ID"),
        ("/api/variant", {"variant": "1-1-A-T", "data_types": "exomes"}, "list"),
        ("/api/variant", {"variant": "1-1-A-T", "ancestry": "yes"}, "true or false"),
        ("/api/gene", {"gene": "PCSK9", "mane_select_only": True}, "lof_hc"),
        ("/api/gene", {"gene": "PCSK9", "data_type": "joint"}, "exomes or genomes"),
        ("/api/gene", {"gene": "PCSK9", "max_af": 2}, "between 0 and 1"),
        ("/api/gene", {"gene": "PCSK9", "max_af": "0.1"}, "number"),
        ("/api/constraint", {"gene": "bad gene!"}, "not a gene symbol"),
        ("/api/constraint", {"gene": "PCSK9", "limit": 0}, "limit"),
        ("/api/constraint", {"gene": "PCSK9", "limit": True}, "limit"),
        ("/api/run", {"code": "  "}, "result"),
        ("/api/run", {"code": 1}, "result"),
    ],
)
def test_bad_input_is_400(no_hail, path, payload, message) -> None:
    """Invalid input is refused with a message, before anything runs."""
    status, data = web.handle_api(path, payload)
    assert status == 400
    assert message in data["error"]


def test_unknown_path_and_non_object(no_hail) -> None:
    """Unknown endpoints are 404; a JSON array or string is 400."""
    assert web.handle_api("/api/nope", {})[0] == 404
    assert web.handle_api("/api/run", ["code"])[0] == 400


def test_run_and_recipe_options(monkeypatch) -> None:
    """The row limit and the cache switch reach the runner and the recipes."""
    calls = []
    monkeypatch.setattr(
        web, "run_code", lambda code, **kw: calls.append((code, kw)) or {"ok": True}
    )
    monkeypatch.setattr(
        web, "answer", lambda recipe, **kw: calls.append((recipe.name, kw)) or {}
    )
    web.handle_api("/api/run", {"code": "result = 1", "limit": 5, "no_cache": True})
    web.handle_api("/api/constraint", {"gene": "PCSK9"})
    assert calls[0] == ("result = 1", {"limit": 5, "use_cache": False})
    assert calls[1][1] == {"limit": 50, "use_cache": True}


@pytest.fixture
def server(no_hail):
    """Serve the real page on a free port."""
    httpd = ThreadingHTTPServer(
        ("127.0.0.1", 0), web.make_handler(TOKEN, web.load_page(), "127.0.0.1")
    )
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield httpd.server_address[1]
    httpd.shutdown()
    httpd.server_close()


def request(port, method, path, body=None, headers=None):
    """Send one request and return the status, headers, and body."""
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
    conn.request(method, path, body=body, headers=headers or {})
    res = conn.getresponse()
    data = res.read()
    conn.close()
    return res.status, res, data


API = {"Content-Type": "application/json", "X-Toolbox-Token": TOKEN}


def test_page_needs_token_and_local_host(server) -> None:
    """The page is served only with the token and a local Host header."""
    assert request(server, "GET", "/")[0] == 403
    assert request(server, "GET", "/?token=wrong")[0] == 403
    evil = {"Host": f"evil.example:{server}"}
    assert request(server, "GET", f"/?token={TOKEN}", headers=evil)[0] == 403
    assert request(server, "GET", "/other")[0] == 404


def test_page_has_token_and_nonce(server) -> None:
    """The page gets the token and a fresh script nonce that matches the CSP."""
    status, res, body = request(server, "GET", f"/?token={TOKEN}")
    html = body.decode()
    assert status == 200
    csp = res.getheader("Content-Security-Policy")
    nonce = re.search(r"'nonce-([^']+)'", csp).group(1)
    assert f'<script nonce="{nonce}">' in html
    assert f'const TOKEN = "{TOKEN}";' in html
    assert "__TOKEN__" not in html and "__NONCE__" not in html
    assert "also starts Hail, which takes 10-30 s" in html
    assert 'id="hist-list"' in html and "localStorage" in html
    assert 'const BROWSER = "https://gnomad.broadinstitute.org";' in html
    assert "frame-ancestors 'none'" in csp
    assert res.getheader("Cache-Control") == "no-store"
    second = request(server, "GET", f"/?token={TOKEN}")[1]
    assert second.getheader("Content-Security-Policy") != csp


def test_page_has_examples_and_browser_frame(server) -> None:
    """The page embeds every notebook example and may frame only the gnomAD browser."""
    status, res, body = request(server, "GET", f"/?token={TOKEN}")
    html = body.decode()
    assert status == 200 and "__EXAMPLES__" not in html
    data = re.search(r"const NOTEBOOK_EXAMPLES = (.*);\n", html).group(1)
    assert json.loads(data) == json.loads(json.dumps(examples.notebook_examples()))
    csp = res.getheader("Content-Security-Policy")
    assert "frame-src https://gnomad.broadinstitute.org;" in csp
    assert 'id="gb-frame"' in html and "allow-top-navigation" not in html


def test_examples_cannot_end_the_script(monkeypatch) -> None:
    """Text in an example is escaped so it cannot close the page's script."""
    sneaky = [{"file": "x", "title": "</script><script>alert(1)</script>"}]
    monkeypatch.setattr(web, "notebook_examples", lambda: sneaky)
    page = web.load_page()
    assert "</script><script>alert(1)" not in page
    data = re.search(r"const NOTEBOOK_EXAMPLES = (.*);\n", page).group(1)
    assert json.loads(data) == sneaky


def test_api_checks(server) -> None:
    """The API needs the token, a local Host, JSON, and a modest body."""
    body = json.dumps({"gene": "PCSK9", "code_only": True}).encode()
    no_token = {"Content-Type": "application/json"}
    assert request(server, "POST", "/api/constraint", body, no_token)[0] == 403
    evil = {**API, "Host": "evil.example"}
    assert request(server, "POST", "/api/constraint", body, evil)[0] == 403
    text = {**API, "Content-Type": "text/plain"}
    assert request(server, "POST", "/api/constraint", body, text)[0] == 415
    assert request(server, "POST", "/api/constraint", b"{", API)[0] == 400
    big = {**API, "Content-Length": str(web.MAX_BODY + 1)}
    assert request(server, "POST", "/api/constraint", b"{}", big)[0] == 413
    status, _, data = request(server, "POST", "/api/constraint", body, API)
    assert status == 200
    assert "get_gene_constraint" in json.loads(data)["code"]


def test_token_not_logged(server, capsys) -> None:
    """Request logs leave out the query string, which holds the token."""
    request(server, "GET", f"/?token={TOKEN}")
    out = capsys.readouterr().out
    assert "GET / 200" in out
    assert TOKEN not in out


def test_log_escapes_control_characters(server, capsys) -> None:
    """A request line with terminal escape codes is logged with them escaped."""
    with socket.create_connection(("127.0.0.1", server), timeout=10) as conn:
        conn.sendall(b"GET /\x1b[2K\x1b[1Afake\x07 HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
        conn.recv(1024)
    out = capsys.readouterr().out
    assert "\x1b" not in out and "\x07" not in out
    assert "GET /\\x1b[2K\\x1b[1Afake\\x07 404" in out


def test_browser_opens_private_redirect(monkeypatch) -> None:
    """The browser gets a file only the user can read, not the URL with the token."""
    opened = []
    monkeypatch.setattr(web.webbrowser, "open", opened.append)
    url = f"http://127.0.0.1:8765/?token={TOKEN}"
    path = web.open_in_browser(url)
    try:
        assert opened == [Path(path).as_uri()] and TOKEN not in opened[0]
        assert stat.S_IMODE(os.stat(path).st_mode) == 0o600
        with open(path, encoding="utf-8") as f:
            assert f'url={url}"' in f.read()
    finally:
        os.remove(path)


def test_port_in_use(server) -> None:
    """A second server on the same port stops with a message, not a traceback."""
    with pytest.raises(SystemExit, match="--port"):
        web.serve(port=server, open_browser=False, token=TOKEN)


FAKE_TOOL = """#!/bin/sh
# Stands in for podman: records its calls, and plays a container that exits at once,
# as one from an image without the `ui` command does.
echo "$*" >>"$LOG"
case "$1" in
    run) echo "token=$GNOMAD_TOOLBOX_UI_TOKEN" >>"$LOG" ;;
    inspect) echo false ;;
    logs) echo "Error: No such command 'ui'." ;;
esac
"""


def test_open_ui_shows_why_the_container_stopped(tmp_path) -> None:
    """If the container stops, the script prints its output and how to rebuild."""
    tool = tmp_path / "fake-podman"
    tool.write_text(FAKE_TOOL)
    tool.chmod(0o755)
    log = tmp_path / "calls.log"
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    env = {
        **os.environ,
        "CONTAINER_TOOL": str(tool),
        "PORT": str(port),
        "LOG": str(log),
    }
    script = os.path.join(ROOT, "docker", "open-ui.sh")
    out = subprocess.run(
        ["sh", script], env=env, capture_output=True, text=True, timeout=30
    )
    assert out.returncode == 1
    assert "No such command 'ui'" in out.stderr
    assert "build -t gnomad-toolbox ." in out.stderr
    lines = log.read_text().splitlines()
    run = next(line for line in lines if line.startswith("run "))
    token = next(line for line in lines if line.startswith("token="))[len("token=") :]
    # The token reaches the tool through its environment, not its arguments.
    assert len(token) == 32 and token not in run
    assert f"-e {web.TOKEN_ENV} " in run and "--rm" not in run


def test_container_ui_files() -> None:
    """The image exposes the page's port and the start script is valid shell."""
    with open(os.path.join(ROOT, "Dockerfile")) as f:
        assert "EXPOSE 8765" in f.read()
    script = os.path.join(ROOT, "docker", "open-ui.sh")
    assert os.access(script, os.X_OK)
    subprocess.run(["sh", "-n", script], check=True)
    with open(script) as f:
        text = f.read()
    assert "127.0.0.1:$port:8765" in text
    assert "GNOMAD_TOOLBOX_UI_TOKEN" in text and web.TOKEN_ENV in text
    # The token stays off command lines: copied from the environment by name, and
    # the browser opens a private redirect file rather than the token URL.
    assert f"-e {web.TOKEN_ENV} " in text and f'-e {web.TOKEN_ENV}="' not in text
    assert 'open "$page"' in text and 'open "$url"' not in text
