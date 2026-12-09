"""
``gnomad-toolbox ui``: a local web page for the recipes and the code runner.

The page is served on the loopback address with a random token in its URL (as
Jupyter does), and the API only accepts JSON requests that carry the token and a
local ``Host`` header, so other websites open in the browser cannot run code.
"""

import contextlib
import errno
import hmac
import html
import json
import os
import secrets
import tempfile
import webbrowser
from dataclasses import asdict
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable, Dict, Optional, Tuple
from urllib.parse import parse_qs, urlparse

from gnomad_toolbox.assistant.examples import notebook_examples
from gnomad_toolbox.assistant.recipes import (
    DATA_TYPES,
    answer,
    gene_constraint,
    gene_variants,
    lookup_variant,
)
from gnomad_toolbox.assistant.runner import run_code

PAGE_PATH = os.path.join(os.path.dirname(__file__), "data", "ui.html")
# The page can show the gnomAD browser in a frame; answers never come from it.
BROWSER_URL = "https://gnomad.broadinstitute.org"
TOKEN_ENV = "GNOMAD_TOOLBOX_UI_TOKEN"
LOCAL_HOSTS = {"localhost", "127.0.0.1", "::1"}
MAX_BODY = 1_000_000
# Control characters in a request line are logged escaped, so a client cannot send
# terminal escape sequences to the terminal running the server.
CONTROL_CHARS = str.maketrans(
    {c: f"\\x{c:02x}" for c in [*range(0x20), *range(0x7F, 0xA0)]}
)
REDIRECT_PAGE = """<!doctype html>
<meta charset="utf-8">
<meta http-equiv="refresh" content="0; url={url}">
<title>gnomad-toolbox</title>
<p>Opening the gnomad-toolbox page. If nothing happens, <a href="{url}">open it</a>.</p>
"""


def _flag(payload: Dict[str, Any], key: str, default: bool = False) -> bool:
    """
    Read a boolean field.

    :param payload: Request JSON.
    :param key: Field name.
    :param default: Value when the field is missing.
    :return: Value.
    :raises ValueError: If the field is not a boolean.
    """
    value = payload.get(key, default)
    if not isinstance(value, bool):
        raise ValueError(f"{key} must be true or false")
    return value


def _limit(payload: Dict[str, Any]) -> int:
    """
    Read the row limit (1-1000, default 50).

    :param payload: Request JSON.
    :return: Limit.
    :raises ValueError: If it is not an integer in range.
    """
    limit = payload.get("limit", 50)
    if not isinstance(limit, int) or isinstance(limit, bool) or not 1 <= limit <= 1000:
        raise ValueError("limit must be a whole number from 1 to 1000")
    return limit


def _max_af(payload: Dict[str, Any]) -> Optional[float]:
    """
    Read the optional maximum allele frequency.

    :param payload: Request JSON.
    :return: Value, or None.
    :raises ValueError: If it is not a number from 0 to 1.
    """
    value = payload.get("max_af")
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("max_af must be a number")
    if not 0 <= value <= 1:
        raise ValueError("max_af must be between 0 and 1")
    return float(value)


def _recipe_response(build: Callable[[], Any], payload: Dict[str, Any]):
    """
    Build a recipe and run it, or return only its code and explanation.

    :param build: Function returning the recipe.
    :param payload: Request JSON (``code_only``, ``limit``, ``no_cache``).
    :return: Recipe dict or answer dict.
    """
    recipe = build()
    if _flag(payload, "code_only"):
        return asdict(recipe)
    return answer(
        recipe, limit=_limit(payload), use_cache=not _flag(payload, "no_cache")
    )


def _variant(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a variant lookup.

    :param payload: Request JSON.
    :return: Response.
    """
    data_types = payload.get("data_types", list(DATA_TYPES))
    if not isinstance(data_types, list) or not all(
        isinstance(d, str) for d in data_types
    ):
        raise ValueError("data_types must be a list of names")
    return _recipe_response(
        lambda: lookup_variant(
            str(payload.get("variant", "")),
            data_types=data_types,
            ancestry=_flag(payload, "ancestry"),
            transcripts=_flag(payload, "transcripts"),
        ),
        payload,
    )


def _gene(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a gene variant list.

    :param payload: Request JSON.
    :return: Response.
    """
    data_type = payload.get("data_type", "exomes")
    if data_type not in ("exomes", "genomes"):
        raise ValueError("data_type must be exomes or genomes")
    return _recipe_response(
        lambda: gene_variants(
            str(payload.get("gene", "")),
            plof=_flag(payload, "plof"),
            missense=_flag(payload, "missense"),
            synonymous=_flag(payload, "synonymous"),
            other=_flag(payload, "other"),
            lof_hc=_flag(payload, "lof_hc"),
            mane_select_only=_flag(payload, "mane_select_only"),
            max_af=_max_af(payload),
            pass_only=_flag(payload, "pass_only", True),
            data_type=data_type,
        ),
        payload,
    )


def _constraint(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Handle a gene constraint lookup.

    :param payload: Request JSON.
    :return: Response.
    """
    return _recipe_response(
        lambda: gene_constraint(str(payload.get("gene", ""))), payload
    )


def _run(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Run the user's own toolbox code.

    :param payload: Request JSON (``code``, ``limit``, ``no_cache``).
    :return: Runner output.
    """
    code = payload.get("code")
    if not isinstance(code, str) or not code.strip():
        raise ValueError("code must be Python that assigns `result`")
    return run_code(
        code, limit=_limit(payload), use_cache=not _flag(payload, "no_cache")
    )


ROUTES = {
    "/api/variant": _variant,
    "/api/gene": _gene,
    "/api/constraint": _constraint,
    "/api/run": _run,
}


def handle_api(path: str, payload: Any) -> Tuple[int, Dict[str, Any]]:
    """
    Answer one API request.

    :param path: Request path, e.g. ``/api/variant``.
    :param payload: Parsed request JSON.
    :return: HTTP status and response JSON. Invalid input is a 400 with ``error``;
        a failed run is a 200 with ``ok`` false, as from the CLI.
    """
    route = ROUTES.get(path)
    if route is None:
        return HTTPStatus.NOT_FOUND, {"error": f"no API endpoint {path}"}
    if not isinstance(payload, dict):
        return HTTPStatus.BAD_REQUEST, {"error": "send a JSON object"}
    try:
        return HTTPStatus.OK, route(payload)
    except ValueError as e:
        return HTTPStatus.BAD_REQUEST, {"error": str(e)}


def make_handler(token: str, page: str, bind_host: str = "") -> type:
    """
    Build the request handler for one server.

    :param token: Token required in the page URL and in every API request.
    :param page: HTML of the page.
    :param bind_host: Address the server listens on; accepted as a ``Host`` too.
    :return: Handler class.
    """
    hosts = LOCAL_HOSTS | (
        {bind_host} if bind_host not in ("", "0.0.0.0", "::") else set()
    )

    class Handler(BaseHTTPRequestHandler):
        """Serve the page and the JSON API."""

        server_version = "gnomad-toolbox-ui"

        def _host_ok(self) -> bool:
            """Refuse other host names, so DNS rebinding cannot reach the API."""
            host = urlparse(f"//{self.headers.get('Host', '')}").hostname or ""
            return host in hosts

        def _token_ok(self, given: str) -> bool:
            """Compare a token in constant time."""
            return hmac.compare_digest(given.encode(), token.encode())

        def _send(
            self, status: int, body: bytes, content_type: str, nonce: str = ""
        ) -> None:
            """Send a response with headers that keep the page to itself."""
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header(
                "Content-Security-Policy",
                f"default-src 'none'; script-src 'nonce-{nonce}'; style-src "
                f"'unsafe-inline'; connect-src 'self'; frame-src {BROWSER_URL}; "
                "frame-ancestors 'none'",
            )
            self.end_headers()
            self.wfile.write(body)

        def _json(self, status: int, data: Dict[str, Any]) -> None:
            """Send JSON."""
            self._send(status, json.dumps(data).encode(), "application/json")

        def do_GET(self) -> None:  # noqa: N802 (http.server's method name)
            """Serve the page when the URL has the token."""
            url = urlparse(self.path)
            if url.path != "/":
                self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
                return
            given = parse_qs(url.query).get("token", [""])[0]
            if not self._host_ok() or not self._token_ok(given):
                self._send(
                    HTTPStatus.FORBIDDEN,
                    b"Open the URL that `gnomad-toolbox ui` printed (it has the token).",
                    "text/plain; charset=utf-8",
                )
                return
            nonce = secrets.token_urlsafe(16)
            html = page.replace("__TOKEN__", token).replace("__NONCE__", nonce)
            self._send(HTTPStatus.OK, html.encode(), "text/html; charset=utf-8", nonce)

        def do_POST(self) -> None:  # noqa: N802 (http.server's method name)
            """Answer an API request that has the token, a local Host, and JSON."""
            if not self._host_ok() or not self._token_ok(
                self.headers.get("X-Toolbox-Token", "")
            ):
                self._json(HTTPStatus.FORBIDDEN, {"error": "missing or wrong token"})
                return
            if self.headers.get_content_type() != "application/json":
                self._json(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, {"error": "send JSON"})
                return
            length = int(self.headers.get("Content-Length") or 0)
            if length > MAX_BODY:
                self._json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"error": "too large"})
                return
            try:
                payload = json.loads(self.rfile.read(length) or b"null")
            except ValueError:
                self._json(HTTPStatus.BAD_REQUEST, {"error": "invalid JSON"})
                return
            self._json(*handle_api(urlparse(self.path).path, payload))

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            """Log requests without the query string, which holds the token."""
            path = urlparse(getattr(self, "path", "")).path
            status = args[1] if len(args) > 1 else ""
            line = f"{getattr(self, 'command', '-')} {path} {status}"
            print(line.translate(CONTROL_CHARS), flush=True)

    return Handler


def load_page() -> str:
    """
    Read the page and put the notebook examples in it.

    :return: HTML, with the token and nonce still to be filled in per request.
    """
    with open(PAGE_PATH, encoding="utf-8") as f:
        page = f.read()
    # Escaping "<" keeps any text in the examples from closing the script element.
    examples = json.dumps(notebook_examples()).replace("<", "\\u003c")
    return page.replace("__EXAMPLES__", examples)


def open_in_browser(url: str) -> str:
    """
    Open the page through a redirect file that only the current user can read.

    Browsers are started with the address they open as a command-line argument,
    which other users of the computer can read from the process list. Opening a
    private file that redirects to the address keeps the token off command lines,
    as Jupyter does.

    :param url: Page address, with its token.
    :return: Path of the redirect file, to delete when the server stops.
    """
    fd, path = tempfile.mkstemp(prefix="gnomad-toolbox-ui-", suffix=".html")
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.write(REDIRECT_PAGE.format(url=html.escape(url)))
    webbrowser.open(Path(path).as_uri())
    return path


def serve(
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
    token: Optional[str] = None,
) -> None:
    """
    Serve the page until interrupted.

    :param host: Address to listen on. Keep the default unless running in a
        container, where 0.0.0.0 is needed for a published port.
    :param port: Port.
    :param open_browser: Open the page in the default browser.
    :param token: URL token (default: ``$GNOMAD_TOOLBOX_UI_TOKEN``, else random).
    :return: None.
    """
    token = token or os.environ.get(TOKEN_ENV) or secrets.token_urlsafe(16)
    try:
        server = ThreadingHTTPServer(
            (host, port), make_handler(token, load_page(), host)
        )
    except OSError as e:
        if e.errno != errno.EADDRINUSE:
            raise
        raise SystemExit(
            f"Port {port} is in use (is the page already open?). "
            "Use --port to pick another."
        ) from e
    shown = "127.0.0.1" if host in ("0.0.0.0", "::") else host
    url = f"http://{shown}:{server.server_address[1]}/?token={token}"
    print(f"gnomad-toolbox UI: {url}\nStop it with Ctrl-C.", flush=True)
    redirect = open_in_browser(url) if open_browser else None
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        if redirect:
            with contextlib.suppress(OSError):
                os.remove(redirect)
