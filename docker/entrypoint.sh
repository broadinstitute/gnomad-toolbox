#!/bin/sh
# `mcp` starts the MCP server on stdio; `ui` serves the web page on port 8765 for a
# published port (-p 127.0.0.1:8765:8765); python and shells run as given; anything
# else is a gnomad-toolbox command (variant, gene, constraint, run, doctor, ...).
set -e
case "${1:-}" in
mcp)
    shift
    exec gnomad-toolbox-mcp "$@"
    ;;
ui)
    shift
    exec gnomad-toolbox ui --host 0.0.0.0 --no-browser "$@"
    ;;
python | python3 | sh | bash)
    exec "$@"
    ;;
*)
    exec gnomad-toolbox "$@"
    ;;
esac
