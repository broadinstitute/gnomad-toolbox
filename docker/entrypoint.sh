#!/bin/sh
# `mcp` starts the MCP server on stdio; python and shells run as given; anything else
# is a gnomad-toolbox command (variant, gene, constraint, run, doctor, ...).
set -e
case "${1:-}" in
mcp)
    shift
    exec gnomad-toolbox-mcp "$@"
    ;;
python | python3 | sh | bash)
    exec "$@"
    ;;
*)
    exec gnomad-toolbox "$@"
    ;;
esac
