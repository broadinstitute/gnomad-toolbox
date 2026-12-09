#!/bin/sh
# Start the gnomad-toolbox web page in a container and open it in your browser.
#
#   docker/open-ui.sh                        # Podman, port 8765
#   CONTAINER_TOOL=docker PORT=9000 docker/open-ui.sh
#
# Stop it with `podman stop gnomad-toolbox-ui`. The stopped container keeps its logs
# until the next run of this script replaces it.
set -e
tool="${CONTAINER_TOOL:-podman}"
port="${PORT:-8765}"
name=gnomad-toolbox-ui
token="$(od -An -N16 -tx1 /dev/urandom | tr -d ' \n')"

"$tool" rm -f "$name" >/dev/null 2>&1 || true
# The token reaches the container through the environment (`-e NAME` copies it from
# here), not as an argument, which other users of this computer could read from the
# process list.
GNOMAD_TOOLBOX_UI_TOKEN="$token" "$tool" run -d --name "$name" \
    -p "127.0.0.1:$port:8765" -e GNOMAD_TOOLBOX_UI_TOKEN \
    -v gnomad-toolbox-cache:/cache gnomad-toolbox ui >/dev/null

# Wait for the server to answer (any HTTP status means it is up). If the container
# stops instead, or never answers, show its output.
tries=0
until curl -s -o /dev/null "http://127.0.0.1:$port/"; do
    tries=$((tries + 1))
    running="$("$tool" inspect -f '{{.State.Running}}' "$name" 2>/dev/null || true)"
    if [ "$running" != "true" ] || [ "$tries" -gt 60 ]; then
        echo "The page did not start. The container's output:" >&2
        "$tool" logs "$name" >&2 || true
        echo "If it says \"No such command 'ui'\", the image is older than the page:" >&2
        echo "rebuild it with \`$tool build -t gnomad-toolbox .\` and run this again." >&2
        exit 1
    fi
    sleep 1
done

url="http://127.0.0.1:$port/?token=$token"
# Open the page through a redirect file in a private directory, so the token is not
# on the browser's command line either (as Jupyter does). printf is a shell
# built-in, so writing the file starts no process.
dir="$(mktemp -d)"
page="$dir/open.html"
printf '<!doctype html><meta http-equiv="refresh" content="0; url=%s">\n' "$url" >"$page"
printf '<p><a href="%s">Open the gnomad-toolbox page</a></p>\n' "$url" >>"$page"
if command -v open >/dev/null 2>&1; then
    open "$page"
elif command -v xdg-open >/dev/null 2>&1; then
    xdg-open "$page"
fi
(sleep 60 && rm -rf "$dir") >/dev/null 2>&1 &
echo "gnomad-toolbox page: $url"
echo "Stop it with: $tool stop $name"
