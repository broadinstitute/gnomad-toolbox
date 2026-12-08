#!/bin/sh
# Start the gnomad-toolbox web page in a container and open it in your browser.
#
#   docker/open-ui.sh                        # Podman, port 8765
#   CONTAINER_TOOL=docker PORT=9000 docker/open-ui.sh
#
# Stop it with `podman stop gnomad-toolbox-ui` (it removes itself when stopped).
set -e
tool="${CONTAINER_TOOL:-podman}"
port="${PORT:-8765}"
name=gnomad-toolbox-ui
token="$(od -An -N16 -tx1 /dev/urandom | tr -d ' \n')"

"$tool" rm -f "$name" >/dev/null 2>&1 || true
"$tool" run -d --rm --name "$name" -p "127.0.0.1:$port:8765" \
    -e GNOMAD_TOOLBOX_UI_TOKEN="$token" \
    -v gnomad-toolbox-cache:/cache gnomad-toolbox ui >/dev/null

# Wait for the server to answer (any HTTP status means it is up).
tries=0
until curl -s -o /dev/null "http://127.0.0.1:$port/"; do
    tries=$((tries + 1))
    if [ "$tries" -gt 60 ]; then
        echo "The page did not start; see \`$tool logs $name\`." >&2
        exit 1
    fi
    sleep 1
done

url="http://127.0.0.1:$port/?token=$token"
if command -v open >/dev/null 2>&1; then
    open "$url"
elif command -v xdg-open >/dev/null 2>&1; then
    xdg-open "$url"
fi
echo "gnomad-toolbox page: $url"
echo "Stop it with: $tool stop $name"
