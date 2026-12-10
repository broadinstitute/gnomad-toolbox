# The gnomad-toolbox CLI and MCP server, with Java 11, Hail, and the GCS connector set
# up to read the public gnomAD bucket without a Google account. Any tool that builds
# and runs Docker (OCI) images works: Podman, Docker, Colima, or Apple's container.
#
#   podman build -t gnomad-toolbox .
#   podman run --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox variant 1-55051215-G-GA
#   podman run -i --rm -v gnomad-toolbox-cache:/cache gnomad-toolbox mcp
#   docker/open-ui.sh    (the web page, opened in your browser)
#
# The image is built for the builder's CPU: arm64 on Apple silicon, amd64 on Intel.
# Hail 0.2.135 ships its own native library only for x86-64 Linux. The toolbox's
# lookups do not load it (checked by logging the JVM's class loading); for Hail's
# supported platform, build with --platform linux/amd64.

ARG PYTHON_VERSION=3.11

FROM docker.io/library/eclipse-temurin:11-jre AS java

FROM docker.io/library/python:${PYTHON_VERSION}-slim-bookworm

# Hail's install docs ask for Java 11, g++, BLAS, and LAPACK. g++ also builds the
# dependencies with no Linux wheels (annoy; hdbscan on arm64).
RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ libopenblas0 liblapack3 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=java /opt/java/openjdk /opt/java/openjdk
ENV JAVA_HOME=/opt/java/openjdk \
    PATH=/opt/java/openjdk/bin:$PATH \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    GNOMAD_TOOLBOX_CACHE_DIR=/cache \
    MPLCONFIGDIR=/cache/matplotlib

WORKDIR /src
# The versions the tests ran with (docker/lock.py writes constraints.txt).
COPY docker/requirements.txt docker/constraints.txt docker/install_connector.py docker/
RUN pip install -r docker/requirements.txt -c docker/constraints.txt

# gcs-connector 3.1.x is the newest line built for Java 11; the install-gcs-connector
# script fetches 4.x, which needs Java 17. Keep the URL and checksum in step with
# gnomad_toolbox/assistant/environment.py (a test checks this).
RUN python docker/install_connector.py \
    https://repo1.maven.org/maven2/com/google/cloud/bigdataoss/gcs-connector/3.1.24/gcs-connector-3.1.24-shaded.jar \
    5620c3792efe43f43590c8da4dff8b892e91eaab69dee0a06c6ebcfdf70e4ae3

# The toolbox itself; its dependencies are pinned above.
COPY setup.py MANIFEST.in README.md requirements.txt requirements-mcp.txt ./
COPY gnomad_toolbox gnomad_toolbox
RUN pip install --no-deps .

RUN useradd --create-home --uid 1000 gnomad \
    && mkdir -p /cache /work \
    && chown gnomad /cache /work
COPY docker/entrypoint.sh /usr/local/bin/gnomad-toolbox-entrypoint
USER gnomad
WORKDIR /work

# Fail the build if Java or the connector is wrong.
RUN gnomad-toolbox doctor --offline

# The web page (`ui`).
EXPOSE 8765
ENTRYPOINT ["gnomad-toolbox-entrypoint"]
CMD ["--help"]
