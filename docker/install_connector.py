"""
Install a GCS connector jar into pyspark and make Spark read the bucket anonymously.

Used by the Dockerfile in place of ``ADD --checksum``, which needs BuildKit, so the
image builds with any builder (Podman, Docker with or without BuildKit, Apple's
container).
"""

import argparse
import hashlib
import os
import urllib.request
from typing import List, Optional

import pyspark


def main(argv: Optional[List[str]] = None) -> None:
    """
    Download the jar, check its SHA-256, and install it.

    :param argv: Command-line arguments (default ``sys.argv[1:]``).
    :return: None.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("url", help="Connector jar URL.")
    parser.add_argument("sha256", help="Expected SHA-256 of the jar.")
    parser.add_argument(
        "--spark-home",
        default=os.path.dirname(pyspark.__file__),
        help="Spark installation (default: pyspark's own).",
    )
    args = parser.parse_args(argv)
    with urllib.request.urlopen(args.url, timeout=300) as response:
        data = response.read()
    digest = hashlib.sha256(data).hexdigest()
    if digest != args.sha256:
        raise SystemExit(f"{args.url} has SHA-256 {digest}, expected {args.sha256}")
    jar = os.path.join(args.spark_home, "jars", os.path.basename(args.url))
    with open(jar, "wb") as f:
        f.write(data)
    conf = os.path.join(args.spark_home, "conf")
    os.makedirs(conf, exist_ok=True)
    with open(os.path.join(conf, "spark-defaults.conf"), "a", encoding="utf-8") as f:
        f.write("spark.hadoop.fs.gs.auth.type UNAUTHENTICATED\n")
    print(f"installed {jar}")


if __name__ == "__main__":
    main()
