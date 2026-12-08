"""
Extract rows for a few genes from the public gnomAD constraint TSV without downloading it.

The v4.1.1 constraint metrics TSV (``gnomad.v4.1.1.constraint_metrics.tsv.bgz``) is
~575 MB, bgzipped, and sorted by gene symbol. This script binary-searches it with
anonymous HTTP range requests against the public bucket (a few MB transferred per
gene) and writes the MANE Select Ensembl transcript rows as JSON.

Usage::

    python dev/extract_constraint_rows.py PCSK9,DRD2,SCN2A out.json
"""

import json
import struct
import sys
import zlib

import httpx

URL = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/"
    "constraint/gnomad.v4.1.1.constraint_metrics.tsv.bgz"
)
COLUMNS = [
    "gene",
    "gene_id",
    "transcript",
    "canonical",
    "mane_select",
    "gene_flags",
    "constraint_flags",
    "lof.obs",
    "lof.exp",
    "lof.oe",
    "lof.oe_ci.lower",
    "lof.oe_ci.upper",
    "lof.oe_ci.upper_bin_percentile",
    "lof.pLI",
    "lof.z_score",
    "mis.obs",
    "mis.exp",
    "mis.oe",
    "mis.oe_ci.lower",
    "mis.oe_ci.upper",
    "mis.z_score",
    "syn.obs",
    "syn.exp",
    "syn.oe",
    "syn.z_score",
]


def blocks_from(buf: bytes):
    """
    Yield decompressed BGZF blocks, starting at the first block header in ``buf``.

    :param buf: Raw bytes from an arbitrary offset in a BGZF file.
    :return: Generator of decompressed block contents.
    """
    i = buf.find(b"\x1f\x8b\x08\x04")
    while i != -1 and i + 18 <= len(buf):
        if buf[i + 12 : i + 14] != b"BC":
            i = buf.find(b"\x1f\x8b\x08\x04", i + 1)
            continue
        bsize = struct.unpack("<H", buf[i + 16 : i + 18])[0] + 1
        if i + bsize > len(buf):
            return
        yield zlib.decompress(buf[i + 18 : i + bsize - 8], -15)
        i += bsize


def fetch_lines(offset: int, length: int) -> list:
    """
    Fetch complete TSV lines from a byte range of the remote file.

    :param offset: Byte offset to start at.
    :param length: Number of bytes to fetch.
    :return: List of complete lines (the partial first and last lines are dropped).
    """
    r = httpx.get(
        URL, headers={"Range": f"bytes={offset}-{offset + length - 1}"}, timeout=60
    )
    r.raise_for_status()
    text = b"".join(blocks_from(r.content))
    return text.split(b"\n")[1:-1]


def main(genes: list, out_path: str) -> None:
    """
    Binary-search the file for each gene and write its MANE Select rows.

    :param genes: Gene symbols.
    :param out_path: Output JSON path.
    :return: None.
    """
    size = int(httpx.head(URL, timeout=60).headers["Content-Length"])
    r = httpx.get(URL, headers={"Range": "bytes=0-200000"}, timeout=60)
    header = b"".join(blocks_from(r.content)).split(b"\n")[0].decode().split("\t")
    out = {
        "source": URL,
        "note": (
            "MANE Select ENST rows extracted with HTTP range requests (anonymous) "
            "from the public gnomAD bucket; file is sorted by gene symbol."
        ),
        "rows": {},
    }
    for gene in genes:
        target = gene.encode()
        lo, hi = 0, size
        while hi - lo > 1_000_000:
            mid = (lo + hi) // 2
            lines = fetch_lines(mid, 200_000)
            if lines and lines[0].split(b"\t")[0] < target:
                lo = mid
            else:
                hi = mid
        lines = fetch_lines(lo, hi - lo + 1_200_000)
        rows = [
            dict(zip(header, line.decode().split("\t")))
            for line in lines
            if line.split(b"\t")[0] == target
        ]
        for row in rows:
            if row["mane_select"] == "true" and row["transcript"].startswith("ENST"):
                out["rows"][gene] = {c: row.get(c) for c in COLUMNS}
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, sort_keys=True)


if __name__ == "__main__":
    main(sys.argv[1].split(","), sys.argv[2])
