"""
Decode the globals of a public gnomAD Hail Table without Java.

Downloads ``globals/metadata.json.gz`` (codec spec) and ``globals/parts/part-0``
(encoded data) for a Hail Table from the public bucket over anonymous HTTPS, decodes
them with a small pure-Python reader of Hail's native format, and writes JSON.

Supports the subset of the format used by gnomAD release globals:
``LEB128BufferSpec -> BlockingBufferSpec -> ZstdBlockBufferSpec -> StreamBlockBufferSpec``
with ETypes EBaseStruct, EArray, EBinary, EInt32, EInt64, EFloat64, and EBoolean.

Usage::

    python dev/decode_hail_globals.py \
        release/4.1.1/ht/exomes/gnomad.exomes.v4.1.1.sites.ht out.json
"""

import gzip
import json
import re
import struct
import sys

import httpx
import zstandard

BUCKET_URL = "https://storage.googleapis.com/gcp-public-data--gnomad"


def parse_etype(s: str, i: int = 0) -> tuple:
    """
    Parse a Hail EType string.

    :param s: EType string, e.g. ``+EBaseStruct{a:+EInt32}``.
    :param i: Index to start parsing at.
    :return: Tuple of ((kind, required, extra), next index).
    """
    required = s[i] == "+"
    if required:
        i += 1
    name = re.match(r"E[A-Za-z0-9]+", s[i:]).group(0)
    i += len(name)
    if name == "EBaseStruct":
        i += 1  # "{"
        fields = []
        while s[i] != "}":
            if s[i] == "`":
                j = s.index("`", i + 1)
                fname, i = s[i + 1 : j], j + 1
            else:
                j = s.index(":", i)
                fname, i = s[i:j], j
            ftype, i = parse_etype(s, i + 1)
            fields.append((fname, ftype))
            if s[i] == ",":
                i += 1
        return ("struct", required, fields), i + 1
    if name == "EArray":
        elem, i = parse_etype(s, i + 1)
        return ("array", required, elem), i + 1
    return (name, required, None), i


def decompress(raw: bytes) -> bytes:
    """
    Undo Hail's StreamBlock and ZstdBlock buffering.

    :param raw: Raw part-file bytes.
    :return: Decompressed LEB128-encoded stream.
    """
    out = bytearray()
    pos = 0
    dctx = zstandard.ZstdDecompressor()
    while pos < len(raw):
        (block_len,) = struct.unpack_from("<i", raw, pos)
        block = raw[pos + 4 : pos + 4 + block_len]
        pos += 4 + block_len
        (decompressed_len,) = struct.unpack_from("<i", block, 0)
        out += dctx.decompress(block[4:], max_output_size=decompressed_len)
    return bytes(out)


class Reader:
    """
    Cursor over a decompressed Hail value stream.

    :param data: Decompressed bytes.
    """

    def __init__(self, data: bytes):
        self.data = data
        self.pos = 0

    def byte(self) -> int:
        """Read one byte."""
        b = self.data[self.pos]
        self.pos += 1
        return b

    def leb128(self) -> int:
        """Read an unsigned LEB128 integer."""
        result = shift = 0
        while True:
            b = self.byte()
            result |= (b & 0x7F) << shift
            shift += 7
            if not b & 0x80:
                return result

    def int32(self) -> int:
        """Read a LEB128-encoded 32-bit signed integer."""
        v = self.leb128() & 0xFFFFFFFF
        return v - (1 << 32) if v >= 1 << 31 else v

    def int64(self) -> int:
        """Read a LEB128-encoded 64-bit signed integer."""
        v = self.leb128() & 0xFFFFFFFFFFFFFFFF
        return v - (1 << 64) if v >= 1 << 63 else v

    def float64(self) -> float:
        """Read a little-endian float64."""
        (v,) = struct.unpack_from("<d", self.data, self.pos)
        self.pos += 8
        return v

    def take(self, n: int) -> bytes:
        """Read ``n`` raw bytes."""
        b = self.data[self.pos : self.pos + n]
        self.pos += n
        return b

    def missing_bits(self, n: int) -> list:
        """Read a bitmap of ``n`` missingness flags."""
        bits = self.take((n + 7) // 8)
        return [(bits[k // 8] >> (k % 8)) & 1 for k in range(n)]

    def read(self, etype: tuple):
        """
        Read a value of the given EType.

        :param etype: Parsed EType from :func:`parse_etype`.
        :return: Decoded Python value.
        """
        kind, _, extra = etype
        if kind == "struct":
            optional = [name for name, t in extra if not t[1]]
            missing = dict(zip(optional, self.missing_bits(len(optional))))
            return {
                name: None if missing.get(name) else self.read(t) for name, t in extra
            }
        if kind == "array":
            n = self.int32()
            missing = self.missing_bits(n) if not extra[1] else [0] * n
            return [None if missing[k] else self.read(extra) for k in range(n)]
        readers = {
            "EBinary": lambda: self.take(self.int32()).decode("utf-8"),
            "EInt32": self.int32,
            "EInt64": self.int64,
            "EFloat64": self.float64,
            "EBoolean": lambda: bool(self.byte()),
        }
        return readers[kind]()


def main(ht_path: str, out_path: str) -> None:
    """
    Download, decode, and write the globals of a public gnomAD Hail Table.

    :param ht_path: Path of the Hail Table within the public bucket.
    :param out_path: Output JSON path.
    :return: None.
    """
    base = f"{BUCKET_URL}/{ht_path}/globals"
    meta = json.loads(
        gzip.decompress(httpx.get(f"{base}/metadata.json.gz", timeout=60).content)
    )
    etype, _ = parse_etype(meta["_codecSpec"]["_eType"])
    reader = Reader(decompress(httpx.get(f"{base}/parts/part-0", timeout=60).content))
    assert reader.byte() == 1, "expected a row marker"
    value = reader.read(etype)
    assert reader.byte() == 0, "expected the end-of-partition marker"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(
            {
                "source": base,
                "decoded_with": "dev/decode_hail_globals.py (pure Python, no Java)",
                "globals": value,
            },
            f,
            indent=1,
        )


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
