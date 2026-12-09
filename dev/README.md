# Developer scripts

Scripts used to build the offline fixtures in `tests/fixtures/` and the packaged release
metadata. None of them need Java, Hail, or GCP credentials: they read the public
`gcp-public-data--gnomad` bucket over anonymous HTTPS (`storage.googleapis.com`).

| Script | What it does | Output |
|---|---|---|
| `decode_hail_globals.py` | Decodes a Hail Table's globals (`freq_meta`, `freq_index_dict`, `vep_globals`, ...) with a pure-Python reader of Hail's native format | `tests/fixtures/public/*.globals.json` |
| `extract_constraint_rows.py` | Binary-searches the 575 MB v4.1.1 constraint TSV with range requests and keeps the MANE Select rows for a few genes | `tests/fixtures/public/constraint_v4.1.1_mane_select.json` |
| `build_release_metadata.py` | Summarizes the decoded globals into the small JSON shipped with the package, and copies each release table's key and row schema from its `metadata.json.gz` (for the column catalog) | `gnomad_toolbox/assistant/data/release_globals.json`, `gnomad_toolbox/assistant/data/table_schemas.json` |

The `metadata.json.gz` files in `tests/fixtures/public/` are copied as-is from each Hail
Table directory. They hold the full row and global schemas (`table_type`).
