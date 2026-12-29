# sequence-annotation-db-build

Builds a combined [vsearch](https://github.com/torognes/vsearch) UDB reference database from
public DNA reference sources.

The build downloads each source listed in `datasets.yaml`, converts it to a common FASTA header
format, concatenates everything, and indexes the result. One command, one config file, two
artefacts: a combined FASTA and the UDB built from it.

---

## Requirements

| Tool | Notes |
|---|---|
| `yq` | **mikefarah v4** — *not* the Python jq-wrapper of the same name. The build checks this and fails fast. `brew install yq` / `snap install yq` |
| `vsearch` | Only needed for the final UDB build. `conda install -c bioconda vsearch`, `apt install vsearch`, `brew install vsearch` |
| `curl`, `unzip`, `tar` | Usually present |
| `python3` | >= 3.9 |
| Python packages | `duckdb`, `pandas`, `openpyxl` — `pip install duckdb pandas openpyxl` |

Linux and macOS both work. No network access is needed beyond the source endpoints and, for
one dataset, the NCBI Entrez API.

## Resource requirements

Measured on a full 26-source build (2026-09), sizes as `ls -lh` reports them:

| | |
|---|---|
| Wall time | ~60 min |
| Downloaded sources | ~11 GB |
| Combined FASTA | ~4.7 GB |
| UDB | ~18 GB |
| Peak RAM | ~9 GB (the vsearch index build) |
| **Free disk needed** | **~35 GB**, sources and outputs combined |

Sources and outputs can live on separate volumes — see `--source-dir` and `--output-dir`.

### Index word length

The UDB is built with `--wordlength 12`, not vsearch's default of 8. Occurrences per
k-mer fall as 1/4^k, and on a reference this size k-mer counting rather than alignment
dominates search time, so a longer word makes search roughly 2.4x faster. Benchmarked on
a 40% sample: 130 to 309 sequences/sec, with no hits lost above 97% identity. Losses
concentrate below 92% — a seed needs k consecutive exact matches, and at 90% identity
mismatches average only ~10 bp apart — so species- and genus-level assignments are
unaffected. The gain saturates at 12; 13 adds ~3%.

Override with `--wordlength N` to compare. Two things to know when you do:

- **The index grows by a fixed 64 MiB**, not proportionally: k=12 needs 4^12 buckets
  regardless of how much reference data there is, at 4 bytes each. Measured delta on a
  test build was 63.8 MiB against that theoretical 64 MiB. Negligible on a full build,
  but it dominates a small one — a 1,160-sequence index goes from 8.5 MiB at k=8 to
  72.3 MiB at k=12, almost entirely empty bucket table.
- **A search adopts the word length stored in the UDB**, so the server needs no matching
  flag; point it at the new index and it uses k=12.

### Runs of N

Runs of `N` longer than one base are shortened to a single `N` in the combined FASTA and
the UDB (`--n-run-cap`, default 1). vsearch scores `N` as a match for any base, so a
GenBank gap placeholder matches whatever lands in it. In the 2026-09-30 index a 262 bp
fungal ITS2 query hit `ncbi_matk` OR360811.1 at 100% identity, 0 mismatches, entirely
inside that record's 510-`N` gap. The real hit, UNITE at 94.7%, then fell outside a
4-point identity window downstream and was dropped.

That index held 43,447 sequences (0.86%) with a run of 5 or more, 10,618 with a run of
100 or more, and runs up to 1,464 bases. They are concentrated in sources taken straight
from GenBank: `bell_brosi_rbcl` 4.1% of its sequences, `ncbi_matk` and several MIDORI gene
sets about 2.5%, `its2_global` 1.9%. PR2, RefSeq ITS, BOLDistilled and UNITE carry runs no
longer than 2, 3, 21 and 40 bases.

A cap of 1 leaves no run worth matching. A cap of 5 would match how GBIF sanitises query
sequences, but each capped run would still count as up to 5 free matches: 2.5 identity
points on a 200 bp query, inside the window.

Every known base is kept and every record keeps its accession; only the placeholder
shrinks. The per-source FASTAs are left as converted, and every shortened run is listed in
`<output-name>.n_runs_capped.tsv` with the record's id, source, marker, original length,
the run's start and its original length. A record left shorter than 32 bases is dropped and
listed in `<output-name>.dropped_too_short.tsv`; vsearch would otherwise discard it
silently. In the 2026-09-30 index that was nine `nbdl_12s` records made of nothing but `N`.
`--n-run-cap off` indexes the sequences as converted.

## Quick start

```bash
git clone <this repo> && cd sequence-annotation-db-build

cp .env.example .env          # optional, see Secrets below
bash bin/build.sh --list      # show the configured sources
bash bin/build.sh             # full build
```

Outputs land in `output/fasta/`:

```
gbif_dna_taxonomy_annotation.fasta   combined, all sources
gbif_dna_taxonomy_annotation.udb     the vsearch index
gbif_dna_taxonomy_annotation.log     vsearch's own build log
gbif_dna_taxonomy_annotation.n_runs_capped.tsv   every run of N shortened, see "Runs of N"
gbif_dna_taxonomy_annotation.dropped_too_short.tsv   records under 32 bases after capping
<source>.fasta                       one per source, kept for inspection
```

Both the name and the location are configurable (`--output-name`, `--output-dir`).

## Options

```
bash bin/build.sh                              full build
bash bin/build.sh gtdb pr2                     only the named sources  (see caveat below)
bash bin/build.sh --list                       list configured sources and exit
bash bin/build.sh --download-only              fetch and extract, no conversion
bash bin/build.sh --convert-only               convert from already-downloaded sources
bash bin/build.sh --skip-udb                   build the combined FASTA but not the index
bash bin/build.sh --index-only                 rebuild the combined FASTA and UDB only
bash bin/build.sh --config other.yaml          use a different config file
bash bin/build.sh --output-name small_12s      name the combined FASTA/UDB
bash bin/build.sh --wordlength 8               UDB k-mer length, 3-15 (default 12)
bash bin/build.sh --n-run-cap 5                longest run of N kept, or off (default 1)
bash bin/build.sh --source-dir  /mnt/data      where downloads are stored
bash bin/build.sh --output-dir  /mnt/data/out  where FASTAs and the UDB are written
```

Flags and source filters combine.

Downloads are cached: a source already present and passing verification is not re-fetched, so a
re-run after a failure resumes rather than starting over.

`--index-only` reuses the per-dataset FASTAs already in the output directory: it re-derives the
same parts list from the config, concatenates, rebuilds the UDB and verifies it, without
downloading or converting anything. Use it to re-index with different settings — a new
`--wordlength`, say — without spending the ~25 minutes of conversion that would produce
identical per-dataset files. It fails if any part is missing, and refuses a dataset filter,
since either would silently yield an index covering less than the full reference.

## Secrets

Only one source needs credentials. `ncbi_matk` queries the NCBI Entrez API live at convert time
and has no static download.

```bash
cp .env.example .env     # then fill in NCBI_API_KEY
set -a; source .env; set +a
```

The build runs without a key at NCBI's anonymous rate limit of 3 requests/sec; with one it gets
10/sec. A key is free from https://www.ncbi.nlm.nih.gov/account/ → Settings → API Key Management.

`.env` is gitignored. Never commit it.

## Configuration

`datasets.yaml` is the whole configuration. Each entry describes one source:

```yaml
- short_name: gtdb                      # identifier; names the output FASTA and source dir
  version: R220                         # informational only, not verified — see Caveats
  target_gene: SSU_rRNA_16S_prokaryotic # written verbatim into every header of this source
  taxonomic_scope: Bacteria and Archaea # informational
  citation: >
    Parks DH et al. (2022) ...
  endpoints:                            # downloaded to <source-dir>/<short_name>/
    - https://data.gtdb.ecogenomic.org/...
  curl_flags: --insecure                # optional, appended to the curl call
  prepare_cmd: tar -xzf ...             # optional, run after download (extraction, renames)
  prepare_sentinel: source-data/...     # optional, skip prepare_cmd if this path exists
  convert_cmd: python3 converters/gtdb_to_fasta.py ...   # required
  postprocess_cmd: python3 converters/duplicate_analysis.py ...  # optional
  postprocess_fasta: gtdb_16s_deduped   # optional, use this FASTA in the combined output
```

In `prepare_cmd`, `convert_cmd` and `postprocess_cmd`, the literal prefixes `source-data/` and
`output/fasta/` are rewritten to the active `--source-dir` and `--output-dir`. Write them as
those literals and the paths follow wherever the build is pointed.

`target_gene` is copied into the header of every sequence from that source and is what
downstream consumers filter on, so keep the values consistent across sources.

### Adding a source

Add an entry, and point `convert_cmd` at a script in `converters/` that emits the shared header
format. Existing converters cover Darwin Core archives, plain and gzipped FASTA with various
header conventions, Excel, and a live NCBI query — one of them is usually close to what a new
source needs.

### Header format

Every converter emits the same 23 pipe-separated fields:

```
>ID|accessionNumber|scientificName|decimalLatitude|decimalLongitude|typeStatus|catalogueNumber|
 identifiedBy|taxonRank|country|locality|basisOfRecord|higherClassification|dataset|targetGene|
 domain|kingdom|phylum|class|order|family|genus|species
```

Empty fields are allowed; the count is not. A field value must contain none of:

| | why |
|---|---|
| `\|` or `>` | the field delimiter and the record marker — the converters strip both |
| whitespace | `vsearch --makeudb_usearch` cuts a label at its first whitespace, so everything after it is dropped from the index — the converters replace it with `_` |
| a literal `\N` | the SQL null marker a DwC export writes for an unset field; in a rank column it becomes a taxon name the consensus walk downstream will compare |

All three have reached a shipped index. `bin/build.sh` now fails on any of them
before building the UDB — see Verification below.

## Verification

Three checks run automatically and fail the build:

- **Every download** is checked for being empty, being an HTML error page rather than data, and
  for archive integrity (`unzip -t` / `tar -tzf` / `gzip -t`). Cached files are re-checked
  before reuse and re-fetched if they fail. Downloads land in `.part` files and are renamed only
  after passing, so an interrupted transfer is never cached as complete.
- **Every header in the combined FASTA** must have 23 fields, no whitespace and no literal
  `\N`, checked before the UDB is built. Each of those three has shipped silently in a past
  index: the sequence was intact, the record count was right, and the self-hit test below
  passed, while the taxonomy was gone or wrong.

- **Capping runs of `N`** must account for every record: written, or listed as dropped.

- **The finished UDB** is queried with ~200 sequences sampled from every source, capped the
  same way as the index. Each must find
  itself at >=99% identity; below 95% the build fails and leaves the sample and results in
  `output/fasta/.udb_selftest.*` for inspection. This is the only check that catches a
  structurally plausible but corrupt index.

## Running on a schedule

- Allow well over an hour. `ncbi_matk` is a live API query whose duration depends on NCBI and
  which produces no progress output while running.
- Log to a file; the progress bar is automatically suppressed when stdout is not a terminal.
- The build is resumable — cached, verified downloads are skipped on a re-run.
- Exit code is non-zero on failure. There is no partial-success mode: see Caveats.

## Caveats

These are known and deliberate to leave visible rather than hide.

- **A filtered run rebuilds the combined FASTA and UDB from only the selected sources.**
  `bash bin/build.sh gtdb` will replace a full combined index with a gtdb-only one. Use
  `--skip-udb`, or a separate `--output-dir`, when building a subset — then `--index-only`
  to rebuild the full index once the part is refreshed. (`--index-only` itself rejects a
  filter for this reason.)
- **One failing source aborts the whole run.** There is no per-source error isolation and no
  summary of what succeeded.
- **Outputs are written in place.** A crash or a full disk during concatenation or indexing
  leaves a truncated artefact where a working one was. There is no atomic promote step and no
  free-space preflight.
- **Most endpoint URLs pin a version** (`GB269`, release dates, `v5.1.0.0`). When an upstream
  rotates, the download fails and the entry needs updating. `version:` in the config is a label,
  not something the build verifies. The exception is `boldistilled`, whose endpoint always
  serves the current release; its converter resolves the release from the extracted filenames
  and records it in `<output>.fasta.version`.
- **`curl_flags: --insecure` is set on the MIDORI sources**, disabling TLS verification for
  those downloads.
- **UNITE is fetched from a mirror** because the official URL sits behind a click-through
  agreement — see the comment on that entry.
