#!/usr/bin/env bash
# Download all reference database sources and convert them to normalised FASTA.
#
# Reads datasets.yaml (repo root) for source URLs, extraction steps, and
# conversion commands. Each dataset is processed independently; pass one or
# more short_names as arguments to run only those datasets.
#
# Usage:
#   bash bin/build.sh                                        # download + convert all
#   bash bin/build.sh gtdb pr2                               # selected datasets
#   bash bin/build.sh --download-only                        # download + prepare only
#   bash bin/build.sh --convert-only                         # convert only (skip download)
#   bash bin/build.sh --skip-udb                             # skip the final UDB build
#   bash bin/build.sh --index-only                           # rebuild combined FASTA + UDB from existing per-dataset FASTAs
#   bash bin/build.sh --convert-only gtdb pr2                # flags and filters can combine
#   bash bin/build.sh --list                                 # print available datasets
#   bash bin/build.sh --config small12s.yaml                 # use a custom config file
#   bash bin/build.sh --output-name small_12s                # set output FASTA/UDB base name
#   bash bin/build.sh --wordlength 8                         # UDB k-mer length (default 12)
#   bash bin/build.sh --n-run-cap 5                          # longest run of N kept in the index (default 1; off to disable)
#   bash bin/build.sh --source-dir /path/to/storage           # store source data on external storage
#   bash bin/build.sh --output-dir /path/to/storage           # write FASTAs and UDB to external storage
#
# Requirements (cross-platform):
#   yq       mikefarah v4 — NOT the Python jq-wrapper 'yq' (https://github.com/mikefarah/yq)
#   vsearch  only for the final UDB build (https://github.com/torognes/vsearch)
#   python3  >= 3.9, plus per-converter deps (duckdb, pandas, openpyxl)
#   curl, unzip, tar

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CONFIG="$REPO_ROOT/datasets.yaml"
cd "$REPO_ROOT"

# ── dependency check ──────────────────────────────────────────────────────────
require_cmd() {  # require_cmd <command> <install hint>
    if ! command -v "$1" &>/dev/null; then
        echo "Error: '$1' is required but was not found on PATH." >&2
        echo "  Install: $2" >&2
        exit 1
    fi
}

# ── UDB verification helper (Tier 3) ─────────────────────────────────────────
# Emit up to <n> records from the start and <n> from the end of a FASTA, without
# reading the whole file: awk exits after n records, and tail seeks. Sampling the
# per-dataset parts rather than the combined FASTA guarantees every dataset is
# represented — including ones far smaller than an even step across the combined
# file would ever land on — and, because the parts are concatenated in order, the
# samples still span the whole index positionally.
sample_records() {  # sample_records <fasta> <n>
    local f="$1" n="$2"
    [[ -s "$f" ]] || return 0
    awk -v n="$n" '/^>/ { c++ } c > n { exit } { print }' "$f"
    # Via a temp file rather than `tail | awk`: awk exits as soon as it has n
    # records, tail then takes SIGPIPE, and under `set -o pipefail` that failure
    # propagates and kills the build. Writing 256 KB to disk avoids the pipe.
    local tmp
    tmp=$(mktemp)
    tail -c 262144 "$f" > "$tmp"
    awk -v n="$n" '
        /^>/ { started = 1; c++ }
        !started { next }
        c > n { exit }
        { print }' "$tmp"
    rm -f "$tmp"
}

# ── download verification (Tier 0) ────────────────────────────────────────────
# Runs on every downloaded file, and on every cached file before it is trusted.
# Catches the two failure modes that otherwise reach a shipped index silently:
# an endpoint returning an HTML error page, and a truncated archive.
verify_download() {  # verify_download <path>
    local f="$1" kind
    if [[ ! -s "$f" ]]; then
        echo "    verify: FAILED — empty file" >&2
        return 1
    fi
    kind=$(file -b "$f" 2>/dev/null || echo unknown)
    case "$kind" in
        *HTML*|*"XML document"*)
            echo "    verify: FAILED — got '$kind', i.e. an error page rather than data" >&2
            return 1 ;;
    esac
    case "$f" in
        *.zip)
            unzip -qt "$f" >/dev/null 2>&1 || { echo "    verify: FAILED — corrupt or truncated zip" >&2; return 1; } ;;
        *.tgz|*.tar.gz)
            tar -tzf "$f" >/dev/null 2>&1  || { echo "    verify: FAILED — corrupt or truncated tar.gz" >&2; return 1; } ;;
        *.gz)
            gzip -t "$f" 2>/dev/null       || { echo "    verify: FAILED — corrupt or truncated gzip" >&2; return 1; } ;;
    esac
    return 0
}

require_cmd yq      "mikefarah yq v4 — https://github.com/mikefarah/yq  (macOS: brew install yq; Linux: snap install yq, or download the binary)"
require_cmd curl    "your OS package manager  (Debian/Ubuntu: apt install curl; Fedora/RHEL: dnf install curl; macOS: brew install curl)"
require_cmd python3 "https://www.python.org  (Debian/Ubuntu: apt install python3; macOS: brew install python)"

# yq must be the mikefarah Go implementation v4. The Python 'yq' (a jq wrapper)
# and mikefarah v3 use incompatible syntax and would fail cryptically downstream.
yq_version="$(yq --version 2>&1 || true)"
if ! printf '%s\n' "$yq_version" | grep -Eq 'mikefarah|version v?4'; then
    echo "Error: the installed 'yq' is not the required mikefarah v4 implementation." >&2
    echo "  Found:    $yq_version" >&2
    echo "  Required: mikefarah yq v4 — https://github.com/mikefarah/yq" >&2
    echo "  (The Python 'yq' jq-wrapper and mikefarah v3 are NOT compatible.)" >&2
    exit 1
fi

# ── argument parsing ──────────────────────────────────────────────────────────
DO_DOWNLOAD=true
DO_CONVERT=true
DO_UDB=true
DO_INDEX_ONLY=false
REQUESTED=""   # colon-delimited list of requested short_names, empty = all
OUTPUT_NAME="gbif_dna_taxonomy_annotation"
# k-mer length for the UDB index. vsearch defaults to 8; 12 makes search ~2.4x
# faster because occurrences per k-mer fall as 1/4^k, and k-mer counting — not
# alignment — dominates search time on a reference this size. Measured on a 40%
# sample: 130 -> 309 seq/s, index 7.2 -> 7.4 GB, no hits lost above 97% identity.
# Losses concentrate below 92% (a seed needs k consecutive exact matches, and at
# 90% identity mismatches average ~10 bp apart), so species- and genus-level
# assignments are structurally unaffected. Gain saturates at 12; 13 adds ~3%.
# See "Index word length" in README.md for the full rationale.
WORDLENGTH=12
# Longest run of N kept in the combined FASTA and the UDB. vsearch scores N as a
# match for any base, so a GenBank gap placeholder matches whatever lands in it:
# a fungal ITS2 query hit ncbi_matk OR360811.1 at 100% inside its 510-N gap, and
# the real hit, 5.3 points lower, fell out of the identity window. 1 leaves no
# run worth matching. "off" indexes the sequences as converted. See "Runs of N".
N_RUN_CAP=1
SOURCE_DIR="$REPO_ROOT/source-data"
OUTPUT_DIR="$REPO_ROOT/output/fasta"
DATASET_FASTAS=()  # FASTAs produced by this run, in order
DO_LIST=false
CURL_PROGRESS="--no-progress-meter"
[[ -t 1 ]] && CURL_PROGRESS="--progress-bar"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --download-only) DO_CONVERT=false ;;
        --convert-only)  DO_DOWNLOAD=false ;;
        --skip-udb)      DO_UDB=false ;;
        --index-only)    DO_DOWNLOAD=false; DO_CONVERT=false; DO_INDEX_ONLY=true ;;
        --list|--help)   DO_LIST=true ;;  # handled after parsing (args are consumed by this loop)
        --config)
            shift
            [[ $# -eq 0 ]] && { echo "Error: --config requires a path argument" >&2; exit 1; }
            CONFIG="$1"
            # Resolve relative paths against repo root
            [[ "$CONFIG" != /* ]] && CONFIG="$REPO_ROOT/$CONFIG"
            [[ -f "$CONFIG" ]] || { echo "Error: config file not found: $CONFIG" >&2; exit 1; }
            ;;
        --output-name)
            shift
            [[ $# -eq 0 ]] && { echo "Error: --output-name requires a name argument" >&2; exit 1; }
            OUTPUT_NAME="$1"
            ;;
        --wordlength)
            shift
            [[ $# -eq 0 ]] && { echo "Error: --wordlength requires an integer argument" >&2; exit 1; }
            [[ "$1" =~ ^[0-9]+$ ]] && [[ "$1" -ge 3 ]] && [[ "$1" -le 15 ]] \
                || { echo "Error: --wordlength must be an integer 3-15 (got '$1')" >&2; exit 1; }
            WORDLENGTH="$1"
            ;;
        --n-run-cap)
            shift
            [[ $# -eq 0 ]] && { echo "Error: --n-run-cap requires an integer or 'off'" >&2; exit 1; }
            [[ "$1" == off ]] || { [[ "$1" =~ ^[0-9]+$ ]] && [[ "$1" -ge 1 ]]; } \
                || { echo "Error: --n-run-cap must be an integer >= 1 or 'off' (got '$1')" >&2; exit 1; }
            N_RUN_CAP="$1"
            ;;
        --source-dir)
            shift
            [[ $# -eq 0 ]] && { echo "Error: --source-dir requires a path argument" >&2; exit 1; }
            SOURCE_DIR="$1"
            [[ "$SOURCE_DIR" != /* ]] && SOURCE_DIR="$REPO_ROOT/$SOURCE_DIR"
            ;;
        --output-dir)
            shift
            [[ $# -eq 0 ]] && { echo "Error: --output-dir requires a path argument" >&2; exit 1; }
            OUTPUT_DIR="$1"
            [[ "$OUTPUT_DIR" != /* ]] && OUTPUT_DIR="$REPO_ROOT/$OUTPUT_DIR"
            ;;
        -*) echo "Unknown flag: $1" >&2; exit 1 ;;
        *)  REQUESTED="$REQUESTED:$1:" ;;
    esac
    shift
done

# ── helpers ───────────────────────────────────────────────────────────────────
count=$(yq '.datasets | length' "$CONFIG")

list_datasets() {
    for i in $(seq 0 $((count - 1))); do
        sn=$(yq ".datasets[$i].short_name" "$CONFIG")
        tg=$(yq ".datasets[$i].target_gene" "$CONFIG")
        ver=$(yq ".datasets[$i].version // \"?\"" "$CONFIG")
        sc=$(yq ".datasets[$i].taxonomic_scope" "$CONFIG")
        printf "  %-16s %-6s %-10s %s\n" "$sn" "$tg" "$ver" "$sc"
    done
}

if [[ "$DO_LIST" == true ]]; then
    echo "Available datasets:"
    list_datasets
    exit 0
fi

# --index-only rebuilds the combined FASTA and UDB from per-dataset FASTAs that are
# already on disk, skipping download and conversion. Reject the combinations that
# would quietly produce a partial or pointless index.
if [[ "$DO_INDEX_ONLY" == true ]]; then
    if [[ "$DO_UDB" != true ]]; then
        echo "Error: --index-only and --skip-udb are contradictory (nothing would be built)." >&2
        exit 1
    fi
    if [[ -n "$REQUESTED" ]]; then
        echo "Error: --index-only cannot be combined with a dataset filter." >&2
        echo "  The combined FASTA and UDB are built from ALL configured datasets; a filter" >&2
        echo "  would replace the full index with one covering only the named datasets." >&2
        exit 1
    fi
fi

# True when this run ends in a combined FASTA (+ UDB): either it converted the
# parts itself, or --index-only is reusing parts already on disk.
BUILD_COMBINED=false
[[ "$DO_CONVERT" == true || "$DO_INDEX_ONLY" == true ]] && BUILD_COMBINED=true

# vsearch is only needed for the final UDB build — check it before doing any work.
if [[ "$DO_UDB" == true && "$BUILD_COMBINED" == true ]]; then
    require_cmd vsearch "https://github.com/torognes/vsearch  (conda: conda install -c bioconda vsearch; Debian/Ubuntu: apt install vsearch; macOS: brew install vsearch)"
fi

# ── main loop ─────────────────────────────────────────────────────────────────
for i in $(seq 0 $((count - 1))); do
    short_name=$(yq ".datasets[$i].short_name" "$CONFIG")
    target_gene=$(yq ".datasets[$i].target_gene" "$CONFIG")

    # Skip if a filter was given and this dataset isn't in it
    if [[ -n "$REQUESTED" && "$REQUESTED" != *":$short_name:"* ]]; then
        continue
    fi

    # Under --index-only nothing happens per dataset — only the parts list is
    # resolved — so skip the banner and let the parts summary below speak.
    if [[ "$DO_INDEX_ONLY" != true ]]; then
        echo ""
        echo "════════════════════════════════════════"
        echo "  $short_name  ($target_gene)"
        echo "════════════════════════════════════════"

        dir="$SOURCE_DIR/$short_name"
        mkdir -p "$dir"
    fi

    # ── download endpoints ──────────────────────────────────────────────────
    if [[ "$DO_DOWNLOAD" == true ]]; then
        endpoint_count=$(yq ".datasets[$i].endpoints | length" "$CONFIG")
        curl_flags=$(yq ".datasets[$i].curl_flags // \"\"" "$CONFIG")

        if [[ "$endpoint_count" -eq 0 ]]; then
            echo "  No endpoints configured — skipping download."
        else
            for j in $(seq 0 $((endpoint_count - 1))); do
                url=$(yq ".datasets[$i].endpoints[$j]" "$CONFIG")
                filename=$(basename "$url")
                dest="$dir/$filename"

                if [[ -f "$dest" ]]; then
                    if verify_download "$dest"; then
                        echo "  Already present: $filename"
                    else
                        echo "  Cached $filename failed verification — re-downloading" >&2
                        rm -f "$dest"
                    fi
                fi

                if [[ ! -f "$dest" ]]; then
                    echo "  Downloading $filename …"
                    # Download to .part and rename only after verifying, so an
                    # interrupted transfer is never cached as complete.
                    rm -f "$dest.part"
                    # shellcheck disable=SC2086
                    curl -L --fail --show-error $CURL_PROGRESS \
                         --retry 3 --retry-delay 5 --connect-timeout 30 \
                         -w "    http %{http_code}  %{size_download} bytes  %{time_total}s\n" \
                         $curl_flags -o "$dest.part" "$url"
                    if ! verify_download "$dest.part"; then
                        rm -f "$dest.part"
                        echo "  Aborting: $filename did not verify." >&2
                        exit 1
                    fi
                    mv "$dest.part" "$dest"
                fi
            done
        fi

        # ── prepare (extraction etc.) ─────────────────────────────────────
        prepare_cmd=$(yq ".datasets[$i].prepare_cmd // \"\"" "$CONFIG")
        prepare_cmd="${prepare_cmd//source-data\//$SOURCE_DIR/}"
        prepare_sentinel=$(yq ".datasets[$i].prepare_sentinel // \"\"" "$CONFIG")
        prepare_sentinel="${prepare_sentinel//source-data\//$SOURCE_DIR/}"

        if [[ -n "$prepare_cmd" ]]; then
            if [[ -n "$prepare_sentinel" && -e "$prepare_sentinel" ]]; then
                echo "  Preparation already done (sentinel exists: $prepare_sentinel)"
            else
                echo "  Preparing …"
                eval "$prepare_cmd"
            fi
        fi
    fi

    # ── convert ─────────────────────────────────────────────────────────────
    # The parts list is derived from the config whenever a combined FASTA is being
    # built, including under --index-only. Only the commands are conditional, so
    # both modes resolve the same files in the same order from the same source.
    if [[ "$BUILD_COMBINED" == true ]]; then
        convert_cmd=$(yq ".datasets[$i].convert_cmd" "$CONFIG")
        convert_cmd="${convert_cmd//source-data\//$SOURCE_DIR/}"
        convert_cmd="$convert_cmd --output-dir \"$OUTPUT_DIR\""
        if [[ "$DO_CONVERT" == true ]]; then
            echo "  Converting …"
            eval "$convert_cmd"
        fi
        # Derive the output FASTA path: last positional argument before any -- flags
        fasta_stem=$(echo "$convert_cmd" | sed 's/ --[a-z].*//' | awk '{print $NF}')
        DATASET_FASTAS+=("$OUTPUT_DIR/${fasta_stem}.fasta")

        # ── post-process (e.g. within-species dedup) ──────────────────────
        postprocess_cmd=$(yq ".datasets[$i].postprocess_cmd // \"\"" "$CONFIG")
        postprocess_fasta=$(yq ".datasets[$i].postprocess_fasta // \"\"" "$CONFIG")
        if [[ -n "$postprocess_cmd" ]]; then
            postprocess_cmd="${postprocess_cmd//source-data\//$SOURCE_DIR/}"
            postprocess_cmd="${postprocess_cmd//output\/fasta\//$OUTPUT_DIR/}"
            if [[ "$DO_CONVERT" == true ]]; then
                echo "  Post-processing …"
                eval "$postprocess_cmd"
            fi
            if [[ -n "$postprocess_fasta" ]]; then
                # Use the post-processed FASTA in the combined output instead of the raw one.
                # (Index explicitly rather than [-1]; negative subscripts need bash 4.3+, not macOS 3.2.)
                DATASET_FASTAS[$((${#DATASET_FASTAS[@]} - 1))]="$OUTPUT_DIR/${postprocess_fasta}.fasta"
            fi
        fi
    fi

done

# ── concatenate all dataset FASTAs into one combined file ─────────────────────
if [[ "$BUILD_COMBINED" == true ]]; then
    mkdir -p "$OUTPUT_DIR"
    COMBINED="$OUTPUT_DIR/${OUTPUT_NAME}.fasta"
    echo ""
    echo "════════════════════════════════════════"
    echo "  Concatenating all FASTAs"
    echo "════════════════════════════════════════"

    parts=("${DATASET_FASTAS[@]+"${DATASET_FASTAS[@]}"}")

    if [[ ${#parts[@]} -eq 0 ]]; then
        echo "  No FASTAs were produced — nothing to concatenate." >&2
        exit 1
    fi

    # Check every part up front. cat would fail on a missing file anyway, but only
    # after writing a truncated combined FASTA, and an empty part would pass
    # silently and shrink the index with nothing to show why.
    missing=()
    for part in "${parts[@]}"; do
        [[ -s "$part" ]] || missing+=("$part")
    done
    if [[ ${#missing[@]} -gt 0 ]]; then
        echo "  ${#missing[@]} of ${#parts[@]} dataset FASTAs are missing or empty:" >&2
        for part in "${missing[@]}"; do echo "    $part" >&2; done
        if [[ "$DO_INDEX_ONLY" == true ]]; then
            echo "  --index-only reuses existing per-dataset FASTAs; run a conversion first." >&2
        fi
        exit 1
    fi
    echo "  ${#parts[@]} dataset FASTAs to combine"

    cat "${parts[@]}" > "$COMBINED"
    COUNT=$(grep -c "^>" "$COMBINED")
    echo "  Done — $COUNT sequences written to $COMBINED"

    # ── header shape check (Tier 2) ──────────────────────────────────────────
    # Every header must have 23 pipe-separated fields, no whitespace and no SQL
    # null marker. All three have actually happened, each silently, and none
    # was caught by a count: the sequences were intact and the totals right.
    #
    #   field count  NBDL's identifiedBy lists collectors as "Pogonoski | Bray",
    #                and the pipe is this header's own delimiter, so 28 records
    #                shifted every field after it.
    #   whitespace   PR2's typeStatus holds "type strain", and vsearch cuts a
    #                label at its first whitespace, so 641 references went into
    #                the index with 6 fields and no taxonomy at all.
    #   \N           a DwC export writes an unset field as the two characters
    #                \N, which in a rank column is a taxon name the consensus
    #                walk downstream will compare against a real one.
    #
    # --notrunclabels above makes the UDB itself safe from the second, but a
    # header with a space still breaks anything that splits on one, so it is
    # still a converter bug and still fails here.
    echo ""
    echo "  Checking header shape …"
    BADSHAPE=$(grep "^>" "$COMBINED" | awk -F'|' 'NF != 23 { print; if (++n == 5) exit }')
    BADSHAPE_N=$(grep "^>" "$COMBINED" | awk -F'|' 'NF != 23' | wc -l | tr -d ' ')
    BADSPACE_N=$(grep "^>" "$COMBINED" | grep -c ' ' || true)
    # The SQL null marker a DwC export writes for an unset field. In a rank
    # column it becomes a taxon name that a consensus walk will compare.
    BADNULL_N=$(grep "^>" "$COMBINED" | grep -c '\\N' || true)
    if [[ "$BADSHAPE_N" -gt 0 || "$BADSPACE_N" -gt 0 || "$BADNULL_N" -gt 0 ]]; then
        echo "  FAILED — the combined FASTA has malformed headers:" >&2
        [[ "$BADSHAPE_N" -gt 0 ]] && echo "    $BADSHAPE_N of $COUNT do not have 23 fields" >&2
        [[ "$BADSPACE_N" -gt 0 ]] && echo "    $BADSPACE_N of $COUNT contain whitespace" >&2
        [[ "$BADNULL_N"  -gt 0 ]] && echo "    $BADNULL_N of $COUNT contain a literal \\N" >&2
        echo "  e.g." >&2
        { [[ -n "$BADSHAPE" ]] && echo "$BADSHAPE"
          grep "^>" "$COMBINED" | grep ' ' | head -2
          grep "^>" "$COMBINED" | grep '\\N' | head -2; } \
            | head -5 | cut -c1-160 | sed 's/^/    /' >&2
        echo "  Fix the converter that produced them; do not index this FASTA." >&2
        exit 1
    fi
    echo "  OK — all $COUNT headers have 23 fields, no whitespace, no null markers"

    # ── cap runs of N ────────────────────────────────────────────────────────
    # The per-dataset FASTAs keep the sequences exactly as converted; only the
    # combined FASTA, and so the UDB, is capped. Every run shortened is listed in
    # the manifest with its original position and length, so a capped reference
    # can always be traced back to what its source published.
    #
    # A record left shorter than 32 bases is dropped here and listed, not left
    # for vsearch to discard: --makeudb_usearch drops anything under 32 without
    # failing, so the index would hold fewer records than the FASTA it was built
    # from, with a line in its log the only sign. Capping the 2026-09-30 index
    # left nine nbdl_12s records, nothing but N, one base long.
    NRUN_MANIFEST="$OUTPUT_DIR/${OUTPUT_NAME}.n_runs_capped.tsv"
    NRUN_DROPPED="$OUTPUT_DIR/${OUTPUT_NAME}.dropped_too_short.tsv"
    if [[ "$N_RUN_CAP" == off ]]; then
        echo ""
        echo "  Runs of N: not capped (--n-run-cap off)"
        rm -f "$NRUN_MANIFEST" "$NRUN_DROPPED"
    else
        echo ""
        echo "  Capping runs of N at $N_RUN_CAP …"
        python3 "$REPO_ROOT/bin/cap_n_runs.py" --cap "$N_RUN_CAP" \
            --manifest "$NRUN_MANIFEST" --dropped "$NRUN_DROPPED" \
            < "$COMBINED" > "$COMBINED.tmp"
        mv "$COMBINED.tmp" "$COMBINED"
        CAPPED_COUNT=$(grep -c "^>" "$COMBINED")
        DROPPED_COUNT=$(( $(wc -l < "$NRUN_DROPPED") - 1 ))
        if [[ $(( CAPPED_COUNT + DROPPED_COUNT )) -ne "$COUNT" ]]; then
            echo "  FAILED — capping lost records: $COUNT in, $CAPPED_COUNT written, $DROPPED_COUNT dropped" >&2
            exit 1
        fi
        echo "  Manifest: $NRUN_MANIFEST"
        if [[ "$DROPPED_COUNT" -gt 0 ]]; then
            echo "  Dropped $DROPPED_COUNT records under 32 bases after capping, listed in $NRUN_DROPPED:"
            tail -n +2 "$NRUN_DROPPED" | head -5 | cut -f1-5 | sed 's/^/    /'
            [[ "$DROPPED_COUNT" -gt 5 ]] && echo "    …"
        fi
        COUNT="$CAPPED_COUNT"
    fi

    # ── build vsearch UDB index ───────────────────────────────────────────────
    if [[ "$DO_UDB" == true ]]; then
        echo ""
        echo "════════════════════════════════════════"
        echo "  Building vsearch UDB"
        echo "════════════════════════════════════════"
        UDB="$OUTPUT_DIR/${OUTPUT_NAME}.udb"
        LOG="$OUTPUT_DIR/${OUTPUT_NAME}.log"
        echo "  Word length: $WORDLENGTH"
        # --notrunclabels or vsearch cuts every label at its first whitespace,
        # keeping only the fields before it and silently discarding the rest of
        # the 23. A search against such an index returns a reference with no
        # taxonomy and no source, so it contributes nothing to a consensus and
        # can be selected as a nameless answer. It is invisible in the build:
        # the sequence is intact, the counts are right, the self-hit test below
        # passes. 641 PR2 references were in that state in the 2026-09-30 index,
        # from the single value `type strain` in their typeStatus field.
        vsearch --makeudb_usearch "$COMBINED" --output "$UDB" --log "$LOG" \
                --notrunclabels --wordlength "$WORDLENGTH"
        echo "  Done — $UDB"

        # ── self-hit smoke test (Tier 3) ─────────────────────────────────────
        # Every count-based check above can pass on a corrupt UDB. This one
        # cannot: sequences taken from the combined FASTA must find themselves
        # in the index that was just built from it.
        echo ""
        echo "  Verifying UDB — self-hit query …"
        SAMPLE="$OUTPUT_DIR/.udb_selftest.fasta"
        HITS="$OUTPUT_DIR/.udb_selftest.tsv"
        PER_PART=4
        : > "$SAMPLE"
        for part in "${parts[@]}"; do
            sample_records "$part" "$PER_PART" >> "$SAMPLE"
        done
        # The parts are uncapped; cap the sample the same way as the index, or a
        # reference with a long gap cannot find itself at >=99%.
        if [[ "$N_RUN_CAP" != off ]]; then
            python3 "$REPO_ROOT/bin/cap_n_runs.py" --cap "$N_RUN_CAP" \
                --manifest /dev/null --dropped /dev/null \
                < "$SAMPLE" > "$SAMPLE.tmp" 2>/dev/null
            mv "$SAMPLE.tmp" "$SAMPLE"
        fi
        # Key on the WHOLE header, which is what vsearch reports in blast6out
        # column 1 (headers contain no whitespace, so nothing is truncated).
        # Keying on the first field instead would merge distinct records: one
        # GenBank accession appears across several MIDORI gene sets, since a
        # mitochondrial genome contributes a region per gene. sort -u also
        # absorbs a genuine duplicate if a part is smaller than the tail window.
        got=$(awk '/^>/ { print substr($0, 2) }' "$SAMPLE" | sort -u | wc -l | tr -d ' ')
        echo "  Sampled $got sequences from ${#parts[@]} datasets"

        VERR="$OUTPUT_DIR/.udb_selftest.err"
        vsearch --usearch_global "$SAMPLE" --db "$UDB" \
                --id 0.99 --maxaccepts 1 --maxhits 1 --maxrejects 32 \
                --blast6out "$HITS" --quiet --threads 4 2>"$VERR"

        # vsearch prints "WARNING: Wordlength adjusted to N as indicated in UDB
        # file" whenever a UDB stores anything other than its own default of 8 —
        # which is exactly the normal case here. Left as-is it reads like a fault,
        # so report the stored word length plainly and reserve the warning for the
        # thing that would actually be wrong: a value we did not ask for.
        udb_wordlength=$(sed -n 's/.*Wordlength adjusted to \([0-9]*\) as indicated in UDB file.*/\1/p' "$VERR" | head -1)
        # Silence means the UDB stores vsearch's default.
        [[ -n "$udb_wordlength" ]] || udb_wordlength=8
        if [[ "$udb_wordlength" == "$WORDLENGTH" ]]; then
            echo "  Index word length: $udb_wordlength, as requested"
        else
            echo "  WARNING: index word length is $udb_wordlength but $WORDLENGTH was requested —" >&2
            echo "           the UDB was not built with the intended setting." >&2
        fi
        # Pass through anything else vsearch reported; only the line above is ours to explain.
        grep -v 'Wordlength adjusted to' "$VERR" | grep -v '^[[:space:]]*$' >&2 || true

        matched=$(awk -F'\t' '$3 >= 99.0 {print $1}' "$HITS" | sort -u | wc -l | tr -d ' ')
        if [[ "$got" -eq 0 ]]; then
            echo "  UDB self-hit test FAILED — could not sample the combined FASTA." >&2
            exit 1
        fi
        pct=$(( matched * 100 / got ))
        echo "  Self-hit: $matched/$got ($pct%) sampled sequences found themselves at >=99% identity"
        if [[ "$pct" -lt 95 ]]; then
            echo "  UDB self-hit test FAILED (<95%) — the index is incomplete or corrupt." >&2
            echo "  Leaving $SAMPLE and $HITS in place for inspection." >&2
            exit 1
        fi
        rm -f "$SAMPLE" "$HITS" "$VERR"
        echo "  UDB verified."
    fi
fi

echo ""
echo "Done."
