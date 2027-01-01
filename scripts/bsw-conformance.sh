#!/usr/bin/env bash
# Compare the banded Smith-Waterman kernels with upstream's own, on random extensions.
# In rare cases upstream's result depends on the other extensions in the same vector, or on stale
# cells, see BWA_MEM2-B026 in UPSTREAM_BUGS.md. So each one runs there both in its batch and on its
# own, and one of the two results has to match.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CPP_DIR="${CPP_DIR:-$ROOT/bwa-mem2}"
OUT_DIR="${OUT_DIR:-$ROOT/.tmp/bsw_conformance}"
CXXFLAGS="${CXXFLAGS:--mavx512bw}"
SEEDS="${SEEDS:-1 2 3}"
BATCHES="${BATCHES:-500}"

mkdir -p "$OUT_DIR"
g++ -O3 -fpermissive -w $CXXFLAGS -I"$CPP_DIR/src" -I"$CPP_DIR/ext/safestringlib/include" \
  -o "$OUT_DIR/harness" "$ROOT/scripts/bsw-conformance/harness.cpp" "$CPP_DIR/src/bandedSWA.cpp"

for seed in $SEEDS; do
  python3 "$ROOT/scripts/bsw-conformance/generate.py" "$seed" "$BATCHES" >"$OUT_DIR/cases"
  "$OUT_DIR/harness" <"$OUT_DIR/cases" >"$OUT_DIR/expected"
  "$OUT_DIR/harness" alone <"$OUT_DIR/cases" >"$OUT_DIR/expected_alone"
  BSW_CASES="$OUT_DIR/cases" BSW_EXPECTED="$OUT_DIR/expected" \
    BSW_EXPECTED_ALONE="$OUT_DIR/expected_alone" \
    cargo test --release --lib vector_kernels_match_upstream_dump -- --ignored --nocapture
done
