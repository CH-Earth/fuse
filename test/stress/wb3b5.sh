#!/usr/bin/env bash
# Run from a checkout. Use the frozen R scripts and binaries after staging.
set -euo pipefail
repo="$(cd "$(dirname "$0")/../.." && pwd)"
base="$HOME/data/fuse/century"
archive="$base/executables/WB3b5"
manifest="$archive/manifest_four_way.R"
result="$base/stress/fourway_112x100_wb3b5"
stage() {
  local modern="$repo/cmake-build-wb3b5-ON/bin/fuse.exe"
  local legacy="$HOME/models/fuse-legacy/bin/fuse.exe"
  if [[ ! -x "$modern" || ! -x "$legacy" ]]; then
    echo "Expected executable files $modern and $legacy" >&2
    exit 1
  fi
  Rscript -e 'stopifnot(requireNamespace("ncdf4",quietly=TRUE))'
  mkdir -p "$base/executables"
  if [[ -e "$archive" || -e "$result" ]]; then
    echo "WB3b5 already exists. Use pilot or full to resume the existing experiment." >&2
    exit 1
  fi
  mkdir "$archive"
  cp "$modern" "$archive/fuse.exe"
  cp "$legacy" "$archive/fuse-legacy.exe"
  cp "$repo"/test/stress/{run,analyze,manifest_four_way,manifest_helpers,stress_helpers,diagnostics,three_way_helpers,three_way_plots,four_way_helpers,four_way_summary,century_summary}.R "$archive/"
  cp "$repo/test/stress/century_basins.txt" "$archive/"
  "$archive/fuse.exe" --version > "$archive/version.txt"
  (cd "$archive" && shasum -a 256 *.exe *.R century_basins.txt > SHA256SUMS)
  echo "Staged $archive"
}
analyze() {
  Rscript "$archive/analyze.R" --manifest "$manifest" --four-way
}
case "${1:-}" in
  stage) stage ;;
  pilot|full)
    (cd "$archive" && shasum -a 256 -c SHA256SUMS)
    flags=(--manifest "$manifest" --four-way)
    if [[ "$1" == pilot ]]; then flags+=(--pilot); fi
    log="$archive/$1-$(date +%Y%m%d-%H%M%S).log"
    echo "Log $log"
    Rscript "$archive/run.R" "${flags[@]}" 2>&1 | tee "$log"
    analyze 2>&1 | tee -a "$log"
    ;;
  analyze) analyze ;;
  pack)
    (cd "$archive" && shasum -a 256 -c SHA256SUMS)
    analyze
    target="$base/stress/WB3b5-$(date +%Y%m%d-%H%M%S).zip"
    (cd "$result" && test -s century_solver_summary.csv && zip -q "$target" century_*.csv century_overview.pdf \
      manifest.R basins.txt parameter_sets.csv time_alignment.csv provenance.txt)
    (cd "$archive" && zip -q "$target" version.txt SHA256SUMS)
    echo "$target"
    ;;
  *) echo "Usage: bash test/stress/wb3b5.sh stage|pilot|full|analyze|pack" >&2; exit 2 ;;
esac
