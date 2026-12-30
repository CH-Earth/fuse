#!/usr/bin/env bash
# Separate archive, binaries and checkpoints. No writes to the TOPMODEL experiment.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
build_dir=${FUSE_BUILD:-"$repo/cmake-build-wb3b5-ON"}
[[ "$build_dir" = /* ]] || build_dir="$PWD/$build_dir"
base="$HOME/data/fuse/century"
old="$base/stress/fourway_112x100_wb3b5"
prev="$base/executables/WB3b5"
archive="$base/executables/QBSAT_direct_core"
out="$base/stress/fourway_112x100_qbsat_direct_core"
# Link only the rate driver. Reuse the same compiled quadrature and
# floating-point arithmetic as the executable that generated the baseline.
core_rates() {
  local lib fc mod dir
  local -a dirs
  dirs=()
  lib=$(find "$build_dir" -name libfuse_core.a -type f)
  [[ -f "$lib" ]] || { echo "Expected one libfuse_core.a under $build_dir" >&2; exit 1; }
  cmp "$build_dir/bin/fuse.exe" "$prev/fuse.exe" || {
    echo "Build differs from the archived TOPMODEL executable. Use its original build tree." >&2
    exit 1
  }
  fc=${FC:-}
  if [[ -z "$fc" && -f "$build_dir/CMakeCache.txt" ]]; then
    fc=$(sed -n 's/^CMAKE_Fortran_COMPILER:[^=]*=//p' "$build_dir/CMakeCache.txt" | head -1)
  fi
  for mod in nrtype multiparam model_defn model_defnames; do
    dir=$(find "$build_dir" -iname "$mod.mod" -type f | head -1)
    [[ -n "$dir" ]] || { echo "Missing $mod.mod" >&2; exit 1; }
    dirs+=("-I$(dirname "$dir")")
  done
  shasum -a 256 "$lib" > core_library.txt
  mkdir build
  "${fc:-gfortran}" "${dirs[@]}" qbsat_rates.f90 "$lib" -o build/rates
  build/rates
}
check_rates() (
  local prior="$base/executables/QBSAT_direct"
  (cd "$prior" && shasum -a 256 -c SHA256SUMS)
  cmp "$prior/fuse.exe" "$prev/fuse.exe"
  cmp "$prior/reference.rds" "$old/experiment.rds"
  local tmp
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' EXIT
  cd "$tmp"
  cp "$prior"/{qbsat_rates.f90,topmodel.bin} .
  core_rates
  QBSAT_PRIOR="$prior/qbsat.bin" Rscript -e '
    read_rates <- function(path) readBin(path,"double",101L,size=8L)
    x <- read_rates(Sys.getenv("QBSAT_PRIOR"))
    y <- read_rates("qbsat.bin")
    stopifnot(length(x)==100L,length(y)==100L,all(is.finite(x)&x>0&is.finite(y)&y>0))
    tab <- data.frame(set=1:100,exact=x==y,old=x,core=y,relative_change=(y-x)/x)
    print(head(tab,5),digits=17,row.names=FALSE)
    cat("Changed rates:",sum(x!=y),"/ 100. Max relative change:",max(abs(tab$relative_change)),"\n")
    if(all(x==y)) stop("Rates identical. Do not restage. Investigate the input and solver paths.")
  '
)
stage() (
  [[ ! -e "$archive" && ! -e "$out" ]] || { echo "Already staged. Use pilot or full to resume." >&2; exit 1; }
  (cd "$prev" && shasum -a 256 -c SHA256SUMS)
  temp=$(mktemp -d "$base/executables/.qbsat.XXXXXXXX")
  trap 'if [[ -d "$temp" ]]; then rm -rf "$temp"; fi' EXIT
  cd "$temp"
  cp "$prev"/{fuse.exe,fuse-legacy.exe,version.txt,manifest_four_way.R,century_basins.txt} .
  cp "$here"/{run,analyze,manifest_helpers,stress_helpers,diagnostics,three_way_helpers,three_way_plots,four_way_helpers,four_way_summary,century_summary,manifest_qbsat,qbsat_direct,qbsat_compare,qbsat_stage}.R .
  cp "$here"/qbsat_rates.f90 .
  Rscript qbsat_stage.R "$old"
  core_rates
  Rscript qbsat_stage.R "$old"
  cp "$old/experiment.rds" reference.rds
  shasum -a 256 *.exe *.R *.bin *.f90 *.csv *.txt *.nc reference.rds > SHA256SUMS
  cd "$base/executables"
  mv "$temp" "$archive"
  echo "Staged $archive"
)
check() {
  (cd "$archive" && shasum -a 256 -c SHA256SUMS)
  cmp "$old/experiment.rds" "$archive/reference.rds"
}
manifest="$archive/manifest_qbsat.R"
analyze() { Rscript "$archive/analyze.R" --manifest "$manifest" --four-way; }
compare() { Rscript "$archive/qbsat_compare.R" "$old" "$out" "$1"; }
case "${1:-}" in
  check-rates) check_rates ;;
  stage) stage ;;
  pilot|full)
    check
    flags=(--manifest "$manifest" --four-way)
    limit=100
    if [[ "$1" == pilot ]]; then flags+=(--pilot); limit=5; fi
    log="$archive/$1-$(date +%Y%m%d-%H%M%S).log"
    Rscript "$archive/run.R" "${flags[@]}" 2>&1 | tee "$log"
    analyze 2>&1 | tee -a "$log"
    compare "$limit" 2>&1 | tee -a "$log"
    ;;
  analyze) check; analyze ;;
  compare) check; compare 100 ;;
  pack)
    check
    target="$base/stress/QBSAT-direct-core-$(date +%Y%m%d-%H%M%S).zip"
    (cd "$out" && test -s qbsat_summary_100.csv && zip -q "$target" century_*.csv century_overview.pdf \
      qbsat_*_100.csv manifest.R basins.txt parameter_sets.csv time_alignment.csv provenance.txt)
    (cd "$archive" && zip -q "$target" version.txt core_library.txt SHA256SUMS qbsat_rates.csv manifest_four_way.R)
    echo "$target" ;;
  *) echo "Usage: bash test/stress/qbsat_century.sh check-rates|stage|pilot|full|analyze|compare|pack" >&2; exit 2 ;;
esac
