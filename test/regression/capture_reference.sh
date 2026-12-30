#!/usr/bin/env bash
# Stage 2.11: capture a new reference directory; never overwrite an old one.
# Run from the repository root, with the Stage 2 toolchain on PATH.
# Usage: bash FUSE_stage2_capture_reference.sh NEW_OUTPUT [CMAKE_ARGS...]
# Optional env:
#   FUSE_EXPECT_REVISION=83754f9 (default; clean tracked tree required)
#   FUSE_LEGACY=/path/to/pinned/legacy/checkout (prebuilt binary)
#   FUSE_PRIOR_REFERENCE=/path/to/reviewed/same-platform/R/reference
#   FUSE_JOBS=4
# FUSE_ALLOW_RECONSTRUCTED=1 is only for explicitly labelled noncanonical evidence.
set -euo pipefail

if [ "$#" -lt 1 ]; then
    echo "Usage: bash $0 NEW_OUTPUT [CMAKE_ARGS...]" >&2
    exit 2
fi
requested=$1; shift
repo=$(git rev-parse --show-toplevel)
cd "$repo"
actual=$(git rev-parse HEAD)
expected=${FUSE_EXPECT_REVISION:-83754f9}
kind=committed
if [ "${FUSE_ALLOW_RECONSTRUCTED:-0}" = 1 ]; then
    kind=reconstructed-not-canonical
else
    wanted=$(git rev-parse --verify "${expected}^{commit}") || {
        echo "Expected Stage 2 revision $expected is missing" >&2; exit 2;
    }
    if [ "$actual" != "$wanted" ] || ! git diff --quiet HEAD --; then
        echo "Refusing canonical capture: check out $expected with a clean tracked tree." >&2
        exit 2
    fi
fi

# Check pinned external dependencies (no fetching or checkout by this script).
modules=$(git submodule status --recursive)
printf '%s\n' "$modules"
if printf '%s\n' "$modules" | grep -Eq '^[-+U]'; then
    echo "Submodule missing, mismatched, or conflicted; initialize the pinned versions first." >&2
    exit 2
fi
git submodule foreach --quiet --recursive 'git diff --quiet HEAD -- || exit 1' || {
    echo "Tracked submodule changes; capture refused." >&2; exit 2;
}
for c in cmake ctest gfortran Rscript shasum; do
    command -v "$c" >/dev/null || { echo "Missing $c" >&2; exit 2; }
done

legacy_args=()
if [ -n "${FUSE_LEGACY:-}" ]; then
    legacy=$(cd "$FUSE_LEGACY" && pwd -P)
    [ "$(git -C "$legacy" rev-parse HEAD)" = 3df37245c30a9ec7227d92b7ff33242ab937f862 ] ||
        { echo "Legacy revision must be pinned to 3df37245c30a9ec7227d92b7ff33242ab937f862." >&2; exit 2; }
    git -C "$legacy" diff --quiet HEAD -- ||
        { echo "Tracked legacy changes; capture refused." >&2; exit 2; }
    [ -x "$legacy/bin/fuse.exe" ] ||
        { echo "Build the pinned legacy executable first." >&2; exit 2; }
    legacy_args+=(--legacy "$legacy")
fi
prior_args=()
if [ -n "${FUSE_PRIOR_REFERENCE:-}" ]; then
    prior=$(cd "$FUSE_PRIOR_REFERENCE" && pwd -P)
    [ -f "$prior/cases.json" ] && [ -f "$prior/status.csv" ] ||
        { echo "Prior R reference directory lacks cases.json or status.csv." >&2; exit 2; }
    prior_args+=(--reference "$prior")
fi

# Create fresh output; no rm, overwrite, or automatic promotion.
parent=$(cd "$(dirname "$requested")" && pwd -P)
out="$parent/$(basename "$requested")"
case "$out/" in "$repo/"*) echo "Place reference outputs outside the Git repository." >&2; exit 2;; esac
mkdir "$out"
build="$out/build"
ref="$out/reference"
mkdir "$ref"
export OMP_NUM_THREADS=1
trap 'echo "Capture failed or interrupted. Inspect $out; it has not been promoted." >&2' ERR

{
    printf 'source_kind=%s\nactual_git_commit=%s\nexpected_stage2_revision=%s\n' "$kind" "$actual" "$expected"
    printf 'source_path=%s\nUTC=%s\n' "$repo" "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    git status --short --branch
    printf '\n--- source history ---\n'
    git log --oneline --decorate -20
    printf '\n--- pinned submodules ---\n%s\n' "$modules"
    printf '\n--- system and tools ---\n'
    uname -a
    cmake --version
    gfortran --version
    Rscript --version
    if command -v nc-config >/dev/null; then nc-config --version; fi
    if command -v nf-config >/dev/null; then nf-config --version; fi
    printf '\nOMP_NUM_THREADS=%s\n' "$OMP_NUM_THREADS"
    printf 'legacy=%s\nprior_reference=%s\n' "${FUSE_LEGACY:-none}" "${FUSE_PRIOR_REFERENCE:-none}"
} > "$ref/provenance.txt" 2>&1
git diff --binary HEAD -- > "$ref/source-working-tree.patch"
# Active tracked source and fixture bytes; submodules identified separately above.
git ls-files -z | while IFS= read -r -d '' f; do
    if [ -f "$f" ]; then shasum -a 256 "$f"; fi
done > "$ref/tracked-source-sha256.txt"

cmake -S "$repo" -B "$build" -DCMAKE_BUILD_TYPE=Release "$@" > "$ref/configure.log" 2>&1
cmake --build "$build" --parallel "${FUSE_JOBS:-4}" > "$ref/build.log" 2>&1
cp "$build/CMakeCache.txt" "$ref/CMakeCache.txt"
shasum -a 256 "$repo/bin/fuse.exe" > "$ref/executable-sha256.txt"
"$repo/bin/fuse.exe" --version > "$ref/version.txt" 2>&1
if [ -n "${FUSE_LEGACY:-}" ]; then
    shasum -a 256 "$legacy/bin/fuse.exe" >> "$ref/executable-sha256.txt"
fi

# Require the expected complete suite, not a successful smoke-only configuration.
ctest --test-dir "$build" -N > "$ref/registered-tests.txt"
grep -Eq '^Total Tests: 14[[:space:]]*$' "$ref/registered-tests.txt" ||
    { echo "Expected 14 registered tests; inspect registered-tests.txt." >&2; exit 1; }
ctest --test-dir "$build" --output-on-failure > "$ref/ctest.log" 2>&1
cp -R "$build/Testing" "$ref/ctest-results"
echo "14 CTest tests passed. Capturing full R matrix and focused unregistered suites."

# Bash 3.2-compatible empty arrays (avoid expansion errors with nounset).
Rscript test/regression/run.R "$ref/full" --full --exe "$repo/bin/fuse.exe" \
    ${legacy_args[@]+"${legacy_args[@]}"} ${prior_args[@]+"${prior_args[@]}"} > "$ref/full.log" 2>&1
Rscript test/regression/analyze.R "$ref/full" "$ref/full-report" > "$ref/analyze.log" 2>&1
# Strict second execution against the newly captured reference, including legacy when requested.
Rscript test/regression/run.R "$ref/full-repeat" --full --exe "$repo/bin/fuse.exe" \
    ${legacy_args[@]+"${legacy_args[@]}"} --reference "$ref/full" > "$ref/full-repeat.log" 2>&1

# These focused R suites are not registered with CTest.
mkdir "$ref/extra"
for suite in output_swe output_chunks output_finalize output_network_chunks; do
    Rscript "test/regression/$suite.R" "$ref/extra/$suite" --exe "$repo/bin/fuse.exe" > "$ref/extra/$suite.log" 2>&1
done

# No implicit promotion; all raw results are kept, including known historical failures.
git status --short --branch > "$ref/final-git-status.txt"
git diff --binary HEAD -- > "$ref/final-working-tree.patch"
cmp "$ref/source-working-tree.patch" "$ref/final-working-tree.patch" ||
    { echo "Tracked source changed during capture; investigate before promotion." >&2; exit 1; }
(
    cd "$ref"
    # Relative paths allow independent integrity verification after copying.
    # Batch paths in one shasum invocation where possible; same checksum format.
    find . -type f ! -name SHA256SUMS -exec shasum -a 256 {} + > SHA256SUMS
    shasum -a 256 -c SHA256SUMS > "$out/integrity-check.log"
)
echo "Capture and strict replay passed; source kind: $kind."
echo "Reference data: $ref"
echo "Review the results before designating this as an approved baseline; preserve earlier references."
