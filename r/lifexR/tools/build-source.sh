#!/usr/bin/env bash
# Makes lifexR's self-contained source package and, with --binary, the binary package for this
# Mac's R (the .tgz that installs without Rust).
#
# In the repository, lifexR's Rust crate depends on ../../../../crates/core and cargo fetches its
# crates.io dependencies.  The source package carries both: lifex-core as `cargo package` writes
# it (its manifest without the workspace's inheritance), and every crates.io dependency vendored
# into src/rust/vendor.tar.xz, which src/Makevars unpacks to build offline.  The commit of lifex
# is written to src/rust/LIFEX_COMMIT.
#
# Usage (from anywhere):  bash r/lifexR/tools/build-source.sh <output folder> [--binary]
# Runs on macOS and Linux.  Needs cargo (~/.cargo/bin is added to PATH), R, rsync, perl, python3
# and xz.  R_LIBS must name a library with
# bayesLife 5.3-1 for --binary.  Writes only to the output folder and target/ folders.
set -euo pipefail
export PATH="$PATH:$HOME/.cargo/bin"
out=$(mkdir -p "$1" && cd "$1" && pwd)
binary=${2:-}
pkg=$(cd "$(dirname "$0")/.." && pwd)
repo=$(cd "$pkg/../.." && pwd)
stage=$(mktemp -d "$out/stage.XXXXXX")
trap 'rm -rf "$stage"' EXIT

echo "lifexR: staging $pkg"
rsync -a --exclude 'src/rust/target' --exclude 'src/rust/.cargo' --exclude 'src/rust/vendor' \
    --exclude 'src/*.o' --exclude 'src/*.so' "$pkg/" "$stage/lifexR/"
rust="$stage/lifexR/src/rust"

echo "lifexR: packaging lifex-core"
(cd "$repo" && cargo package -p lifex-core --no-verify --allow-dirty --quiet)
version=$(cd "$repo" && cargo metadata --no-deps --format-version 1 |
    python3 -I -c 'import json,sys; print([p["version"] for p in json.load(sys.stdin)["packages"] if p["name"]=="lifex-core"][0])')
tar xzf "$repo/target/package/lifex-core-$version.crate" -C "$rust"
mv "$rust/lifex-core-$version" "$rust/lifex-core"
# the tests and their fixtures stay in the repository
rm -rf "$rust/lifex-core/tests" "$rust/lifex-core/Cargo.toml.orig" "$rust/lifex-core/Cargo.lock" \
    "$rust/lifex-core/.cargo_vcs_info.json"
python3 -I - "$rust/lifex-core/Cargo.toml" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
s = re.sub(r'\n\[\[test\]\]\nname = "[^"]*"\npath = "[^"]*"\n', "\n", s)
# without its tests lifex-core needs no dev-dependencies (and, being inside lifexR's crate, it
# is a member of its workspace, whose lock file must not change)
s = re.sub(r'\n\[dev-dependencies(\.[^\]]*)?\][^\[]*', "\n", s)
open(p, "w").write(s)
PY
perl -pi -e 's|^lifex-core = \{ path = "../../../../crates/core" \}|lifex-core = { path = "lifex-core" }|' "$rust/Cargo.toml"
grep -q '^lifex-core = { path = "lifex-core" }' "$rust/Cargo.toml"
(cd "$repo" && git describe --always --dirty --abbrev=12) > "$rust/LIFEX_COMMIT"

echo "lifexR: vendoring the crates.io dependencies"
(cd "$rust" && cargo vendor --locked --quiet vendor > /dev/null)
cat > "$rust/vendor-config.toml" <<'TOML'
[source.crates-io]
replace-with = "vendored-sources"

[source.vendored-sources]
directory = "vendor"
TOML
(cd "$rust" && tar -cJf vendor.tar.xz vendor && rm -rf vendor)

echo "lifexR: R CMD build"
(cd "$out" && R CMD build "$stage/lifexR")
tarball=$(ls -t "$out"/lifexR_*.tar.gz | head -1)
echo "lifexR: $tarball"
shasum -a 256 "$tarball"

if [ "$binary" = "--binary" ]; then
    echo "lifexR: binary package"
    lib=$(mktemp -d "$out/lib.XXXXXX")
    (cd "$out" && R CMD INSTALL --build -l "$lib" "$tarball")
    rm -rf "$lib"
    ls -t "$out"/lifexR_*.tgz | head -1 | xargs shasum -a 256
fi
