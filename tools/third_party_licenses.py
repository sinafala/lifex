"""Writes the licence notices of the Rust crates that lifex's binaries contain.

The lifex program and lifexR's compiled code link crates from crates.io (most under MIT or
Apache-2.0), whose licences ask that their notices go with every binary.  This script lists, from
Cargo.lock and the crates' own sources, every crate the release targets build into the program or
lifexR (normal and build dependencies, on any of the release targets), with its licence and the text
of each licence file it ships, identical texts printed once.

    python3 -I tools/third_party_licenses.py           # writes both files
    python3 -I tools/third_party_licenses.py --check   # exit 1 if either file is out of date

Writes THIRD-PARTY-LICENSES.md (the program; packed into the release archives) and
r/lifexR/inst/THIRD-PARTY-LICENSES (lifexR; installed with the package).  Needs cargo; cargo
metadata fetches the crates' sources if they are not in cargo's cache.
"""

import json
import os
import pathlib
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
TARGETS = ["aarch64-apple-darwin", "x86_64-apple-darwin", "x86_64-unknown-linux-gnu",
           "x86_64-pc-windows-msvc"]
OUTPUTS = [
    ("the lifex program", "lifex-cli", REPO / "Cargo.toml", REPO / "THIRD-PARTY-LICENSES.md"),
    ("lifexR's compiled code", "lifexr", REPO / "r/lifexR/src/rust/Cargo.toml",
     REPO / "r/lifexR/inst/THIRD-PARTY-LICENSES"),
]
PREFIXES = ("LICENSE", "LICENCE", "COPYING", "COPYRIGHT", "NOTICE", "UNLICENSE")
# Crates whose published package ships no licence file: the file from the crate's own repository at
# the release tag, kept in tools/licenses/ (the URL it came from is in the comment).
SHIPPED_ELSEWHERE = {
    # https://github.com/extendr/extendr/blob/v0.9.0/LICENSE (MIT; the three crates' repository)
    ("extendr-api", "0.9.0"): "extendr-0.9.0-LICENSE",
    ("extendr-ffi", "0.9.0"): "extendr-0.9.0-LICENSE",
    ("extendr-macros", "0.9.0"): "extendr-0.9.0-LICENSE",
}


def crates(root, manifest):
    """Every crates.io package the root depends on (normal or build) on any release target."""
    found = {}
    env = dict(os.environ, PATH=os.environ.get("PATH", "") + os.pathsep +
               str(pathlib.Path.home() / ".cargo" / "bin"))
    for target in TARGETS:
        out = subprocess.run(["cargo", "metadata", "--format-version", "1", "--locked",
                              "--manifest-path", str(manifest), "--filter-platform", target],
                             check=True, capture_output=True, text=True, env=env).stdout
        meta = json.loads(out)
        packages = {p["id"]: p for p in meta["packages"]}
        nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
        start = [i for i, p in packages.items() if p["name"] == root and p["source"] is None]
        if len(start) != 1:
            sys.exit(f"{root} not found in {manifest}")
        stack, seen = start, set()
        while stack:
            i = stack.pop()
            if i in seen:
                continue
            seen.add(i)
            for dep in nodes[i]["deps"]:
                if any(k["kind"] in (None, "build") for k in dep["dep_kinds"]):
                    stack.append(dep["pkg"])
        for i in seen:
            p = packages[i]
            if p["source"] is not None:
                found[(p["name"], p["version"])] = p
    return [found[k] for k in sorted(found)]


def licence_files(package):
    folder = pathlib.Path(package["manifest_path"]).parent
    files = sorted(f for f in folder.iterdir()
                   if f.is_file() and f.name.upper().startswith(PREFIXES))
    key = (package["name"], package["version"])
    if not files and key in SHIPPED_ELSEWHERE:
        files = [REPO / "tools" / "licenses" / SHIPPED_ELSEWHERE[key]]
    if not files:
        sys.exit(f"{package['name']} {package['version']} ships no licence file: add its "
                 "repository's licence file to tools/licenses/ and to SHIPPED_ELSEWHERE")
    return files


def render(what, root, manifest):
    pkgs = crates(root, manifest)
    lines = [
        f"# Third-party software in {what}",
        "",
        f"{what[0].upper() + what[1:]} contains the following Rust crates from crates.io (on macOS,",
        "Linux and Windows; a crate used on one system only is listed too).  Their copyright holders",
        "are not involved in lifex.  Each crate's licence is the one its authors give in its",
        "Cargo.toml; where a crate offers a choice (\"MIT OR Apache-2.0\"), lifex uses it under any of",
        "them.  The texts of the licence files each crate ships follow the list, each text once, with",
        "the crates that ship it.  Written by tools/third_party_licenses.py from the lock file; do not",
        "edit.",
        "",
        "| Crate | Version | Licence | Source |",
        "|---|---|---|---|",
    ]
    texts = {}
    for p in pkgs:
        source = p.get("repository") or "https://crates.io/crates/" + p["name"]
        lines.append(f"| {p['name']} | {p['version']} | "
                     f"{p.get('license') or 'see its licence file'} | {source} |")
        for f in licence_files(p):
            raw = f.read_text(encoding="utf-8", errors="replace").strip()
            text = "\n".join(line.rstrip() for line in raw.splitlines())
            name = "LICENSE, from the crate's repository" if f.parent.name == "licenses" else f.name
            texts.setdefault(text, []).append(f"{p['name']} {p['version']} ({name})")
    lines += ["", "## The licence texts", ""]
    for text, users in sorted(texts.items(), key=lambda kv: kv[1][0]):
        lines += [f"### {', '.join(users)}", "", "```text", text, "```", ""]
    return "\n".join(lines).rstrip() + "\n"


def main():
    check = "--check" in sys.argv[1:]
    stale = []
    for what, root, manifest, out in OUTPUTS:
        text = render(what, root, manifest)
        if check:
            if not out.exists() or out.read_text(encoding="utf-8") != text:
                stale.append(str(out.relative_to(REPO)))
        else:
            out.write_text(text, encoding="utf-8")
            print(f"wrote {out.relative_to(REPO)} ({text.count(chr(10))} lines)")
    if stale:
        sys.exit("out of date (run python3 -I tools/third_party_licenses.py): " + ", ".join(stale))


if __name__ == "__main__":
    main()
