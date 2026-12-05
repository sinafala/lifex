//! The author's name, ORCID and contact address agree wherever lifex and lifexR state them
//! (`Cargo.toml`, `CITATION.cff`, `NOTICE`, `README.md`, and lifexR's `DESCRIPTION`, `README.md`
//! and vignette), with the acknowledgement of the AI assistance; and no file of the repository
//! gives the author's other address, which is not his contact.

use std::path::{Path, PathBuf};

const NAME: &str = "Samuel J. Clark";
const ORCID: &str = "0000-0002-4929-6231";
const EMAIL: &str = "work@samclark.net";
const AI: &str = "Developed with the assistance of Claude (Anthropic) as a research assistant; \
                  every scientific decision is the author's";

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// A file's text with its lines joined, so that a phrase wrapped over lines is found.
fn text(rel: &str) -> String {
    let p = root().join(rel);
    let s = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    s.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn has(rel: &str, t: &str, what: &str) {
    assert!(
        text(rel).contains(what),
        "{rel} should contain {what:?}:\n{t}"
    );
}

#[test]
fn the_authors_name_orcid_and_address_agree() {
    let cargo = text("Cargo.toml");
    has(
        "Cargo.toml",
        &cargo,
        &format!("authors = [\"{NAME} <{EMAIL}>\"]"),
    );
    let cff = text("CITATION.cff");
    for what in [
        "family-names: Clark given-names: Samuel J.".to_string(),
        format!("email: {EMAIL}"),
        format!("orcid: \"https://orcid.org/{ORCID}\""),
        "affiliation: \"Department of Sociology, The Ohio State University\"".to_string(),
        format!("version: {}", env!("CARGO_PKG_VERSION")),
        "license: GPL-3.0-only".to_string(),
        AI.to_string(),
    ] {
        has("CITATION.cff", &cff, &what);
    }
    for rel in [
        "NOTICE",
        "README.md",
        "r/lifexR/README.md",
        "r/lifexR/vignettes/lifexR.Rmd",
    ] {
        let t = text(rel);
        for what in [NAME, ORCID, EMAIL] {
            has(rel, &t, what);
        }
    }
    has(
        "NOTICE",
        &text("NOTICE"),
        &format!("Copyright (C) 2026 {NAME} (https://samclark.net; ORCID {ORCID})"),
    );
    for rel in [
        "README.md",
        "r/lifexR/README.md",
        "r/lifexR/vignettes/lifexR.Rmd",
    ] {
        has(rel, &text(rel), AI);
    }
    let desc = text("r/lifexR/DESCRIPTION");
    has(
        "r/lifexR/DESCRIPTION",
        &desc,
        &format!(
            "person(\"Samuel J.\", \"Clark\", role = c(\"aut\", \"cre\"), email = \"{EMAIL}\", \
             comment = c(ORCID = \"{ORCID}\"))"
        ),
    );
}

/// Every file under `dir` but git's and the build folders.
fn files(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let e = e.unwrap();
        let p = e.path();
        let name = e.file_name();
        let name = name.to_string_lossy();
        if e.file_type().unwrap().is_dir() {
            if !matches!(name.as_ref(), ".git" | "target" | "vendor") && !name.ends_with(".Rcheck")
            {
                files(&p, out);
            }
        } else {
            out.push(p);
        }
    }
}

#[test]
fn no_file_gives_the_other_address() {
    // built from its parts, so that this file does not contain it
    let other = format!("{}@{}", "sam", "samclark.net");
    let mut all = Vec::new();
    files(&root(), &mut all);
    assert!(all.len() > 100, "{} files", all.len());
    let bad: Vec<String> = all
        .iter()
        .filter(|p| {
            let b = std::fs::read(p).unwrap();
            b.windows(other.len()).any(|w| w == other.as_bytes())
        })
        .map(|p| p.display().to_string())
        .collect();
    assert!(bad.is_empty(), "{other} in {bad:?}");
}
