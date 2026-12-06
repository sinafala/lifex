//! The author's name, ORCID and contact address agree wherever lifex and lifexR state them
//! (`Cargo.toml`, `CITATION.cff`, `NOTICE`, `README.md`, and lifexR's `DESCRIPTION`, `README.md`,
//! `inst/COPYRIGHTS` and vignette), with the acknowledgement of the AI assistance, and his roles
//! (author, maintainer and copyright holder) in lifexR's `DESCRIPTION` and both READMEs; no file
//! of the repository gives the author's other address, which is not his contact; and the authors
//! of the code lifex ports are credited alike in `NOTICE`, `CITATION.cff`, both READMEs, lifexR's
//! `DESCRIPTION` (as copyright holders) and its `inst/COPYRIGHTS`.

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
        "r/lifexR/inst/COPYRIGHTS",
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
            "person(\"Samuel J.\", \"Clark\", role = c(\"aut\", \"cre\", \"cph\"), \
             email = \"{EMAIL}\", comment = c(ORCID = \"{ORCID}\"))"
        ),
    );
    // author, maintainer and copyright holder, as R's roles, in both READMEs as in the
    // DESCRIPTION
    for rel in ["README.md", "r/lifexR/README.md"] {
        has(
            rel,
            &text(rel),
            &format!("| {NAME} | author, maintainer, copyright holder (aut, cre, cph) |"),
        );
    }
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

/// The code lifex ports: each package's version, licence (as `NOTICE` writes it, and its SPDX
/// identifier) and authors, given and family names, as the package's DESCRIPTION gives them
/// (checked against the CRAN tarballs and the private library on 5 December 2026).
struct Source {
    name: &'static str,
    version: &'static str,
    licence: &'static str,
    spdx: &'static str,
    authors: &'static [(&'static str, &'static str)],
}

const SOURCES: &[Source] = &[
    Source {
        name: "bayesLife",
        version: "5.3-1",
        licence: "GPL-3",
        spdx: "GPL-3.0-only",
        authors: &[
            ("Hana", "Sevcikova"),
            ("Adrian", "Raftery"),
            ("Jennifer", "Chunn"),
        ],
    },
    Source {
        name: "bayesTFR",
        version: "7.4-5",
        licence: "GPL-3",
        spdx: "GPL-3.0-only",
        authors: &[
            ("Hana", "Sevcikova"),
            ("Leontine", "Alkema"),
            ("Peiran", "Liu"),
            ("Adrian", "Raftery"),
            ("Bailey", "Fosdick"),
            ("Patrick", "Gerland"),
        ],
    },
    Source {
        name: "MortCast",
        version: "2.8-0",
        licence: "GPL >= 2",
        spdx: "GPL-2.0-or-later",
        authors: &[("Hana", "Sevcikova"), ("Nan", "Li"), ("Patrick", "Gerland")],
    },
    Source {
        name: "hett",
        version: "0.3-3",
        licence: "GPL >= 2",
        spdx: "GPL-2.0-or-later",
        authors: &[("Julian", "Taylor")],
    },
    Source {
        name: "coda",
        version: "0.19-4.1",
        licence: "GPL >= 2",
        spdx: "GPL-2.0-or-later",
        authors: &[
            ("Martyn", "Plummer"),
            ("Nicky", "Best"),
            ("Kate", "Cowles"),
            ("Karen", "Vines"),
            ("Deepayan", "Sarkar"),
            ("Douglas", "Bates"),
            ("Russell", "Almond"),
            ("Arni", "Magnusson"),
        ],
    },
];

/// The copyright holders of the R 4.5.3 code lifex ports, as the files' copyright lines name
/// them (`NOTICE` lists the files).
const R_HOLDERS: &[&str] = &[
    "R Core Team",
    "The R Foundation",
    "Ross Ihaka",
    "Robert Gentleman",
    "Saikat DebRoy",
    "Makoto Matsumoto",
    "Takuji Nishimura",
    "B.D. Ripley",
    "Royal Statistical Society",
];

/// The copyright holders of the reference BLAS routines R ships (LAPACK's licence).
const BLAS_HOLDERS: &[&str] = &[
    "The University of Tennessee and The University of Tennessee Research Foundation",
    "The University of California Berkeley",
    "The University of Colorado Denver",
];

fn names(s: &Source) -> String {
    s.authors
        .iter()
        .map(|(g, f)| format!("{g} {f}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// The text of `t` from `from` up to the next `to` (or the end).
fn section<'a>(t: &'a str, from: &str, to: &str) -> &'a str {
    let i = t.find(from).unwrap_or_else(|| panic!("{from:?} not found"));
    let rest = &t[i + from.len()..];
    &t[i..i + from.len() + rest.find(to).unwrap_or(rest.len())]
}

#[test]
fn notice_names_every_source_its_licence_and_lapacks_licence() {
    let notice = text("NOTICE");
    for s in SOURCES {
        let head = format!("{} {} ({}): {}", s.name, s.version, s.licence, names(s));
        has("NOTICE", &notice, &head);
    }
    has("NOTICE", &notice, "R 4.5.3 (GPL >= 2): the R Core Team");
    for h in R_HOLDERS.iter().chain(BLAS_HOLDERS) {
        has("NOTICE", &notice, h);
    }
    for what in [
        "Redistributions of source code must retain the above copyright notice",
        "Neither the name of the copyright holders nor the names of its contributors",
        "EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.",
    ] {
        has("NOTICE", &notice, what);
    }
}

#[test]
fn citation_references_every_source() {
    let cff = text("CITATION.cff");
    for s in SOURCES {
        let r = section(&cff, &format!("title: \"{}: ", s.name), "- type:");
        for what in [
            format!("version: {}", s.version),
            format!("license: {}", s.spdx),
            format!("url: \"https://CRAN.R-project.org/package={}\"", s.name),
        ] {
            assert!(r.contains(&what), "CITATION.cff, {}: {what}\n{r}", s.name);
        }
        let authors: String = s
            .authors
            .iter()
            .map(|(g, f)| format!("- family-names: {f} given-names: {g} "))
            .collect();
        assert!(
            r.contains(authors.trim_end()),
            "CITATION.cff, {}'s authors:\n{r}",
            s.name
        );
    }
    let r = section(&cff, "title: \"R: A Language", "- type:");
    for what in [
        "version: 4.5.3",
        "- name: \"R Core Team\"",
        "license: GPL-2.0-or-later",
    ] {
        assert!(r.contains(what), "CITATION.cff, R: {what}\n{r}");
    }
}

#[test]
fn both_readmes_credit_every_source() {
    for (rel, project) in [("README.md", "lifex"), ("r/lifexR/README.md", "lifexR")] {
        let p = root().join(rel);
        let t = std::fs::read_to_string(&p).unwrap();
        let row = |starts: &str| -> &str {
            t.lines()
                .find(|l| l.starts_with(starts))
                .unwrap_or_else(|| panic!("{rel}: no row {starts:?}"))
        };
        let not_involved = format!("not involved in {project} |");
        for s in SOURCES {
            let r = row(&format!("| {} | ", names(s)));
            let by = if s.authors.len() == 1 {
                "the author of"
            } else {
                "the authors of"
            };
            for what in [
                format!("{} code", s.name),
                "(cph)".to_string(),
                not_involved.clone(),
                format!("{by} {} {} |", s.name, s.version),
            ] {
                assert!(r.contains(&what), "{rel}: {what:?} in\n{r}");
            }
        }
        let r = row("| The R Core Team;");
        for what in R_HOLDERS.iter().chain(&["(cph)", "R 4.5.3"]) {
            assert!(r.contains(what), "{rel}: {what:?} in\n{r}");
        }
        assert!(r.contains(&not_involved), "{rel}: {r}");
        let r = row(&format!("| {} |", BLAS_HOLDERS.join(", ")));
        for what in ["(cph)", "LAPACK's licence", not_involved.as_str()] {
            assert!(r.contains(what), "{rel}: {what:?} in\n{r}");
        }
    }
}

#[test]
fn lifexrs_description_names_every_copyright_holder_and_no_other() {
    let desc = text("r/lifexR/DESCRIPTION");
    has(
        "r/lifexR/DESCRIPTION",
        &desc,
        "Copyright: See file COPYRIGHTS",
    );
    let mut holders = 0;
    let mut people: Vec<(&str, &str)> = Vec::new();
    for s in SOURCES {
        for &a in s.authors {
            if !people.contains(&a) {
                people.push(a);
            }
        }
    }
    for (g, f) in &people {
        let c = section(
            &desc,
            &format!("person(\"{g}\", \"{f}\", role = \"cph\", comment = \""),
            "\")",
        );
        assert!(c.ends_with("not involved in lifexR"), "{c}");
        // the comment names every package whose code the person wrote
        for s in SOURCES.iter().filter(|s| s.authors.contains(&(*g, *f))) {
            assert!(c.contains(s.name), "{g} {f}: {} in {c}", s.name);
        }
        holders += 1;
    }
    for h in R_HOLDERS.iter().chain(BLAS_HOLDERS) {
        let entity = format!("person(\"{h}\", role = \"cph\", comment = \"");
        let c = if desc.contains(&entity) {
            section(&desc, &entity, "\")")
        } else {
            let (g, f) = h.rsplit_once(' ').unwrap();
            section(
                &desc,
                &format!("person(\"{g}\", \"{f}\", role = \"cph\", comment = \""),
                "\")",
            )
        };
        assert!(c.ends_with("not involved in lifexR"), "{c}");
        holders += 1;
    }
    assert_eq!(desc.matches("role = \"cph\"").count(), holders);
}

#[test]
fn lifexrs_copyrights_file_reproduces_the_notice() {
    let notice = text("NOTICE");
    let copyrights = text("r/lifexR/inst/COPYRIGHTS");
    let credits = section(
        &notice,
        "bayesLife 5.3-1 (GPL-3):",
        "reproduced at the end of this file.",
    );
    has("r/lifexR/inst/COPYRIGHTS", &copyrights, credits);
    let lapack = section(
        &notice,
        "LAPACK's licence (src/modules/lapack/LICENSE",
        "\u{0}",
    );
    has("r/lifexR/inst/COPYRIGHTS", &copyrights, lapack);
}
