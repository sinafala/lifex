//! Records which commit of lifex the package was built from: `git describe` in the repository,
//! or the file LIFEX_COMMIT that tools/build-source.sh writes into a source package.

use std::process::Command;

fn main() {
    let git = |args: &[&str]| -> Option<String> {
        let out = Command::new("git").args(args).output().ok()?;
        out.status
            .success()
            .then(|| String::from_utf8_lossy(&out.stdout).trim().to_string())
    };
    let commit = std::fs::read_to_string("LIFEX_COMMIT")
        .ok()
        .map(|s| s.trim().to_string())
        .or_else(|| git(&["describe", "--always", "--dirty", "--abbrev=12"]))
        .unwrap_or_else(|| "unknown".to_string());
    println!("cargo:rustc-env=LIFEX_COMMIT={commit}");
    println!("cargo:rerun-if-changed=LIFEX_COMMIT");
    // rebuild the record when the checkout moves to another commit
    for path in ["HEAD", "index"] {
        if let Some(p) = git(&["rev-parse", "--git-path", path]) {
            println!("cargo:rerun-if-changed={p}");
        }
    }
}
