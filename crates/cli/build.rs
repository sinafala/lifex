//! Records what `lifex --version` and every run's manifest report about the build: the commit
//! (`LIFEX_GIT_COMMIT` if the release workflow sets it, else `git`, else "unknown"), whether the
//! tree had uncommitted changes, the compiler and the target.

use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    if !out.status.success() {
        return None;
    }
    Some(String::from_utf8_lossy(&out.stdout).trim().to_string())
}

fn main() {
    println!("cargo:rerun-if-env-changed=LIFEX_GIT_COMMIT");
    // rebuild when HEAD moves; in a worktree .git is a file, so ask git where its directory is
    if let Some(dir) = git(&["rev-parse", "--git-dir"]) {
        println!("cargo:rerun-if-changed={dir}/HEAD");
        println!("cargo:rerun-if-changed={dir}/index");
        if let Some(common) = git(&["rev-parse", "--git-common-dir"]) {
            println!("cargo:rerun-if-changed={common}/refs");
        }
    }
    let commit = std::env::var("LIFEX_GIT_COMMIT")
        .ok()
        .filter(|s| !s.is_empty())
        .or_else(|| {
            let c = git(&["rev-parse", "--short=12", "HEAD"])?;
            // a build from a modified tree must not claim to be that commit
            let dirty = git(&["status", "--porcelain", "--untracked-files=no"])
                .is_some_and(|s| !s.is_empty());
            Some(if dirty { format!("{c}-modified") } else { c })
        })
        .unwrap_or_else(|| "unknown".to_string());
    println!("cargo:rustc-env=LIFEX_COMMIT={commit}");
    let rustc = std::env::var("RUSTC").unwrap_or_else(|_| "rustc".to_string());
    let version = Command::new(rustc)
        .arg("--version")
        .output()
        .ok()
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .unwrap_or_else(|| "unknown".to_string());
    println!("cargo:rustc-env=LIFEX_RUSTC={version}");
    println!(
        "cargo:rustc-env=LIFEX_TARGET={}",
        std::env::var("TARGET").unwrap_or_default()
    );
}
