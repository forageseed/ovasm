use std::path::Path;
use std::process::Command;

fn main() {
    for path in ["src", "data", "Cargo.toml", "Cargo.lock"] {
        if Path::new(path).exists() {
            println!("cargo:rerun-if-changed={path}");
        }
    }
    if !Path::new(".git").exists() {
        return;
    }
    if let Some(head) = git(&["rev-parse", "--path-format=absolute", "--git-path", "HEAD"]) {
        println!("cargo:rerun-if-changed={head}");
    }
    if let Some(head_ref) = git(&["symbolic-ref", "-q", "HEAD"]) {
        if let Some(path) = git(&["rev-parse", "--path-format=absolute", "--git-path", &head_ref]) {
            if Path::new(&path).exists() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
    }
    if let Some(path) = git(&["rev-parse", "--path-format=absolute", "--git-path", "packed-refs"]) {
        if Path::new(&path).exists() {
            println!("cargo:rerun-if-changed={path}");
        }
    }
    if let Some(commit) = git(&["rev-parse", "HEAD"]) {
        println!("cargo:rustc-env=OVASM_BUILD_COMMIT={commit}");
    }
    if let Some(status) = git(&[
        "status", "--porcelain", "--untracked-files=normal", "--",
        "src", "data", "Cargo.toml", "Cargo.lock", "build.rs",
    ]) {
        println!("cargo:rustc-env=OVASM_BUILD_DIRTY={}", !status.is_empty());
    }
}

fn git(args: &[&str]) -> Option<String> {
    let output = Command::new("git").env("GIT_OPTIONAL_LOCKS", "0").args(args).output().ok()?;
    output.status.success().then(|| String::from_utf8_lossy(&output.stdout).trim().to_owned())
}
