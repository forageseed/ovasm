//! `<out>/result.json`: the outcome of `ovasm run` for scripts and agents (schema
//! `ovasm.result.v1`). One small file with a stable shape, written whether the run worked or
//! not: the status, per organelle its molecules (name, length, circular) and files (paths
//! relative to `<out>`), the run's time and peak memory, and the warnings. `summary.json` keeps
//! everything else.
//!
//! Status of an organelle: `complete` (molecules, all circular, or one linear molecule whose
//! chromosome call is decisive, from an accepted k), `partial` (molecules, some open, or no k
//! explained half of the graph), `no_molecule` (a graph and no
//! molecule) or `failed` (the run stopped; `error` says why). The run's status is the worst of its
//! organelles'.

use std::fs;
use std::path::Path;

use anyhow::Result;
use serde_json::{json, Value};

const FILES: [&str; 6] =
    ["molecules.fasta", "organelle.gfa", "assembly.gfa", "summary.json", "assessment.json", "evidence.json"];

fn molecules(dir: &Path) -> Vec<Value> {
    let Ok(text) = fs::read_to_string(dir.join("molecules.fasta")) else {
        return Vec::new();
    };
    text.lines()
        .filter_map(|l| l.strip_prefix('>'))
        .map(|h| {
            let mut f = h.split_whitespace();
            let name = f.next().unwrap_or("").to_string();
            let tags: Vec<&str> = f.collect();
            let tag = |k: &str| tags.iter().find_map(|t| t.strip_prefix(k));
            json!({
                "name": name,
                "length": tag("length=").and_then(|x| x.parse::<u64>().ok()),
                "circular": tag("circular=") == Some("true"),
            })
        })
        .collect()
}

fn organelle(out: &Path, dir: &Path, name: &str, summary: Option<&Value>, error: Option<String>) -> Value {
    let mols = molecules(dir);
    let all_circular = !mols.is_empty() && mols.iter().all(|m| m["circular"] == true);
    let decisive = summary.and_then(|s| s["decisive"].as_bool()).unwrap_or(false);
    // recruited under the genome's minimum and assembled anyway (`pipeline::below_minimum`)
    let accepted = summary.map_or(true, |s| s["k_accepted"] != false && s["seed_database"]["below_minimum"].is_null());
    let status = if error.is_some() {
        "failed"
    } else if accepted && (all_circular || (mols.len() == 1 && decisive)) {
        "complete"
    } else if !mols.is_empty() {
        "partial"
    } else {
        "no_molecule"
    };
    let rel = |f: &str| {
        let p = dir.join(f);
        p.exists().then(|| p.strip_prefix(out).unwrap_or(&p).display().to_string())
    };
    let files: serde_json::Map<String, Value> =
        FILES.iter().filter_map(|f| rel(f).map(|p| (f.to_string(), Value::String(p)))).collect();
    let mut warnings: Vec<Value> = Vec::new();
    if let Some(s) = summary {
        for key in ["warnings", "recruitment_warnings"] {
            if let Some(a) = s[key].as_array() {
                warnings.extend(a.iter().cloned());
            }
        }
        if let Some(a) = s["recruitment"]["warnings"].as_array() {
            warnings.extend(a.iter().cloned());
        }
        if s["k_accepted"] == false {
            warnings.push(json!("no k explained half of the graph with molecules (k_accepted: false)"));
        }
    }
    json!({
        "organelle": name,
        "status": status,
        "error": error,
        "molecules": mols,
        "total_length": mols.iter().filter_map(|m| m["length"].as_u64()).sum::<u64>(),
        "k": summary.map(|s| s["k"].clone()),
        "gene_calls": summary.map(|s| s["assessment"]["gene_calls"].clone()),
        "seconds": summary.and_then(|s| s["assembly_wall_seconds"].as_f64().or(s["elapsed_seconds"].as_f64())),
        "cpu_seconds": summary.and_then(|s| s["assembly_cpu_seconds"].as_f64().or(s["cpu_seconds"].as_f64())),
        "sampled_peak_rss_mib": summary.and_then(|s| s["assembly_sampled_rss_mib"].as_f64().or(s["stage_peak_rss_mb"].as_f64())),
        "files": files,
        "warnings": warnings,
    })
}

fn read_optional_json(path: &Path) -> Option<Value> {
    let text = fs::read_to_string(path).ok()?;
    serde_json::from_str(&text).ok()
}

fn summarize_protein_seeds(out: &Path) -> Option<Value> {
    let v = read_optional_json(&out.join("protein-seeds/protein_seeds.json"))?;
    Some(json!({
        "elapsed_seconds": v["elapsed_seconds"],
        "cpu_seconds": v["cpu_seconds"],
        "stage_peak_rss_mb": v["stage_peak_rss_mb"],
        "peak_rss_mb": v["peak_rss_mb"],
        "stages": v["stages"],
    }))
}

fn summarize_recruit(out: &Path) -> Option<Value> {
    let v = read_optional_json(&out.join("recruit/recruit.json"))?;
    Some(json!({
        "elapsed_seconds": v["elapsed_seconds"],
        "cpu_seconds": v["cpu_seconds"],
        "stage_peak_rss_mb": v["stage_peak_rss_mb"],
        "peak_rss_mb": v["peak_rss_mb"],
        "input_replay": v["input_replay"],
        "stages": v["stages"],
    }))
}

fn summarize_organelle_profile(v: &Value) -> Value {
    json!({
        "elapsed_seconds": v["elapsed_seconds"],
        "cpu_seconds": v["cpu_seconds"],
        "stage_peak_rss_mb": v["stage_peak_rss_mb"],
        "peak_rss_mb": v["peak_rss_mb"],
        "k_tried": v["k_tried"],
        "stages": v["stage_profiles"],
        "attempt_profiles": v["attempt_profiles"],
    })
}

fn build_profile(out: &Path, report: &Result<Value>, total_seconds: f64, total_cpu_seconds: Option<f64>, peak_memory_mb: f64) -> Value {
    let mut profile = serde_json::Map::new();
    profile.insert("total_seconds".into(), json!((total_seconds * 1000.0).round() / 1000.0));
    profile.insert("total_cpu_seconds".into(), json!(total_cpu_seconds));
    profile.insert("peak_memory_mb".into(), json!(peak_memory_mb.round()));
    if let Some(ps) = summarize_protein_seeds(out) {
        if let Some(shared) = ps["stages"].as_array().and_then(|arr| {
            arr.iter().find(|s| s["stage"] == "shared_cache_and_sketch").cloned()
        }) {
            profile.insert("shared_cache_and_sketch".into(), shared);
        }
        profile.insert("protein_seeds".into(), ps);
    }
    if let Some(rec) = summarize_recruit(out) {
        profile.insert("recruit".into(), rec);
    }
    match report {
        Ok(v) if v["organelles"].is_object() => {
            if !v["recruit_profile"].is_null() {
                profile.insert("shared_recruitment".into(), v["recruit_profile"].clone());
            }
            if let Some(map) = v["organelles"].as_object() {
                for (name, s) in map {
                    profile.insert(name.clone(), summarize_organelle_profile(s));
                }
            }
            if !v["cross_organelle_profile"].is_null() {
                profile.insert("cross_organelle".into(), v["cross_organelle_profile"].clone());
            }
        }
        Ok(v) => {
            let name = v["organelle"].as_str().unwrap_or("organelle");
            profile.insert(name.to_string(), summarize_organelle_profile(v));
        }
        Err(_) => {}
    }
    Value::Object(profile)
}

fn log_outcome(organelles: &[Value], error: Option<&str>) {
    if let Some(error) = error {
        crate::run_log::detail(format_args!("[ovasm:result] error: {error}"));
    }
    for organelle in organelles {
        let name = organelle["organelle"].as_str().unwrap_or("organelle");
        let status = organelle["status"].as_str().unwrap_or("failed");
        let output = &organelle["files"];
        crate::run_log::detail(format_args!(
            "[ovasm:{name}] assembly outcome | status: {status} | k: {} | molecules: {} | total: {} bp | wall: {} | CPU: {} | sampled RSS peak: {} | files: {output}",
            organelle["k"], organelle["molecules"].as_array().map_or(0, Vec::len),
            organelle["total_length"], crate::run_log::duration(organelle["seconds"].as_f64()),
            crate::run_log::duration(organelle["cpu_seconds"].as_f64()),
            crate::run_log::memory(organelle["sampled_peak_rss_mib"].as_f64())
        ));
        for warning in organelle["warnings"].as_array().into_iter().flatten().filter_map(Value::as_str) {
            crate::run_log::detail(format_args!("[ovasm:result] {name} | warning: {warning}"));
        }
    }
}

/// Write `<out>/result.json` from the pipeline's outcome; returns what was written.
pub fn write(out: &Path, report: &Result<Value>, seconds: f64) -> Result<Value> {
    fs::create_dir_all(out)?;
    let mut organelles = Vec::new();
    let mut peak = crate::recruit::peak_rss_mb().unwrap_or(0.0);
    let mut error = None;
    match report {
        Ok(v) if v["organelles"].is_object() => {
            for (name, s) in v["organelles"].as_object().expect("checked") {
                let e = s["error"].as_str().map(str::to_string);
                organelles.push(organelle(out, &out.join(name), name, Some(s), e));
            }
            peak = v["peak_rss_mb"].as_f64().unwrap_or(peak);
        }
        Ok(v) => {
            let name = v["organelle"].as_str().unwrap_or("organelle");
            organelles.push(organelle(out, out, name, Some(v), None));
            peak = v["peak_rss_mb"].as_f64().unwrap_or(peak);
        }
        Err(e) => error = Some(format!("{e:#}")),
    }
    let rank = |s: &str| match s {
        "complete" => 0,
        "partial" => 1,
        "no_molecule" => 2,
        _ => 3,
    };
    let status = if error.is_some() {
        "failed"
    } else {
        organelles
            .iter()
            .map(|o| o["status"].as_str().unwrap_or("failed"))
            .max_by_key(|s| rank(s))
            .unwrap_or("failed")
    };
    log_outcome(&organelles, error.as_deref());
    let timing = crate::run_log::finish(status);
    let wall_seconds = timing.as_ref().map_or(seconds, |t| t.seconds);
    let cpu_seconds = timing.as_ref().map_or_else(crate::metrics::cpu_seconds, |t| t.cpu_seconds);
    let peak_rss_mib = timing.as_ref().and_then(|t| t.peak_rss_mib);
    let peak = peak_rss_mib.unwrap_or(peak);
    let profile = build_profile(out, report, wall_seconds, cpu_seconds, peak);
    let mut result = json!({
        "schema": "ovasm.result.v1",
        "version": env!("CARGO_PKG_VERSION"),
        "build_commit": crate::run_log::BUILD_COMMIT,
        "build_dirty": crate::run_log::BUILD_DIRTY.map(|dirty| dirty == "true"),
        "command": crate::run_log::arguments(),
        "status": status,
        "error": error,
        "organelles": organelles,
        "seconds": (wall_seconds * 10.0).round() / 10.0,
        "wall_seconds": wall_seconds,
        "cpu_seconds": cpu_seconds,
        "peak_rss_mib": peak_rss_mib,
        "peak_memory_mb": peak.round(),
        "profile": profile,
    });
    if let Some(timing) = timing {
        result["start_time_utc"] = timing.start_time_utc.into();
        result["end_time_utc"] = timing.end_time_utc.into();
        result["elapsed"] = timing.elapsed.into();
        if timing.log_written {
            result["log"] = crate::run_log::NAME.into();
        }
    }
    fs::write(out.join("result.json"), serde_json::to_string_pretty(&result)? + "\n")?;
    if let Err(error) = crate::assembly_report::write(out, &result) {
        eprintln!("[ovasm] cannot write {}: {error}", out.join(crate::assembly_report::NAME).display());
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn result_json_reports_molecules_status_and_failures() {
        let dir = std::env::temp_dir().join(format!("ovasm-result-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("molecules.fasta"), ">linear.1 circular=true length=16014 path=u0+\nACGT\n").unwrap();
        fs::write(dir.join("organelle.gfa"), "S\tsample.u0\tACGT\tLN:i:4\tdp:f:83.700\n").unwrap();
        // A folder kept from an earlier both-organelle run is unrelated to this
        // run's flat output. Follow the result's recorded file paths.
        let previous = dir.join("mitochondrion");
        fs::create_dir_all(&previous).unwrap();
        fs::write(previous.join("summary.json"), "{}\n").unwrap();
        fs::write(previous.join("organelle.gfa"), "S\tstale\tAAA\tLN:i:3\tdp:f:5.0\n").unwrap();
        let ok: Result<Value> = Ok(json!({"organelle": "mitochondrion", "k": 1001, "decisive": false,
            "elapsed_seconds": 1.5, "peak_rss_mb": 420.0, "assessment": {"gene_calls": ["complete"]}}));
        let r = write(&dir, &ok, 2.04).unwrap();
        assert_eq!(r["schema"], "ovasm.result.v1");
        assert_eq!(r["status"], "complete");
        assert_eq!(r["organelles"][0]["molecules"][0]["length"], 16014);
        assert_eq!(r["organelles"][0]["files"]["molecules.fasta"], "molecules.fasta");
        assert_eq!(r["peak_memory_mb"], 420.0);
        let text = fs::read_to_string(dir.join(crate::assembly_report::NAME)).unwrap();
        assert!(text.contains("\nMethod\n"));
        assert!(text.contains("sample.u0\t4\t83.700"));
        assert!(!text.contains("stale\t"));
        assert!(text.contains("linear.1\t16014\tcircular"));
        let short: Result<Value> = Ok(json!({"organelle": "mitochondrion", "k": 1001, "decisive": true,
            "seed_database": {"below_minimum": {"recruited_bases": 77606}}}));
        assert_eq!(write(&dir, &short, 1.0).unwrap()["status"], "partial");
        let failed: Result<Value> = Err(anyhow::anyhow!("no k gave the reads an assembly graph"));
        let r = write(&dir, &failed, 1.0).unwrap();
        assert_eq!(r["status"], "failed");
        assert!(r["error"].as_str().unwrap().contains("no k"));
        assert!(fs::read_to_string(dir.join("result.json")).unwrap().contains("ovasm.result.v1"));
        fs::remove_dir_all(&dir).ok();
    }
}
