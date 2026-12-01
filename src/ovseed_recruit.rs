//! Connect explicit .ovseed scans to the ordinary bait recruitment entry point.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

use crate::seed_detect::Profile;
use crate::seed_detect_cli::first_round::{self, ProteinOptions};
use crate::Preset;

pub(crate) struct InitialBait {
    pub target: String,
    pub path: PathBuf,
    pub sparse_minimum: bool,
}

pub(crate) fn prepare(
    pack: &Path,
    reads: &[PathBuf],
    targets: &[&str],
    out: &Path,
    preset: Preset,
    lineage: crate::seeddb::Lineage,
    options: ProteinOptions,
) -> Result<Vec<InitialBait>> {
    let profile = match preset {
        Preset::Hifi => Profile::Hifi,
        Preset::Ont => Profile::Ont,
        Preset::Sr => Profile::Short,
    };
    let k = preset.defaults().0;
    let baits = if options.ovseed_paired {
        let [left, right] = reads else { bail!(".ovseed paired preparation requires two mate files") };
        first_round::prepare_paired_protein(pack, [left, right], targets, out, k, lineage, options)?
    } else {
        first_round::prepare_protein(pack, reads, targets, out, k, profile, lineage, options)?
    };
    let receipt = out.join("report.json");
    let report: serde_json::Value = serde_json::from_slice(&fs::read(&receipt)?)
        .with_context(|| format!("reading .ovseed preparation report {}", receipt.display()))?;
    baits
        .into_iter()
        .map(|(target, path)| {
            let support = &report["targets"][&target]["solid_min_support"];
            let sparse_minimum = match support.as_u64() {
                Some(2) if matches!(profile, Profile::Hifi) && target == "mitochondrion" => true,
                Some(3) | None => false,
                Some(other) => bail!("unexpected .ovseed record support {other} for {target}"),
            };
            Ok(InitialBait { target, path, sparse_minimum })
        })
        .collect()
}
