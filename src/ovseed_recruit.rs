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

impl InitialBait {
    pub(crate) fn add_solid_kmers(
        &self, bait: &mut crate::bait::BaitSet, target: usize, usual_minimum: u32,
    ) -> Result<(u32, usize)> {
        if !self.sparse_minimum || usual_minimum != 3 {
            return Ok((usual_minimum, bait.add_seed_reads(target, &self.path, usual_minimum)?));
        }
        let mut reader = needletail::parse_fastx_file(&self.path)
            .with_context(|| format!("reading sparse .ovseed bait {}", self.path.display()))?;
        let mut reads = Vec::new();
        while let Some(record) = reader.next() {
            reads.push(record?.seq().into_owned());
        }
        let words = crate::bait::solid_kmers_for_initial_bait(
            bait.k, reads.iter().map(Vec::as_slice), 2,
        );
        bait.add_kmers(target, &words);
        bait.targets[target].seed_files.push(format!("{} (two-record .ovseed bait)", self.path.display()));
        Ok((2, words.len()))
    }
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
        if !matches!(profile, Profile::Short) {
            bail!(".ovseed paired preparation is for short reads");
        }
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
