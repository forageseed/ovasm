//! Origin checks for short-read organelle reconstruction from two pan references.

use std::path::PathBuf;

use anyhow::Result;
use rustc_hash::FxHashSet;

use crate::evidence::Graph;
use crate::frontier::K;
use crate::kmer::CanonicalKmers;

use super::{paired_component_links, ComponentReport};

pub(crate) struct PanPlastid {
    mito_only: FxHashSet<u64>,
    plastid_only: FxHashSet<u64>,
}

impl PanPlastid {
    pub(crate) fn new<'a>(
        mito: impl IntoIterator<Item = &'a [u8]>,
        plastid: impl IntoIterator<Item = &'a [u8]>,
    ) -> Self {
        let words = |seq: &'a [u8]| CanonicalKmers::new(seq, K).map(|(_, key)| key);
        let mito: FxHashSet<_> = mito.into_iter().flat_map(words).collect();
        let plastid: FxHashSet<_> = plastid.into_iter().flat_map(words).collect();
        Self {
            mito_only: mito.difference(&plastid).copied().collect(),
            plastid_only: plastid.difference(&mito).copied().collect(),
        }
    }

    fn profile(&self, seq: &[u8]) -> (usize, usize, usize) {
        CanonicalKmers::new(seq, K).fold((0, 0, 0), |(total, mito, plastid), (_, key)| {
            (total + 1, mito + usize::from(self.mito_only.contains(&key)),
             plastid + usize::from(self.plastid_only.contains(&key)))
        })
    }

    pub(super) fn exclude<'a>(
        &self,
        graph: &'a Graph,
        parts: &[Vec<usize>],
        components: &mut [ComponentReport],
        removed: &mut FxHashSet<&'a str>,
        depth_of: impl Fn(usize) -> Option<f64>,
        reads: Option<&[PathBuf]>,
    ) -> Result<()> {
        let Some(reads) = reads.filter(|files| !files.is_empty()) else { return Ok(()); };
        if self.mito_only.is_empty() || self.plastid_only.is_empty() {
            return Ok(());
        }
        let profiles: Vec<_> = graph.seqs.iter().map(|seq| self.profile(seq)).collect();
        let mut depth_samples = Vec::new();
        for part in parts.iter().zip(components.iter()).filter_map(|(p, c)| c.kept.then_some(p)) {
            for &node in part {
                let (total, mito, _) = profiles[node];
                if mito >= 32 && mito * 5 >= total {
                    if let Some(depth) = depth_of(node).filter(|d| d.is_finite() && *d > 0.0) {
                        depth_samples.push((depth, mito));
                    }
                }
            }
        }
        let weight: usize = depth_samples.iter().map(|(_, n)| n).sum();
        if weight < 500 {
            return Ok(());
        }
        depth_samples.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut cumulative = 0usize;
        let mito_depth = depth_samples.into_iter().find_map(|(depth, n)| {
            cumulative += n;
            (cumulative >= weight.div_ceil(2)).then_some(depth)
        }).expect("positive depth sample weight");

        let mut host = Vec::with_capacity(parts.len());
        let mut candidates = Vec::new();
        for (id, (part, component)) in parts.iter().zip(components.iter()).enumerate() {
            let (total, mito, plastid) = part.iter().map(|&s| profiles[s])
                .fold((0, 0, 0), |(a, b, c), (x, y, z)| (a + x, b + y, c + z));
            // Physical graph and path links have already grouped this part.
            // Keep a whole component if any target gene or mitochondrial anchor
            // identifies it, or much of its sequence is shared with the MT panel.
            let anchored = component.kept && (mito >= 20 || !component.target_genes.is_empty());
            host.push(anchored);
            if component.kept && !anchored && total >= 100
                && (plastid as f64) >= 0.9 * (total as f64)
                && component.depth.is_some_and(|d| d.is_finite() && d >= 2.5 * mito_depth)
            {
                candidates.push(id);
            }
        }
        if candidates.is_empty() {
            return Ok(());
        }

        // A mate pair from the recruited library can certify a link even when
        // the assembler left the two pieces disconnected.
        let links = paired_component_links(graph, parts, reads)?;
        for id in candidates {
            if links[id].iter().any(|&(neighbor, _)| host[neighbor]) {
                continue;
            }
            components[id].kept = false;
            components[id].reason = "pan_plastid_spillover";
            components[id].target_assignment = "excluded";
            removed.extend(parts[id].iter().map(|&s| graph.names[s].as_str()));
        }
        Ok(())
    }
}
