//! Origin checks for short-read organelle reconstruction from two pan references.

use std::path::PathBuf;

use anyhow::{anyhow, Result};
use rustc_hash::FxHashSet;

use crate::evidence::Graph;
use crate::frontier::K;
use crate::kmer::CanonicalKmers;

use super::{components_of, hash_pair_name, paired_component_links, ComponentReport};

const HIGH_PLASTID_DEPTH_FOLD: f64 = 2.5;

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

    fn mt_depth(
        profiles: &[(usize, usize, usize)],
        nodes: impl IntoIterator<Item = usize>,
        depth_of: &impl Fn(usize) -> Option<f64>,
    ) -> Option<f64> {
        let mut samples: Vec<_> = nodes.into_iter().filter_map(|node| {
            let (total, mito, _) = profiles[node];
            (mito >= 32 && mito * 5 >= total).then(|| depth_of(node)).flatten()
                .filter(|d| d.is_finite() && *d > 0.0).map(|depth| (depth, mito))
        }).collect();
        let weight: usize = samples.iter().map(|&(_, n)| n).sum();
        if weight < 500 {
            return None;
        }
        samples.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut cumulative = 0;
        samples.into_iter().find_map(|(depth, n)| {
            cumulative += n;
            (cumulative >= weight.div_ceil(2)).then_some(depth)
        })
    }

    fn plastid_only(total: usize, plastid: usize) -> bool {
        total >= 100 && plastid >= total - total / 10
    }

    /// Remove high-depth plastid branches attached through shared graph sequence. An
    /// edge at a shared repeat can exist without a molecule spanning both sources.
    /// Mitochondrial markers, host-depth neighbors, and original-read links veto removal.
    pub(super) fn unanchored_branches(
        &self,
        graph: &Graph,
        links: &[(usize, usize)],
        declared_links: &[(usize, usize)],
        depth_of: &impl Fn(usize) -> Option<f64>,
        reads: &[PathBuf],
        has_mt_gene: impl Fn(&[usize]) -> bool,
    ) -> Result<FxHashSet<usize>> {
        let profiles: Vec<_> = graph.seqs.iter().map(|s| self.profile(s)).collect();
        let Some(depth) = Self::mt_depth(&profiles, 0..graph.names.len(), depth_of) else {
            return Ok(FxHashSet::default());
        };
        let high = |i| depth_of(i).is_some_and(|x| x.is_finite() && x >= HIGH_PLASTID_DEPTH_FOLD * depth);
        let suspect: Vec<_> = profiles.iter().enumerate().map(|(i, &(total, mito, pt))| {
            mito < 20 && Self::plastid_only(total, pt) && high(i)
        }).collect();
        let suspect_links: Vec<_> = links.iter().copied()
            .filter(|&(a, b)| suspect[a] && suspect[b]).collect();
        let mut adjacent = vec![Vec::new(); graph.names.len()];
        for &(a, b) in links {
            if a != b {
                adjacent[a].push(b);
                adjacent[b].push(a);
            }
        }
        let declared: FxHashSet<_> = declared_links.iter().flat_map(|&(a, b)| [a, b]).collect();
        let branches: Vec<_> = components_of(graph.names.len(), &suspect_links).into_iter()
            .filter(|part| suspect[part[0]])
            .filter(|part| {
                let neighbors: Vec<_> = part.iter().flat_map(|&s| adjacent[s].iter().copied())
                    .filter(|&s| !suspect[s]).collect();
                !neighbors.is_empty() && part.iter().all(|s| !declared.contains(s))
                    && neighbors.iter().all(|&n| profiles[n].1 < 20 && high(n))
                    && !has_mt_gene(part)
            }).collect();
        if branches.is_empty() || reads.is_empty() {
            return Ok(FxHashSet::default());
        }
        let words = |node: usize| CanonicalKmers::new(&graph.seqs[node], K)
            .map(|(_, key)| key).filter(|key| self.plastid_only.contains(key));
        let branch_words: FxHashSet<_> = branches.iter().flatten().copied().flat_map(words).collect();
        // First record host-anchored originals or read pairs. Then intersect their
        // reads with branch words, also finding bridges inside a single read.
        let mut anchored_pairs = FxHashSet::default();
        let (batches, reader) = crate::recruit::read_batches(reads);
        for batch in batches {
            for read in batch {
                if CanonicalKmers::new(&read.seq, K)
                    .filter(|(_, w)| self.mito_only.contains(w)).take(3).count() == 3
                {
                    anchored_pairs.insert(hash_pair_name(crate::recruit::sample_name(&read.id, true)));
                }
            }
        }
        reader.join().map_err(|_| anyhow!("pan mitochondrial anchor reader panicked"))??;
        let mut bridged = FxHashSet::default();
        let (batches, reader) = crate::recruit::read_batches(reads);
        for batch in batches {
            for read in batch {
                let group = hash_pair_name(crate::recruit::sample_name(&read.id, true));
                if anchored_pairs.contains(&group) {
                    bridged.extend(CanonicalKmers::new(&read.seq, K)
                        .map(|(_, w)| w).filter(|w| branch_words.contains(w)));
                }
            }
        }
        reader.join().map_err(|_| anyhow!("pan plastid bridge reader panicked"))??;
        Ok(branches.into_iter().filter(|part| {
            !part.iter().copied().flat_map(words).any(|w| bridged.contains(&w))
        }).flatten().collect())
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
        let kept_nodes = parts.iter().zip(components.iter()).filter(|(_, c)| c.kept)
            .flat_map(|(p, _)| p.iter().copied());
        let Some(mito_depth) = Self::mt_depth(&profiles, kept_nodes, &depth_of) else {
            return Ok(());
        };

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
            if component.kept && !anchored && Self::plastid_only(total, plastid)
                && component.depth.is_some_and(|d| d.is_finite() && d >= HIGH_PLASTID_DEPTH_FOLD * mito_depth)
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
