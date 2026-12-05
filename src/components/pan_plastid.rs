//! Origin checks for short-read organelle reconstruction from two pan references.

use std::collections::{BTreeMap, VecDeque};
use std::path::PathBuf;
use std::sync::OnceLock;

use anyhow::{anyhow, Result};
use rustc_hash::FxHashSet;

use crate::evidence::Graph;
use crate::frontier::K;
use crate::junction_support as js;
use crate::kmer::CanonicalKmers;

use super::{components_of, hash_pair_name, paired_component_links, ComponentReport};

const HIGH_PLASTID_DEPTH_FOLD: f64 = 2.5;
const MAX_FLANK_WALKS: usize = 256;

pub(crate) struct PanPlastid {
    mito_only: FxHashSet<u64>,
    plastid_only: FxHashSet<u64>,
    observed_plastid: FxHashSet<u64>,
    library: OnceLock<js::Report>,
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
            observed_plastid: FxHashSet::default(),
            library: OnceLock::new(),
        }
    }

    pub(crate) fn with_observed_plastid<'a>(
        mut self, sequences: impl IntoIterator<Item = &'a [u8]>,
    ) -> Self {
        self.observed_plastid = sequences.into_iter()
            .flat_map(|s| CanonicalKmers::new(s, K).map(|(_, word)| word))
            .collect();
        self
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

    /// A plastid insertion can share most of its words with the mitochondrial
    /// panel. Use the observed plastid as a second source of evidence in this
    /// case. A fragment must support the actual oriented graph walk into a
    /// mitochondrial flank to claim the high-copy plastid sequence for the MT.
    pub(super) fn observed_spillover(
        &self,
        graph: &Graph,
        declared: &[(usize, usize)],
        depth_of: &impl Fn(usize) -> Option<f64>,
        reads: &[PathBuf],
        has_mt_gene: impl Fn(&[usize]) -> bool,
    ) -> Result<(FxHashSet<usize>, FxHashSet<usize>)> {
        if reads.is_empty() || self.observed_plastid.is_empty() {
            return Ok(Default::default());
        }
        let profiles: Vec<_> = graph.seqs.iter().map(|s| self.profile(s)).collect();
        let Some(mt_depth) = Self::mt_depth(&profiles, 0..graph.names.len(), depth_of) else {
            return Ok(Default::default());
        };
        let pinned: FxHashSet<_> = declared.iter().flat_map(|&(a, b)| [a, b]).collect();
        let host: Vec<_> = profiles.iter().enumerate().map(|(i, &(total, mito, _))| {
            mito >= 32 && mito * 5 >= total
                && depth_of(i).is_some_and(|d| (mt_depth / 2.5..2.5 * mt_depth).contains(&d))
        }).collect();
        let candidates: Vec<_> = profiles.iter().enumerate().filter_map(|(i, &(total, mito, pt))| {
            if total < 100 || mito >= 20 || pinned.contains(&i)
                || !depth_of(i).is_some_and(|d| d >= HIGH_PLASTID_DEPTH_FOLD * mt_depth)
            {
                return None;
            }
            let explained = CanonicalKmers::new(&graph.seqs[i], K)
                .filter(|(_, w)| self.observed_plastid.contains(w)).count();
            // A node wholly spelled by the individual's plastid can have
            // no plastid-only words if another accession has the insertion.
            // In this case require an exact imprint and test the same
            // physical host-flank criterion before assigning it.
            let observed_copy = if pt >= K {
                explained >= total - total / 50
            } else {
                explained == total && mito == 0
            };
            (observed_copy && !has_mt_gene(&[i])).then_some(i)
        }).collect();
        if candidates.is_empty() {
            return Ok(Default::default());
        }

        let segments: BTreeMap<_, _> = (0..graph.names.len()).map(|i| {
            (graph.names[i].clone(), (graph.seqs[i].clone(), depth_of(i).unwrap_or(0.0)))
        }).collect();
        if self.library.get().is_none() {
            let controls: Vec<_> = host.iter().enumerate().filter(|&(i, &is_host)| {
                is_host && graph.seqs[i].len() >= 2_000
            }).map(|(i, _)| js::Molecule {
                name: graph.names[i].clone(),
                sequence: graph.seqs[i].clone(),
                circular: false,
                path: Some(vec![(graph.names[i].clone(), true)]),
            }).collect();
            let (model, _) = js::analyse(&controls, &segments, reads, &[])?;
            if model.library_fragments < 20 || model.span_limit <= 0 || model.span_limit == i64::MAX {
                return Ok(Default::default());
            }
            let _ = self.library.set(model);
        }
        let model = self.library.get().expect("measured short-read library");
        // Search backwards from each orientation of the candidate. A hop
        // through shared sequence spends part of the measured fragment span.
        // Keep a branch if its possible walks exceed the search budget.
        let reverse = |(i, f): (usize, bool)| (i, !f);
        let name = |(i, f): (usize, bool)| (graph.names[i].clone(), f);
        let mut incoming = vec![Vec::new(); 2 * graph.names.len()];
        let id = |(i, f): (usize, bool)| i * 2 + usize::from(f);
        let mut overlaps = BTreeMap::new();
        for (&(a, b), &overlap) in graph.links.iter().zip(&graph.overlaps) {
            for (a, b) in [(a, b), (reverse(b), reverse(a))] {
                incoming[id(b)].push((a, overlap));
                overlaps.insert((name(a), name(b)), overlap);
            }
        }
        let mut protected = FxHashSet::default();
        let mut walks = Vec::new();
        let mut segment_walks = Vec::new();
        for &node in &candidates {
            let mut pending = VecDeque::from([(vec![(node, true)], 0usize), (vec![(node, false)], 0)]);
            let mut seen = 0;
            while let Some((walk, span)) = pending.pop_front() {
                seen += 1;
                if seen > MAX_FLANK_WALKS {
                    protected.insert(node);
                    break;
                }
                for &(prior, overlap) in &incoming[id(*walk.last().unwrap())] {
                    if walk.contains(&prior) {
                        continue;
                    }
                    let mut path = walk.clone();
                    path.push(prior);
                    if host[prior.0] {
                        walks.push(path.iter().rev().copied().map(name).collect());
                        segment_walks.push(path);
                    } else {
                        let next = span + graph.seqs[prior.0].len().saturating_sub(overlap);
                        if next <= model.span_limit as usize {
                            pending.push_back((path, next));
                        }
                    }
                }
            }
        }
        for pair in js::source_flank_support(&walks, &segments, &overlaps, reads, model)? {
            if pair.class == "supported" && (pair.reads_crossing > 0 || pair.pairs_crossing >= 2) {
                protected.extend(segment_walks[pair.bridge].iter().map(|&(i, _)| i));
            }
        }
        Ok((candidates.into_iter().filter(|i| !protected.contains(i)).collect(), protected))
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
