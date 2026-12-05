//! A plastid with a shared inverted-repeat walk consumes that walk in both
//! directions. Local read-supported edges define the flow; depth distinguishes
//! possible single-copy flanks and is not rounded into integer copy counts.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::Value;

use super::{canonical_key, parse_label, rc_walk};
use crate::evidence::{flip, Graph, Oriented};

const MIN_IR_BP: usize = 10_000;
const LARGE_SEGMENT_BP: usize = 3_000;
const MAX_SEGMENTS: usize = 48;
const MAX_SEARCH_STEPS: usize = 16_384;
const MIN_LINK_READS: u64 = 5;
const MIN_SPAN_READS: u64 = 5;

struct SupportedGraph<'a> {
    graph: &'a Graph,
    next: BTreeMap<Oriented, BTreeMap<Oriented, u64>>,
    overlaps: BTreeMap<(Oriented, Oriented), usize>,
    single_copy: Vec<bool>,
    can_be_shared: Vec<bool>,
    observed: Vec<(Vec<Oriented>, u64)>,
}

impl<'a> SupportedGraph<'a> {
    fn new(graph: &'a Graph, report: &Value, repeat: &[bool], min_reads: u64) -> Option<Self> {
        let median = report["median_depth"].as_f64().filter(|d| *d > 0.0)?;
        let depths: Vec<f64> = graph.names.iter().map(|name| {
            report["segment_depths"][name].as_f64()
        }).collect::<Option<_>>()?;
        let single_copy = depths.iter().zip(repeat).map(|(&d, &r)| !r && d <= median * 1.30).collect();
        // A short repeater can carry two IR copies and one LSC copy.
        let can_be_shared = graph.seqs.iter().zip(depths.iter()).map(|(seq, &d)| {
            seq.len() < LARGE_SEGMENT_BP && d >= median * 2.2
        }).collect();
        let labels = graph.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
        let mut overlaps = BTreeMap::new();
        for (&(a, b), &n) in graph.links.iter().zip(&graph.overlaps) {
            overlaps.entry((a, b)).or_insert(n);
            overlaps.entry((flip(b), flip(a))).or_insert(n);
        }
        let mut next = BTreeMap::<Oriented, BTreeMap<Oriented, u64>>::new();
        for row in report["links"].as_array()? {
            let reads = row["reads"].as_u64().unwrap_or_default();
            if reads < min_reads.max(MIN_LINK_READS) {
                continue;
            }
            let a = parse_label(&labels, row["from"].as_str()?).ok()?;
            let b = parse_label(&labels, row["to"].as_str()?).ok()?;
            if overlaps.contains_key(&(a, b)) {
                for (x, y) in [(a, b), (flip(b), flip(a))] {
                    let n = next.entry(x).or_default().entry(y).or_default();
                    *n = (*n).max(reads);
                }
            }
        }
        let mut observed = Vec::new();
        for row in report["observed_walks"].as_array().into_iter().flatten() {
            let Some(path) = row["path"].as_str() else { continue };
            let Some(reads) = row["reads"].as_u64().filter(|&n| n >= MIN_SPAN_READS) else { continue };
            let Some(walk): Option<Vec<_>> = path.split_whitespace()
                .map(|s| parse_label(&labels, s).ok()).collect() else { continue };
            if walk.len() > 2 {
                let reverse = rc_walk(&walk);
                if reverse != walk {
                    observed.push((reverse, reads));
                }
                observed.push((walk, reads));
            }
        }
        Some(Self { graph, next, overlaps, single_copy, can_be_shared, observed })
    }

    fn len(&self, walk: &[Oriented]) -> Option<usize> {
        let mut length = self.graph.seqs[walk.first()?.0].len();
        for pair in walk.windows(2) {
            length += self.graph.seqs[pair[1].0].len().checked_sub(*self.overlaps.get(&(pair[0], pair[1]))?)?;
        }
        Some(length)
    }

    fn paired_end(&self, anchor: usize) -> Option<Oriented> {
        if !self.single_copy[anchor] || self.graph.seqs[anchor].len() < LARGE_SEGMENT_BP {
            return None;
        }
        let plus = self.next.get(&(anchor, true))?;
        let minus = self.next.get(&(anchor, false))?;
        let (&first, &forward) = plus.first_key_value()?;
        let (&other, &reverse) = minus.first_key_value()?;
        (plus.len() == 1 && minus.len() == 1 && first == other
            && first.0 != anchor && forward.min(reverse) >= forward.max(reverse).div_ceil(3))
            .then_some(first)
    }

    fn usable_link(&self, a: Oriented, b: Oriented) -> bool {
        self.next.get(&a).is_some_and(|xs| xs.contains_key(&b))
    }

    /// Restore a tandem only when one observed traversal bridges both flanks.
    /// A repeated k-mer at either end can contribute many hits to a link count.
    fn observed_tandems(&self, walk: &[Oriented]) -> (Vec<Oriented>, u64) {
        let anchors: Vec<_> = (0..walk.len()).filter(|&i| {
            i == 0 || i + 1 == walk.len()
                || self.single_copy[walk[i].0] || self.graph.seqs[walk[i].0].len() >= 2_000
        }).collect();
        let mut result = Vec::with_capacity(walk.len());
        result.push(walk[0]);
        let mut supporting = 0;
        for indices in anchors.windows(2) {
            let old = &walk[indices[0]..=indices[1]];
            let mut votes = BTreeMap::<Vec<Oriented>, u64>::new();
            for (observed, reads) in &self.observed {
                let Some(start) = observed.iter().position(|&o| o == old[0]) else { continue };
                let Some(end) = observed.iter().rposition(|&o| o == old[old.len() - 1]) else { continue };
                if end <= start {
                    continue;
                }
                let span = &observed[start..=end];
                if !span.windows(2).all(|x| self.usable_link(x[0], x[1])) {
                    continue;
                }
                // Additional traversals may repeat a short internal segment, or
                // take a short return into one. Keep the original order as a subsequence.
                let mut retained = 0;
                for &step in span {
                    if old.get(retained) == Some(&step) {
                        retained += 1;
                    }
                }
                if retained != old.len() || span[1..span.len() - 1].iter().any(|&o| {
                    self.graph.seqs[o.0].len() >= LARGE_SEGMENT_BP && !old[1..old.len() - 1].contains(&o)
                }) {
                    continue;
                }
                *votes.entry(span.to_vec()).or_default() += *reads;
            }
            let total: u64 = votes.values().sum();
            let chosen = votes.iter().max_by_key(|(_, n)| *n).filter(|(w, n)| {
                **n >= MIN_SPAN_READS && **n >= (total * 2).div_ceil(3) && w.len() >= old.len()
            });
            if let Some((w, &reads)) = chosen {
                supporting += reads;
                result.extend_from_slice(&w[1..]);
            } else {
                result.extend_from_slice(&old[1..]);
            }
        }
        (result, supporting)
    }
}

struct Layout {
    ssc: usize,
    ir: Vec<Oriented>,
    lsc: Vec<Oriented>,
}

impl Layout {
    fn walk(&self) -> Vec<Oriented> {
        let mut result = vec![(self.ssc, true)];
        result.extend_from_slice(&self.ir);
        result.extend_from_slice(&self.lsc);
        result.extend(rc_walk(&self.ir));
        result
    }

    fn already_balanced(&self, walk: &[Oriented], circular: bool) -> bool {
        if !circular {
            return false;
        }
        let mut positions = walk.iter().enumerate().filter(|(_, o)| o.0 == self.ssc);
        let Some((ssc, _)) = positions.next() else { return false };
        if positions.next().is_some() {
            return false;
        }
        let shared = (1..=(walk.len() - 1) / 2)
            .map(|i| (walk[(ssc + i) % walk.len()], flip(walk[(ssc + walk.len() - i) % walk.len()])))
            .take_while(|(a, b)| a == b)
            .map(|(a, _)| a);
        let mut remaining = self.ir.iter().peekable();
        for step in shared {
            if remaining.peek() == Some(&&step) {
                remaining.next();
            }
        }
        remaining.next().is_none()
    }
}

struct Search<'a> {
    graph: &'a SupportedGraph<'a>,
    left: usize,
    best: Option<((usize, u64), Layout)>,
    tied: bool,
}

impl Search<'_> {
    fn place(&mut self, ssc: usize, ir: &[Oriented], lsc: &[Oriented]) {
        let visited: BTreeSet<_> = ir.iter().chain(lsc).map(|o| o.0).chain([ssc]).collect();
        if self.graph.graph.seqs.iter().enumerate().any(|(i, seq)| {
            (self.graph.single_copy[i] || seq.len() >= LARGE_SEGMENT_BP) && !visited.contains(&i)
        }) {
            return;
        }
        let (ir, ir_reads) = self.graph.observed_tandems(ir);
        let (lsc, lsc_reads) = self.graph.observed_tandems(lsc);
        let layout = Layout { ssc, ir, lsc };
        let represented = visited.iter().map(|&i| self.graph.graph.seqs[i].len()).sum();
        let rank = (represented, ir_reads + lsc_reads);
        match self.best.as_ref() {
            Some((previous, _)) if rank < *previous => {}
            Some((previous, other)) if rank == *previous => {
                self.tied |= canonical_key(&other.walk(), true) != canonical_key(&layout.walk(), true);
            }
            _ => {
                self.best = Some((rank, layout));
                self.tied = false;
            }
        }
    }

    fn lsc(&mut self, ssc: usize, ir: &[Oriented], end: Oriented, path: &mut Vec<Oriented>) {
        if self.left == 0 {
            return;
        }
        self.left -= 1;
        let last = *path.last().unwrap();
        if last == end {
            self.place(ssc, ir, path);
            return;
        }
        if let Some(ways) = self.graph.next.get(&last) {
            for &o in ways.keys() {
                if o.0 == ssc || path.iter().any(|x| x.0 == o.0)
                    || (ir.iter().any(|x| x.0 == o.0) && !self.graph.can_be_shared[o.0])
                {
                    continue;
                }
                path.push(o);
                self.lsc(ssc, ir, end, path);
                path.pop();
            }
        }
    }

    fn ir(&mut self, ssc: usize, path: &mut Vec<Oriented>) {
        if self.left == 0 {
            return;
        }
        self.left -= 1;
        let last = *path.last().unwrap();
        let Some(ways) = self.graph.next.get(&last) else { return };
        let exits: Vec<_> = ways.iter().filter_map(|(&o, &n)| {
            (o.0 != ssc && self.graph.single_copy[o.0]).then_some((o, n))
        }).collect();
        if self.graph.len(path).is_some_and(|length| length >= MIN_IR_BP) {
            for (i, &(a, x)) in exits.iter().enumerate() {
                for &(b, y) in &exits[i + 1..] {
                    if x.min(y) >= x.max(y).div_ceil(3) {
                        self.lsc(ssc, path, flip(b), &mut vec![a]);
                    }
                }
            }
        }
        for &o in ways.keys() {
            if !self.graph.single_copy[o.0] && !path.iter().any(|x| x.0 == o.0) {
                path.push(o);
                self.ir(ssc, path);
                path.pop();
            }
        }
    }
}

pub(super) fn resolve(
    graph: &Graph, report: &Value, repeat: &[bool], min_reads: u64,
    old: &[Oriented], circular: bool,
) -> Option<Vec<Oriented>> {
    if !(3..=MAX_SEGMENTS).contains(&graph.names.len()) {
        return None;
    }
    let supported = SupportedGraph::new(graph, report, repeat, min_reads)?;
    let mut search = Search { graph: &supported, left: MAX_SEARCH_STEPS, best: None, tied: false };
    for ssc in 0..graph.names.len() {
        if let Some(first) = supported.paired_end(ssc).filter(|o| !supported.single_copy[o.0]) {
            search.ir(ssc, &mut vec![first]);
        }
    }
    let (_, layout) = search.best?;
    if search.left == 0 || search.tied || layout.already_balanced(old, circular) {
        return None;
    }
    Some(layout.walk())
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn graph(sizes: &[usize], links: &[(Oriented, Oriented)]) -> Graph {
        Graph {
            names: (0..sizes.len()).map(|i| format!("s{i}")).collect(),
            seqs: sizes.iter().map(|&bp| vec![b'A'; bp]).collect(),
            links: links.to_vec(),
            overlaps: vec![0; links.len()],
        }
    }

    fn evidence(g: &Graph, depths: &[f64], supports: &[u64], spans: &[(&str, u64)]) -> Value {
        let depths: BTreeMap<_, _> = g.names.iter().zip(depths.iter()).collect();
        let links: Vec<_> = g.links.iter().zip(supports.iter()).map(|(&(a, b), &n)| {
            json!({"from": g.label(a), "to": g.label(b), "reads": n})
        }).collect();
        let observed: Vec<_> = spans.iter().map(|&(path, n)| json!({"path": path, "reads": n})).collect();
        json!({"median_depth": 120.0, "segment_depths": depths, "links": links, "observed_walks": observed})
    }

    fn assert_reciprocal_arms(actual: &[Oriented], expected: &mut [Oriented], lsc: usize) {
        let actual = canonical_key(actual, true);
        if actual != canonical_key(expected, true) {
            // The same supported edges allow the other single-copy orientation.
            expected[lsc] = flip(expected[lsc]);
            assert_eq!(actual, canonical_key(expected, true));
        }
    }

    #[test]
    fn balances_two_ir_segments_despite_compressed_depth() {
        let (lsc, ir1, ir2, ssc) = ((0, true), (1, true), (2, true), (3, true));
        let g = graph(
            &[110_000, 29_000, 21_000, 11_000],
            &[(ssc, ir1), (flip(ssc), ir1), (ir1, ir2), (ir2, lsc), (ir2, flip(lsc))],
        );
        let repeat = [false, true, false, false];
        let old = [ssc, ir1, ir2, lsc];
        let support = [179, 176, 818, 159, 137];
        let depths = [121.0, 167.0, 161.0, 112.0];
        let report = evidence(&g, &depths, &support, &[]);
        let repaired = resolve(&g, &report, &repeat, 2, &old, false).unwrap();
        let mut expected = [ssc, ir1, ir2, lsc, flip(ir2), flip(ir1)];
        assert_reciprocal_arms(&repaired, &mut expected, 3);
        assert!(resolve(&g, &report, &repeat, 2, &repaired, true).is_none());

        let weak = evidence(&g, &depths, &[179, 176, 3, 159, 137], &[]);
        assert!(resolve(&g, &weak, &repeat, 2, &old, false).is_none());
    }

    #[test]
    fn allocates_the_internal_segment_and_read_spanned_tandem_to_both_arms() {
        let (ssc, near, a, inserted, b, far, lsc) =
            ((0, true), (1, true), (2, true), (3, true), (4, true), (5, true), (6, true));
        let g = graph(
            &[9_000, 21_000, 1_100, 10_000, 1_000, 7_000, 110_000],
            &[(ssc, near), (flip(ssc), near), (near, a), (a, b), (a, inserted),
              (inserted, b), (b, a), (b, far), (far, lsc), (far, flip(lsc))],
        );
        let report = evidence(
            &g, &[115.0, 183.0, 840.0, 186.0, 990.0, 224.0, 120.0], &[100; 10],
            &[("s3+ s4+ s2+ s4+ s5+", 48), ("s3+ s4+ s5+", 9)],
        );
        let repeat = [false, true, true, true, true, true, false];
        let old = [
            ssc, near, a, inserted, b, a, inserted, b, far, lsc,
            flip(far), flip(b), flip(a), flip(near),
        ];
        let actual = resolve(&g, &report, &repeat, 2, &old, true).unwrap();
        let mut expected = [
            ssc, near, a, inserted, b, a, b, far, lsc,
            flip(far), flip(b), flip(a), flip(b), flip(inserted), flip(a), flip(near),
        ];
        assert_reciprocal_arms(&actual, &mut expected, 8);
    }
}
