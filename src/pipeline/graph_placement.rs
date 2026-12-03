//! Preserve unsupported graph placements in a side graph after assembly.
use std::fs;
use std::path::Path;

use anyhow::{Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use serde_json::{json, Value};

use crate::evidence::{flip, parse_gfa, revcomp, Graph, Oriented};
use super::{filter_gfa_segments, parse_fasta_records, read_json, write_json};

type Link = (Oriented, Oriented);
const MIN_ORIGINALS: u64 = 3;
const MIN_HOST_NODE_BP: usize = 1_000;
const MIN_MEDIAN_DEPTH_FOR_LOW_DEPTH_DEMOTION: f64 = 15.0;
const MAX_UNPUBLISHED_DEPTH_RATIO: f64 = 0.45;
pub(super) const ORIGINAL: &str = "organelle.unpartitioned.gfa";
pub(super) const SIDE: &str = "organelle.unresolved.gfa";
pub(super) const PLACEMENT: &str = "graph-placement.json";

fn node_index(graph: &Graph) -> FxHashMap<&str, usize> {
    graph.names.iter().enumerate().map(|(i, name)| (name.as_str(), i)).collect()
}

fn oriented_label(name: &str, names: &FxHashMap<&str, usize>) -> Option<Oriented> {
    let node = name.strip_suffix(['+', '-'])?;
    Some((*names.get(node)?, name.ends_with('+')))
}

fn source_node(name: &str, prefix: &str, native: &FxHashMap<&str, usize>) -> Option<usize> {
    // The unified writer names a whole piece SAMPLE.NODE and a split piece
    // SAMPLE.NODE.RANK. The extra exact lookup also handles an unsplit input.
    let name = name.strip_prefix(prefix).unwrap_or(name);
    native.get(name).copied().or_else(|| {
        let (node, rank) = name.rsplit_once('.')?;
        rank.parse::<usize>().ok()?;
        native.get(node).copied()
    })
}

fn published_nodes(text: &str, names: &FxHashMap<&str, usize>) -> Result<FxHashSet<usize>> {
    let mut published = FxHashSet::default();
    for line in text.lines().filter_map(|line| line.strip_prefix("P\t")) {
        let path = line.split('\t').nth(1).context("unified GFA path lacks steps")?;
        for label in path.split([',', ';']) {
            let (node, _) = oriented_label(label, names)
                .with_context(|| format!("unified GFA path contains an unknown step {label}"))?;
            published.insert(node);
        }
    }
    Ok(published)
}

fn retain_host_connections(
    walk: &[Oriented],
    edges: &FxHashSet<Link>,
    anchors: &FxHashSet<usize>,
    rooted: &mut FxHashSet<usize>,
) {
    let reverse: Vec<_> = walk.iter().rev().copied().map(flip).collect();
    for direction in [walk, reverse.as_slice()] {
        let mut downstream_anchor = false;
        for step in direction.windows(2).rev() {
            let (from, to) = (step[0], step[1]);
            downstream_anchor = edges.contains(&(from, to))
                && (downstream_anchor || anchors.contains(&to.0));
            if downstream_anchor {
                rooted.insert(from.0);
            }
        }
    }
}

fn same_circle(sequence: &[u8], spelled: &[u8]) -> bool {
    if sequence.len() != spelled.len() || sequence.is_empty() {
        return false;
    }
    let mut twice = spelled.to_vec();
    twice.extend_from_slice(spelled);
    let (Ok(text), Ok(sequence_text)) = (std::str::from_utf8(&twice), std::str::from_utf8(sequence)) else {
        return false;
    };
    text.contains(sequence_text) || std::str::from_utf8(&revcomp(sequence)).is_ok_and(|rc| text.contains(rc))
}

fn verified_closed_nodes(
    native: &Graph,
    fasta: &Path,
    names: &FxHashMap<&str, usize>,
    exported_links: &FxHashSet<Link>,
    original_links: &FxHashSet<Link>,
) -> Result<FxHashSet<usize>> {
    let mut retained = FxHashSet::default();
    for (header, sequence) in parse_fasta_records(fasta)? {
        if !header.split_whitespace().any(|part| part == "circular=true") {
            continue;
        }
        let Some(path) = header.split_whitespace().find_map(|part| part.strip_prefix("path=")) else {
            continue;
        };
        let Some(walk) = path.split(',').map(|step| oriented_label(step, names)).collect::<Option<Vec<_>>>() else {
            continue;
        };
        let nodes: FxHashSet<_> = walk.iter().map(|step| step.0).collect();
        if nodes.len() != walk.len() || walk.is_empty() || !walk.iter().copied()
            .zip(walk.iter().copied().cycle().skip(1)).all(|link| {
                exported_links.contains(&link) && original_links.contains(&link)
            })
        {
            continue;
        }
        if crate::linearize::spell(native, &walk, true).is_ok_and(|spelled| same_circle(&sequence, &spelled)) {
            retained.extend(nodes);
        }
    }
    Ok(retained)
}

fn boundary_records<'a>(
    text: &'a str,
    unresolved: &FxHashSet<String>,
) -> (Vec<&'a str>, FxHashSet<&'a str>) {
    let mut edges = Vec::new();
    let mut context = FxHashSet::default();
    for line in text.split_inclusive('\n') {
        let mut fields = line.trim_end_matches(['\r', '\n']).split('\t');
        if !matches!(fields.next(), Some("L" | "C" | "J")) {
            continue;
        }
        let (Some(a), Some(b)) = (fields.next(), fields.nth(1)) else {
            continue;
        };
        let (a_side, b_side) = (unresolved.contains(a), unresolved.contains(b));
        if a_side || b_side {
            edges.push(line);
            if !a_side { context.insert(a); }
            if !b_side { context.insert(b); }
        }
    }
    (edges, context)
}

fn side_graph(
    text: &str,
    unresolved: &FxHashSet<String>,
    context: &FxHashSet<&str>,
    edges: &[&str],
) -> String {
    let mut out = String::new();
    for line in text.split_inclusive('\n') {
        let mut fields = line.split('\t');
        match fields.next() {
            Some("H") => out.push_str(line),
            Some("S") if fields.next().is_some_and(|n| unresolved.contains(n) || context.contains(n)) => {
                out.push_str(line);
            }
            _ => {}
        }
    }
    for line in edges {
        out.push_str(line);
    }
    out
}

fn weighted_median_depth(items: &[(f64, usize)]) -> Option<f64> {
    let mut valid: Vec<(f64, usize)> = items.iter().copied()
        .filter(|&(d, l)| d.is_finite() && d > 0.0 && l > 0)
        .collect();
    if valid.is_empty() {
        return None;
    }
    valid.sort_by(|a, b| a.0.total_cmp(&b.0));
    let total: usize = valid.iter().map(|&(_, l)| l).sum();
    let half = (total + 1) / 2;
    let mut acc = 0usize;
    for (d, l) in valid {
        acc += l;
        if acc >= half {
            return Some(d);
        }
    }
    None
}

fn segment_depths(text: &str, unified: &Graph) -> Vec<Option<f64>> {
    let tags = crate::unify::segment_tags(text);
    unified.names.iter().zip(&unified.seqs).map(|(name, seq)| {
        tags.get(name.as_str())
            .and_then(|t| crate::unify::depth(t, seq.len()))
            .map(|(d, _)| d)
            .filter(|d| d.is_finite() && *d > 0.0)
    }).collect()
}

fn segment_has_target_gene(seq: &[u8], organelle: &str, panel: &crate::panel::Panel) -> bool {
    let ip = crate::panel::PanelParams {
        min_gene_segments: 1,
        min_genes: 1,
        min_density: 0.0,
        ..crate::panel::PanelParams::default()
    };
    let (mito, plastid) = crate::panel::sequence_genes([seq], panel, &ip);
    if organelle == "plastid" { plastid.genes > 0 } else { mito.genes > 0 }
}

fn low_depth_unpublished_nodes(
    organelle: &str,
    unified: &Graph,
    published: &FxHashSet<usize>,
    aliases: &[Option<usize>],
    circles: &FxHashSet<usize>,
    depths: &[Option<f64>],
    ref_depth: Option<f64>,
) -> Result<(FxHashSet<usize>, Option<f64>)> {
    let median = ref_depth.filter(|d| d.is_finite() && *d > 0.0).or_else(|| {
        let pub_items: Vec<_> = published.iter()
            .filter_map(|&i| depths[i].map(|d| (d, unified.seqs[i].len())))
            .collect();
        weighted_median_depth(&pub_items)
    });
    let Some(median) = median.filter(|&d| d >= MIN_MEDIAN_DEPTH_FOR_LOW_DEPTH_DEMOTION) else {
        return Ok((FxHashSet::default(), median));
    };
    let mut published_native = FxHashSet::default();
    for &i in published {
        if let Some(n) = aliases[i] {
            published_native.insert(n);
        }
    }
    let threshold = MAX_UNPUBLISHED_DEPTH_RATIO * median;
    let mut candidates_by_native: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
    for (i, &alias) in aliases.iter().enumerate() {
        if published.contains(&i) {
            continue;
        }
        let Some(n) = alias else { continue; };
        if published_native.contains(&n) || circles.contains(&n) {
            continue;
        }
        candidates_by_native.entry(n).or_default().push(i);
    }
    let has_low_candidate = candidates_by_native.values().any(|pieces| {
        !pieces.is_empty() && pieces.iter().all(|&i| depths[i].is_some_and(|d| d < threshold))
    });
    if !has_low_candidate {
        return Ok((FxHashSet::default(), Some(median)));
    }
    let panel = crate::panel::Panel::embedded(6, &[])?;
    let mut blocked = FxHashSet::default();
    for (n, pieces) in candidates_by_native {
        let all_low = pieces.iter().all(|&i| depths[i].is_some_and(|d| d < threshold));
        if all_low && !pieces.iter().any(|&i| segment_has_target_gene(&unified.seqs[i], organelle, &panel)) {
            blocked.insert(n);
        }
    }
    Ok((blocked, Some(median)))
}

pub(super) fn partition(
    dir: &Path,
    organelle: &str,
    native_gfa: &Path,
    fasta: &Path,
    sample: &str,
    evidence: &Value,
    linear: &Value,
) -> Result<Option<Value>> {
    let threads = &evidence["thread_evidence"];
    let Some(links) = threads["links"].as_array() else { return Ok(None); };
    let output = dir.join("organelle.gfa");
    let text = fs::read_to_string(&output)?;
    let unified = parse_gfa(&output)?;
    let published = published_nodes(&text, &node_index(&unified))?;
    if published.len() == unified.names.len() {
        return Ok(None);
    }
    let native = parse_gfa(native_gfa)?;
    let names = node_index(&native);
    let prefix = format!("{sample}.");
    let aliases: Vec<_> = unified.names.iter().map(|n| source_node(n, &prefix, &names)).collect();
    let repeats: FxHashSet<_> = linear["repeats"].as_array().into_iter().flatten()
        .filter_map(Value::as_str).collect();
    let anchors: FxHashSet<_> = published.iter().filter_map(|&i| {
        let node = aliases[i]?;
        (unified.seqs[i].len() >= MIN_HOST_NODE_BP && !repeats.contains(native.names[node].as_str()))
            .then_some(node)
    }).collect();
    let mut edges = FxHashSet::default();
    for &(a, b) in &unified.links {
        if let (Some(x), Some(y)) = (aliases[a.0], aliases[b.0]) {
            let (a, b) = ((x, a.1), (y, b.1));
            edges.extend([(a, b), (flip(b), flip(a))]);
        }
    }

    let mut original_links = FxHashSet::default();
    let supported_links: Vec<_> = links.iter()
        .filter(|link| link["records"].as_u64().unwrap_or(0) >= MIN_ORIGINALS)
        .filter_map(|link| {
            let a = link["from"].as_str().and_then(|s| oriented_label(s, &names))?;
            let b = link["to"].as_str().and_then(|s| oriented_label(s, &names))?;
            original_links.extend([(a, b), (flip(b), flip(a))]);
            Some((a, b))
        })
        .collect();
    let circles = verified_closed_nodes(&native, fasta, &names, &edges, &original_links)?;
    if published.is_empty() && circles.is_empty() {
        return Ok(None);
    }
    let depths = segment_depths(&text, &unified);
    let (low_depth_blocked, ref_depth) = low_depth_unpublished_nodes(
        organelle, &unified, &published, &aliases, &circles, &depths, evidence["median_depth"].as_f64(),
    )?;
    let filtered_edges: FxHashSet<_> = edges.iter().copied()
        .filter(|&(a, b)| !low_depth_blocked.contains(&a.0) && !low_depth_blocked.contains(&b.0))
        .collect();
    let mut rooted = FxHashSet::default();
    for (a, b) in supported_links {
        retain_host_connections(&[a, b], &filtered_edges, &anchors, &mut rooted);
    }
    for path in threads["paths"].as_array().into_iter().flatten()
        .filter(|path| path["reads"].as_u64().unwrap_or(0) >= MIN_ORIGINALS)
    {
        let walk = path["path"].as_str().and_then(|s| {
            s.split_whitespace().map(|step| oriented_label(step, &names)).collect::<Option<Vec<_>>>()
        });
        if let Some(walk) = walk {
            retain_host_connections(&walk, &filtered_edges, &anchors, &mut rooted);
        }
    }
    let unresolved: FxHashSet<_> = unified.names.iter().enumerate().filter(|&(i, _)| {
        !published.contains(&i) && aliases[i].is_some_and(|n| {
            !circles.contains(&n) && (!rooted.contains(&n) || low_depth_blocked.contains(&n))
        })
    }).map(|(_, name)| name.clone()).collect();
    if unresolved.is_empty() {
        return Ok(None);
    }
    let primary = filter_gfa_segments(&text, &unresolved);
    let (side_edges, context) = boundary_records(&text, &unresolved);
    let side = side_graph(&text, &unresolved, &context, &side_edges);
    let mut boundary_segments: Vec<_> = context.into_iter().collect();
    boundary_segments.sort_unstable();
    let unresolved_segments: Vec<_> = unified.names.iter().enumerate()
        .filter(|(_, name)| unresolved.contains(name.as_str()))
        .map(|(i, name)| {
            let reason = if aliases[i].is_some_and(|n| low_depth_blocked.contains(&n)) {
                "low_depth_unpublished"
            } else {
                "unrooted"
            };
            let mut item = json!({"segment": name, "length": unified.seqs[i].len(), "reason": reason});
            if let Some(depth) = depths[i] {
                item["depth"] = json!(depth);
                if let Some(m) = ref_depth.filter(|m| *m > 0.0) {
                    item["median_depth_ratio"] = json!(depth / m);
                }
            }
            item
        })
        .collect();
    let count_links = |gfa: &str| gfa.lines().filter(|line| line.starts_with("L\t")).count();
    let report = json!({
        "status": "unresolved_placement",
        "unpartitioned_graph": ORIGINAL,
        "unresolved_graph": SIDE,
        "original_segments": unified.names.len(),
        "primary_segments": unified.names.len() - unresolved.len(),
        "original_links": count_links(&text),
        "primary_links": count_links(&primary),
        "unresolved_graph_links": count_links(&side),
        "unresolved_segments": unresolved_segments,
        "boundary_segments_copied_to_unresolved_graph": boundary_segments,
    });
    fs::write(dir.join(ORIGINAL), text)?;
    fs::write(dir.join(SIDE), side)?;
    write_json(&dir.join(PLACEMENT), &report)?;
    let metadata_path = dir.join("organelle.json");
    let mut metadata = read_json(&metadata_path)?;
    metadata["pieces_out"] = report["primary_segments"].clone();
    metadata["links_out"] = report["primary_links"].clone();
    metadata["graph_placement"] = json!(PLACEMENT);
    let pending = output.with_extension("gfa.placement.tmp");
    fs::write(&pending, primary)?;
    fs::rename(pending, output)?;
    write_json(&metadata_path, &metadata)?;
    Ok(Some(report))
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "sample.with.dot";

    struct Fixture {
        dir: std::path::PathBuf,
        original: String,
    }

    impl Fixture {
        fn new(label: &str) -> Self {
            let dir = std::env::temp_dir().join(format!(
                "ovasm-graph-placement-{}-{label}", std::process::id(),
            ));
            fs::create_dir(&dir).unwrap();
            let sequences = [
                "AGGT".repeat(275), "ATGC".repeat(260), "AATG".repeat(276),
                "ACTT".repeat(275), "CATCA".repeat(233), "TTCCA".repeat(240), "CAAG".repeat(275),
            ];
            let links = [(1, 0, 8), (2, 1, 18), (3, 1, 12), (6, 0, 0), (4, 5, 6), (5, 4, 6)];
            let graph = |sample: &str, path: bool| {
                let name = |i| if path && i == 1 { format!("{sample}u{i}.1") } else { format!("{sample}u{i}") };
                let mut gfa = String::from("H\tVN:Z:1.0\n");
                for (i, seq) in sequences.iter().enumerate() {
                    gfa.push_str(&format!("S\t{}\t{seq}\n", name(i)));
                }
                for (a, b, support) in links {
                    gfa.push_str(&format!("L\t{}\t+\t{}\t+\t0M\tev:i:{support}\n", name(a), name(b)));
                }
                if path {
                    gfa.push_str(&format!("P\tprincipal\t{}+,{}+\t0M\tst:Z:published\n", name(1), name(0)));
                }
                gfa
            };
            fs::write(dir.join("native.gfa"), graph("", false)).unwrap();
            let original = graph(&format!("{SAMPLE}."), true);
            fs::write(dir.join("organelle.gfa"), &original).unwrap();
            fs::write(dir.join("organelle.json"), "{\"pieces_out\":7,\"links_out\":6}\n").unwrap();
            fs::write(dir.join("molecules.fasta"),
                format!(">standalone circular=true path=u4+,u5+\n{}{}\n", sequences[4], sequences[5]),
            ).unwrap();
            Self { dir, original }
        }

        fn run(&self, closing_edge_reads: usize) -> Value {
            let native_links: Vec<_> = [
                (1, 0, 8), (2, 1, 18), (3, 1, 12), (6, 0, 0),
                (4, 5, 6), (5, 4, closing_edge_reads),
            ].into_iter().map(|(a,b,n)| json!({
                "from": format!("u{a}+"), "to": format!("u{b}+"), "records": n,
            })).collect();
            let evidence = json!({"thread_evidence": {
                "links": native_links, "paths": [
                    {"path": "u3+ u1+ u0+", "reads": 5},
                    {"path": "u2+ u0+", "reads": 9}
                ],
            }});
            partition(&self.dir, "mitochondrion", &self.dir.join("native.gfa"),
                &self.dir.join("molecules.fasta"), SAMPLE, &evidence, &json!({"repeats": ["u1"]}),
            ).unwrap().unwrap()
        }
    }

    impl Drop for Fixture {
        fn drop(&mut self) {
            if let Ok(entries) = fs::read_dir(&self.dir) {
                for entry in entries.flatten() {
                    let _ = fs::remove_file(entry.path());
                }
            }
            let _ = fs::remove_dir(&self.dir);
        }
    }

    #[test]
    fn graph_placement_preserves_published_paths_and_supported_isolated_circle() {
        let fixture = Fixture::new("supported");
        let report = fixture.run(6);
        let primary = fs::read_to_string(fixture.dir.join("organelle.gfa")).unwrap();
        let side = fs::read_to_string(fixture.dir.join(SIDE)).unwrap();
        assert_eq!(fs::read_to_string(fixture.dir.join(ORIGINAL)).unwrap(), fixture.original);
        let paths: Vec<_> = fixture.original.lines().filter(|line| line.starts_with("P\t")).collect();
        assert_eq!(primary.lines().filter(|line| line.starts_with("P\t")).collect::<Vec<_>>(), paths);
        assert!(!side.lines().any(|line| line.starts_with("P\t")));
        let mut edges: Vec<_> = primary.lines().chain(side.lines())
            .filter(|line| line.starts_with("L\t")).collect();
        let mut old_edges: Vec<_> = fixture.original.lines().filter(|line| line.starts_with("L\t")).collect();
        edges.sort_unstable();
        old_edges.sort_unstable();
        assert_eq!(edges, old_edges);
        assert_eq!(report["primary_segments"], 5);
        assert_eq!(report["unresolved_segments"], json!([
            {"segment": format!("{SAMPLE}.u2"), "length": 1104, "reason": "unrooted"},
            {"segment": format!("{SAMPLE}.u6"), "length": 1100, "reason": "unrooted"},
        ]));
        let main = parse_gfa(&fixture.dir.join("organelle.gfa")).unwrap();
        assert!(main.names.iter().any(|n| n.ends_with(".u3")));
        assert!(main.names.iter().any(|n| n.ends_with(".u4")));
        assert!(main.names.iter().any(|n| n.ends_with(".u5")));
        let side = parse_gfa(&fixture.dir.join(SIDE)).unwrap();
        assert!(side.names.iter().any(|n| n.ends_with(".u1.1")));
        assert!(side.names.iter().any(|n| n.ends_with(".u0")));
    }

    #[test]
    fn circular_label_requires_original_support_on_the_closing_edge() {
        let fixture = Fixture::new("no-closing-support");
        let report = fixture.run(2);
        let unresolved = report["unresolved_segments"].as_array().unwrap();
        assert!(unresolved.iter().any(|n| n["segment"] == format!("{SAMPLE}.u4")));
        assert!(unresolved.iter().any(|n| n["segment"] == format!("{SAMPLE}.u5")));
    }

    fn first_mito_cds_dna() -> String {
        let mut reading = false;
        let mut aa = String::new();
        for line in include_str!("../../data/organelle_proteins.faa").lines() {
            if line.starts_with('>') {
                if reading { break; }
                reading = line.starts_with(">mito|");
            } else if reading {
                aa.push_str(line.trim());
            }
        }
        let code = crate::panel::genetic_code(1).unwrap();
        let bases = [b'A', b'C', b'G', b'T'];
        let mut dna = String::new();
        for b in aa.bytes() {
            let idx = code.iter().position(|&c| c == b).unwrap();
            dna.push(bases[idx / 16] as char);
            dna.push(bases[(idx / 4) % 4] as char);
            dna.push(bases[idx % 4] as char);
        }
        dna
    }

    fn run_depth_fixture(label: &str, u2_seq: &str, u2_dp: f64, u3_dp: f64) -> Value {
        let dir = std::env::temp_dir().join(format!(
            "ovasm-graph-placement-{}-{label}", std::process::id(),
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir(&dir).unwrap();
        let u0 = "AGGT".repeat(300);
        let u1 = "ATGC".repeat(300);
        let graph = |sample: &str, with_path: bool| {
            let mut gfa = format!("H\tVN:Z:1.0\n\
S\t{sample}u0\t{u0}\tdp:f:50.0\n\
S\t{sample}u1\t{u1}\tdp:f:52.0\n\
S\t{sample}u2\t{u2_seq}\tdp:f:{u2_dp}\n\
S\t{sample}u3\t{u1}\tdp:f:{u3_dp}\n\
L\t{sample}u0\t+\t{sample}u1\t+\t0M\tev:i:40\n\
L\t{sample}u1\t+\t{sample}u2\t+\t0M\tev:i:20\n\
L\t{sample}u1\t+\t{sample}u3\t+\t0M\tev:i:38\n");
            if with_path {
                gfa.push_str(&format!("P\tprincipal\t{sample}u0+,{sample}u1+\t0M\n"));
            }
            gfa
        };
        fs::write(dir.join("native.gfa"), graph("", false)).unwrap();
        fs::write(dir.join("organelle.gfa"), graph(&format!("{SAMPLE}."), true)).unwrap();
        fs::write(dir.join("organelle.json"), "{\"pieces_out\":4,\"links_out\":3}\n").unwrap();
        fs::write(dir.join("molecules.fasta"), "").unwrap();
        let evidence = json!({
            "median_depth": 50.0,
            "thread_evidence": {
                "links": [
                    {"from": "u0+", "to": "u1+", "records": 40},
                    {"from": "u1+", "to": "u2+", "records": 20},
                    {"from": "u1+", "to": "u3+", "records": 38}
                ],
                "paths": []
            }
        });
        let report = partition(
            &dir, "mitochondrion", &dir.join("native.gfa"), &dir.join("molecules.fasta"),
            SAMPLE, &evidence, &json!({"repeats": []}),
        ).unwrap().unwrap();
        let _ = fs::remove_dir_all(&dir);
        report
    }

    #[test]
    fn low_depth_unpublished_nuclear_branch_moves_to_side_graph() {
        let non_coding = "ACTGGATC".repeat(160);
        let report = run_depth_fixture("low-depth-branch", &non_coding, 14.0, 45.0);
        assert_eq!(report["primary_segments"], 3);
        let unresolved = report["unresolved_segments"].as_array().unwrap();
        assert_eq!(unresolved.len(), 1);
        assert_eq!(unresolved[0]["segment"], format!("{SAMPLE}.u2"));
        assert_eq!(unresolved[0]["reason"], "low_depth_unpublished");
    }

    #[test]
    fn gene_bearing_low_depth_unpublished_branch_stays_in_primary() {
        let gene_seq = first_mito_cds_dna();
        // u2 has a real mitochondrial gene and stays; u3 (gene-free at 14.0x) moves.
        let report = run_depth_fixture("gene-protected", &gene_seq, 14.0, 14.0);
        let unresolved = report["unresolved_segments"].as_array().unwrap();
        assert_eq!(unresolved.len(), 1);
        assert_eq!(unresolved[0]["segment"], format!("{SAMPLE}.u3"));
        assert_eq!(unresolved[0]["reason"], "low_depth_unpublished");
    }

    #[test]
    #[ignore = "invoked explicitly against staged server output directories"]
    fn partition_dir_from_env() {
        let dir = Path::new(&std::env::var("OVASM_TEST_PARTITION_DIR").unwrap()).to_path_buf();
        let organelle = std::env::var("OVASM_TEST_ORGANELLE").unwrap_or_else(|_| "mitochondrion".into());
        let sample = std::env::var("OVASM_TEST_SAMPLE").unwrap();
        let native = dir.join("assembly.filtered.gfa");
        let native = if native.is_file() { native } else { dir.join("assembly.gfa") };
        let evidence = read_json(&dir.join("evidence.json")).unwrap();
        let linear = read_json(&dir.join("linearization.json")).unwrap();
        let res = partition(&dir, &organelle, &native, &dir.join("molecules.fasta"), &sample, &evidence, &linear).unwrap();
        println!("{}", serde_json::to_string_pretty(&res).unwrap());
    }
}
