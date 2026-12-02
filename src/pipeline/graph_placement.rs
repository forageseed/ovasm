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

pub(super) fn partition(
    dir: &Path,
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
    let mut rooted = FxHashSet::default();
    for link in links.iter().filter(|link| link["records"].as_u64().unwrap_or(0) >= MIN_ORIGINALS) {
        let (Some(a), Some(b)) = (
            link["from"].as_str().and_then(|s| oriented_label(s, &names)),
            link["to"].as_str().and_then(|s| oriented_label(s, &names)),
        ) else { continue; };
        original_links.extend([(a, b), (flip(b), flip(a))]);
        retain_host_connections(&[a, b], &edges, &anchors, &mut rooted);
    }
    for path in threads["paths"].as_array().into_iter().flatten()
        .filter(|path| path["reads"].as_u64().unwrap_or(0) >= MIN_ORIGINALS)
    {
        let walk = path["path"].as_str().and_then(|s| {
            s.split_whitespace().map(|step| oriented_label(step, &names)).collect::<Option<Vec<_>>>()
        });
        if let Some(walk) = walk {
            retain_host_connections(&walk, &edges, &anchors, &mut rooted);
        }
    }
    let circles = verified_closed_nodes(&native, fasta, &names, &edges, &original_links)?;
    if published.is_empty() && circles.is_empty() {
        return Ok(None);
    }
    let unresolved: FxHashSet<_> = unified.names.iter().enumerate().filter(|&(i, _)| {
        !published.contains(&i) && aliases[i].is_some_and(|n| !rooted.contains(&n) && !circles.contains(&n))
    }).map(|(_, name)| name.clone()).collect();
    if unresolved.is_empty() {
        return Ok(None);
    }
    let primary = filter_gfa_segments(&text, &unresolved);
    let (side_edges, context) = boundary_records(&text, &unresolved);
    let side = side_graph(&text, &unresolved, &context, &side_edges);
    let mut boundary_segments: Vec<_> = context.into_iter().collect();
    boundary_segments.sort_unstable();
    let unresolved_segments: Vec<_> = unified.names.iter().zip(&unified.seqs)
        .filter(|(name, _)| unresolved.contains(name.as_str()))
        .map(|(name, seq)| json!({"segment": name, "length": seq.len()})).collect();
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
            partition(&self.dir, &self.dir.join("native.gfa"), &self.dir.join("molecules.fasta"), SAMPLE,
                &evidence, &json!({"repeats": ["u1"]}),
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
            {"segment": format!("{SAMPLE}.u2"), "length": 1104},
            {"segment": format!("{SAMPLE}.u6"), "length": 1100},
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
}
