//! Publish a local open sequence when independent original threads join it to a placed anchor.
use std::collections::BTreeMap;
use std::fs::{self, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};
use serde_json::{json, Value};

use crate::evidence::{flip, revcomp, Graph, Oriented};
use crate::graph_end_addback::{mostly_plastid, Words, MIN_UNPLACED_SEGMENT_BP};

const MAX_REPEAT_CONTEXT_BP: usize = 20_000;
// Keep lower-support alternative paths in the ambiguity check. Promotion itself
// needs five independent originals agreeing on the rooted thread.
const MIN_ORIGINALS: u64 = crate::tip_rescue::MIN_SUPPORT as u64;
const MIN_EXPORT_ORIGINALS: u64 = 5;
type LocalPathSupport = BTreeMap<Vec<Oriented>, BTreeMap<Oriented, u64>>;

fn sequence_depths(text: &str) -> FxHashMap<&str, f64> {
    text.lines().filter_map(|line| {
        let mut fields = line.strip_prefix("S\t")?.split('\t');
        let name = fields.next()?;
        fields.next()?;
        let finite_depth = |prefix: &str| fields.clone().find_map(|tag| {
            tag.strip_prefix(prefix)?.parse::<f64>().ok().filter(|x| x.is_finite())
        });
        let depth = finite_depth("dm:f:").or_else(|| finite_depth("dp:f:"))?;
        Some((name, depth))
    }).collect()
}

fn oriented(label: &str, names: &FxHashMap<&str, usize>) -> Option<Oriented> {
    let node = label.strip_suffix(['+', '-'])?;
    Some((*names.get(node)?, label.ends_with('+')))
}

fn shared_thread_nodes(graph: &Graph, paths: &[(Vec<Oriented>, u64)]) -> FxHashSet<usize> {
    let valid: FxHashSet<_> = graph.links.iter().flat_map(|&(a,b)| [(a,b),(flip(b),flip(a))]).collect();
    let mut arrivals = FxHashMap::<(Oriented, Oriented), FxHashSet<usize>>::default();
    for (forward, _) in paths {
        let reverse: Vec<_> = forward.iter().rev().copied().map(flip).collect();
        for route in [forward, &reverse] {
            for triple in route.windows(3) {
                let (a,b,c) = (triple[0],triple[1],triple[2]);
                if a.0 != b.0 && b.0 != c.0 && a.0 != c.0
                    && valid.contains(&(a,b)) && valid.contains(&(b,c))
                {
                    arrivals.entry((b,c)).or_default().insert(a.0);
                }
            }
        }
    }
    arrivals.into_iter().filter_map(|((context,_), arrivals)| (arrivals.len() > 1).then_some(context.0))
        .collect()
}

fn collect(
    graph: &Graph,
    depths: &FxHashMap<&str, f64>,
    primary: &[(String, Vec<u8>)],
    evidence: &Value,
    linear: &Value,
    plastid: &Words,
    nuclear: f64,
) -> BTreeMap<usize, LocalPathSupport> {
    let mut local = BTreeMap::<usize, LocalPathSupport>::new();
    let threads = &evidence["thread_evidence"];
    if !nuclear.is_finite() || nuclear <= 0.0
        || threads["schema"].as_str() != Some(crate::thread_evidence::SCHEMA)
        || threads["graph_fingerprint"].as_str() != Some(crate::unzip::graph_fingerprint(graph).as_str())
    {
        return local;
    }
    let names: FxHashMap<&str, usize> = graph.names.iter().enumerate()
        .map(|(i, n)| (n.as_str(), i)).collect();
    let paths: Vec<_> = threads["paths"].as_array().into_iter().flatten().filter_map(|row| {
        let records = row["reads"].as_u64().filter(|&n| n >= MIN_ORIGINALS)?;
        let walk = row["path"].as_str()?.split_whitespace().map(|step| oriented(step, &names))
            .collect::<Option<Vec<_>>>()?;
        Some((walk, records))
    }).collect();
    let mut repeats: FxHashSet<usize> = linear["repeats"].as_array().into_iter().flatten()
        .filter_map(|r| names.get(r.as_str()?).copied()).collect();
    // Different original-read routes may share one local suffix without giving
    // the shared unitig a solver repeat tag. The complete rooted thread is still
    // required below to export anything through it.
    repeats.extend(shared_thread_nodes(graph, &paths));
    let published: FxHashSet<usize> = primary.iter().filter_map(|(header, _)| {
        let mut fields = header.split_whitespace();
        let name = fields.next()?;
        if name.starts_with("unplaced.") { return None; }
        fields.find_map(|f| f.strip_prefix("path="))
    }).flat_map(|path| path.split(',')).filter_map(|step| oriented(step, &names)).map(|step| step.0)
        .collect();
    let anchors: Vec<_> = graph.names.iter().enumerate().map(|(node, name)| {
        !repeats.contains(&node)
            && graph.seqs[node].len() >= MIN_UNPLACED_SEGMENT_BP
            && depths.get(name.as_str()).is_some_and(|&depth| depth > nuclear)
    }).collect();

    for (forward, records) in &paths {
        let reverse: Vec<_> = forward.iter().rev().copied().map(flip).collect();
        for route in [forward, &reverse] {
            for (i, &(start, _)) in route.iter().enumerate() {
                if !anchors[start] || published.contains(&start) { continue; }
                let remaining = &route[i + 1..];
                let repeat_count = remaining.iter().take_while(|r| repeats.contains(&r.0)).count();
                let Some(&host) = remaining.get(repeat_count) else { continue; };
                if repeat_count == 0 || !anchors[host.0] || !published.contains(&host.0) { continue; }
                let between = &remaining[..repeat_count];
                if between.iter().map(|r| graph.seqs[r.0].len()).sum::<usize>() > MAX_REPEAT_CONTEXT_BP {
                    continue;
                }
                let walk = &route[i..i + repeat_count + 2];
                if walk.iter().map(|r| r.0).collect::<FxHashSet<_>>().len() != walk.len()
                    || walk.iter().any(|r| mostly_plastid(&graph.seqs[r.0], plastid))
                    || crate::linearize::spell(graph, walk, false).is_err()
                {
                    continue;
                }
                let path = walk[..walk.len() - 1].to_vec();
                let supported = local.entry(start).or_default().entry(path).or_default();
                // Do not sum overlapping candidate spans or imply phasing past the published anchor.
                let count = supported.entry(host).or_default();
                *count = (*count).max(*records);
            }
        }
    }
    local
}

pub(super) fn publish(
    graph: &Graph,
    native_gfa: &Path,
    fasta: &Path,
    evidence: &Value,
    linear: &Value,
    plastid: &Words,
    nuclear: f64,
) -> Result<Vec<Value>> {
    let primary = super::parse_fasta_records(fasta)?;
    let text = fs::read_to_string(native_gfa)?;
    let depths = sequence_depths(&text);
    let local = collect(graph, &depths, &primary, evidence, linear, plastid, nuclear);
    let primary_sequences: Vec<_> = primary.iter().filter_map(|(_, seq)| std::str::from_utf8(seq).ok()).collect();
    let mut output = Vec::new();
    let mut report = Vec::new();
    for (node, routes) in local {
        if routes.len() != 1 { continue; }
        let Some((route, anchors)) = routes.into_iter().next() else { continue; };
        if anchors.values().all(|&count| count < MIN_EXPORT_ORIGINALS) { continue; }
        let Ok(forward) = std::str::from_utf8(&graph.seqs[node]) else { continue; };
        let rc = revcomp(&graph.seqs[node]);
        let Ok(reverse) = std::str::from_utf8(&rc) else { continue; };
        if primary_sequences.iter().any(|seq| seq.contains(forward) || seq.contains(reverse)) { continue; }
        let sequence = crate::linearize::spell(graph, &route, false)?;
        let labels: Vec<_> = route.iter().map(|&step| graph.label(step)).collect();
        let name = format!("read_supported_fragment.{}", graph.names[node]);
        let support: BTreeMap<_,_> = anchors.iter().map(|(&step, &count)| (graph.label(step), count)).collect();
        report.push(json!({"name":&name,"length":sequence.len(),"native_graph_path":&labels,
            "original_threads_by_published_anchor":support,"graph_depth":depths[graph.names[node].as_str()],
            "nuclear_peak_depth":nuclear}));
        output.push((name, labels.join(","), sequence));
    }
    if !output.is_empty() {
        let pending = fasta.with_extension("fasta.read-supported.tmp");
        fs::copy(fasta, &pending)?;
        let mut writer = BufWriter::new(OpenOptions::new().append(true).open(&pending)?);
        for (name, path, sequence) in output {
            writeln!(writer, ">{name} circular=false length={} status=read_supported_open_fragment path={path}", sequence.len())?;
            for chunk in sequence.chunks(80) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
        writer.flush()?;
        drop(writer);
        fs::rename(pending, fasta)?;
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn graph() -> Graph {
        Graph {
            names: ["open", "repeat_a", "repeat_b", "host", "repeat_alt", "other"]
                .into_iter().map(String::from).collect(),
            seqs: vec![b"ACGT".repeat(300); 6],
            links: vec![((0,true),(1,true)),((1,true),(2,true)),((2,true),(3,true)),
                        ((0,true),(4,true)),((4,true),(5,true)),((0,false),(5,true))],
            overlaps: vec![0; 6],
        }
    }

    fn routes(graph: &Graph, main_threads: u64, alternative_threads: u64) -> Value {
        json!({"thread_evidence": {
            "schema":crate::thread_evidence::SCHEMA,
            "graph_fingerprint":crate::unzip::graph_fingerprint(graph),
            "paths":[
                {"path":"host- repeat_b- repeat_a- open-", "reads":main_threads},
                {"path":"open+ repeat_alt+ other+", "reads":alternative_threads},
                {"path":"repeat_a- open- other+", "reads":10}
            ],
            "links":[{"from":"open-", "to":"other+", "records":30}]
        }})
    }

    #[test]
    fn original_threads_through_two_repeats_keep_only_the_exact_local_prefix() {
        let g = graph();
        let primary = vec![("linear.1 path=host+".into(), g.seqs[3].clone()),
                           ("linear.2 path=other+".into(), g.seqs[5].clone())];
        let linear = json!({"repeats":["repeat_a","repeat_b","repeat_alt"]});
        let depths = [("open",20.0),("host",35.0),("other",30.0)].into_iter().collect();
        let result = collect(&g, &depths, &primary, &routes(&g,5,1), &linear, &Words::default(), 14.0);
        let path: Vec<Oriented> = vec![(0,true),(1,true),(2,true)];
        assert_eq!(result[&0].len(), 1);
        assert_eq!(result[&0][&path][&(3,true)], 5);
        assert_eq!(crate::linearize::spell(&g, &path, false).unwrap().len(), 3_600);
        let ambiguous = collect(&g, &depths, &primary, &routes(&g,5,3), &linear, &Words::default(), 14.0);
        assert_eq!(ambiguous[&0].len(), 2);
    }

    #[test]
    fn rejects_stale_threads_and_anchors_at_the_nuclear_peak() {
        let g = graph();
        let primary = vec![("linear.1 path=host+".into(), g.seqs[3].clone())];
        let linear = json!({"repeats":["repeat_a","repeat_b","repeat_alt"]});
        let depths = [("open",14.0),("host",35.0)].into_iter().collect();
        let mut evidence = routes(&g,5,2);
        assert!(collect(&g, &depths, &primary, &evidence, &linear, &Words::default(), 14.0).is_empty());
        evidence["thread_evidence"]["graph_fingerprint"] = json!("previous_graph");
        let depths = [("open",20.0),("host",35.0)].into_iter().collect();
        assert!(collect(&g, &depths, &primary, &evidence, &linear, &Words::default(), 14.0).is_empty());
    }

    #[test]
    fn shared_context_needs_two_observed_routes_and_a_published_farside() {
        let mut g = graph();
        g.links.push(((5,false),(1,true)));
        g.overlaps.push(0);
        let primary = vec![("linear.1 path=host+".into(), g.seqs[3].clone())];
        let linear = json!({"repeats":["repeat_b","repeat_alt"]});
        let depths = [("open",20.0),("host",35.0),("other",30.0)].into_iter().collect();
        let mut evidence = routes(&g,5,1);
        assert!(collect(&g, &depths, &primary, &evidence, &linear, &Words::default(), 14.0).is_empty());
        evidence["thread_evidence"]["paths"].as_array_mut().unwrap()
            .push(json!({"path":"other- repeat_a+ repeat_b+ host+", "reads":6}));
        let confirmed = collect(&g, &depths, &primary, &evidence, &linear, &Words::default(), 14.0);
        assert_eq!(confirmed[&0][&vec![(0,true),(1,true),(2,true)]][&(3,true)], 5);
        assert!(collect(&g, &depths, &[], &evidence, &linear, &Words::default(), 14.0).is_empty());
    }

    #[test]
    #[ignore = "explicit replay of captured native assembly artifacts"]
    fn replay_captured_export() -> Result<()> {
        use anyhow::Context;
        use std::path::PathBuf;

        let input = PathBuf::from(std::env::var_os("OVASM_REPEAT_FRAGMENT_REPLAY")
            .context("set OVASM_REPEAT_FRAGMENT_REPLAY to the captured artifact directory")?);
        let native = input.join("native.gfa");
        let graph = crate::evidence::parse_gfa(&native)?;
        let evidence = super::super::read_json(&input.join("evidence.json"))?;
        let linear = super::super::read_json(&input.join("linearization.json"))?;
        let recruitment = super::super::read_json(&input.join("recruit.json"))?;
        let nuclear = recruitment["depth_gate"]["nuclear_peak_depth"].as_f64()
            .context("recorded nuclear peak required for replay")?;
        let plastid = crate::graph_end_addback::plastid_words(
            &super::super::parse_fasta_records(&input.join("plastid.fasta"))?,
        );
        let export = input.join("export");
        fs::create_dir(&export)?;
        let fasta = export.join("molecules.fasta");
        fs::copy(input.join("primary.fasta"), &fasta)?;
        let fragments = publish(&graph, &native, &fasta, &evidence, &linear, &plastid, nuclear)?;
        super::super::write_json(&export.join("read-supported-fragments.json"), &json!(fragments))?;
        Ok(())
    }
}
