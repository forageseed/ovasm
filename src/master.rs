//! Plant mitochondrion output, last step (`--master-circle` rule; `linearize::promote_master_circle`
//! chose the molecules). Runs after every step that numbers molecules 1:1 with linearization.json:
//!
//! * the master circle of each component is marked (`master_circle=true`, `unresolved=<n>` and,
//!   when n > 0, `unresolved_junctions=` the junctions reads do not decide) and laid out from the
//!   start of an anchor gene (cox1; without cox1 the first of `ANCHOR_GENES` found) on the strand
//!   that gene reads on, so that the same circle is written byte for byte the same whatever order
//!   the reads came in;
//! * the isoforms `linearize` wrote beside the molecules (`molecules.isoforms.fasta`) are laid out
//!   the same way and appended, marked `conformation=isoform share=`; the side file is removed.
//!
//! Sequence is only rotated and reverse-complemented, never changed.

use std::fs;
use std::path::Path;

use anyhow::{Context, Result};
use serde_json::{json, Value};

use crate::evidence::revcomp;
use crate::panel::{gene_strands, Panel, PanelParams};

/// Genes a circle is started at, in order of preference: cox1, then other conserved genes
/// present in (nearly) every land-plant mitochondrion.
pub const ANCHOR_GENES: [&str; 8] = ["cox1", "cox3", "cob", "atp1", "atp6", "atp9", "nad1", "nad5"];

struct Record {
    header: String,
    seq: Vec<u8>,
}

fn read_fasta(path: &Path) -> Result<Vec<Record>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut records: Vec<Record> = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            records.push(Record { header: h.to_string(), seq: Vec::new() });
        } else if let Some(r) = records.last_mut() {
            r.seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    Ok(records)
}

fn write_fasta(path: &Path, records: &[Record]) -> Result<()> {
    let mut out = String::with_capacity(records.iter().map(|r| r.seq.len() + r.seq.len() / 80 + r.header.len() + 4).sum());
    for r in records {
        out.push('>');
        out.push_str(&r.header);
        out.push('\n');
        for chunk in r.seq.chunks(80) {
            out.push_str(std::str::from_utf8(chunk).context("non-ASCII sequence")?);
            out.push('\n');
        }
    }
    // written beside and renamed over the old file: a failed write leaves the old one whole
    let tmp = path.with_extension("fasta.tmp");
    fs::write(&tmp, out).with_context(|| format!("writing {}", tmp.display()))?;
    fs::rename(&tmp, path).with_context(|| format!("replacing {}", path.display()))
}

fn field<'a>(header: &'a str, key: &str) -> Option<&'a str> {
    header.split_whitespace().find_map(|t| t.strip_prefix(key))
}

/// The start of `gene` on the forward strand of the circle `seq`: (position, stretch length) of its
/// longest open stretch that starts in the first copy of the doubled sequence, moved on to the
/// first in-frame ATG inside the stretch. Ties: the earliest.
fn forward_start(seq: &[u8], panel: &Panel, gene: &str) -> Option<(usize, usize)> {
    let n = seq.len();
    let doubled = [seq, seq].concat();
    let p = PanelParams::default();
    gene_strands(&doubled, panel, &p)
        .into_iter()
        .filter(|&(g, s, _, fwd)| fwd && s < n && panel.gene_name(g).eq_ignore_ascii_case(gene))
        .map(|(_, s, e, _)| {
            let atg = (s..e.saturating_sub(2)).step_by(3).find(|&i| &doubled[i..i + 3] == b"ATG").unwrap_or(s);
            (atg % n, e - s)
        })
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(&a.0)))
}

/// Lay a circle out from its anchor gene: (sequence, report). The strand is the one the gene reads
/// on; without any anchor gene the circle is left as it is.
pub fn lay_out(seq: &[u8], panel: &Panel) -> (Vec<u8>, Value) {
    let rc = revcomp(seq);
    for gene in ANCHOR_GENES {
        let fwd = forward_start(seq, panel, gene);
        let rev = forward_start(&rc, panel, gene);
        // the strand with the longer stretch of the gene; equal: the forward one
        let (flip, start) = match (fwd, rev) {
            (None, None) => continue,
            (Some(f), None) => (false, f.0),
            (None, Some(r)) => (true, r.0),
            (Some(f), Some(r)) => if r.1 > f.1 { (true, r.0) } else { (false, f.0) },
        };
        let mut out = if flip { rc } else { seq.to_vec() };
        out.rotate_left(start);
        return (out, json!({"start_gene": gene, "rotated_by": start, "reverse_complemented": flip}));
    }
    (seq.to_vec(), json!({"start_gene": Value::Null, "rotated_by": 0, "reverse_complemented": false}))
}

/// Strip earlier layout fields so that a rerun on its own output gives the same header.
fn clean(header: &str) -> Vec<String> {
    header
        .split_whitespace()
        .filter(|t| {
            !["master_circle=", "unresolved=", "unresolved_junctions=", "start_gene=", "rotated_by=", "reverse_complemented="]
                .iter()
                .any(|p| t.starts_with(p))
        })
        .map(str::to_string)
        .collect()
}

/// The last step for a plant mitochondrion directory: see the module documentation. Returns a
/// report (also when there is nothing to do).
pub fn finish(dir: &Path, panel: &Panel) -> Result<Value> {
    let fasta = dir.join("molecules.fasta");
    let iso_path = crate::linearize::isoform_fasta_path(&fasta);
    if !fasta.exists() {
        fs::remove_file(&iso_path).ok();
        return Ok(json!({"master_circles": 0, "isoforms": 0}));
    }
    let lin: Value = serde_json::from_str(&fs::read_to_string(dir.join("linearization.json"))?)?;
    // master circle path ("u0+,u5+,...") -> its junctions reads do not decide
    let masters: Vec<(String, Vec<String>)> = lin["components"]
        .as_array()
        .into_iter()
        .flatten()
        // a master circle the reads outvoted (`demoted`) is not the output: only its isoform is
        .filter(|c| !c["master_circle"].is_null() && c["master_circle"]["demoted"].as_bool() != Some(true))
        .filter_map(|c| {
            let path = c["best"]["molecules"].get(0)?["path"].as_str()?.replace(' ', ",");
            let unresolved = c["master_circle"]["unresolved"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|u| u.as_str().map(str::to_string))
                .collect();
            Some((path, unresolved))
        })
        .collect();
    let mut records = read_fasta(&fasta)?;
    let mut reports = Vec::new();
    for r in records.iter_mut() {
        let Some(path) = field(&r.header, "path=") else { continue };
        let Some((_, unresolved)) = masters.iter().find(|(p, _)| p == path) else { continue };
        if field(&r.header, "circular=") != Some("true") {
            continue;
        }
        let (seq, mut rep) = lay_out(&r.seq, panel);
        let mut fields = clean(&r.header);
        fields.push("master_circle=true".into());
        fields.push(format!("unresolved={}", unresolved.len()));
        if !unresolved.is_empty() {
            // "u0+ u5+ u1- (2 reads)" -> "u0+,u5+,u1-(2_reads)", junctions joined by ';'
            let j: Vec<String> = unresolved
                .iter()
                .map(|u| u.replace(" (", "(").replace(", ", ",").replace(' ', ",").replace(",reads", "_reads"))
                .collect();
            fields.push(format!("unresolved_junctions={}", j.join(";")));
        }
        // where the input started is not in the header: it depends on how the graph was walked
        fields.push(format!("start_gene={}", rep["start_gene"].as_str().unwrap_or("none")));
        rep["name"] = json!(fields.first().cloned().unwrap_or_default());
        rep["kind"] = json!("master_circle");
        rep["unresolved"] = json!(unresolved);
        reports.push(rep);
        r.header = fields.join(" ");
        r.seq = seq;
    }
    let mut isoforms = 0;
    if iso_path.exists() {
        // the side file is the isoforms; any already in molecules.fasta were appended by a run of
        // this step that stopped before it removed the side file: they are replaced, not doubled
        records.retain(|r| field(&r.header, "conformation=") != Some("isoform"));
        for mut iso in read_fasta(&iso_path)? {
            let (seq, mut rep) = lay_out(&iso.seq, panel);
            let mut fields = clean(&iso.header);
            fields.push(format!("start_gene={}", rep["start_gene"].as_str().unwrap_or("none")));
            rep["name"] = json!(fields.first().cloned().unwrap_or_default());
            rep["kind"] = json!("isoform");
            reports.push(rep);
            iso.header = fields.join(" ");
            iso.seq = seq;
            records.push(iso);
            isoforms += 1;
        }
    }
    write_fasta(&fasta, &records)?;
    // only now that molecules.fasta holds them
    if iso_path.exists() {
        fs::remove_file(&iso_path)?;
    }
    Ok(json!({
        "master_circles": reports.iter().filter(|r| r["kind"] == "master_circle").count(),
        "isoforms": isoforms,
        "records": reports,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize]
            })
            .collect()
    }

    #[test]
    fn lay_out_without_genes_keeps_the_circle() {
        let panel = Panel::embedded(6, &[]).unwrap();
        let s = random(3000, 7);
        let (out, rep) = lay_out(&s, &panel);
        assert_eq!(out, s);
        assert!(rep["start_gene"].is_null());
    }

    #[test]
    fn same_circle_from_any_start_or_strand_lays_out_the_same() {
        let panel = Panel::embedded(6, &[]).unwrap();
        // a cox1-like ORF: back-translate a panel protein would need the panel text; use the
        // embedded cox1 through gene_strands on a real fragment when the panel has one
        let text = include_str!("../data/organelle_proteins.faa");
        let cox1: Vec<u8> = text
            .split('>')
            .find(|r| r.starts_with("mito|cox1|"))
            .map(|r| r.lines().skip(1).collect::<String>().into_bytes())
            .expect("cox1 in the panel");
        let codon = |a: u8| -> &'static [u8] {
            match a {
                b'A' => b"GCT", b'C' => b"TGT", b'D' => b"GAT", b'E' => b"GAA", b'F' => b"TTT",
                b'G' => b"GGT", b'H' => b"CAT", b'I' => b"ATT", b'K' => b"AAA", b'L' => b"CTT",
                b'M' => b"ATG", b'N' => b"AAT", b'P' => b"CCT", b'Q' => b"CAA", b'R' => b"CGT",
                b'S' => b"TCT", b'T' => b"ACT", b'V' => b"GTT", b'W' => b"TGG", b'Y' => b"TAT",
                _ => b"",
            }
        };
        // a stop codon in front, so the open stretch begins just before the ATG
        let mut cds = b"TAA".to_vec();
        for &a in &cox1 {
            cds.extend_from_slice(codon(a));
        }
        cds.extend_from_slice(b"TAA");
        let mut circle = random(5000, 3);
        circle.extend_from_slice(&cds);
        circle.extend_from_slice(&random(4000, 11));
        let (a, ra) = lay_out(&circle, &panel);
        assert_eq!(ra["start_gene"], "cox1");
        let mut b = circle.clone();
        b.rotate_left(1234);
        let b = revcomp(&b);
        let (b, _) = lay_out(&b, &panel);
        assert_eq!(a, b);
        assert_eq!(&a[..3], b"ATG");
    }

    #[test]
    fn rerun_after_replace_before_side_file_removal_appends_isoforms_once() {
        let d = std::env::temp_dir().join(format!("ovasm-master-reentry-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let panel = Panel::embedded(6, &[]).unwrap();
        let s = random(2000, 9);
        let iso = format!(">isoform.1.1 circular=true length=1000 path=u0+ conformation=isoform share=0.400\n{}\n",
            std::str::from_utf8(&s[..1000]).unwrap());
        fs::write(d.join("molecules.fasta"), format!(">linear circular=true length=2000 path=u0+,u1+ chromosome=1\n{}\n",
            std::str::from_utf8(&s).unwrap())).unwrap();
        fs::write(d.join("molecules.isoforms.fasta"), &iso).unwrap();
        fs::write(d.join("linearization.json"), r#"{"components":[{"best":{"molecules":[{"path":"u0+ u1+"}]},"master_circle":{"unresolved":[],"isoforms":[]}}]}"#).unwrap();
        finish(&d, &panel).unwrap();
        let once = fs::read_to_string(d.join("molecules.fasta")).unwrap();
        assert_eq!(once.matches("conformation=isoform").count(), 1);
        // stopped after molecules.fasta was replaced, before the side file went: it is still there
        fs::write(d.join("molecules.isoforms.fasta"), &iso).unwrap();
        let rep = finish(&d, &panel).unwrap();
        assert_eq!(rep["isoforms"], 1);
        assert_eq!(fs::read_to_string(d.join("molecules.fasta")).unwrap(), once, "the isoform is not appended twice");
        assert!(!d.join("molecules.isoforms.fasta").exists());
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn failed_write_keeps_molecules_and_isoforms() {
        let d = std::env::temp_dir().join(format!("ovasm-master-fail-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let panel = Panel::embedded(6, &[]).unwrap();
        let s = random(2000, 7);
        let mol = format!(">linear circular=true length=2000 path=u0+,u1+\n{}\n", std::str::from_utf8(&s).unwrap());
        let iso = format!(">isoform.1.1 circular=true length=1000 path=u0+ conformation=isoform share=0.400\n{}\n",
            std::str::from_utf8(&s[..1000]).unwrap());
        fs::write(d.join("molecules.fasta"), &mol).unwrap();
        fs::write(d.join("molecules.isoforms.fasta"), &iso).unwrap();
        fs::write(d.join("linearization.json"), r#"{"components":[]}"#).unwrap();
        // the temporary file cannot be written: a directory stands in its place
        fs::create_dir_all(d.join("molecules.fasta.tmp")).unwrap();
        assert!(finish(&d, &panel).is_err());
        assert_eq!(fs::read_to_string(d.join("molecules.fasta")).unwrap(), mol);
        assert_eq!(fs::read_to_string(d.join("molecules.isoforms.fasta")).unwrap(), iso);
        // once it can be written, the isoforms are appended and the side file goes
        fs::remove_dir(d.join("molecules.fasta.tmp")).unwrap();
        let rep = finish(&d, &panel).unwrap();
        assert_eq!(rep["isoforms"], 1);
        assert!(!d.join("molecules.isoforms.fasta").exists());
        assert!(!d.join("molecules.fasta.tmp").exists());
        fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn finish_marks_master_and_appends_isoforms() {
        let d = std::env::temp_dir().join(format!("ovasm-master-{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let panel = Panel::embedded(6, &[]).unwrap();
        let s = random(2000, 5);
        fs::write(d.join("molecules.fasta"), format!(">linear circular=true length=2000 path=u0+,u1+ chromosome=1 conformation=1 share=1.000\n{}\n", std::str::from_utf8(&s).unwrap())).unwrap();
        fs::write(d.join("molecules.isoforms.fasta"), format!(">isoform.1.1 circular=true length=1000 path=u0+ conformation=isoform share=0.400 junction_reads=5\n{}\n", std::str::from_utf8(&s[..1000]).unwrap())).unwrap();
        fs::write(d.join("linearization.json"), r#"{"components":[{"best":{"molecules":[{"path":"u0+ u1+"}]},"master_circle":{"unresolved":["u1+ u0+ (2 reads)"],"isoforms":[]}}]}"#).unwrap();
        let rep = finish(&d, &panel).unwrap();
        assert_eq!(rep["master_circles"], 1);
        assert_eq!(rep["isoforms"], 1);
        let text = fs::read_to_string(d.join("molecules.fasta")).unwrap();
        let headers: Vec<&str> = text.lines().filter(|l| l.starts_with('>')).collect();
        assert_eq!(headers.len(), 2);
        assert!(headers[0].contains("master_circle=true unresolved=1 unresolved_junctions=u1+,u0+(2_reads)"), "{}", headers[0]);
        assert!(headers[1].contains("conformation=isoform share=0.400"), "{}", headers[1]);
        assert!(!d.join("molecules.isoforms.fasta").exists());
        // a second run on its own output changes nothing
        finish(&d, &panel).unwrap();
        assert_eq!(fs::read_to_string(d.join("molecules.fasta")).unwrap(), text);
        fs::remove_dir_all(&d).ok();
    }
}
