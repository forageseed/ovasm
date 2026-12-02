use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use serde_json::Value;

pub(crate) const NAME: &str = "assembly-report.txt";

fn text(value: &Value) -> String {
    match value {
        Value::String(s) => s.clone(),
        Value::Null => "unavailable".into(),
        Value::Number(n) => n.to_string(),
        Value::Bool(b) => b.to_string(),
        _ => "unavailable".into(),
    }
}

fn optional_json(path: &Path) -> Value {
    fs::read(path)
        .ok()
        .and_then(|b| serde_json::from_slice(&b).ok())
        .unwrap_or_default()
}

fn fasta_records(path: &Path, label: &str, default_role: &str, out: &mut impl Write) -> io::Result<()> {
    let Ok(file) = File::open(path) else { return Ok(()); };
    writeln!(out, "\n{label}")?;
    writeln!(out, "Record\tLength (bp)\tPath\tRole")?;
    for line in BufReader::new(file).lines() {
        let line = line?;
        let Some(header) = line.strip_prefix('>') else { continue; };
        let mut tags = header.split_whitespace();
        let Some(name) = tags.next() else { continue; };
        let (mut length, mut topology, mut role) = ("unavailable", "unavailable", default_role);
        for tag in tags {
            if let Some(n) = tag.strip_prefix("length=") {
                length = n;
            } else if tag == "circular=true" {
                topology = "circular";
            } else if tag == "circular=false" {
                topology = "linear";
            } else if tag == "conformation=isoform" {
                role = "alternative";
            }
        }
        writeln!(out, "{name}\t{length}\t{topology}\t{role}")?;
    }
    Ok(())
}

fn tigs(path: &Path, out: &mut impl Write) -> io::Result<()> {
    let Ok(file) = File::open(path) else {
        return writeln!(out, "\nTig table unavailable");
    };
    writeln!(out, "\nGraph tigs ({})", path.file_name().unwrap_or_default().to_string_lossy())?;
    writeln!(out, "Tig\tLength (bp)\tGraph k-mer depth")?;
    for line in BufReader::new(file).lines() {
        let line = line?;
        let mut columns = line.split('\t');
        if columns.next() != Some("S") {
            continue;
        }
        let (Some(name), Some(sequence)) = (columns.next(), columns.next()) else { continue; };
        let mut length = (sequence != "*").then_some(sequence.len());
        let mut depth = None;
        for field in columns {
            if let Some(n) = field.strip_prefix("LN:i:").and_then(|n| n.parse().ok()) {
                length = Some(n);
            }
            if let Some(d) = field.strip_prefix("dp:f:").or_else(|| field.strip_prefix("dp:i:")) {
                depth = Some(d);
            }
        }
        writeln!(
            out, "{name}\t{}\t{}", length.map_or_else(|| "unavailable".into(), |n| n.to_string()),
            depth.unwrap_or("unavailable")
        )?;
    }
    Ok(())
}

fn pooled(assembly: &Path, report: &Value, out: &mut impl Write) -> io::Result<()> {
    let Some(bubbles) = report["bubbles"].as_array() else { return Ok(()) };
    writeln!(out, "\nPooled or heteroplasmic reads")?;
    writeln!(out, "WARNING: {}", text(&report["interpretation"]))?;
    writeln!(out, "{}", text(&report["read_policy"]))?;
    writeln!(out, "Allelic bubbles\t{}", bubbles.len())?;
    writeln!(out, "Density per 100 kb of pre-clean unitigs\t{}", text(&report["bubbles_per_100kb"]))?;
    writeln!(out, "Total variable bases\t{}", text(&report["total_variant_span_bp"]))?;
    writeln!(out, "Bubble\tEntrance\tExit\tAllele 1\tAllele 2\tDepth 1\tDepth 2\tMinor fraction")?;
    for (i, row) in bubbles.iter().enumerate() {
        writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", i + 1, text(&row["entrance"]),
            text(&row["exit"]), text(&row["alleles"][0]), text(&row["alleles"][1]),
            text(&row["allele_depths"][0]), text(&row["allele_depths"][1]), text(&row["minor_fraction"]))?;
    }
    if let Some(blocks) = report["phase_blocks"].as_array().filter(|items| !items.is_empty()) {
        const NAME: &str = "pooled-haplotypes.fasta";
        let mut fasta = BufWriter::new(File::create(assembly.join(NAME))?);
        for (index, block) in blocks.iter().enumerate() {
            for haplotype in ["primary", "secondary"] {
                let sequence = block[haplotype]["sequence"].as_str().unwrap_or_default().as_bytes();
                writeln!(fasta, ">pooled.block{}.{} length={} closed_graph={}",
                    index + 1, haplotype, sequence.len(), text(&block["closed_graph"]))?;
                for line in sequence.chunks(80) {
                    fasta.write_all(line)?;
                    fasta.write_all(b"\n")?;
                }
            }
        }
        fasta.flush()?;
        writeln!(out, "Read-backed phase blocks\t{} ({NAME}; original read witnesses in assembly.json)", blocks.len())?;
        if report["unphased_polishing_skipped"].as_bool() == Some(true) {
            writeln!(out, "Unphased consensus edits skipped to preserve linked alleles.")?;
        }
    }
    Ok(())
}

pub(crate) fn write(dir: &Path, run: &Value) -> io::Result<()> {
    let mut out = BufWriter::new(File::create(dir.join(NAME))?);
    writeln!(out, "OVASM organelle assembly report")?;
    writeln!(out, "\nMethod")?;
    writeln!(out, "OVASM recruits organelle reads for whole-genome inputs and uses supplied target reads directly.")?;
    writeln!(out, "The workflow builds a k-mer assembly graph and uses read support across links and repeats")?;
    writeln!(out, "to spell representative and candidate organelle paths.")?;
    writeln!(out, "A circular path describes closure in the assembly graph. Physical topology requires its own evidence.")?;
    writeln!(out, "Tig depth is the graph's k-mer depth (GFA dp tag) for the reads used to build the graph.")?;
    let mode = run["command"].get(2).and_then(Value::as_str);
    match mode {
        Some("hifi") => writeln!(out, "Input mode: HiFi long reads.")?,
        Some("ont") => writeln!(out, "Input mode: noisy long reads with correction before graph assembly.")?,
        Some("hybrid") => writeln!(out, "Input mode: long reads with short-read evidence for correction and polishing.")?,
        Some("short") => writeln!(out, "Input mode: short reads with graph adjacency and available paired-read evidence.")?,
        _ => {}
    }

    writeln!(out, "\nRun")?;
    writeln!(out, "Version\t{}", text(&run["version"]))?;
    writeln!(out, "Build commit\t{}", text(&run["build_commit"]))?;
    writeln!(out, "Modified source at build\t{}", text(&run["build_dirty"]))?;
    writeln!(out, "Status\t{}", text(&run["status"]))?;
    writeln!(out, "Started (UTC)\t{}", text(&run["start_time_utc"]))?;
    writeln!(out, "Finished (UTC)\t{}", text(&run["end_time_utc"]))?;
    let elapsed = run["elapsed"].as_str().map(str::to_string).or_else(|| {
        run["seconds"].as_f64().map(crate::run_log::elapsed)
    });
    writeln!(out, "Elapsed\t{}", elapsed.as_deref().unwrap_or("unavailable"))?;
    writeln!(out, "CPU time\t{}", crate::run_log::duration(run["cpu_seconds"].as_f64()))?;
    writeln!(out, "Peak RSS\t{}", crate::run_log::memory(run["peak_rss_mib"].as_f64()))?;
    if let Some(seconds) = run["profile"]["shared_recruitment"]["elapsed_seconds"].as_f64() {
        writeln!(out, "Shared recruitment\t{}", crate::run_log::elapsed(seconds))?;
    }
    if let Some(error) = run["error"].as_str() {
        writeln!(out, "Error\t{error}")?;
    }
    if let Some(argv) = run["command"].as_array() {
        let argv = argv.iter().filter_map(Value::as_str).map(str::to_owned).collect::<Vec<_>>();
        writeln!(out, "Command\n{}", crate::run_log::command(&argv))?;
    }
    if let Some(organelles) = run["organelles"].as_array() {
        for organelle in organelles {
            let name = organelle["organelle"].as_str().unwrap_or("organelle");
            let assembly = ["summary.json", "organelle.gfa", "molecules.fasta", "assembly.gfa"]
                .into_iter()
                .find_map(|name| organelle["files"][name].as_str())
                .and_then(|path| Path::new(path).parent())
                .map_or_else(|| dir.to_path_buf(), |path| dir.join(path));
            writeln!(out, "\n{name}\nStatus\t{}", text(&organelle["status"]))?;
            writeln!(out, "Assembly time\t{}", crate::run_log::duration(organelle["seconds"].as_f64()))?;
            writeln!(out, "Assembly CPU time\t{}", crate::run_log::duration(organelle["cpu_seconds"].as_f64()))?;
            writeln!(out, "Assembly sampled RSS peak\t{}", crate::run_log::memory(organelle["sampled_peak_rss_mib"].as_f64()))?;
            if let Some(error) = organelle["error"].as_str() {
                writeln!(out, "Error\t{error}")?;
                continue;
            }
            let summary = optional_json(&assembly.join("summary.json"));
            let solve = optional_json(&assembly.join("linearization.json"));
            let assessment = optional_json(&assembly.join("assessment.json"));
            pooled(&assembly, &summary["pooled_or_heteroplasmic"], &mut out)?;
            writeln!(out, "Assembly k\t{}", text(&organelle["k"]))?;
            if let Some(depth) = assessment["depth"]["single_copy_depth"].as_f64() {
                writeln!(out, "Single-copy graph k-mer depth\t{depth:.3}")?;
            }
            if let Some(n) = summary["recruited_reads"].as_u64() {
                writeln!(out, "Recruited reads\t{n}")?;
            }
            if let (Some(n), Some(total)) = (summary["supported_links"].as_u64(), summary["links"].as_u64()) {
                writeln!(out, "Supported graph links\t{n}/{total}")?;
            }
            if let Some(d) = solve["decisive"].as_bool() {
                writeln!(out, "Decisive representative\t{}", if d { "yes" } else { "no" })?;
            }
            if let Some(graph) = solve["graph"].as_str() {
                writeln!(out, "Graph used for solving\t{graph}")?;
            }
            if let Some(reason) = summary["status_reason"].as_str() {
                writeln!(out, "Status reason\t{reason}")?;
            }
            if let Some(warnings) = organelle["warnings"].as_array() {
                for warning in warnings {
                    if let Some(message) = warning.as_str() {
                        writeln!(out, "Warning\t{message}")?;
                    }
                }
            }
            fasta_records(&assembly.join("molecules.fasta"), "Output sequence records", "representative", &mut out)?;
            fasta_records(&assembly.join("molecules.configurations.fasta"), "Candidate configurations", "candidate", &mut out)?;
            let final_graph = assembly.join("organelle.gfa");
            let fallback_graph = assembly.join("assembly.gfa");
            tigs(if final_graph.is_file() { &final_graph } else { &fallback_graph }, &mut out)?;
            if let Some(stages) = summary["stage_profiles"].as_array().filter(|s| !s.is_empty()) {
                writeln!(out, "\nStage timings")?;
                writeln!(out, "Stage\tElapsed\tCPU time\tSampled RSS peak")?;
                for stage in stages {
                    if let (Some(name), Some(seconds)) = (stage["stage"].as_str(), stage["elapsed_seconds"].as_f64()) {
                        writeln!(out, "{name}\t{}\t{}\t{}",
                            crate::run_log::elapsed(seconds),
                            crate::run_log::duration(stage["cpu_seconds"].as_f64()),
                            crate::run_log::memory(stage["stage_peak_rss_mb"].as_f64()))?;
                    }
                }
            }
        }
    }
    writeln!(out, "\nFiles and log")?;
    writeln!(out, "result.json gives the run outcome. summary.json and assessment.json give metrics where available.")?;
    writeln!(out, "evidence.json and linearization.json give junction support and candidate path details.")?;
    if let Some(log) = run["log"].as_str() {
        writeln!(out, "Timestamped progress log\t{log} (UTC)")?;
    }
    for name in ["run.log", "run.err"] {
        if dir.join(name).is_file() {
            writeln!(out, "Captured log\t{name}")?;
        }
    }
    writeln!(out, "OVASM writes progress and warnings to standard error. Capture it with 2> run.log.")?;
    out.flush()
}
