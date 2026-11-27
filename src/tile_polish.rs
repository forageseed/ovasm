//! Short stretches of a HiFi molecule that most of the reads hold otherwise, set to what they hold.
//!
//! The molecule is read in tiles of `TILE` bp every `STEP` bp; a tile's two boundary words must be
//! unique in the molecule (both strands), and each read that holds both, once each and in order,
//! gives the exact bases between them. Where the most common of those is held by at least
//! `TOP_SHARE` of at least `MIN_READS` reads (and `TOP_OVER_NEXT` times the next) and the
//! molecule's own by at most `OWN_SHARE`, the tile is replaced. HiFi reads hold a correct tile identically about three times in four (one read in
//! four has an error somewhere in 500 bp), so a tile no read in five holds is the assembly's error.
//! Rhizosphaera kalkhoffii (PMAT2 panel, the run's first 0.3 Gbp): the k 101 graph, at node
//! threshold 3 against a depth of ~218, took a low-count path through a short repeat at 23,323
//! (GCCCAATGTATTAATTAATT for TCCCCATAGTTAAATTAATTATAA, which 63 of 101 reads hold and none the
//! assembly's): the 44,377 bp circle 11 edits from PMAT2's. Tiles are compared base for base, not
//! by alignment: no read is placed by score, and the result does not depend on read order.
//!
//! Tiles that overlap one replaced in a round wait for the next, so every edit is judged against
//! the molecule as it then is; a tile across a circle's start is judged in the rounds that read the
//! circle from half its length on. Words in repeats are not unique and their tiles are left alone,
//! as are reads that hold a boundary word twice.

use std::path::{Path, PathBuf};

use anyhow::Result;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Serialize;

use crate::evidence::revcomp;
use crate::recruit::{for_each_rec, Rec, BATCH_BASES};

const TILE: usize = 500;
const STEP: usize = 250;
const K: usize = 25;
pub const MIN_READS: u32 = 5;
/// The reads' tile must be held by this share and this many times as often as the next; the
/// molecule's by at most `OWN_SHARE` (which leaves a stretch two versions share alone: the
/// molecule's is then about half the reads'). A short repeat's reads scatter over error variants:
/// Rhizosphaera's 23,323 tile was held by 63 of 100 reads, none the molecule's, the rest in ones
/// and twos.
const TOP_SHARE: f64 = 0.4;
const TOP_OVER_NEXT: u32 = 2;
const OWN_SHARE: f64 = 0.2;
/// Reads counted per tile (enough to judge; bounds memory on deep plant libraries): those with the
/// smallest name hashes, so the sample is the same in any read order (a first-come cap let the
/// order of a FASTQ decide which 100 of a deep library were counted).
const MAX_READS_PER_TILE: u32 = 100;
/// Rounds: as read, from half a circle on, as read again.
const ROUNDS: usize = 3;

#[derive(Debug, Clone, Default, Serialize)]
pub struct Edit {
    pub molecule: String,
    pub at: usize,
    pub from: String,
    pub to: String,
    pub reads: u32,
    pub holding_new: u32,
    pub holding_old: u32,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct TileReport {
    pub tiles: usize,
    pub tiles_read: usize,
    pub edits: Vec<Edit>,
}

type Mol = (String, Vec<u8>, bool);
/// (molecule, tile start, the reads' tile, reads, holding it, holding the molecule's)
type Todo = (usize, usize, Vec<u8>, u32, u32, u32);

/// FNV-1a of a read's name: the order-free key of the per-tile read sample.
fn name_hash(name: &[u8]) -> u64 {
    name.iter().fold(0xcbf29ce484222325u64, |h, &b| (h ^ u64::from(b)).wrapping_mul(0x100000001b3))
}

#[inline]
fn base_code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn pack_k(w: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in w {
        v = (v << 2) | base_code(b)?;
    }
    Some(v)
}

fn scan_strand_tiles(
    seq: &[u8],
    h: u64,
    bound_u64: &FxHashMap<u64, (usize, usize)>,
    bound_other: &FxHashMap<Vec<u8>, (usize, usize)>,
    is_start: &[rustc_hash::FxHashSet<usize>],
    out: &mut Vec<(usize, usize, u64, Vec<u8>)>,
) {
    if seq.len() < K {
        return;
    }
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    let mut hits: FxHashMap<(usize, usize), Vec<usize>> = FxHashMap::default();
    let mut word = 0u64;
    let mut valid = 0usize;
    let check_other = !bound_other.is_empty();
    for (idx, &b) in seq.iter().enumerate() {
        if let Some(code) = base_code(b) {
            word = ((word << 2) | code) & MASK;
            valid += 1;
            if valid >= K {
                let j = idx + 1 - K;
                if let Some(&loc) = bound_u64.get(&word) {
                    hits.entry(loc).or_default().push(j);
                }
            }
        } else {
            valid = 0;
        }
        if check_other && valid < K && idx + 1 >= K {
            let j = idx + 1 - K;
            if let Some(&loc) = bound_other.get(&seq[j..j + K]) {
                hits.entry(loc).or_default().push(j);
            }
        }
    }
    for (&(mi, a), ja) in &hits {
        if ja.len() != 1 || !is_start[mi].contains(&a) {
            continue;
        }
        let Some(jb) = hits.get(&(mi, a + TILE - K)) else { continue };
        if jb.len() != 1 || jb[0] <= ja[0] {
            continue;
        }
        out.push((mi, a, h, seq[ja[0]..jb[0] + K].to_vec()));
    }
}

/// Stream reads through `for_each_rec` in `BATCH_BASES`-sized batches so empty files are skipped
/// and reads <= 600 bp keep their raw bases without adapter trimming.
fn read_tile_batches(
    reads: &[PathBuf],
) -> (
    crossbeam_channel::Receiver<Vec<Rec>>,
    std::thread::JoinHandle<Result<()>>,
) {
    let (tx, rx) = crossbeam_channel::bounded::<Vec<Rec>>(4);
    let paths = reads.to_vec();
    let reader = std::thread::spawn(move || -> Result<()> {
        let mut batch = Vec::new();
        let mut bases = 0usize;
        let mut disconnected = false;
        for path in &paths {
            if disconnected {
                break;
            }
            for_each_rec(path, |rec| {
                if disconnected {
                    return;
                }
                bases += rec.seq.len();
                batch.push(rec);
                if bases >= BATCH_BASES {
                    let send = std::mem::take(&mut batch);
                    bases = 0;
                    if tx.send(send).is_err() {
                        disconnected = true;
                    }
                }
            })?;
        }
        if !disconnected && !batch.is_empty() {
            let _ = tx.send(batch);
        }
        Ok(())
    });
    (rx, reader)
}

fn judge(mols: &[Mol], reads: &[PathBuf]) -> Result<(usize, usize, Vec<Todo>)> {
    let mut exts = Vec::new();
    let mut starts: Vec<Vec<usize>> = Vec::new();
    // what words are counted from: a circle of any length goes once round and K - 1 bases on
    // (its words across its start), a linear molecule as it is
    let mut spells: Vec<Vec<u8>> = Vec::new();
    for (_, seq, circ) in mols {
        let wraps = *circ && seq.len() >= TILE;
        let ext: Vec<u8> = if wraps { [seq.as_slice(), &seq[..TILE]].concat() } else { seq.clone() };
        let st: Vec<usize> = if seq.len() < TILE {
            Vec::new()
        } else if wraps {
            (0..seq.len()).step_by(STEP).collect()
        } else {
            (0..=seq.len() - TILE).step_by(STEP).collect()
        };
        spells.push(if *circ && !seq.is_empty() {
            seq.iter().cycle().take(seq.len() + K - 1).copied().collect()
        } else {
            seq.clone()
        });
        exts.push(ext);
        starts.push(st);
    }
    // words of all molecules, both strands (a circle's words across its start included): a
    // boundary word must be unique among all of them, or the reads of one molecule are placed on
    // another (two isoforms that share a tile's ends but not its inside: the commoner one's reads
    // would rewrite the rarer)
    // (a circle shorter than a tile has no tile of its own, but its words still count: review C24)
    let rcs: Vec<Vec<u8>> = spells.iter().map(|e| revcomp(e)).collect();
    let mut count: FxHashMap<&[u8], u32> = FxHashMap::default();
    for w in spells.iter().chain(rcs.iter()).flat_map(|e| e.windows(K)) {
        *count.entry(w).or_default() += 1;
    }
    // boundary word -> (molecule, position in the molecule's extended sequence)
    let mut bound_u64: FxHashMap<u64, (usize, usize)> = FxHashMap::default();
    let mut bound_other: FxHashMap<Vec<u8>, (usize, usize)> = FxHashMap::default();
    for (mi, ext) in exts.iter().enumerate() {
        for &a in &starts[mi] {
            for p in [a, a + TILE - K] {
                let w = &ext[p..p + K];
                if count.get(w).copied() == Some(1) {
                    if let Some(code) = pack_k(w) {
                        bound_u64.insert(code, (mi, p));
                    } else {
                        bound_other.insert(w.to_vec(), (mi, p));
                    }
                }
            }
        }
    }
    let is_start: Vec<rustc_hash::FxHashSet<usize>> = starts.iter().map(|s| s.iter().copied().collect()).collect();
    // per tile: (hash of the read's name, the read's tile), the MAX_READS_PER_TILE smallest hashes
    // kept (a sample of the reads that does not depend on their order in the files)
    type Sample = Vec<(u64, Vec<u8>)>;
    let mut seen: Vec<FxHashMap<usize, Sample>> = vec![FxHashMap::default(); mols.len()];
    let (rx, reader) = read_tile_batches(reads);
    for batch in rx {
        let hits: Vec<Vec<(usize, usize, u64, Vec<u8>)>> = batch
            .par_iter()
            .map(|r| {
                let name = r.id.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(&r.id[..]);
                let h = name_hash(name);
                let fw = r.seq.to_ascii_uppercase();
                let rc = revcomp(&fw);
                let mut found = Vec::new();
                scan_strand_tiles(&fw, h, &bound_u64, &bound_other, &is_start, &mut found);
                scan_strand_tiles(&rc, h, &bound_u64, &bound_other, &is_start, &mut found);
                found
            })
            .collect();
        for per_read in hits {
            for (mi, a, h, tile_seq) in per_read {
                let tile = seen[mi].entry(a).or_default();
                tile.push((h, tile_seq));
                if tile.len() >= 2 * MAX_READS_PER_TILE as usize {
                    tile.sort_unstable();
                    tile.truncate(MAX_READS_PER_TILE as usize);
                }
            }
        }
    }
    reader.join().expect("tile_polish reader panicked")?;
    let tiles: usize = starts.iter().map(Vec::len).sum();
    let mut read = 0;
    let mut out = Vec::new();
    for (mi, per) in seen.iter_mut().enumerate() {
        let mut keys: Vec<usize> = per.keys().copied().collect();
        keys.sort_unstable();
        for a in keys {
            read += 1;
            let sample = per.get_mut(&a).expect("tile");
            sample.sort_unstable();
            sample.truncate(MAX_READS_PER_TILE as usize);
            let mut c: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
            for (_, s) in sample.iter() {
                *c.entry(s.clone()).or_default() += 1;
            }
            let c = &c;
            let n: u32 = c.values().sum();
            let mine = &exts[mi][a..a + TILE];
            let own = c.get(mine).copied().unwrap_or(0);
            // the most common, ties by sequence (the counts do not depend on read order), and the next
            let mut ranked: Vec<(&Vec<u8>, u32)> = c.iter().map(|(s, &k)| (s, k)).collect();
            ranked.sort_by(|x, y| y.1.cmp(&x.1).then_with(|| x.0.cmp(y.0)));
            let (top, tn) = ranked[0];
            let second = ranked.get(1).map_or(0, |x| x.1);
            // the reads' version is held by MIN_READS reads itself: a short tandem repeat read ten
            // times spreads over its lengths (Bibio marci's (AT)n: 4 of 10 one unit short, 2 the
            // molecule's, PMAT2's and the random draw's), and four reads do not outvote that
            if n >= MIN_READS
                && tn >= MIN_READS
                && f64::from(tn) >= TOP_SHARE * f64::from(n)
                && tn >= TOP_OVER_NEXT * second
                && f64::from(own) <= OWN_SHARE * f64::from(n)
                && top.as_slice() != mine
            {
                out.push((mi, a, top.clone(), n, tn, own));
            }
        }
    }
    Ok((tiles, read, out))
}

fn turn(m: &mut Mol, back: bool) {
    if m.2 && m.1.len() >= 2 * TILE {
        let h = m.1.len() / 2;
        let l = m.1.len();
        m.1.rotate_left(if back { l - h } else { h });
    }
}

/// Apply the tile edits of `fasta`'s molecules from `reads`; writes `out` (always) and reports.
pub fn polish(fasta: &Path, reads: &[PathBuf], out: &Path) -> Result<TileReport> {
    let mut mols: Vec<Mol> = Vec::new();
    for line in std::fs::read_to_string(fasta)?.lines() {
        if let Some(h) = line.strip_prefix('>') {
            mols.push((h.to_string(), Vec::new(), h.split(' ').any(|f| f == "circular=true")));
        } else if let Some(m) = mols.last_mut() {
            m.1.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    let mut rep = TileReport::default();
    for round in 0..ROUNDS {
        let odd = round % 2 == 1;
        if odd {
            mols.iter_mut().for_each(|m| turn(m, false));
        }
        let (tiles, read, todo) = judge(&mols, reads)?;
        if round == 0 {
            rep.tiles = tiles;
            rep.tiles_read = read;
        }
        let mut by_mol: FxHashMap<usize, Vec<Todo>> = FxHashMap::default();
        for t in todo {
            // a tile across the circle's start waits for a turned round
            if t.1 + TILE <= mols[t.0].1.len() {
                by_mol.entry(t.0).or_default().push(t);
            }
        }
        let mut mis: Vec<usize> = by_mol.keys().copied().collect();
        mis.sort_unstable();
        for mi in mis {
            let mut edits = by_mol.remove(&mi).unwrap();
            edits.sort_by_key(|e| e.1);
            // left to right, skipping tiles that overlap one taken: they wait for the next round
            let mut taken: Vec<Todo> = Vec::new();
            for e in edits {
                if taken.last().is_none_or(|l| e.1 >= l.1 + TILE) {
                    taken.push(e);
                }
            }
            let name = mols[mi].0.split(' ').next().unwrap_or("").to_string();
            let len = mols[mi].1.len();
            let shift = if odd && mols[mi].2 && len >= 2 * TILE { len / 2 } else { 0 };
            let seq = &mut mols[mi].1;
            // right to left, so the coordinates of the ones before hold
            for (_, a, t, n, tn, own) in taken.into_iter().rev() {
                let old = seq[a..a + TILE].to_vec();
                let (mut p, mut q) = (0, 0);
                while p < old.len().min(t.len()) && old[p] == t[p] {
                    p += 1;
                }
                while q < old.len().min(t.len()) - p && old[old.len() - 1 - q] == t[t.len() - 1 - q] {
                    q += 1;
                }
                rep.edits.push(Edit {
                    molecule: name.clone(),
                    at: (a + p + shift) % len,
                    from: String::from_utf8_lossy(&old[p..old.len() - q]).into_owned(),
                    to: String::from_utf8_lossy(&t[p..t.len() - q]).into_owned(),
                    reads: n,
                    holding_new: tn,
                    holding_old: own,
                });
                seq.splice(a..a + TILE, t);
            }
        }
        if odd {
            mols.iter_mut().for_each(|m| turn(m, true));
        }
    }
    let mut text = String::new();
    for (h, s, _) in &mols {
        let h = h
            .split(' ')
            .map(|f| if f.starts_with("length=") { format!("length={}", s.len()) } else { f.to_string() })
            .collect::<Vec<_>>()
            .join(" ");
        text.push_str(&format!(">{h}\n"));
        for c in s.chunks(80) {
            text.push_str(std::str::from_utf8(c)?);
            text.push('\n');
        }
    }
    std::fs::write(out, text)?;
    Ok(rep)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[((*seed >> 33) % 4) as usize]
            })
            .collect()
    }

    fn circle_reads(truth: &[u8], n: usize, step: usize, len: usize) -> String {
        let twice = [truth, truth].concat();
        let mut fq = String::new();
        for i in 0..n {
            let s = &twice[(i * step) % truth.len()..(i * step) % truth.len() + len];
            let s = if i % 2 == 0 { s.to_vec() } else { revcomp(s) };
            fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", String::from_utf8(s.clone()).unwrap(), "I".repeat(s.len())));
        }
        fq
    }

    /// Review C24: a 490 bp circle (shorter than a tile) and a linear molecule holding one walk
    /// round it with one base of its own, both ends of its tile across the circle's start. Five
    /// reads of the circle do not rewrite the linear molecule's base: the circle's words across
    /// its start count, so those ends are not unique and the tile is not judged.
    #[test]
    fn a_short_circles_words_across_its_start_count() {
        let mut seed = 47;
        let c = random(490, &mut seed);
        // the walk from 485, once round and 10 bp on: both 25 bp ends cross the circle's start
        let walk: Vec<u8> = [&c[485..], &c[..], &c[..5]].concat();
        assert_eq!(walk.len(), 500);
        let mut lin: Vec<u8> = [random(250, &mut seed), walk.clone(), random(350, &mut seed)].concat();
        lin[500] = match lin[500] { b'A' => b'C', _ => b'A' };
        let dir = std::env::temp_dir().join(format!("ovasm-tile-short-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let read: Vec<u8> = [&c[480..], &c[..], &c[..15]].concat();
        let fq: String = (0..5).map(|i| format!("@c{i}\n{}\n+\n{}\n", String::from_utf8(read.clone()).unwrap(), "I".repeat(read.len()))).collect();
        std::fs::write(dir.join("r.fq"), fq).unwrap();
        let fa = format!(
            ">lin circular=false length={}\n{}\n>circ circular=true length=490\n{}\n",
            lin.len(),
            String::from_utf8(lin.clone()).unwrap(),
            String::from_utf8(c.clone()).unwrap()
        );
        std::fs::write(dir.join("m.fa"), fa).unwrap();
        let rep = polish(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("o.fa")).unwrap();
        assert!(rep.edits.is_empty(), "{rep:?}");
        let out = std::fs::read_to_string(dir.join("o.fa")).unwrap();
        let got: String = out.split(">circ").next().unwrap().lines().skip(1).collect();
        assert_eq!(got.as_bytes(), &lin[..]);
        std::fs::remove_dir_all(&dir).ok();
    }

    fn rotation_of(seq: &[u8], truth: &[u8]) -> bool {
        seq.len() == truth.len() && [seq, seq].concat().windows(truth.len()).any(|w| w == truth)
    }

    /// A circle with one 4 bp deletion the reads do not share, and one across the circle's start:
    /// both come back to the reads' bases; a molecule the reads agree with is left as it is.
    #[test]
    fn a_stretch_the_reads_hold_otherwise_is_set_to_theirs() {
        let mut seed = 5;
        let truth = random(6000, &mut seed);
        let mut wrong = truth.clone();
        wrong.drain(3010..3014);
        wrong.remove(10); // a base the reads hold, 10 bp after the circle's start
        let dir = std::env::temp_dir().join(format!("ovasm-tile-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("r.fq"), circle_reads(&truth, 16, 700, 5000)).unwrap();
        std::fs::write(dir.join("m.fa"), format!(">m circular=true length={}\n{}\n", wrong.len(), String::from_utf8(wrong).unwrap())).unwrap();
        let rep = polish(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("o.fa")).unwrap();
        assert_eq!(rep.edits.len(), 2, "{rep:?}");
        let out = std::fs::read_to_string(dir.join("o.fa")).unwrap();
        assert!(out.starts_with(">m circular=true length=6000"));
        let seq: String = out.lines().skip(1).collect();
        assert!(rotation_of(seq.as_bytes(), &truth));
        let again = polish(&dir.join("o.fa"), &[dir.join("r.fq")], &dir.join("o2.fa")).unwrap();
        assert!(again.edits.is_empty(), "{again:?}");
        std::fs::remove_dir_all(&dir).ok();
    }

    /// More reads over a tile than are counted (150: 80 hold one version, 70 the molecule's): the
    /// counted reads, and so the result, are the same whatever the order of the reads in the file.
    #[test]
    fn a_deep_tile_gives_the_same_result_in_any_read_order() {
        let mut seed = 13;
        let truth = random(4000, &mut seed);
        let mut other = truth.clone();
        other.drain(2010..2014);
        let dir = std::env::temp_dir().join(format!("ovasm-tile-order-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let rec = |i: usize, s: &[u8]| format!("@read{i}\n{}\n+\n{}\n", String::from_utf8(s.to_vec()).unwrap(), "I".repeat(s.len()));
        let mut recs: Vec<String> = Vec::new();
        for i in 0..150usize {
            let src = if i < 80 { &truth } else { &other };
            recs.push(rec(i, &src[500 + i % 7..3400 - i % 5]));
        }
        std::fs::write(dir.join("m.fa"), format!(">m circular=false length={}\n{}\n", other.len(), String::from_utf8(other.clone()).unwrap())).unwrap();
        std::fs::write(dir.join("a.fq"), recs.concat()).unwrap();
        recs.reverse();
        std::fs::write(dir.join("b.fq"), recs.concat()).unwrap();
        polish(&dir.join("m.fa"), &[dir.join("a.fq")], &dir.join("oa.fa")).unwrap();
        polish(&dir.join("m.fa"), &[dir.join("b.fq")], &dir.join("ob.fa")).unwrap();
        assert_eq!(std::fs::read(dir.join("oa.fa")).unwrap(), std::fs::read(dir.join("ob.fa")).unwrap());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Two molecules (isoforms) that share a tile's two ends but not its inside, the first read
    /// 12 times, the second 3: the second keeps its own inside (the shared ends are not unique, so
    /// that tile is not judged at all).
    #[test]
    fn isoforms_sharing_a_tiles_ends_keep_their_own_inside() {
        let mut seed = 31;
        let left = random(1500, &mut seed);
        let right = random(1500, &mut seed);
        let a_in = random(450, &mut seed);
        let b_in = random(450, &mut seed);
        // the tile at 1250 (500 bp): its first and last 25 bp are in `left`/`right`, its inside differs
        let a: Vec<u8> = [&left[..1275], &a_in, &right[..]].concat();
        let b: Vec<u8> = [&left[..1275], &b_in, &right[..]].concat();
        let dir = std::env::temp_dir().join(format!("ovasm-tile-iso-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let rec = |name: String, s: &[u8]| format!("@{name}\n{}\n+\n{}\n", String::from_utf8(s.to_vec()).unwrap(), "I".repeat(s.len()));
        let mut fq = String::new();
        for i in 0..12 { fq.push_str(&rec(format!("a{i}"), &a[200 + i..3000 + i])); }
        for i in 0..3 { fq.push_str(&rec(format!("b{i}"), &b[200 + i..3000 + i])); }
        std::fs::write(dir.join("r.fq"), fq).unwrap();
        let fa = format!(">a circular=false length={}\n{}\n>b circular=false length={}\n{}\n", a.len(), String::from_utf8(a.clone()).unwrap(), b.len(), String::from_utf8(b.clone()).unwrap());
        std::fs::write(dir.join("m.fa"), fa).unwrap();
        let rep = polish(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("o.fa")).unwrap();
        assert!(rep.edits.is_empty(), "{rep:?}");
        // each record comes out as it went in (80-column lines joined)
        let out = std::fs::read_to_string(dir.join("o.fa")).unwrap();
        let mut recs: Vec<String> = Vec::new();
        for l in out.lines() {
            if l.starts_with('>') { recs.push(String::new()) } else { recs.last_mut().unwrap().push_str(l) }
        }
        assert_eq!(recs[0].as_bytes(), a.as_slice());
        assert_eq!(recs[1].as_bytes(), b.as_slice());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Reads split between two versions of a stretch (heteroplasmy) do not move the molecule.
    #[test]
    fn a_stretch_the_reads_split_on_is_left_alone() {
        let mut seed = 9;
        let truth = random(6000, &mut seed);
        let mut other = truth.clone();
        other.drain(3010..3014);
        let dir = std::env::temp_dir().join(format!("ovasm-tile-split-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fq = circle_reads(&truth, 8, 700, 5000) + &circle_reads(&other, 8, 700, 5000).replace("@r", "@s");
        std::fs::write(dir.join("r.fq"), fq).unwrap();
        std::fs::write(dir.join("m.fa"), format!(">m circular=true length=6000\n{}\n", String::from_utf8(truth.clone()).unwrap())).unwrap();
        let rep = polish(&dir.join("m.fa"), &[dir.join("r.fq")], &dir.join("o.fa")).unwrap();
        assert!(rep.edits.is_empty(), "{rep:?}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn empty_read_file_before_or_after_non_empty_is_skipped() {
        let mut seed = 19;
        let truth = random(4000, &mut seed);
        let mut wrong = truth.clone();
        wrong.drain(2010..2014);
        let dir = std::env::temp_dir().join(format!("ovasm-tile-empty-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let m = dir.join("m.fa");
        let r = dir.join("r.fq");
        let empty = dir.join("empty.fq");
        std::fs::write(&m, format!(">m circular=false length={}\n{}\n", wrong.len(), String::from_utf8(wrong).unwrap())).unwrap();
        std::fs::write(&r, circle_reads(&truth, 16, 200, 3500)).unwrap();
        std::fs::write(&empty, "").unwrap();

        let out_ref = dir.join("ref.fa");
        let out_before = dir.join("before.fa");
        let out_after = dir.join("after.fa");
        let rep_ref = polish(&m, std::slice::from_ref(&r), &out_ref).unwrap();
        let rep_before = polish(&m, &[empty.clone(), r.clone()], &out_before).unwrap();
        let rep_after = polish(&m, &[r, empty.clone()], &out_after).unwrap();

        assert_eq!(rep_before.edits.len(), rep_ref.edits.len());
        assert_eq!(rep_after.edits.len(), rep_ref.edits.len());
        assert!(!rep_ref.edits.is_empty());
        assert_eq!(std::fs::read(&out_before).unwrap(), std::fs::read(&out_ref).unwrap());
        assert_eq!(std::fs::read(&out_after).unwrap(), std::fs::read(&out_ref).unwrap());

        let out_only_empty = dir.join("only_empty.fa");
        let rep_empty = polish(&m, &[empty], &out_only_empty).unwrap();
        assert!(rep_empty.edits.is_empty(), "{rep_empty:?}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn short_reads_under_600bp_polish_tile_without_adapter_trim() {
        let mut seed = 23;
        let truth = random(3000, &mut seed);
        let mut wrong = truth.clone();
        wrong.drain(1510..1512);
        let dir = std::env::temp_dir().join(format!("ovasm-tile-540bp-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let m = dir.join("m.fa");
        let r = dir.join("r.fq");
        let fq: String = (0..8)
            .map(|i| {
                let s = &truth[1230..1770];
                assert!(s.len() <= 600);
                let seq = if i % 2 == 0 { s.to_vec() } else { revcomp(s) };
                format!("@s{i}\n{}\n+\n{}\n", String::from_utf8(seq.clone()).unwrap(), "I".repeat(seq.len()))
            })
            .collect();
        std::fs::write(&m, format!(">m circular=false length={}\n{}\n", wrong.len(), String::from_utf8(wrong).unwrap())).unwrap();
        std::fs::write(&r, fq).unwrap();
        let rep = polish(&m, &[r], &dir.join("o.fa")).unwrap();
        assert_eq!(rep.edits.len(), 1, "{rep:?}");
        let got: String = std::fs::read_to_string(dir.join("o.fa")).unwrap().lines().skip(1).collect();
        assert_eq!(got.as_bytes(), truth.as_slice());
        std::fs::remove_dir_all(&dir).ok();
    }
}
