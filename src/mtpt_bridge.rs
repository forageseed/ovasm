//! Final HiFi read admission without extending the mitochondrial bait.

use super::*;

/// Minimum continuous anchor on mitochondrial-only bait for a bridge read.
const MTPT_BRIDGE_ANCHOR_BP: usize = 1_000;
type JunctionKey = (u64, u64);
type JunctionRead = ((usize, usize), Vec<JunctionKey>);

fn has_trans_mtpt_anchor_shape(
    seq: &[u8],
    bait: &BaitSet,
    mt: usize,
    pt: u8,
    params: &ClassifyParams,
) -> bool {
    if seq.is_empty() {
        return false;
    }
    let bit = 1u8 << mt;
    let combined_mask = bit | pt;
    let k = bait.k;
    let min_excl = if params.numt_min_block < usize::MAX {
        params.numt_min_block
    } else {
        1
    };
    let mut total = 0usize;
    let mut hits = 0usize;
    let mut has_pt = false;
    let mut comb_cur: Option<(usize, usize)> = None;
    let mut comb_cover = 0usize;
    let mut excl_cur: Option<(usize, usize)> = None;
    let mut excl_longest = 0usize;
    bait.scan_masks(seq, |pos, mask| {
        total += 1;
        let end = pos + k;
        if (mask & pt) != 0 {
            has_pt = true;
        }
        if (mask & combined_mask) != 0 {
            hits += 1;
            match &mut comb_cur {
                Some((_, e)) if pos <= *e + params.block_gap => *e = end,
                Some((s, e)) => {
                    comb_cover += *e - *s;
                    comb_cur = Some((pos, end));
                }
                None => comb_cur = Some((pos, end)),
            }
        }
        if mask == bit {
            match &mut excl_cur {
                Some((_, e)) if pos <= *e + params.block_gap => *e = end,
                Some((s, e)) => {
                    excl_longest = excl_longest.max(*e - *s);
                    excl_cur = Some((pos, end));
                }
                None => excl_cur = Some((pos, end)),
            }
        }
    });
    if let Some((s, e)) = comb_cur {
        comb_cover += e - s;
    }
    if let Some((s, e)) = excl_cur {
        excl_longest = excl_longest.max(e - s);
    }
    total > 0
        && has_pt
        && excl_longest >= min_excl
        && (comb_cover as f64 / seq.len() as f64) >= params.min_cover
        && (hits as f64 / total as f64) >= params.min_hit_frac
}

fn junctions(
    seq: &[u8], bait: &BaitSet, mt: usize, pt: u8, params: &ClassifyParams,
    anchor_ok: impl Fn(&[u8]) -> bool,
) -> Vec<JunctionKey> {
    if !has_trans_mtpt_anchor_shape(seq, bait, mt, pt, params) {
        return Vec::new();
    }
    if params.min_distinct > 0.0 && distinct_share(seq, bait.k) < params.min_distinct {
        return Vec::new();
    }
    let transition = mtpt_junction_kmers(seq, bait, mt, pt, params);
    if transition.is_empty() {
        return Vec::new();
    }
    let k = bait.k;
    let mt_bit = 1 << mt;
    let mut words = Vec::new();
    let mut keys = Vec::new();
    bait.scan_masks(seq, |i, mask| words.push((i, mask)));
    // Bait exclusivity is not enough before plastid assembly: an incomplete pt
    // bait can leave truly plastid sequence labelled mt-only. Verify the local
    // mt side in the library-depth sketch, not the median over the entire read.
    let min_anchor = params.numt_min_block;
    let mut blocks = Vec::<(usize, usize)>::new();
    let mut interrupted = true;
    for &(pos, mask) in &words {
        if mask == mt_bit {
            if let Some((_, end)) = blocks.last_mut().filter(|(_, end)| !interrupted && pos <= *end + params.block_gap) {
                *end = pos + k;
            } else {
                blocks.push((pos, pos + k));
            }
            interrupted = false;
        } else if mask & pt != 0 {
            interrupted = true;
        }
    }
    blocks.retain(|(start, end)| end - start >= min_anchor);
    let checked: Vec<_> = blocks.into_iter().map(|(start, end)| {
        (start, end, anchor_ok(&seq[start..start + min_anchor]), anchor_ok(&seq[end - min_anchor..end]))
    }).collect();
    // Require a full mt-exclusive word and a full plastid word on opposite
    // sides of a novel straddling word. A donor word or a one-base shift of
    // the donor alone is not an independent junction fingerprint.
    let width = 2 * k - 2;
    for span in words.windows(width + 1) {
        let ((left, a), (right, b)) = (span[0], span[width]);
        if right - left != width || !((a == mt_bit && b & pt != 0) || (b == mt_bit && a & pt != 0)) {
            continue;
        }
        let canonical = |i| CanonicalKmers::new(&seq[i..i + k], k).next().map(|(_, km)| km);
        let mt_left = a == mt_bit;
        let pos = if mt_left { left } else { right };
        let i = checked.partition_point(|&(start, _, _, _)| start <= pos);
        if i == 0 { continue; }
        let (_, end, head_ok, tail_ok) = checked[i - 1];
        if pos + k > end || !(if mt_left { tail_ok } else { head_ok }) { continue; }
        let Some(anchor) = canonical(pos) else { continue };
        for &(i, mask) in &span[1..width] {
            if mask == 0 {
                if let Some(mid) = canonical(i).filter(|key| transition.binary_search(key).is_ok()) {
                    keys.push((anchor, mid));
                }
            }
        }
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn supported(reads: &FxHashMap<Vec<u8>, JunctionRead>) -> Vec<(usize, usize)> {
    let mut support = FxHashMap::<JunctionKey, u32>::default();
    for (_, keys) in reads.values() {
        for &key in keys {
            *support.entry(key).or_default() += 1;
        }
    }
    reads.values().filter_map(|(pos, keys)| {
        keys.iter().any(|k| support[k] >= crate::tip_rescue::MIN_SUPPORT).then_some(*pos)
    }).collect()
}

/// Route concordant bridges from the final mt, partial and plastid pools. Count
/// original read IDs, not appearances in pools. Whole records retain their qualities.
pub(super) fn admit(
    bait: &BaitSet,
    mt: usize,
    pt: u8,
    params: &ClassifyParams,
    dir: &Path,
    partial: &Path,
    exclusions: Option<&crate::read_admission::Exclusions>,
    anchor_ok: impl Fn(&[u8]) -> bool + Sync,
) -> Result<TargetCounts> {
    let mt_path = pass_path(dir, &bait.targets[mt].name);
    let mut paths = vec![mt_path.clone(), partial.to_path_buf()];
    paths.extend(bait.targets.iter().enumerate().filter(|(i, _)| pt & (1 << i) != 0)
        .map(|(_, t)| pass_path(dir, &t.name)));
    let params = ClassifyParams { numt_min_block: MTPT_BRIDGE_ANCHOR_BP.max(params.numt_min_block), ..params.clone() };
    let mut reads = FxHashMap::<Vec<u8>, JunctionRead>::default();
    let mut already_mt = FxHashSet::<u64>::default();
    for (pool, path) in paths.iter().enumerate() {
        if std::fs::metadata(path)?.len() == 0 {
            continue;
        }
        let (rx, reader) = read_batches(std::slice::from_ref(path));
        let mut offset = 0;
        for batch in rx {
            let keys: Vec<_> = batch.par_iter().map(|rec| {
                if (pool != 0 && already_mt.contains(&pair_key(&rec.id)))
                    || exclusions.is_some_and(|e| e.mask(&rec.id) & (1 << mt) != 0)
                {
                    Vec::new()
                } else {
                    junctions(&rec.seq, bait, mt, pt, &params, &anchor_ok)
                }
            }).collect();
            let n = batch.len();
            for (i, (rec, keys)) in batch.into_iter().zip(keys).enumerate() {
                let key = pair_key(&rec.id);
                if pool == 0 {
                    already_mt.insert(key);
                } else if already_mt.contains(&key) {
                    continue;
                }
                if !keys.is_empty() {
                    let id = sample_name(&rec.id, true).to_vec();
                    reads.entry(id).or_insert(((pool, offset + i), keys));
                }
            }
            offset += n;
        }
        reader.join().expect("MTPT bridge pool reader panicked")?;
    }
    let mut selected = vec![FxHashSet::default(); paths.len()];
    for (pool, i) in supported(&reads) {
        if pool != 0 {
            selected[pool].insert(i);
        }
    }
    let mut counts = TargetCounts::default();
    if selected.iter().all(FxHashSet::is_empty) {
        return Ok(counts);
    }
    let mut w = BufWriter::new(std::fs::OpenOptions::new().append(true).open(&mt_path)?);
    for (path, ids) in paths.into_iter().zip(selected).skip(1) {
        if ids.is_empty() {
            continue;
        }
        let mut i = 0;
        let mut write = Ok(());
        for_each_rec(&path, |r| {
            if ids.contains(&i) && write.is_ok() {
                write = write_rec(&mut w, &r);
                counts.reads += 1;
                counts.bases += r.seq.len() as u64;
            }
            i += 1;
        })?;
        write?;
    }
    w.flush()?;
    Ok(counts)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n).map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(seed >> 35 & 3) as usize]
        }).collect()
    }

    #[test]
    fn c43_bait_gap_does_not_make_a_deep_plastid_flank_mitochondrial() {
        let a = dna(1_200, 607);
        let b = dna(6_000, 608);
        let ab = [&a[..], &b[..]].concat();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &a);
        bait.add_sequence(pt, &b);
        bait.prepare_lookup();
        let p = ClassifyParams {
            min_cover: 0.80, min_hit_frac: 0.20, numt_min_block: MTPT_BRIDGE_ANCHOR_BP,
            block_gap: 50, min_distinct: 0.50,
        };
        assert!(!junctions(&ab, &bait, mt, 1 << pt, &p, |_| true).is_empty());
        let path = std::env::temp_dir().join(format!("ovasm-c43-early-depth-{}.fa", std::process::id()));
        let mut f = File::create(&path).unwrap();
        for i in 0..120 { writeln!(f, ">pt{i}
{}", std::str::from_utf8(&ab).unwrap()).unwrap(); }
        drop(f);
        let gate = crate::seedfree::DepthGate::long_reads(&[path.clone()]).unwrap();
        let check = |s: &[u8]| gate.slice_in_depth_band(s, 0.0, 60.0, 3);
        assert!(junctions(&ab, &bait, mt, 1 << pt, &p, check).is_empty());
        assert!(junctions(&crate::evidence::revcomp(&ab), &bait, mt, 1 << pt, &p, check).is_empty());
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn final_bridge_requires_a_kilobase_and_three_distinct_junction_reads() {
        let mt_flank = dna(1_200, 7);
        let donor = dna(6_000, 23);
        let bridge = [&mt_flank[..], &donor[..]].concat();
        let short = [&mt_flank[201..], &donor[..]].concat();
        let mut bait = BaitSet::new(21);
        let mt = bait.target("mitochondrion").unwrap();
        let pt = bait.target("plastid").unwrap();
        bait.add_sequence(mt, &mt_flank);
        bait.add_sequence(pt, &donor);
        bait.prepare_lookup();
        let p = ClassifyParams {
            min_cover: 0.80, min_hit_frac: 0.20, numt_min_block: MTPT_BRIDGE_ANCHOR_BP,
            block_gap: 50, min_distinct: 0.50,
        };
        assert_eq!(classify(&bridge, &bait, &p).0, Call::Organelle(1 << pt));
        assert!(!junctions(&bridge, &bait, mt, 1 << pt, &p, |_| true).is_empty());
        assert!(junctions(&short, &bait, mt, 1 << pt, &p, |_| true).is_empty());
        assert!(junctions(&donor, &bait, mt, 1 << pt, &p, |_| true).is_empty());

        let dir = std::env::temp_dir().join(format!("ovasm-mtpt-bridge-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mt_path = pass_path(&dir, "mitochondrion");
        let pt_path = pass_path(&dir, "plastid");
        let partial = dir.join("numt_candidates.fastq");
        let write = |path: &Path, entries: &[(&[u8], &[u8])]| {
            let mut file = File::create(path).unwrap();
            for &(id, seq) in entries {
                write_rec(&mut file, &Rec { id: id.to_vec(), seq: seq.to_vec(), qual: Some(vec![b'H'; seq.len()]) }).unwrap();
            }
        };
        write(&mt_path, &[(b"plain-mt", &mt_flank)]);
        write(&pt_path, &[(b"pure-plastid", &donor), (b"one duplicate", &bridge), (b"short", &short)]);
        write(&partial, &[(b"one", &bridge), (b"two", &bridge)]);
        assert_eq!(admit(&bait, mt, 1 << pt, &p, &dir, &partial, None, |_| true).unwrap().reads, 0);
        write(&partial, &[(b"one", &bridge), (b"two", &bridge), (b"three", &bridge)]);
        let admitted = admit(&bait, mt, 1 << pt, &p, &dir, &partial, None, |_| true).unwrap();
        assert_eq!(admitted.reads, 3);
        assert_eq!(admitted.bases, 3 * bridge.len() as u64);
        let mut got = Vec::new();
        for_each_rec(&mt_path, |r| {
            assert_eq!(r.qual, Some(vec![b'H'; r.seq.len()]));
            got.push(r.id);
        }).unwrap();
        assert_eq!(got, [b"plain-mt".to_vec(), b"one".to_vec(), b"two".to_vec(), b"three".to_vec()]);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
