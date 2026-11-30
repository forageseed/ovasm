//! Bounded, topology-neutral fit of candidate covers to graph-bound record evidence.
//! The lexicographic objective is explicit, not a calibrated likelihood or abundance.
use std::cmp::Ordering;
use std::sync::OnceLock;
use std::collections::{BTreeMap, BTreeSet};

use anyhow::{bail, Context, Result};
use serde::Serialize;
use serde_json::Value;

use crate::evidence::{flip, Graph, Oriented};

pub const WORK_BUDGET: u64 = 10_000_000;
pub const MODEL: &str = "single_record_linkage_v1";

type Edge = (Oriented, Oriented);
fn edge(a: Oriented, b: Oriented) -> Edge { (a,b).min((flip(b),flip(a))) }

#[derive(Clone, Debug, Serialize, Default)]
pub struct ReadFit {
    pub joint_records_explained: u64,
    pub thread_records_explained: u64,
    pub unexplained_thread_records: u64,
    /// Each adjacency counts at most once per record and once per candidate cover.
    /// A record can support several adjacencies; this is NOT independent sample size.
    pub adjacency_record_occurrences_explained: u64,
    pub unexplained_adjacency_record_occurrences: u64,
    /// A branching segment's entrance/exit pairing needs a same-record witness.
    pub unphased_branch_visits: usize,
    pub unobserved_junctions: usize,
    pub weak_junctions: usize,
    /// Records and adjacency occurrences through a shallow (optional) anchor: a low-frequency
    /// configuration, counted apart from the ones above. The representative is ranked on the
    /// backbone; these stay in the witness family (`matched_*`) and the configurations.
    pub low_frequency_thread_records_explained: u64,
    pub low_frequency_unexplained_thread_records: u64,
    pub low_frequency_adjacency_record_occurrences_explained: u64,
    pub low_frequency_unexplained_adjacency_record_occurrences: u64,
    #[serde(skip)]
    pub matched_paths: Vec<usize>,
    #[serde(skip)]
    pub matched_adjacencies: Vec<usize>,
    #[serde(skip)]
    pub low_support_matched: Vec<usize>,
}

impl ReadFit {
    /// Less means a better evidence fit. Topology, length and molecule count do not enter.
    pub fn order(&self, other: &Self) -> Ordering {
        other.joint_records_explained.cmp(&self.joint_records_explained)
            .then(other.thread_records_explained.cmp(&self.thread_records_explained))
            .then(other.adjacency_record_occurrences_explained.cmp(&self.adjacency_record_occurrences_explained))
            .then(self.unobserved_junctions.cmp(&other.unobserved_junctions))
            .then(self.weak_junctions.cmp(&other.weak_junctions))
            // equal on the backbone, the reads through shallow anchors decide: they cannot outrank
            // the backbone, but where it is silent they still say which way the molecule goes (the
            // terminal inverted repeats of a linear mitochondrion read thinner than its middle)
            .then(other.low_frequency_adjacency_record_occurrences_explained.cmp(&self.low_frequency_adjacency_record_occurrences_explained))
    }
    pub fn complete(&self) -> bool {
        self.unexplained_thread_records == 0 && self.unobserved_junctions == 0
            && self.weak_junctions == 0 && self.adjacency_record_occurrences_explained > 0
            && self.unexplained_adjacency_record_occurrences == 0 && self.unphased_branch_visits == 0
    }
}

pub struct ReadModel {
    paths: Vec<(Vec<Oriented>,u64,bool)>,
    links: BTreeMap<Edge,u64>,
    min_reads: u64,
    index: OnceLock<ScoreIndex>,
    /// Shallow (optional) anchors of the component (`linearize::LinearizeParams::optional_below`).
    shallow: BTreeSet<usize>,
}

struct ScoreIndex {
    successors: BTreeMap<Oriented,BTreeSet<Oriented>>,
    pairings: BTreeMap<[Oriented;3],u64>,
    supported: BTreeMap<Edge,(usize,u64)>,
    total: u64,
}

/// Index of positions where a supported thread can extend a required anchor.
/// Each occurrence retains the entire oriented record path for prefix checks.
pub(crate) struct ThreadEnds {
    paths: Vec<Vec<Oriented>>,
    positions: BTreeMap<(Oriented, Option<Oriented>), Vec<(usize, usize)>>,
}

impl ThreadEnds {
    pub(crate) fn is_empty(&self) -> bool {
        self.positions.is_empty()
    }

    pub(crate) fn has_anchor(&self, anchor: Oriented, previous: Option<Oriented>) -> bool {
        self.positions.contains_key(&(anchor, previous))
    }

    /// Return exact ends of individual records whose entire inbound path is
    /// the suffix of this candidate through its last required anchor.
    pub(crate) fn tails<'a>(&'a self, walk: &[Oriented], budget: &mut u64) -> Option<BTreeSet<&'a [Oriented]>> {
        let anchor = *walk.last().unwrap();
        let previous = walk.len().checked_sub(2).map(|i| walk[i]);
        let mut tails = BTreeSet::new();
        for &(path, offset) in self.positions.get(&(anchor, previous)).into_iter().flatten() {
            if !spend(budget, 1) {
                return None;
            }
            let (prefix, tail) = self.paths[path].split_at(offset + 1);
            if prefix.len() > walk.len() {
                continue;
            }
            if !spend(budget, prefix.len()) {
                return None;
            }
            if walk.ends_with(prefix) {
                if !spend(budget, tail.len()) {
                    return None;
                }
                tails.insert(tail);
            }
        }
        Some(tails)
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct ReadPathCover {
    pub scope: &'static str,
    /// Zero is the selected representative; other indices are in the full ranked list.
    pub candidate_indices: Vec<usize>,
    pub supported_thread_records: u64,
    pub represented_thread_records: u64,
    pub unrepresentable_thread_records: u64,
    pub low_support_thread_records: u64,
    pub supported_local_adjacencies: usize,
    pub represented_local_adjacencies: usize,
    pub unrepresentable_local_adjacencies: usize,
    pub minimum_family_size_proven: bool,
    pub budget_exhausted: bool,
    /// Greedy evidence mask preparation uses a separate, bounded work allowance; the
    /// original matched-set construction is outside both allowances.
    pub greedy_algorithm: &'static str,
    /// Separate bounded preparation allowance (2x the initial greedy allowance).
    pub greedy_preparation_limit: u64,
    /// Estimated charged work, not a measurement of CPU operations.
    pub greedy_preparation_estimated_work: u64,
    /// Charged estimated work; zero when the original set algorithm is used.
    pub greedy_preparation_work: u64,
    /// Union of candidates participating in all found minimum explanatory families.
    /// This prevents an arbitrary minimum-family tiebreak from erasing ambiguity.
    pub equivalent_candidate_indices: Vec<usize>,
    pub equivalent_minimum_families: u64,
    pub equivalent_families_complete: bool,
}

/// Greedy cover with bounded *additional* mask preparation. Stable original-index
/// iteration preserves the old tie break. No candidate is dropped from matched.
fn greedy_family(matched:&[BTreeSet<usize>],target:&BTreeSet<usize>,budget:&mut u64)
    -> (BTreeSet<usize>,Vec<usize>,bool,&'static str,u64,u64)
{
    let limit=budget.saturating_mul(2);
    let words=target.len().div_ceil(64);
    let slots=matched.len().checked_mul(words);
    // Flat payload, evidence indices and remainder, plus a conservative 64 KiB
    // allowance for allocator overhead. This is an estimate for added mask
    // storage, not a strict total-process or allocator byte limit.
    let lookup_len=target.last().map_or(Some(0),|n|n.checked_add(1));
    let bytes=slots.and_then(|n|n.checked_mul(8))
        .and_then(|n|n.checked_add(lookup_len?.checked_mul(std::mem::size_of::<usize>())?))
        .and_then(|n|n.checked_add(words.checked_mul(8)?))
        .and_then(|n|n.checked_add(65536));
    let work=matched.iter().fold((target.len() as u64).saturating_add(matched.len() as u64),
        |a,s|a.saturating_add(s.len() as u64)).saturating_add(slots.unwrap_or(usize::MAX) as u64)
        .saturating_add(lookup_len.unwrap_or(usize::MAX) as u64);
    let dense=bytes.is_some_and(|n|n<=64*1024*1024) && work<=limit;
    let mut remaining=target.clone();let mut selected=Vec::new();let mut exhausted=false;
    if dense {
        let mut indices=vec![usize::MAX;lookup_len.unwrap()];
        for (i,&j) in target.iter().enumerate(){indices[j]=i;}
        let mut masks=vec![0u64;slots.unwrap()];
        for (candidate,fit) in matched.iter().enumerate() {
            for &j in fit {let i=indices[j];debug_assert_ne!(i,usize::MAX);masks[candidate*words+i/64]|=1u64<<(i%64);}
        }
        let mut rem=vec![u64::MAX;words];
        if target.len()%64!=0 {if let Some(last)=rem.last_mut(){*last=(1u64<<(target.len()%64))-1;}}
        while !remaining.is_empty() {
            let mut best=None;
            for i in 0..matched.len() {
                if !spend(budget,words+1){exhausted=true;break;}
                let gain=masks[i*words..(i+1)*words].iter().zip(&rem).map(|(a,b)|(a&b).count_ones() as usize).sum::<usize>();
                if gain>0 && best.map_or(true,|(_,old)|gain>old){best=Some((i,gain));}
            }
            if exhausted{break;}
            let Some((i,_))=best else{break;};
            if !spend(budget,words.saturating_add(matched[i].len())){exhausted=true;break;}
            selected.push(i);
            for (r,m) in rem.iter_mut().zip(&masks[i*words..(i+1)*words]){*r &= !m;}
            for j in &matched[i]{remaining.remove(j);}
        }
    } else {
        while !remaining.is_empty() {
            let mut best=None;
            for (i,fit) in matched.iter().enumerate() {
                if !spend(budget,fit.len()+1){exhausted=true;break;}
                let gain=fit.iter().filter(|i|remaining.contains(i)).count();
                if gain>0 && best.map_or(true,|(_,old)|gain>old){best=Some((i,gain));}
            }
            if exhausted{break;}
            let Some((i,_))=best else{break;};
            selected.push(i);for j in &matched[i]{remaining.remove(j);}
        }
    }
    (remaining,selected,exhausted,if dense {"bitset"} else {"set"},limit,work)
}

fn cover_envelope(masks:&[u64],target:u64,size:usize,budget:&mut u64)->(Vec<usize>,u64,bool) {
    let mut suffix=vec![0u64;masks.len()+1];
    for i in (0..masks.len()).rev(){suffix[i]=suffix[i+1]|masks[i];}
    struct Envelope<'a>{masks:&'a [u64],suffix:&'a [u64],size:usize,members:BTreeSet<usize>,families:u64,exhausted:bool}
    fn visit(e:&mut Envelope,start:usize,remaining:u64,path:&mut Vec<usize>,budget:&mut u64){
        if !spend(budget,1){e.exhausted=true;return;}
        if path.len()==e.size {
            if remaining==0 {e.families=e.families.saturating_add(1);e.members.extend(path.iter().copied());}
            return;
        }
        if remaining==0 || e.masks.len()-start<e.size-path.len() || remaining&!e.suffix[start]!=0 {return;}
        for i in start..e.masks.len(){
            if !spend(budget,1){e.exhausted=true;return;}
            if e.masks[i]&remaining==0 {continue;}
            path.push(i);visit(e,i+1,remaining&!e.masks[i],path,budget);path.pop();
            if e.exhausted{return;}
        }
    }
    let mut e=Envelope{masks,suffix:&suffix,size,members:BTreeSet::new(),families:0,exhausted:false};
    visit(&mut e,0,target,&mut Vec::new(),budget);
    (e.members.into_iter().collect(),e.families,!e.exhausted)
}

fn exact_cover(masks: &[u64], target: u64, initial: Vec<usize>, budget: &mut u64) -> (Vec<usize>,bool) {
    struct Search<'a> {masks:&'a [u64],best:Vec<usize>,memo:BTreeMap<u64,usize>,exhausted:bool}
    fn visit(s:&mut Search,remaining:u64,path:&mut Vec<usize>,budget:&mut u64) {
        if !spend(budget,1) {s.exhausted=true;return;}
        if remaining==0 {if path.len()<s.best.len() {s.best=path.clone();}return;}
        if path.len()+1>=s.best.len() {return;}
        if s.memo.get(&remaining).is_some_and(|&depth|depth<=path.len()) {return;}
        s.memo.insert(remaining,path.len());
        if !spend(budget,s.masks.len()) {s.exhausted=true;return;}
        let gain=s.masks.iter().map(|m|(m&remaining).count_ones()).max().unwrap_or(0);
        if gain==0 || path.len()+(remaining.count_ones().div_ceil(gain) as usize)>=s.best.len() {return;}
        let pivot=1u64<<remaining.trailing_zeros();
        let mut choices:Vec<_>=s.masks.iter().enumerate().filter(|(_,m)|*m&pivot!=0)
            .map(|(i,m)|(i,(m&remaining).count_ones())).collect();
        choices.sort_by_key(|&(i,g)|(std::cmp::Reverse(g),i));
        for (i,_) in choices {
            path.push(i);visit(s,remaining&!s.masks[i],path,budget);path.pop();
            if s.exhausted {return;}
        }
    }
    let mut search=Search{masks,best:initial,memo:BTreeMap::new(),exhausted:false};
    visit(&mut search,target,&mut Vec::new(),budget);
    (search.best,!search.exhausted)
}

fn spend(budget: &mut u64, cost: usize) -> bool {
    match budget.checked_sub(cost as u64) { Some(left)=>{*budget=left;true},None=>false }
}

fn contains(path: &[Oriented], circular: bool, query: &[Oriented], budget: &mut u64) -> Option<bool> {
    if path.is_empty() || query.is_empty() { return Some(false); }
    if !circular && query.len()>path.len() { return Some(false); }
    let rc: Vec<_> = query.iter().rev().map(|&x|flip(x)).collect();
    for q in [query,rc.as_slice()] {
        let starts=if circular {path.len()} else {path.len()-q.len()+1};
        for start in 0..starts {
            let mut matches=true;
            for (i,&o) in q.iter().enumerate() {
                if !spend(budget,1) { return None; }
                if path[(start+i)%path.len()]!=o { matches=false;break; }
            }
            if matches { return Some(true); }
        }
    }
    Some(false)
}

fn contains_indexed(path:&[Oriented], circular:bool, query:&[Oriented], positions:&BTreeMap<Oriented,Vec<usize>>, budget:&mut u64)->Option<bool> {
    if path.is_empty() || query.is_empty() || (!circular && query.len()>path.len()) {return Some(false);}
    let rc:Vec<_>=query.iter().rev().map(|&x|flip(x)).collect();
    for q in [query,rc.as_slice()] {
        for &start in positions.get(&q[0]).into_iter().flatten() {
            if !circular && start+q.len()>path.len() {continue;}
            let mut matches=true;
            for (i,&o) in q.iter().enumerate() {
                if !spend(budget,1) {return None;}
                if path[(start+i)%path.len()]!=o {matches=false;break;}
            }
            if matches {return Some(true);}
        }
    }
    Some(false)
}

impl ReadModel {
    pub fn load(g: &Graph, report: &Value, repeats: &[bool], min_reads: u64) -> Result<Option<Self>> {
        let Some(v)=report.get("thread_evidence") else { return Ok(None); };
        if v["schema"].as_str()!=Some(crate::thread_evidence::SCHEMA) {
            bail!("unknown single-record evidence schema; regenerate check evidence");
        }
        if v["graph_fingerprint"].as_str()!=Some(crate::unzip::graph_fingerprint(g).as_str()) {
            bail!("single-record evidence does not match graph sequences, links and overlaps");
        }
        let index: BTreeMap<_,_>=g.names.iter().enumerate().map(|(i,n)|(n.as_str(),i)).collect();
        let parse=|s:&str| -> Result<Oriented> {
            let Some((name,sign))=s.len().checked_sub(1).map(|n|s.split_at(n)) else {bail!("empty thread label")};
            if sign!="+" && sign!="-" {bail!("invalid thread orientation")}
            Ok((*index.get(name).context("thread names unknown graph segment")?,sign=="+"))
        };
        let valid: BTreeSet<_>=g.links.iter().map(|&(a,b)|edge(a,b)).collect();
        let mut links=BTreeMap::new();
        for l in v["links"].as_array().context("thread evidence has no local links")? {
            let e=edge(parse(l["from"].as_str().context("missing link from")?)?,parse(l["to"].as_str().context("missing link to")?)?);
            let n=l["records"].as_u64().context("invalid thread link count")?;
            if !valid.contains(&e) || links.insert(e,n).is_some() {bail!("unknown or duplicate thread evidence link")}
        }
        let mut paths=Vec::new(); let mut seen=BTreeSet::new(); let mut total=0u64;
        for p in v["paths"].as_array().context("thread evidence has no paths")? {
            let w=p["path"].as_str().context("missing thread path")?.split_whitespace().map(parse).collect::<Result<Vec<_>>>()?;
            let n=p["reads"].as_u64().filter(|&n|n>0).context("invalid thread record count")?;
            if w.len()<3 || w.windows(2).any(|x|!valid.contains(&edge(x[0],x[1]))) {bail!("thread path does not walk the graph")}
            let rc:Vec<_>=w.iter().rev().map(|&x|flip(x)).collect();
            let key=w.clone().min(rc);
            if !seen.insert(key) {bail!("duplicate canonical record thread")}
            // Two complete repeat visits can concern the same repeat copy label. End
            // nodes are only partial anchors and must not manufacture joint phasing.
            let joint=w[1..w.len()-1].iter().filter(|o|repeats[o.0]).count()>=2;
            total=total.checked_add(n).context("thread counts overflow")?;
            paths.push((w,n,joint));
        }
        if Some(total)!=v["accepted_records"].as_u64() {bail!("single-record thread totals disagree")}
        Ok(Some(Self{paths,links,min_reads:min_reads.max(1),index:OnceLock::new(),shallow:BTreeSet::new()}))
    }

    /// The single-record threads that count (at least `min_reads` records each): the walk one
    /// read takes through three or more segments, its records, and whether it passes two
    /// repeats or more. For a caller that weighs covers it builds itself (`linearize::prior_cover`)
    /// as `score` weighs the ones it is given.
    pub(crate) fn threads(&self) -> impl Iterator<Item = (&[Oriented], u64, bool)> + '_ {
        self.paths.iter().filter(move |(_, n, _)| *n >= self.min_reads).map(|(w, n, joint)| (w.as_slice(), *n, *joint))
    }

    pub fn for_anchors(&self, anchors: &[usize], repeats: &[bool]) -> Self {
        let belongs:BTreeSet<_>=anchors.iter().copied().collect();
        let mut nodes=belongs.clone();
        let mut adjacency:BTreeMap<usize,Vec<usize>>=BTreeMap::new();
        for &(a,b) in self.links.keys(){adjacency.entry(a.0).or_default().push(b.0);adjacency.entry(b.0).or_default().push(a.0);}
        let mut queue:Vec<_>=belongs.iter().copied().collect();
        while let Some(a)=queue.pop(){
            for &b in adjacency.get(&a).into_iter().flatten(){
                if (repeats[b] || belongs.contains(&b)) && nodes.insert(b){queue.push(b);}
            }
        }
        Self {paths:self.paths.iter().filter(|(w,_,_)|
            w.iter().any(|o|!repeats[o.0] && belongs.contains(&o.0))).cloned().collect(),
            links:self.links.iter().filter(|((a,b),_)|nodes.contains(&a.0)&&nodes.contains(&b.0)).map(|(&e,&n)|(e,n)).collect(),min_reads:self.min_reads,index:OnceLock::new(),shallow:BTreeSet::new()}
    }

    /// Marks the component's shallow anchors. A thread or adjacency through one describes a
    /// low-frequency configuration: `score` counts it apart from the backbone the representative
    /// is ranked on. Without this a short side segment readable end to end (Gnaphalium
    /// uliginosum: 1,606 bp at 4.9x beside 30-125 kb backbone segments at 95x) holds the only
    /// thread records of its graph, and ten reads through it outrank the circle the backbone's
    /// hundreds of reads support.
    pub fn with_shallow(mut self, shallow: impl IntoIterator<Item = usize>) -> Self {
        self.shallow = shallow.into_iter().collect();
        self
    }

    /// Moves what passes a shallow anchor from the backbone counts to the low-frequency ones.
    fn split_shallow(&self, fit: &mut ReadFit) {
        if self.shallow.is_empty() {
            return;
        }
        let low = |w: &[Oriented]| w.iter().any(|o| self.shallow.contains(&o.0));
        let matched: BTreeSet<usize> = fit.matched_paths.iter().copied().collect();
        for (i, (w, n, joint)) in self.paths.iter().enumerate() {
            if !low(w) {
                continue;
            }
            if matched.contains(&i) {
                fit.thread_records_explained -= n;
                if *joint {
                    fit.joint_records_explained -= n;
                }
                fit.low_frequency_thread_records_explained += n;
            } else if !self.walk_matched(i, fit) {
                fit.unexplained_thread_records -= n;
                fit.low_frequency_unexplained_thread_records += n;
            }
        }
        let used: BTreeSet<usize> = fit.matched_adjacencies.iter().copied().collect();
        for (i, (&(a, b), &n)) in self.links.iter().enumerate() {
            if n < self.min_reads || !(self.shallow.contains(&a.0) || self.shallow.contains(&b.0)) {
                continue;
            }
            if used.contains(&i) {
                fit.adjacency_record_occurrences_explained -= n;
                fit.low_frequency_adjacency_record_occurrences_explained += n;
            } else {
                fit.unexplained_adjacency_record_occurrences -= n;
                fit.low_frequency_unexplained_adjacency_record_occurrences += n;
            }
        }
    }

    /// A record below `min_reads` the cover holds: matched, but neither explained nor unexplained.
    fn walk_matched(&self, i: usize, fit: &ReadFit) -> bool {
        self.paths[i].1 < self.min_reads && fit.low_support_matched.contains(&i)
    }

    pub(crate) fn thread_ends(&self, anchors: &[usize], optional: &[bool]) -> ThreadEnds {
        let mut index = ThreadEnds { paths: Vec::new(), positions: BTreeMap::new() };
        if !anchors.iter().any(|&a| optional[a]) {
            return index;
        }
        let required: BTreeSet<_> = anchors.iter().copied().filter(|&a| !optional[a]).collect();
        let mut oriented: Vec<_> = self.paths.iter().filter(|(_, n, _)| *n >= self.min_reads)
            .flat_map(|(walk, _, _)| [walk.clone(), walk.iter().rev().map(|&node| flip(node)).collect()])
            .collect();
        oriented.sort_unstable();
        oriented.dedup();
        for path in oriented {
            let id = index.paths.len();
            let mut indexed = false;
            for (i, &anchor) in path[..path.len() - 1].iter().enumerate() {
                if required.contains(&anchor.0) {
                    let previous = i.checked_sub(1).map(|j| path[j]);
                    index.positions.entry((anchor, previous)).or_default().push((id, i));
                    indexed = true;
                }
            }
            if indexed {
                index.paths.push(path);
            }
        }
        index
    }

    /// A minimal explanatory family is a representation of observed paths, not a count
    /// or identification of physical isoforms. Exact cardinality search is bounded.
    pub fn path_cover(&self, fits: &[&ReadFit], mut budget: u64) -> ReadPathCover {
        let offset=self.paths.len();
        let mut eligible:BTreeSet<_>=self.paths.iter().enumerate().filter(|(_,(_,n,_))|*n>=self.min_reads).map(|(i,_)|i).collect();
        eligible.extend(self.links.values().enumerate().filter(|(_,n)|**n>=self.min_reads).map(|(i,_)|offset+i));
        // Local links constrain representation but do not establish a repeat pairing.
        let matched:Vec<BTreeSet<usize>>=fits.iter().map(|f|f.matched_paths.iter().copied()
            .chain(f.matched_adjacencies.iter().map(|&i|offset+i)).filter(|i|eligible.contains(i)).collect()).collect();
        let target:BTreeSet<_>=matched.iter().flat_map(|f|f.iter().copied()).collect();
        let (remaining,mut selected,mut exhausted,algorithm,prep_limit,prep_work)=
            greedy_family(&matched,&target,&mut budget);
        let mut proven=target.is_empty();
        if !target.is_empty() && remaining.is_empty() && target.len()<=64 && !exhausted {
            let bit:BTreeMap<_,_>=target.iter().enumerate().map(|(i,&j)|(j,i)).collect();
            let masks:Vec<u64>=matched.iter().map(|f|f.iter().filter_map(|j|bit.get(j)).fold(0u64,|mask,i|mask|(1u64<<i))).collect();
            let all=masks.iter().fold(0,|a,m|a|m);
            (selected,proven)=exact_cover(&masks,all,selected,&mut budget);
            exhausted=!proven;
        }
        selected.sort_unstable();
        let mut equivalent=selected.clone();let mut families=0;let mut envelope_complete=false;
        if proven && target.len()<=64 {
            let bit:BTreeMap<_,_>=target.iter().enumerate().map(|(i,&j)|(j,i)).collect();
            let masks:Vec<u64>=matched.iter().map(|f|f.iter().filter_map(|j|bit.get(j)).fold(0u64,|mask,i|mask|(1u64<<i))).collect();
            let all=masks.iter().fold(0,|a,m|a|m);
            let (members,n,complete)=cover_envelope(&masks,all,selected.len(),&mut budget);
            equivalent.extend(members);equivalent.sort_unstable();equivalent.dedup();
            families=n;envelope_complete=complete;
        }
        let represented:BTreeSet<_>=selected.iter().flat_map(|&i|matched[i].iter().copied()).collect();
        let count=|indices:&BTreeSet<usize>|indices.iter().filter(|&&i|i<offset).map(|&i|self.paths[i].1).sum::<u64>();
        let local=|indices:&BTreeSet<usize>|indices.iter().filter(|&&i|i>=offset).count();
        ReadPathCover {scope:"minimum family representing supported record paths and local adjacencies within enumerated candidates; not physical isoform count or abundance",
            candidate_indices:selected,supported_thread_records:count(&eligible),represented_thread_records:count(&represented),
            unrepresentable_thread_records:count(&eligible)-count(&target),
            low_support_thread_records:self.paths.iter().filter(|(_,n,_)|*n<self.min_reads).map(|(_,n,_)|*n).sum(),
            supported_local_adjacencies:local(&eligible),represented_local_adjacencies:local(&represented),
            unrepresentable_local_adjacencies:local(&eligible)-local(&target),
            minimum_family_size_proven:proven,budget_exhausted:exhausted,
            greedy_algorithm:algorithm,greedy_preparation_limit:prep_limit,
            greedy_preparation_estimated_work:prep_work,
            greedy_preparation_work:if algorithm=="bitset" {prep_work} else {0},
            equivalent_candidate_indices:equivalent,equivalent_minimum_families:families,equivalent_families_complete:envelope_complete}
    }

    /// None means budget exhausted: callers must discard ALL partial new-model ranks.
    pub fn score(&self, walks: &[Vec<Oriented>], circular: &[bool], budget: &mut u64) -> Option<ReadFit> {
        let mut fit=ReadFit::default();
        let mut used=BTreeSet::new();
        for (path,&closed) in walks.iter().zip(circular) {
            if !spend(budget,path.len()) {return None;}
            for pair in path.windows(2) {used.insert(edge(pair[0],pair[1]));}
            if closed && !path.is_empty() {used.insert(edge(*path.last().unwrap(),path[0]));}
        }
        for &e in &used {
            let n=self.links.get(&e).copied().unwrap_or(0);
            if n==0 {fit.unobserved_junctions+=1;}
            else if n<self.min_reads {fit.weak_junctions+=1;}
            else {fit.adjacency_record_occurrences_explained+=n;}
        }
        let canonical_triple=|t:[Oriented;3]|t.min([flip(t[2]),flip(t[1]),flip(t[0])]);
        if self.index.get().is_none() {
            let cost=self.links.len()+self.paths.iter().map(|(w,_,_)|w.len()).sum::<usize>();
            if !spend(budget,cost) { return None; }
        }
        let index=self.index.get_or_init(|| {
            let mut successors:BTreeMap<Oriented,BTreeSet<Oriented>>=BTreeMap::new();
            let mut supported=BTreeMap::new(); let mut total=0u64;
            for (i,(&(a,b),&n)) in self.links.iter().enumerate() {
                if n<self.min_reads {continue;}
                successors.entry(a).or_default().insert(b);
                successors.entry(flip(b)).or_default().insert(flip(a));
                supported.insert(edge(a,b),(i,n)); total+=n;
            }
            let mut pairings:BTreeMap<[Oriented;3],u64>=BTreeMap::new();
            for (w,n,_) in &self.paths {
                let distinct:BTreeSet<_>=w.windows(3).map(|t|canonical_triple([t[0],t[1],t[2]])).collect();
                for t in distinct {*pairings.entry(t).or_default()+=n;}
            }
            ScoreIndex{successors,pairings,supported,total}
        });
        fit.unexplained_adjacency_record_occurrences=index.total;
        for e in &used {
            if !spend(budget,1) {return None;}
            if let Some(&(i,n))=index.supported.get(e) {
                fit.matched_adjacencies.push(i);fit.unexplained_adjacency_record_occurrences-=n;
            }
        }
        fit.matched_adjacencies.sort_unstable();
        let successors=&index.successors; let pairings=&index.pairings;
        let mut unresolved=BTreeSet::new();
        for (p,&closed) in walks.iter().zip(circular) {
            let starts=if closed {p.len()}else{p.len().saturating_sub(2)};
            for i in 0..starts {
                if !spend(budget,1){return None;}
                let t=[p[i],p[(i+1)%p.len()],p[(i+2)%p.len()]];
                if successors.get(&t[1]).map_or(0,BTreeSet::len)>1
                    && successors.get(&flip(t[1])).map_or(0,BTreeSet::len)>1
                    && pairings.get(&canonical_triple(t)).copied().unwrap_or(0)<self.min_reads {
                    unresolved.insert(canonical_triple(t));
                }
            }
        }
        fit.unphased_branch_visits=unresolved.len();
        let mut starts=Vec::new();
        for p in walks {
            if !spend(budget,p.len()) {return None;}
            let mut pos:BTreeMap<Oriented,Vec<usize>>=BTreeMap::new();
            for (i,&o) in p.iter().enumerate() {pos.entry(o).or_default().push(i);}
            starts.push(pos);
        }
        for (index,(w,n,joint)) in self.paths.iter().enumerate() {
            let mut matched=false;
            for ((p,&c),positions) in walks.iter().zip(circular).zip(&starts) {
                if contains_indexed(p,c,w,positions,budget)? {matched=true;break;}
            }
            if !matched {fit.unexplained_thread_records+=n;}
            else if *n>=self.min_reads {
                fit.matched_paths.push(index);
                fit.thread_records_explained+=n;
                if *joint {fit.joint_records_explained+=n;}
            }
            else {fit.low_support_matched.push(index);}
        }
        self.split_shallow(&mut fit);
        Some(fit)
    }
    #[cfg(test)]
    fn score_oracle(&self, walks: &[Vec<Oriented>], circular: &[bool], budget: &mut u64) -> Option<ReadFit> {
        let mut fit=ReadFit::default();
        let mut used=BTreeSet::new();
        for (path,&closed) in walks.iter().zip(circular) {
            if !spend(budget,path.len()) {return None;}
            for pair in path.windows(2) {used.insert(edge(pair[0],pair[1]));}
            if closed && !path.is_empty() {used.insert(edge(*path.last().unwrap(),path[0]));}
        }
        for &e in &used {
            let n=self.links.get(&e).copied().unwrap_or(0);
            if n==0 {fit.unobserved_junctions+=1;}
            else if n<self.min_reads {fit.weak_junctions+=1;}
            else {fit.adjacency_record_occurrences_explained+=n;}
        }
        let mut successors:BTreeMap<Oriented,BTreeSet<Oriented>>=BTreeMap::new();
        for (index,(&(a,b),&n)) in self.links.iter().enumerate() {
            if !spend(budget,1){return None;}
            if n<self.min_reads {continue;}
            successors.entry(a).or_default().insert(b);
            successors.entry(flip(b)).or_default().insert(flip(a));
            if used.contains(&edge(a,b)){fit.matched_adjacencies.push(index);}
            else{fit.unexplained_adjacency_record_occurrences+=n;}
        }
        let canonical_triple=|t:[Oriented;3]|t.min([flip(t[2]),flip(t[1]),flip(t[0])]);
        let mut pairings:BTreeMap<[Oriented;3],u64>=BTreeMap::new();
        for (w,n,_) in &self.paths {
            if !spend(budget,w.len()){return None;}
            let distinct:BTreeSet<_>=w.windows(3).map(|t|canonical_triple([t[0],t[1],t[2]])).collect();
            for t in distinct {*pairings.entry(t).or_default()+=n;}
        }
        let mut unresolved=BTreeSet::new();
        for (p,&closed) in walks.iter().zip(circular) {
            let starts=if closed {p.len()}else{p.len().saturating_sub(2)};
            for i in 0..starts {
                if !spend(budget,1){return None;}
                let t=[p[i],p[(i+1)%p.len()],p[(i+2)%p.len()]];
                if successors.get(&t[1]).map_or(0,BTreeSet::len)>1
                    && successors.get(&flip(t[1])).map_or(0,BTreeSet::len)>1
                    && pairings.get(&canonical_triple(t)).copied().unwrap_or(0)<self.min_reads {
                    unresolved.insert(canonical_triple(t));
                }
            }
        }
        fit.unphased_branch_visits=unresolved.len();
        for (index,(w,n,joint)) in self.paths.iter().enumerate() {
            let mut matched=false;
            for (p,&c) in walks.iter().zip(circular) {
                if contains(p,c,w,budget)? {matched=true;break;}
            }
            if !matched {fit.unexplained_thread_records+=n;}
            else if *n>=self.min_reads {
                fit.matched_paths.push(index);
                fit.thread_records_explained+=n;
                if *joint {fit.joint_records_explained+=n;}
            }
            else {fit.low_support_matched.push(index);}
        }
        self.split_shallow(&mut fit);
        Some(fit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn greedy_bitset_matches_ordered_set_oracle() {
        fn oracle(m:&[BTreeSet<usize>],t:&BTreeSet<usize>)->Vec<usize>{
            let mut rem=t.clone();let mut out=Vec::new();
            while !rem.is_empty(){let mut best=None;for (i,f) in m.iter().enumerate(){let n=f.intersection(&rem).count();if n>0&&best.map_or(true,|(_,b)|n>b){best=Some((i,n));}}
                let Some((i,_))=best else{break};out.push(i);for j in &m[i]{rem.remove(j);}}
            out
        }
        let mut state=42u64;
        for n in [0,1,64,65,72,129,257] {
            for _ in 0..100 {
                let mut m=Vec::new();
                for _ in 0..20 {let mut x=BTreeSet::new();for i in 0..n {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);if state>>60<3{x.insert(i);}}m.push(x);}
                if m.len()>2 {m[1]=m[0].clone();}
                let target=m.iter().flat_map(|x|x.iter().copied()).collect();let mut budget=10_000_000;
                let (remaining,selected,exhausted,algorithm,limit,work)=greedy_family(&m,&target,&mut budget);
                assert_eq!(algorithm,"bitset");assert!(work<=limit);assert!(!exhausted);assert!(remaining.is_empty());assert_eq!(selected,oracle(&m,&target));
            }
        }
    }
    #[test]
    fn dense_scan_budget_exhaustion_never_selects_a_partial_round() {
        let mut matched=vec![[0usize].into_iter().collect::<BTreeSet<_>>();99];
        matched.push([1usize].into_iter().collect());
        let target=matched.iter().flat_map(|m|m.iter().copied()).collect();
        let mut budget=205;
        let (remaining,selected,exhausted,algorithm,_,_)=greedy_family(&matched,&target,&mut budget);
        assert_eq!(algorithm,"bitset");assert!(exhausted);assert_eq!(selected,vec![0]);
        assert_eq!(remaining,[1usize].into_iter().collect());
    }
    #[test]
    fn greedy_budget_and_mask_allocation_fallback_are_bounded() {
        let m:Vec<BTreeSet<usize>>=vec![[0,1].into_iter().collect(),[1,2].into_iter().collect()];
        let target=m.iter().flat_map(|x|x.iter().copied()).collect();let mut budget=1;
        let (remaining,selected,exhausted,algorithm,_,_)=greedy_family(&m,&target,&mut budget);
        assert_eq!(algorithm,"set");assert!(exhausted);assert_eq!(remaining,target);assert!(selected.is_empty());
        // Sparse huge ID must fall back before allocating a multi-GiB lookup table.
        let m:Vec<BTreeSet<usize>>=vec![[0,1usize<<30].into_iter().collect()];
        let target=m.iter().flat_map(|x|x.iter().copied()).collect();let mut budget=100;
        let (remaining,selected,exhausted,algorithm,_,_)=greedy_family(&m,&target,&mut budget);
        assert_eq!(algorithm,"set");assert!(!exhausted);assert!(remaining.is_empty());assert_eq!(selected,vec![0]);
    }
    fn w(ns:&[usize])->Vec<Oriented>{ns.iter().map(|&n|(n,true)).collect()}
    #[test]
    fn records_through_a_shallow_side_segment_do_not_outrank_the_backbone_circle() {
        // backbone 0 -> 1 -> 2 -> 0 read by hundreds; a short side segment 3 (1 -> 3 -> 2) read
        // end to end by ten, the only thread records of the graph
        let links:BTreeMap<_,_>=[(edge((0,true),(1,true)),201),(edge((1,true),(2,true)),205),(edge((2,true),(0,true)),256),
            (edge((1,true),(3,true)),11),(edge((3,true),(2,true)),11)].into_iter().collect();
        let paths=vec![(w(&[1,3,2]),10,false)];
        let circle=(vec![w(&[0,1,2])],vec![true]);
        let side=(vec![w(&[0,1,3,2])],vec![false]);
        let plain=ReadModel{paths:paths.clone(),links:links.clone(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let mut b=1_000_000;
        let (c,s)=(plain.score(&circle.0,&circle.1,&mut b).unwrap(),plain.score(&side.0,&side.1,&mut b).unwrap());
        assert_eq!(s.order(&c),Ordering::Less,"without depth the ten records decide");
        let model=ReadModel{paths,links,min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()}.with_shallow([3]);
        let (c,s)=(model.score(&circle.0,&circle.1,&mut b).unwrap(),model.score(&side.0,&side.1,&mut b).unwrap());
        assert_eq!(c.order(&s),Ordering::Less,"{c:?} {s:?}");
        assert_eq!((c.adjacency_record_occurrences_explained,s.adjacency_record_occurrences_explained),(662,201));
        assert_eq!((c.low_frequency_unexplained_thread_records,s.low_frequency_thread_records_explained),(10,10));
        assert!(c.complete(),"{c:?}");
        // the side walk still represents its records in the witness family
        assert_eq!(s.matched_paths,vec![0]);
        let mut b2=1_000_000;
        let o=model.score_oracle(&side.0,&side.1,&mut b2).unwrap();
        assert_eq!(serde_json::to_value(&o).unwrap(),serde_json::to_value(&s).unwrap());
    }

    #[test]
    fn where_the_backbone_is_silent_the_shallow_records_still_decide() {
        // Lactarius pubescens (panel, HiFi): a linear mitochondrion u0 (51,938 bp, 204x) with a
        // terminal inverted repeat u1 (1,445 bp, 79x: read thinner at the ends) joined to both of
        // u0's ends; every link touches the shallow u1, so the backbone counts tie, and the walk
        // that keeps the repeat must not lose to the bare u0
        let links:BTreeMap<_,_>=[(edge((1,false),(0,true)),55),(edge((0,true),(1,true)),47)].into_iter().collect();
        let model=ReadModel{paths:vec![],links,min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()}.with_shallow([1]);
        let mut b=1_000_000;
        let bare=model.score(&[w(&[0])],&[false],&mut b).unwrap();
        let kept=model.score(&[vec![(1,false),(0,true)]],&[false],&mut b).unwrap();
        assert_eq!((bare.adjacency_record_occurrences_explained,kept.adjacency_record_occurrences_explained),(0,0));
        assert_eq!(kept.low_frequency_adjacency_record_occurrences_explained,55);
        assert_eq!(kept.order(&bare),Ordering::Less,"{kept:?} {bare:?}");
    }

    #[test]
    fn indexed_score_matches_exhaustive_oracle() {
        let model=ReadModel { paths:vec![(w(&[0,1,2]),5,true),(w(&[2,0,1,2,0]),3,true),(w(&[3,2,1]),1,false)], links:[(edge((0,true),(1,true)),6),(edge((1,true),(2,true)),4),(edge((2,true),(0,true)),1)].into_iter().collect(), min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new() };
        for paths in [vec![w(&[0,1,2])],vec![w(&[2,1,0]),w(&[0,1,2,0])],vec![w(&[0,1,2,0,1])]] {
            for closed in [false,true] {
                let flags=vec![closed;paths.len()]; let mut a=1_000_000;let mut b=1_000_000;
                let fast=model.score(&paths,&flags,&mut a).unwrap();let old=model.score_oracle(&paths,&flags,&mut b).unwrap();
                assert_eq!(serde_json::to_value(&fast).unwrap(),serde_json::to_value(&old).unwrap());
                assert_eq!(fast.matched_paths,old.matched_paths);assert_eq!(fast.matched_adjacencies,old.matched_adjacencies);
            }
        }
    }
    #[test]
    fn indexed_score_matches_oracle_across_random_small_covers() {
        let mut state=0x7139cafeu64;
        fn next(s:&mut u64)->u64 {*s=s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);*s}
        fn walk(s:&mut u64,len:usize)->Vec<Oriented> {(0..len).map(|_|{let x=next(s);((x%6) as usize,x&16!=0)}).collect()}
        for _ in 0..300 {
            let mut links=BTreeMap::new();
            for _ in 0..12 {let a=walk(&mut state,2);let n=1+next(&mut state)%5;links.insert(edge(a[0],a[1]),n);}
            let mut paths=Vec::new();
            for _ in 0..5 {let n=(next(&mut state)%8) as usize;let w=walk(&mut state,n);let count=1+next(&mut state)%7;let joint=next(&mut state)&1!=0;paths.push((w,count,joint));}
            let model=ReadModel{paths,links,min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
            let nwalks=(1+next(&mut state)%3) as usize;let mut walks=Vec::new();let mut circular=Vec::new();
            for _ in 0..nwalks {let n=(next(&mut state)%10) as usize;walks.push(walk(&mut state,n));circular.push(next(&mut state)&1!=0);}
            let mut a=1_000_000;let mut b=1_000_000;
            let fast=model.score(&walks,&circular,&mut a).unwrap();let slow=model.score_oracle(&walks,&circular,&mut b).unwrap();
            assert_eq!(serde_json::to_value(&fast).unwrap(),serde_json::to_value(&slow).unwrap());
            assert_eq!(fast.matched_paths,slow.matched_paths);assert_eq!(fast.matched_adjacencies,slow.matched_adjacencies);
            let mut short=0;assert!(model.score(&walks,&circular,&mut short).is_none() || walks.iter().all(Vec::is_empty));
        }
    }
    #[test]
    fn indexed_contains_matches_oracle_on_many_deterministic_paths() {
        let mut state=42u64;
        for _ in 0..500 {
            let mut next=||{state=state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);state};
            let n=(next()%8) as usize; let m=(next()%14) as usize;
            let p:Vec<Oriented>=(0..n).map(|_|{let x=next();((x%5) as usize, x&8!=0)}).collect();
            let q:Vec<Oriented>=(0..m).map(|_|{let x=next();((x%5) as usize, x&8!=0)}).collect();
            let mut idx:BTreeMap<Oriented,Vec<usize>>=BTreeMap::new();for (i,&o) in p.iter().enumerate(){idx.entry(o).or_default().push(i);}
            for closed in [false,true] {let mut a=100_000;let mut b=100_000;assert_eq!(contains(&p,closed,&q,&mut a),contains_indexed(&p,closed,&q,&idx,&mut b));}
        }
    }
    #[test]
    fn indexed_contains_matches_oracle_on_empty_repeats_and_long_wrapping_queries() {
        let paths=vec![vec![],w(&[0]),w(&[0,1,0]),w(&[0,1,2,0])];
        let queries=vec![vec![],w(&[0]),w(&[0,1,0,1,0]),w(&[2,0,1]),vec![(2,false),(1,false),(0,false)]];
        for p in &paths { let mut idx:BTreeMap<Oriented,Vec<usize>>=BTreeMap::new(); for (i,&v) in p.iter().enumerate(){idx.entry(v).or_default().push(i);}
            for q in &queries { for circular in [false,true] {let mut a=10000;let mut b=10000;
                assert_eq!(contains(p,circular,q,&mut a),contains_indexed(p,circular,q,&idx,&mut b));
            }}
        }
    }
    #[test]
    fn indexed_score_respects_empty_budget_and_caches_only_complete_index() {
        let model=ReadModel{paths:vec![(w(&[0,1,2]),1,false)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let mut b=0;assert!(model.score(&[w(&[0,1,2])],&[false],&mut b).is_none());assert!(model.index.get().is_none());
        let mut b=100;assert!(model.score(&[w(&[0,1,2])],&[false],&mut b).is_some());
        let mut b=0;assert!(model.score(&[w(&[0,1,2])],&[false],&mut b).is_none());
    }
    #[test]
    fn wrapping_requires_closed_path_and_works_on_both_strands() {
        let p=w(&[0,1,2]);let q=w(&[2,0,1]);let mut b=100;
        assert_eq!(contains(&p,false,&q,&mut b),Some(false));
        assert_eq!(contains(&p,true,&q,&mut b),Some(true));
        let rc:Vec<_>=q.iter().rev().map(|&o|flip(o)).collect();
        assert_eq!(contains(&p,true,&rc,&mut b),Some(true));
    }
    #[test]
    fn equal_local_marginals_do_not_substitute_for_joint_linkage() {
        let model=ReadModel{paths:vec![(w(&[0,1,2,3,4]),10,true),(w(&[5,1,2,3,6]),10,true)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let mut budget=10000;
        let yes=model.score(&[w(&[0,1,2,3,4]),w(&[5,1,2,3,6])],&[false,false],&mut budget).unwrap();
        let no=model.score(&[w(&[0,1,2,3,6]),w(&[5,1,2,3,4])],&[false,false],&mut budget).unwrap();
        assert_eq!((yes.joint_records_explained,no.joint_records_explained),(20,0));
        assert_eq!(yes.order(&no),Ordering::Less);
    }
    #[test]
    fn coexisting_configurations_are_not_forced_apart() {
        let model=ReadModel{paths:vec![(w(&[0,1,2]),10,true),(w(&[0,1,3]),10,true)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let mut budget=1000;
        let a=model.score(&[w(&[0,1,2])],&[false],&mut budget).unwrap();
        let b=model.score(&[w(&[0,1,3])],&[false],&mut budget).unwrap();
        assert_eq!(a.order(&b),Ordering::Equal);assert_eq!(a.unexplained_thread_records,10);assert!(!a.complete());
    }
    #[test]
    fn closure_has_no_bonus_without_observed_connection() {
        let model=ReadModel{paths:vec![],links:[(edge((0,true),(1,true)),10),(edge((1,true),(2,true)),10)].into_iter().collect(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let mut budget=1000;
        let open=model.score(&[w(&[0,1,2])],&[false],&mut budget).unwrap();
        let closed=model.score(&[w(&[0,1,2])],&[true],&mut budget).unwrap();
        assert_eq!(open.order(&closed),Ordering::Less);assert_eq!(closed.unobserved_junctions,1);
    }
    #[test]
    fn closing_evidence_supplies_an_actual_gain() {
        let links=[(edge((0,true),(1,true)),10),(edge((1,true),(2,true)),10),(edge((2,true),(0,true)),10)].into_iter().collect();
        let model=ReadModel{paths:vec![],links,min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};let mut b=1000;
        let open=model.score(&[w(&[0,1,2])],&[false],&mut b).unwrap();
        let closed=model.score(&[w(&[0,1,2])],&[true],&mut b).unwrap();
        assert_eq!(closed.order(&open),Ordering::Less);
    }
    #[test]
    fn local_edges_cannot_phase_a_long_branching_segment() {
        let links=[(edge((0,true),(1,true)),20),(edge((1,true),(0,true)),25),
            (edge((0,true),(2,true)),24),(edge((2,true),(0,true)),28)].into_iter().collect();
        let model=ReadModel{paths:vec![],links,min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};let mut b=10000;
        let a=model.score(&[w(&[0,1]),w(&[2])],&[true,false],&mut b).unwrap();
        let z=model.score(&[w(&[0,2]),w(&[1])],&[true,false],&mut b).unwrap();
        assert!(a.unphased_branch_visits>0 && a.unexplained_adjacency_record_occurrences>0);
        assert!(!a.complete());assert!(!z.complete());
        let family=model.path_cover(&[&a,&z],10000);
        assert_eq!(family.candidate_indices.len(),2);assert!(family.minimum_family_size_proven);
        assert_eq!((family.supported_local_adjacencies,family.represented_local_adjacencies),(4,4));
    }
    #[test]
    fn repeat_loops_do_not_recount_the_same_edge_or_record() {
        let model=ReadModel{paths:vec![(w(&[0,1,0]),10,false)],links:[(edge((0,true),(1,true)),10),(edge((1,true),(0,true)),10)].into_iter().collect(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let mut b=1000;
        let a=model.score(&[w(&[0,1,0])],&[false],&mut b).unwrap();
        let z=model.score(&[w(&[0,1,0,1,0])],&[false],&mut b).unwrap();
        assert_eq!(a.thread_records_explained,10);assert_eq!(a.order(&z),Ordering::Equal);
    }
    #[test]
    fn one_record_cannot_become_supported_joint_structure() {
        let model=ReadModel{paths:vec![(w(&[0,1,2]),1,true)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};let mut b=1000;
        let a=model.score(&[w(&[0,1,2])],&[false],&mut b).unwrap();
        assert_eq!((a.joint_records_explained,a.thread_records_explained),(0,0));
    }
    #[test]
    fn exhausted_budget_never_returns_a_partial_score() {
        let model=ReadModel{paths:vec![(w(&[0,1,2]),10,false)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};let mut b=1;
        assert!(model.score(&[w(&[0,1,2])],&[false],&mut b).is_none());
    }
    #[test]
    fn mismatched_graph_is_rejected_before_scoring() {
        let g=Graph{names:vec!["A".into()],seqs:vec![b"ACGT".to_vec()],links:vec![],overlaps:vec![]};
        let report=serde_json::json!({"thread_evidence":{"schema":crate::thread_evidence::SCHEMA,"graph_fingerprint":"wrong"}});
        assert!(ReadModel::load(&g,&report,&[false],2).err().unwrap().to_string().contains("does not match graph"));
    }
    #[test]
    fn another_components_records_are_not_unexplained_evidence() {
        let model=ReadModel{paths:vec![(w(&[0,1,2]),10,false),(w(&[3,4,5]),20,false)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let scoped=model.for_anchors(&[0,1,2],&[false;6]);let mut b=1000;
        let fit=scoped.score(&[w(&[0,1,2])],&[false],&mut b).unwrap();
        assert_eq!(fit.thread_records_explained,10);assert_eq!(fit.unexplained_thread_records,0);
    }
    #[test]
    fn explanatory_family_uses_exact_search_when_greedy_is_suboptimal() {
        let model=ReadModel{paths:(0..6).map(|i|(w(&[i]),10,false)).collect(),links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let f=|xs:&[usize]|ReadFit{matched_paths:xs.to_vec(),..ReadFit::default()};
        let fits=[f(&[0,1,2,3]),f(&[0,1,4]),f(&[2,3,5]),f(&[4]),f(&[5])];
        let cover=model.path_cover(&fits.iter().collect::<Vec<_>>(),10000);
        assert_eq!(cover.candidate_indices,vec![1,2]);assert!(cover.minimum_family_size_proven);
        assert_eq!(cover.represented_thread_records,60);
    }
    #[test]
    fn explanatory_family_preserves_unrepresentable_and_weak_records() {
        let model=ReadModel{paths:vec![(w(&[0]),10,false),(w(&[1]),5,false),(w(&[2]),1,false)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let fit=ReadFit{matched_paths:vec![0],..ReadFit::default()};let c=model.path_cover(&[&fit],1000);
        assert_eq!((c.supported_thread_records,c.represented_thread_records,c.unrepresentable_thread_records,c.low_support_thread_records),(15,10,5,1));
    }
    #[test]
    fn explanatory_family_budget_does_not_manufacture_optimality() {
        let model=ReadModel{paths:vec![(w(&[0]),10,false)],links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let fit=ReadFit{matched_paths:vec![0],..ReadFit::default()};let c=model.path_cover(&[&fit],0);
        assert!(c.budget_exhausted);assert!(!c.minimum_family_size_proven);assert_eq!(c.represented_thread_records,0);
    }
    #[test]
    fn equivalent_minimum_families_preserve_their_entire_ambiguity_envelope() {
        let model=ReadModel{paths:(0..4).map(|i|(w(&[i]),10,false)).collect(),links:BTreeMap::new(),min_reads:2,index:OnceLock::new(),shallow:BTreeSet::new()};
        let f=|xs:&[usize]|ReadFit{matched_paths:xs.to_vec(),..ReadFit::default()};
        let fits=[f(&[0,1]),f(&[2,3]),f(&[0,2]),f(&[1,3])];
        let cover=model.path_cover(&fits.iter().collect::<Vec<_>>(),10000);
        assert_eq!(cover.candidate_indices.len(),2);assert!(cover.minimum_family_size_proven);
        assert_eq!(cover.equivalent_candidate_indices,vec![0,1,2,3]);
        assert_eq!(cover.equivalent_minimum_families,2);assert!(cover.equivalent_families_complete);
    }
}
