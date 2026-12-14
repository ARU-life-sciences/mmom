//! For bench/spans (the spanning-read tier's step 5): how far from each
//! stretch its anchors lie, picked as `mmom ... --span` picks them (one
//! k-mer in [`EVERY`], at least [`GAP`] bases from the stretch, once in its
//! compartment, with few reads from copies elsewhere), and how far if an
//! anchor may be repeated up to [`REP`] times in its compartment.
//!
//! usage: anchors GENOME SITES.tsv DEPTHS WINDOW THREADS > OUT.tsv
//!   SITES.tsv  id, comp, seq, start, end (0-based, half-open), after a header line
//!   DEPTHS     each compartment's read depth, NAME=D[,NAME=D] (the nucleus's over all its copies)
//!   WINDOW     bases looked at on each side
//! OUT.tsv, one row per site and side:
//!   id side bases       bases looked at (not N, not past a linear sequence's end)
//!   sampled_1k          the anchors' kind of k-mer in the first 1 kb (mmom's window)
//!   single_1k rep_1k    of them, anchors once in the compartment / up to REP times
//!   single_d2 rep_d2    the distance of the second nearest anchor of each kind (-1: none)
//!   copies_1k           median copies in the compartment of the first 1 kb's sampled k-mers
//!   elsewhere_1k        share of them with too many reads from other compartments' copies
use std::collections::HashMap;
use std::io::{BufRead, Write};

const K: usize = 31;
const EVERY: u64 = 8;
const GAP: usize = 50;
const ANCHOR: usize = 1000;
const ELSEWHERE: f64 = 0.5;
const REP: u32 = 8;

fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// As src/spans.rs's `sampled`.
fn sampled(x: u128) -> bool {
    mix(x as u64 ^ ((x >> 64) as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)).is_multiple_of(EVERY)
}

/// As src/spans.rs's `kmer_at`: the canonical code of bases[s..s + K].
fn kmer_at(bases: &[u8], s: usize) -> Option<u128> {
    let w = bases.get(s..s + K)?;
    let (mut f, mut r) = (0u128, 0u128);
    for (i, &c) in w.iter().enumerate() {
        if c > 3 {
            return None;
        }
        f = (f << 2) | c as u128;
        r |= ((3 - c) as u128) << (2 * i);
    }
    Some(f.min(r))
}

fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// As src/reads.rs's `fetch_seq`: codes of [from, to), round the origin of a
/// circular sequence, 4 (N) past a linear one's ends.
fn fetch(genome: &mmat::Genome, circular: bool, seq: usize, from: i64, to: i64) -> Vec<u8> {
    let len = genome.seq_len(seq) as i64;
    let mut out = vec![4u8; (to - from).max(0) as usize];
    if len == 0 {
        return out;
    }
    let mut letters = Vec::new();
    let mut p = from;
    while p < to {
        let (q, n) = if circular {
            let q = p.rem_euclid(len);
            (q, (len - q).min(to - p))
        } else if p < 0 {
            p = 0.min(to);
            continue;
        } else if p >= len {
            break;
        } else {
            (p, (len - p).min(to - p))
        };
        letters.clear();
        genome.letters(seq, q as u64, (q + n) as u64, &mut letters);
        let o = (p - from) as usize;
        for (x, &b) in out[o..o + n as usize].iter_mut().zip(&letters) {
            *x = code(b);
        }
        p += n;
    }
    out
}

/// Each key's copies in each compartment (key i, compartment c at i * nc + c),
/// as src/reads.rs's `genome_counts`, origins of circular sequences included.
fn counts(comps: &mmom::Compartments, keys: &[u128], threads: usize) -> Vec<u32> {
    let nc = comps.list.len();
    let mut out = vec![0u32; keys.len() * nc];
    let list = mmkt::list::KmerList::from_kmers(K, keys.iter().map(|&x| (mmkt::Kmer::from_bits(x, K), 1u16))).expect("sorted keys");
    let counter = mmkt::Counter::new(K).expect("k").threads(threads);
    for (c, comp) in comps.list.iter().enumerate() {
        let mut held: Vec<Vec<u8>> = Vec::new();
        let mut bases = 0u64;
        let mut flush = |held: &mut Vec<Vec<u8>>| {
            if held.is_empty() {
                return;
            }
            let n = counter.count_set_seqs(mmkt::matrix::KmerSet::List(&list), held.iter()).expect("counts");
            for (i, n) in n.into_iter().enumerate() {
                out[i * nc + c] += n as u32;
            }
            held.clear();
        };
        for s in 0..comp.genome.len() {
            let len = comp.genome.seq_len(s);
            let mut p = 0;
            while p < len {
                let mut v = Vec::new();
                comp.genome.letters(s, p, (p + (1 << 26) + K as u64 - 1).min(len), &mut v);
                bases += v.len() as u64;
                held.push(v);
                p += 1 << 26;
            }
            if comp.circular[s] && len > 0 {
                let m = (K as u64 - 1).min(len);
                let mut v = Vec::new();
                comp.genome.letters(s, len - m, len, &mut v);
                comp.genome.letters(s, 0, m, &mut v);
                held.push(v);
            }
            if bases >= 1 << 28 {
                flush(&mut held);
                bases = 0;
            }
        }
        flush(&mut held);
    }
    out
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 6 {
        eprintln!("usage: anchors GENOME SITES.tsv DEPTHS WINDOW THREADS > OUT.tsv");
        std::process::exit(2);
    }
    let (window, threads): (usize, usize) = (a[4].parse().expect("WINDOW"), a[5].parse().expect("THREADS"));
    let comps = mmom::Compartments::read(&mmom::Inputs::new(&a[1]), threads).expect("the assembly");
    let nc = comps.list.len();
    let mut at: HashMap<(&str, &str), (usize, usize)> = HashMap::new();
    for (c, comp) in comps.list.iter().enumerate() {
        for s in 0..comp.genome.len() {
            at.insert((comp.name.as_str(), comp.genome.name(s)), (c, s));
        }
    }
    let depth: Vec<f64> = {
        let given: HashMap<&str, f64> = a[3].split(',').filter_map(|x| x.split_once('=')).map(|(n, d)| (n, d.parse().expect("a depth"))).collect();
        comps.list.iter().map(|c| *given.get(c.name.as_str()).unwrap_or(&0.0)).collect()
    };
    // sites: (id, compartment, sequence, start, end)
    let text = std::fs::read(&a[2]).expect("SITES.tsv");
    let mut sites: Vec<(String, usize, usize, i64, i64)> = Vec::new();
    for line in text.lines().skip(1) {
        let line = line.expect("a line");
        let f: Vec<&str> = line.split('\t').collect();
        let Some(&(c, s)) = at.get(&(f[1], f[2])) else {
            eprintln!("anchors: no {} sequence {}", f[1], f[2]);
            continue;
        };
        sites.push((f[0].to_string(), c, s, f[3].parse().expect("start"), f[4].parse().expect("end")));
    }
    // the sampled k-mers on each side: (code, site, side, distance from the stretch)
    let mut found: Vec<(u128, u32, u8, u32)> = Vec::new();
    let mut bases = vec![[0usize; 2]; sites.len()];
    for (i, &(_, c, s, start, end)) in sites.iter().enumerate() {
        let (g, circ) = (&comps.list[c].genome, comps.list[c].circular[s]);
        let w = window as i64;
        let left = fetch(g, circ, s, start - w, start);
        let right = fetch(g, circ, s, end, end + w);
        bases[i] = [left.iter().filter(|&&b| b < 4).count(), right.iter().filter(|&&b| b < 4).count()];
        for off in 0..=window - K {
            // left: the k-mer ends `window - off - K` bases before the stretch
            let d = window - off - K;
            if let Some(x) = kmer_at(&left, off).filter(|&x| d >= GAP && sampled(x)) {
                found.push((x, i as u32, 0, d as u32));
            }
            if let Some(x) = kmer_at(&right, off).filter(|&x| off >= GAP && sampled(x)) {
                found.push((x, i as u32, 1, off as u32));
            }
        }
    }
    let mut keys: Vec<u128> = found.iter().map(|x| x.0).collect();
    keys.sort_unstable();
    keys.dedup();
    eprintln!("anchors: {} sites, {} sampled k-mers, {} distinct", sites.len(), found.len(), keys.len());
    let n = counts(&comps, &keys, threads);
    // per site and side: (distance, copies in the compartment, reads from elsewhere)
    let mut per: Vec<[Vec<(u32, u32, f64)>; 2]> = vec![[Vec::new(), Vec::new()]; sites.len()];
    for &(x, i, side, d) in &found {
        let c = sites[i as usize].1;
        let j = keys.binary_search(&x).expect("a key");
        let row = &n[j * nc..(j + 1) * nc];
        let elsewhere: f64 = row.iter().enumerate().filter(|&(e, _)| e != c).map(|(e, &m)| m as f64 * depth[e]).sum();
        per[i as usize][side as usize].push((d, row[c], elsewhere));
    }
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    writeln!(out, "id\tside\tbases\tsampled_1k\tsingle_1k\trep_1k\tsingle_d2\trep_d2\tcopies_1k\telsewhere_1k").unwrap();
    for (i, (id, c, ..)) in sites.iter().enumerate() {
        let dc = depth[*c];
        for side in 0..2 {
            let v = &mut per[i][side];
            v.sort_by_key(|x| x.0);
            let single = |x: &(u32, u32, f64)| x.1 == 1 && x.2 <= ELSEWHERE * dc;
            let rep = |x: &(u32, u32, f64)| (1..=REP).contains(&x.1) && x.2 <= ELSEWHERE * x.1 as f64 * dc;
            let near: Vec<&(u32, u32, f64)> = v.iter().filter(|x| x.0 as usize + K <= ANCHOR).collect();
            let d2 = |f: &dyn Fn(&(u32, u32, f64)) -> bool| v.iter().filter(|x| f(x)).nth(1).map_or(-1, |x| x.0 as i64);
            let mut copies: Vec<u32> = near.iter().map(|x| x.1).collect();
            copies.sort_unstable();
            let median = copies.get(copies.len() / 2).map_or("-".to_string(), |x| x.to_string());
            let elsewhere = near.iter().filter(|x| x.2 > ELSEWHERE * x.1.max(1) as f64 * dc).count();
            writeln!(
                out,
                "{id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{median}\t{}",
                ["left", "right"][side],
                bases[i][side],
                near.len(),
                near.iter().filter(|x| single(x)).count(),
                near.iter().filter(|x| rep(x)).count(),
                d2(&single),
                d2(&rep),
                if near.is_empty() { "-".to_string() } else { format!("{:.2}", elsewhere as f64 / near.len() as f64) },
            )
            .unwrap();
        }
    }
}
