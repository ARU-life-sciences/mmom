//! Reads across stretches whose flanks are repeated (the spanning-read tier's step 5). A genome is
//! built by hand with each case at a known place, and reads made of it: two nuclear haplotypes at
//! 25 each, the organelles at 60. Scanned with `--span`, each stretch must be anchored as its
//! flanks allow and called as its copies are:
//! - a NUMT inside a 14 kb duplication, both copies holding it: `copies`, 2/2, on all four
//!   haplotypes of the two copies;
//! - a NUMT in one copy of a duplication, the other copy without it: `copies`, 1/2, on both
//!   haplotypes of the copy holding it (half the reads lack it, as the assembly does);
//! - a NUMT in both copies of a duplication, one haplotype of one copy without it: `copies`, 2/2,
//!   on 3 of 4;
//! - a NUMT beside a 2.5 kb repeat in 12 copies: single-copy anchors past the repeat, `far`;
//! - a NUMT whose left flank is duplicated, its right flank not: `repeated`, one place;
//! - a NUPT copied from the middle of the plastid's 12 kb inverted repeat: its plastid stretch
//!   `copies`, 2/2 (the two copies of the repeat), on all copies;
//! - a NUMT on one haplotype, its left flank the repeat twice but for the 80 bases beside it,
//!   where the haplotype without it differs by a base: every anchor of those 80 bases shares that
//!   base, and the reads of that haplotype would lose them all and leave only those holding the
//!   NUMT (on all haplotypes, as anchored before); the single-copy anchors across the two repeat
//!   copies' join, 2.5 kb out, are kept, `far`, on 1 of 2.

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// xorshift64*, seeded: the same genome every run.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4) as usize]).collect()
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

type Row = HashMap<String, String>;

fn rows(path: &Path) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines.map(|l| head.iter().map(|h| h.to_string()).zip(l.split('\t').map(String::from)).collect()).collect()
}

/// A nuclear sequence built piece by piece, recording where named pieces land.
struct Chrom {
    seq: Vec<u8>,
    at: Vec<(&'static str, usize)>,
}

impl Chrom {
    fn add(&mut self, s: &[u8]) -> &mut Self {
        self.seq.extend_from_slice(s);
        self
    }
    fn mark(&mut self, name: &'static str, s: &[u8]) -> &mut Self {
        self.at.push((name, self.seq.len()));
        self.add(s)
    }
}

/// Where a planted stretch starts: (name, compartment, sequence, start).
type Planted = (&'static str, &'static str, &'static str, usize);

/// The genome (genome.fa, the assembly) and reads (reads.fa), made once, in the directory returned;
/// and where each planted stretch starts.
fn data() -> &'static (PathBuf, Vec<Planted>) {
    static DATA: std::sync::OnceLock<(PathBuf, Vec<Planted>)> = std::sync::OnceLock::new();
    DATA.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("copies");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        let mut r = Rng(0x0005_C0F1_2026);
        let mt = r.seq(60_000);
        // the plastid: LSC, IRa, SSC, IRb (IRa reverse-complemented)
        let (lsc, ira, ssc) = (r.seq(20_000), r.seq(12_000), r.seq(8_000));
        let pt: Vec<u8> = [lsc.clone(), ira.clone(), ssc, revcomp(&ira)].concat();
        let (n1, n2, n3, n4, n5, n6) = (&mt[5_000..6_200], &mt[20_000..21_000], &mt[35_000..36_000], &mt[45_000..46_000], &mt[52_000..53_000], &mt[10_000..10_800]);
        let p1 = &pt[25_500..26_500];
        let t = r.seq(2_500);
        let (d1, d2, e1, e2, f1, f2, g1) = (r.seq(6_500), r.seq(6_500), r.seq(6_500), r.seq(6_500), r.seq(6_500), r.seq(6_500), r.seq(6_500));
        let mut fill = |n: usize| r.seq(n);
        let mut c1 = Chrom { seq: Vec::new(), at: Vec::new() };
        c1.add(&fill(30_000)).add(&d1).mark("n1", n1).add(&d2).add(&fill(20_000));
        c1.add(&e1).mark("n2", n2).add(&e2).add(&fill(20_000));
        c1.add(&t).mark("n3", n3).add(&fill(20_000));
        c1.add(&f1).mark("n4", n4).add(&f2).add(&fill(20_000));
        c1.add(&g1).mark("n5", n5).add(&fill(20_000));
        for _ in 0..5 {
            c1.add(&t).add(&fill(5_000));
        }
        c1.add(&fill(20_000));
        // chr2 as assembled, and as the second haplotype has it (the second copy of n4's
        // duplication without it)
        let mut c2 = Chrom { seq: Vec::new(), at: Vec::new() };
        let mut c2b = Vec::new();
        let tail: Vec<Vec<u8>> = (0..10).map(|_| fill(20_000)).collect();
        c2.add(&tail[0]).add(&d1).mark("n1b", n1).add(&d2).add(&tail[1]);
        c2.add(&e1).add(&e2).add(&tail[2]);
        let before_f = c2.seq.len();
        c2.add(&f1).mark("n4b", n4).add(&f2).add(&tail[3]);
        c2b.extend_from_slice(&c2.seq[..before_f]);
        c2b.extend_from_slice(&[f1.clone(), f2.clone(), tail[3].clone()].concat());
        let rest_from = c2.seq.len();
        c2.add(&g1).add(&tail[4]).mark("p1", p1).add(&tail[5]);
        for i in 0..6 {
            c2.add(&t).add(&tail[6 + i % 4][..5_000]);
        }
        c2.add(&tail[9]);
        c2b.extend_from_slice(&c2.seq[rest_from..]);
        // n6 on the assembled haplotype only, beside 80 single-copy bases after the repeat twice;
        // the other haplotype's first of those bases its own
        let (u, past) = (fill(80), fill(20_000));
        c2.add(&t).add(&t).add(&u).mark("n6", n6).add(&past);
        let mut ub = u.clone();
        ub[0] = if ub[0] == b'A' { b'C' } else { b'A' };
        c2b.extend_from_slice(&[t.clone(), t.clone(), ub, past].concat());
        let mut fa = Vec::new();
        for (name, desc, s) in [("chr1", "", &c1.seq), ("chr2", "", &c2.seq), ("mt", " organelle: mitochondrion", &mt), ("pt", " organelle: plastid:chloroplast", &pt)] {
            fa.extend_from_slice(format!(">{name}{desc}\n").as_bytes());
            for line in s.chunks(80) {
                fa.extend_from_slice(line);
                fa.push(b'\n');
            }
        }
        fs::write(base.join("genome.fa"), fa).unwrap();
        // reads of 8-14 kb, either strand: each nuclear haplotype at 25, the organelles at 60
        let mut reads = Vec::new();
        let mut n = 0;
        for (s, depth, circular) in [(&c1.seq, 25, false), (&c1.seq, 25, false), (&c2.seq, 25, false), (&c2b, 25, false), (&mt, 60, true), (&pt, 60, true)] {
            let len = s.len();
            for _ in 0..len * depth / 11_000 {
                let l = 8_000 + r.below(6_001) as usize;
                let read: Vec<u8> = if circular {
                    let from = r.below(len as u64) as usize;
                    (0..l).map(|i| s[(from + i) % len]).collect()
                } else {
                    let from = r.below((len - l) as u64) as usize;
                    s[from..from + l].to_vec()
                };
                let read = if r.below(2) == 0 { read } else { revcomp(&read) };
                reads.extend_from_slice(format!(">r{n}\n").as_bytes());
                reads.extend_from_slice(&read);
                reads.push(b'\n');
                n += 1;
            }
        }
        fs::write(base.join("reads.fa"), reads).unwrap();
        let mut at: Vec<Planted> = Vec::new();
        at.extend(c1.at.iter().map(|&(x, p)| (x, "nuclear", "chr1", p)));
        at.extend(c2.at.iter().map(|&(x, p)| (x, "nuclear", "chr2", p)));
        at.push(("p1_plastid", "plastid", "pt", 25_500));
        (base, at)
    })
}

fn scan() -> &'static Vec<Row> {
    static ROWS: std::sync::OnceLock<Vec<Row>> = std::sync::OnceLock::new();
    ROWS.get_or_init(|| {
        let (base, _) = data();
        let out = base.join("scan");
        let _ = fs::remove_dir_all(&out);
        let o = Command::new(env!("CARGO_BIN_EXE_mmom"))
            .current_dir(base)
            .args(["scan", "genome.fa", "--reads", "reads.fa", "--span", "--no-provenance", "-o", out.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        rows(&out.join("spans.tsv"))
    })
}

/// The stretch of a planted piece: its row in spans.tsv (a start within 20 bases of the plant's;
/// the plastid's also at the other copy of the inverted repeat).
fn stretch(name: &str) -> &'static Row {
    let (_, at) = data();
    let &(_, comp, seq, start) = at.iter().find(|x| x.0 == name).unwrap();
    let starts = if comp == "plastid" { vec![start, 52_000 - start - 1_000] } else { vec![start] };
    scan()
        .iter()
        .find(|r| r["comp"] == comp && r["seq"] == seq && starts.iter().any(|&s| r["start"].parse::<usize>().unwrap().abs_diff(s) <= 20))
        .unwrap_or_else(|| panic!("no stretch for {name} at {comp} {seq} {starts:?}"))
}

fn says(name: &str) -> [&'static str; 4] {
    let r = stretch(name);
    [r["anchoring"].as_str(), r["copies"].as_str(), r["call"].as_str(), r["haplotypes"].as_str()]
}

#[test]
fn a_duplication_holding_the_insert_in_both_copies_is_read_as_two_copies() {
    for n in ["n1", "n1b"] {
        assert_eq!(says(n), ["copies", "2/2", "all_haplotypes", "4/4"], "{n}: {:?}", stretch(n));
    }
}

#[test]
fn a_duplication_holding_it_in_one_copy_is_read_as_the_assembly_has_it() {
    assert_eq!(says("n2"), ["copies", "1/2", "all_haplotypes", "2/4"], "{:?}", stretch("n2"));
}

#[test]
fn one_haplotype_of_one_copy_without_it_is_three_of_four() {
    for n in ["n4", "n4b"] {
        assert_eq!(says(n), ["copies", "2/2", "some_haplotypes", "3/4"], "{n}: {:?}", stretch(n));
    }
}

#[test]
fn single_copy_anchors_past_a_repeat_and_a_repeated_flank_beside_a_single_one() {
    assert_eq!(says("n3"), ["far", "1/1", "all_haplotypes", "2/2"], "{:?}", stretch("n3"));
    assert_eq!(says("n5"), ["repeated", "1/1", "all_haplotypes", "2/2"], "{:?}", stretch("n5"));
}

#[test]
fn anchors_one_difference_takes_from_a_haplotype_are_looked_for_farther() {
    assert_eq!(says("n6"), ["far", "1/1", "some_haplotypes", "1/2"], "{:?}", stretch("n6"));
}

#[test]
fn a_stretch_in_the_inverted_repeat_is_read_on_both_its_copies() {
    let [anchoring, copies, call, _] = says("p1_plastid");
    assert_eq!([anchoring, copies, call], ["copies", "2/2", "all_copies"], "{:?}", stretch("p1_plastid"));
    // the NUPT itself has single-copy flanks
    assert_eq!(says("p1")[..3], ["near", "1/1", "all_haplotypes"], "{:?}", stretch("p1"));
}
