//! Planted events in a synthetic genome: random chromosomes, a random mitogenome and plastome,
//! and copies of organelle stretches put in at known places with 1% substitutions. mmom must
//! find each as one event, at the right places on both sides, and give the same tables at any
//! thread count.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use mmom::{Inputs, Options};

/// xorshift64*, seeded: the same genome every run.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect()
    }
    /// A copy with about `per_mille` substitutions per 1,000 bases.
    fn mutate(&mut self, s: &[u8], per_mille: u64) -> Vec<u8> {
        s.iter()
            .map(|&b| {
                if self.next() % 1000 < per_mille {
                    let others: Vec<u8> = b"ACGT".iter().copied().filter(|&c| c != b).collect();
                    others[(self.next() % 3) as usize]
                } else {
                    b
                }
            })
            .collect()
    }
}

fn rc(s: &[u8]) -> Vec<u8> {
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

fn fasta(records: &[(&str, &[u8])]) -> String {
    let mut out = String::new();
    for (head, s) in records {
        out.push('>');
        out.push_str(head);
        out.push('\n');
        for line in s.chunks(80) {
            out.push_str(std::str::from_utf8(line).unwrap());
            out.push('\n');
        }
    }
    out
}

/// The planted genome, written once per test binary. Truth (0-based, half-open):
/// - mito (21,500 bp) holds plastid 3,000..4,500 at 15,000..16,500 (an MTPT);
/// - chr1 60,000..64,000 = mito 5,000..9,000 (+); chr1 114,000..116,000 = plastid 8,000..10,000 (+);
/// - chr2 50,000..51,500 = mito 12,000..13,500 (+), then 51,500..52,700 = mito 1,000..2,200 (-): a mosaic;
/// - chr3 40,000..41,800 = mito 20,500..21,500 then 0..800 (+): over the mitogenome's origin.
fn genome() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(write_genome).clone()
}

fn write_genome() -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted");
    let path = dir.join("genome.fa");
    let mut r = Rng(0x9E37_79B9_7F4A_7C15);
    let plastid = r.seq(15_000);
    let mut mito = r.seq(15_000);
    mito.extend_from_slice(&plastid[3000..4500]);
    mito.extend(r.seq(5_000));
    assert_eq!(mito.len(), 21_500);
    let mut chr1 = r.seq(60_000);
    chr1.extend(r.mutate(&mito[5000..9000], 10));
    chr1.extend(r.seq(50_000));
    chr1.extend(r.mutate(&plastid[8000..10000], 10));
    chr1.extend(r.seq(30_000));
    let mut chr2 = r.seq(50_000);
    chr2.extend(r.mutate(&mito[12000..13500], 10));
    chr2.extend(r.mutate(&rc(&mito[1000..2200]), 10));
    chr2.extend(r.seq(50_000));
    let mut chr3 = r.seq(40_000);
    let mut over = mito[20500..21500].to_vec();
    over.extend_from_slice(&mito[0..800]);
    chr3.extend(r.mutate(&over, 10));
    chr3.extend(r.seq(40_000));
    let text = fasta(&[
        ("chr1 Synthetic genome assembly, chromosome: 1", &chr1),
        ("chr2 Synthetic genome assembly, chromosome: 2", &chr2),
        ("mt Synthetic genome assembly, organelle: mitochondrion", &mito),
        ("chr3 Synthetic genome assembly, chromosome: 3", &chr3),
        ("pt Synthetic genome assembly, organelle: plastid:chloroplast", &plastid),
    ]);
    fs::create_dir_all(&dir).unwrap();
    fs::write(&path, text).unwrap();
    path
}

fn near(got: u64, want: u64) -> bool {
    got.abs_diff(want) <= 25
}

#[test]
fn planted_events_found() {
    let path = genome();
    let run = mmom::scan(&Inputs::new(&path), &Options::default()).unwrap();
    let c = &run.compartments;
    let names: Vec<&str> = c.list.iter().map(|x| x.name.as_str()).collect();
    assert_eq!(names, ["nuclear", "mito", "plastid"]);
    assert_eq!(c.list[0].genome.len(), 3);

    // (host compartment, host sequence, start, end, pieces as (other compartment, start, end, reverse))
    type Want = (&'static str, &'static str, u64, u64, Vec<(&'static str, u64, u64, bool)>);
    let want: Vec<Want> = vec![
        ("nuclear", "chr1", 60_000, 64_000, vec![("mito", 5_000, 9_000, false)]),
        ("nuclear", "chr1", 114_000, 116_000, vec![("plastid", 8_000, 10_000, false)]),
        ("nuclear", "chr2", 50_000, 52_700, vec![("mito", 12_000, 13_500, false), ("mito", 1_000, 2_200, true)]),
        // the end of a piece over the origin is past the length (21,500 + 800)
        ("nuclear", "chr3", 40_000, 41_800, vec![("mito", 20_500, 22_300, false)]),
        ("mito", "mt", 15_000, 16_500, vec![("plastid", 3_000, 4_500, false)]),
    ];
    let got: Vec<String> = run
        .events
        .iter()
        .map(|e| format!("{} {}:{}-{} {} pieces", c.list[e.host].name, c.seq_name(e.host, e.seq), e.start, e.end, e.pieces.len()))
        .collect();
    assert_eq!(run.events.len(), want.len(), "events: {got:#?}");
    for (e, (host, seq, s, en, pieces)) in run.events.iter().zip(&want) {
        let label = format!("{host} {seq}:{s}-{en}; got {got:#?}");
        assert_eq!(c.list[e.host].name, *host, "{label}");
        assert_eq!(c.seq_name(e.host, e.seq), *seq, "{label}");
        assert!(near(e.start, *s) && near(e.end, *en), "{label}");
        assert_eq!(e.pieces.len(), pieces.len(), "{label}");
        for (&i, &(other, ps, pe, rev)) in e.pieces.iter().zip(pieces) {
            let m = &run.matches[i];
            assert_eq!(c.list[m.a.comp].name, other, "{label}");
            assert!(near(m.a.start, ps) && near(m.a.end, pe), "{label}: piece {:?}", m.a);
            assert_eq!(m.reverse, rev, "{label}");
            // the nuclear copies carry 1% substitutions; the MTPT is an exact copy
            let (lo, hi) = if *host == "mito" { (100.0, 100.0) } else { (97.0, 99.9) };
            assert!(m.identity() >= lo && m.identity() <= hi, "{label}: identity {}", m.identity());
        }
    }
    // the copy over the origin is one alignment, and nothing repeats part of it
    let chr3: Vec<_> = run.matches.iter().filter(|m| c.seq_name(m.b.comp, m.b.seq) == "chr3").collect();
    assert_eq!(chr3.len(), 1, "{chr3:#?}");
}

fn mmom(args: &[&str]) -> std::process::Output {
    let out = Command::new(env!("CARGO_BIN_EXE_mmom")).args(args).output().unwrap();
    assert!(out.status.success(), "mmom {args:?}: {}", String::from_utf8_lossy(&out.stderr));
    out
}

fn tables(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut v: Vec<(String, Vec<u8>)> = fs::read_dir(dir)
        .unwrap()
        .map(|e| {
            let p = e.unwrap().path();
            (p.file_name().unwrap().to_string_lossy().into_owned(), fs::read(&p).unwrap())
        })
        .collect();
    v.sort();
    v
}

#[test]
fn same_tables_at_any_thread_count() {
    let path = genome();
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted");
    let g = path.to_str().unwrap();
    let mut seen = Vec::new();
    for t in ["1", "4"] {
        let out = base.join(format!("out_t{t}"));
        let _ = fs::remove_dir_all(&out);
        mmom(&["scan", g, "-t", t, "--no-provenance", "-o", out.to_str().unwrap()]);
        seen.push(tables(&out));
    }
    let names: Vec<&str> = seen[0].iter().map(|(n, _)| n.as_str()).collect();
    assert_eq!(
        names,
        ["compartments.tsv", "events.mito.bed", "events.nuclear.bed", "events.tsv", "hits.tsv", "summary.tsv"]
    );
    assert_eq!(seen[0], seen[1], "tables differ between 1 and 4 threads");
}

#[test]
fn provenance_and_check() {
    let path = genome();
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("out_prov");
    let _ = fs::remove_dir_all(&out);
    mmom(&["scan", path.to_str().unwrap(), "-o", out.to_str().unwrap()]);
    let events = fs::read_to_string(out.join("events.tsv")).unwrap();
    assert!(events.starts_with("#mm {"), "{}", &events[..80.min(events.len())]);
    assert_eq!(events.lines().nth(1).unwrap().split('\t').next(), Some("event"));

    let check = mmom(&["check", path.to_str().unwrap()]);
    let text = String::from_utf8(check.stdout).unwrap();
    let rows: Vec<&str> = text.lines().collect();
    assert_eq!(rows[0], "compartment\tseq\tlength\tcircular\tsource");
    assert!(rows.contains(&"mito\tmt\t21500\ttrue\theader"), "{text}");
    assert!(rows.contains(&"plastid\tpt\t15000\ttrue\theader"), "{text}");
    assert!(rows.contains(&"nuclear\tchr3\t81800\tfalse\tdefault"), "{text}");
}

#[test]
fn bad_inputs_are_named() {
    let path = genome();
    let g = path.to_str().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mmom")).args(["check", g, "--assign", "mito=nosuch"]).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("no sequence named nosuch"));
    let out = Command::new(env!("CARGO_BIN_EXE_mmom")).args(["check", "/nonexistent/genome.fa"]).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("/nonexistent/genome.fa"));
}
