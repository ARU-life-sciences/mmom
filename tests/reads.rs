//! Read evidence on planted transfers. Transfers are planted in a random genome (`mmom simulate`),
//! with reads made of it (`--reads`): some transfers on one of the nucleus's haplotypes only, some
//! in no read at all, as a misassembly would be. Scanned with the reads (`--reads`, only the
//! k-mers needed counted) and with a k-mer table made of them (`--kmers`), every transfer in no read
//! must come back unsupported, every other supported, on as many haplotypes as the reads have it;
//! the two ways must count alike; and `mmom reads` on a finished run must give what the scan does.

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
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect()
    }
}

fn mmom(dir: &Path, args: &[&str]) -> std::process::Output {
    let out = Command::new(env!("CARGO_BIN_EXE_mmom")).current_dir(dir).args(args).output().unwrap();
    assert!(out.status.success(), "mmom {args:?}: {}", String::from_utf8_lossy(&out.stderr));
    out
}

type Row = HashMap<String, String>;

fn rows(path: &Path) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines.map(|l| head.iter().map(|h| h.to_string()).zip(l.split('\t').map(String::from)).collect()).collect()
}

/// The event that finds a planted transfer, as bench/simulate/score.py finds it: one between the
/// two compartments (hosted by one) covering at least half of the copy, the most covering.
fn found<'a>(t: &Row, events: &'a [Row]) -> &'a Row {
    let (s, e): (u64, u64) = (t["start"].parse().unwrap(), t["end"].parse().unwrap());
    let best = events
        .iter()
        .filter_map(|ev| {
            let mut spans = vec![(ev["host_comp"].clone(), ev["host_seq"].clone(), ev["host_start"].parse::<u64>().unwrap(), ev["host_end"].parse::<u64>().unwrap())];
            for p in ev["pieces"].split(';') {
                let f: Vec<&str> = p.split(':').collect();
                let (a, z) = f[2].split_once('-').unwrap();
                spans.push((f[0].to_string(), f[1].to_string(), a.parse().unwrap(), z.parse().unwrap()));
            }
            let host_ok = ev["host_comp"] == t["donor"] || ev["host_comp"] == t["recipient"];
            if !host_ok || !spans.iter().any(|x| x.0 == t["donor"]) || !spans.iter().any(|x| x.0 == t["recipient"]) {
                return None;
            }
            let cov: u64 = spans.iter().filter(|x| x.0 == t["recipient"] && x.1 == t["seq"]).map(|x| x.3.min(e).saturating_sub(x.2.max(s))).sum();
            Some((cov, ev))
        })
        .max_by_key(|x| x.0);
    let (cov, ev) = best.unwrap_or_else(|| panic!("{} not found: {t:?}", t["id"]));
    assert!(cov * 2 >= e - s, "{} covered {cov} of {}: {t:?}", t["id"], e - s);
    ev
}

/// The simulated genome, reads and k-mer table, made once, in the directory returned: a nucleus of
/// two 250 kb chromosomes, a 60 kb mitogenome and a 50 kb plastome; 5 each of NUMTs, NUPTs, MTPTs
/// and nuclear DNA in the mitochondrion, 300-2,500 bp at 92-100%; reads at a depth of 60 over both
/// haplotypes (organelles at 4 times it), 0.1% errors, the haplotypes otherwise alike, 30% of
/// nuclear transfers on one haplotype and 20% of all in no read.
fn data() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("reads");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        let mut r = Rng(0x0002_EAD5_2026);
        let mut fa = Vec::new();
        for (name, desc, n) in [("chr1", "", 250_000), ("chr2", "", 250_000), ("mt", " organelle: mitochondrion", 60_000), ("pt", " organelle: plastid:chloroplast", 50_000)] {
            fa.extend_from_slice(format!(">{name}{desc}\n").as_bytes());
            for line in r.seq(n).chunks(80) {
                fa.extend_from_slice(line);
                fa.push(b'\n');
            }
        }
        fs::write(base.join("source.fa"), fa).unwrap();
        #[rustfmt::skip]
        mmom(&base, &["simulate", "source.fa", "-o", ".", "--kinds", "numt,nupt,mtpt,nuclear-in-mito", "-n", "5",
            "--length", "300-2500", "--identity", "92-100", "--spacing", "2500", "--seed", "9", "--no-provenance",
            "--reads", "60", "--organelle-depth", "4", "--read-length", "4k-8k", "--het", "0",
            "--some-haplotypes", "0.3", "--unread", "0.2"]);
        let h = mmkt::Counter::new(31)
            .unwrap()
            .threads(2)
            .count_files_to(&[base.join("reads.fa")], base.join("table"), Some(&mmkt::TableOptions::default()))
            .unwrap();
        assert!(h.distinct() > 0);
        base
    })
    .clone()
}

/// Each event's support, from junctions.tsv.
fn support(dir: &Path) -> HashMap<String, String> {
    rows(&dir.join("junctions.tsv")).into_iter().map(|j| (j["event"].clone(), j["support"].clone())).collect()
}

/// What an event of this transfer should be called: unsupported in no read; else by haplotypes
/// for a transfer into the nucleus, or (in the organelle) present in every copy. With no gene
/// sets nothing has a direction, so both sides are tested: nuclear DNA in the mitochondrion is
/// judged by its nuclear side, native and on both haplotypes.
fn expected(t: &Row) -> &'static str {
    match (t["reads"].as_str(), t["kind"].as_str()) {
        ("none", _) => "unsupported",
        ("1/2", _) => "some_haplotypes",
        (_, "mtpt") => "all_copies",
        _ => "all_haplotypes",
    }
}

#[test]
fn planted_transfers_in_no_read_are_unsupported_and_the_rest_on_their_haplotypes() {
    let base = data();
    let truth = rows(&base.join("truth.tsv"));
    assert_eq!(truth.len(), 20);
    let count = |z: &str| truth.iter().filter(|t| t["reads"] == z).count();
    let both = count("2/2") + count("all");
    assert!(count("none") >= 2 && count("1/2") >= 2 && both >= 8, "{} {} {both}", count("none"), count("1/2"));
    for (flag, source) in [("--reads", "reads.fa"), ("--kmers", "table.ktab")] {
        let out = base.join(format!("scan{flag}"));
        let _ = fs::remove_dir_all(&out);
        mmom(&base, &["scan", "genome.fa", flag, source, "--no-provenance", "-o", out.to_str().unwrap()]);
        let events = rows(&out.join("events.tsv"));
        let sup = support(&out);
        let (mut right, mut mixed, mut wrong) = (0, 0, Vec::new());
        for t in &truth {
            let ev = found(t, &events);
            let got = sup[&ev["event"]].as_str();
            match got {
                g if g == expected(t) => right += 1,
                "mixed" if t["reads"] != "none" => mixed += 1,
                g => wrong.push(format!("{} {} reads {}: {g}", t["id"], t["kind"], t["reads"])),
            }
        }
        assert!(wrong.is_empty() && mixed <= 1, "{flag}: {right} right, {mixed} mixed, wrong: {wrong:?}");
        // the depth over both haplotypes, from the table's histogram or the sampled k-mers; the
        // haplotypes alike, so two are assumed
        let reads = rows(&out.join("reads.tsv"));
        let d: f64 = reads[0]["depth_all"].parse().unwrap();
        assert!((52.0..=62.0).contains(&d), "{flag}: {reads:?}");
        assert_eq!((reads[0]["ploidy"].as_str(), reads[0]["ploidy_from"].as_str()), ("2", "assumed"));
        assert_eq!(reads[0]["depth_from"], if flag == "--kmers" { "histogram" } else { "sample" });
    }
    // the reads and the table count alike
    let cols = ["event", "side", "end", "breakpoint", "crossing", "missing", "cross", "flank", "insert", "copies", "step"];
    let pick = |dir: &str| -> Vec<Vec<String>> { rows(&base.join(dir).join("junctions.tsv")).iter().map(|j| cols.iter().map(|c| j[*c].clone()).collect()).collect() };
    assert_eq!(pick("scan--reads"), pick("scan--kmers"));
}

#[test]
fn reads_added_to_a_finished_run_are_as_if_scanned_with_them() {
    let base = data();
    let dir = base.join("added");
    let _ = fs::remove_dir_all(&dir);
    let (plain, with, added) = (dir.join("plain"), dir.join("with"), dir.join("added"));
    // the reads named alike in both (the tables and the state give their path as given)
    let reads = base.join("reads.fa");
    let reads = reads.to_str().unwrap();
    mmom(&base, &["scan", "genome.fa", "--no-provenance", "-o", plain.to_str().unwrap()]);
    mmom(&base, &["scan", "genome.fa", "--reads", reads, "--no-provenance", "-o", with.to_str().unwrap()]);
    let out = mmom(&base, &["reads", plain.to_str().unwrap(), "--reads", reads, "--no-provenance", "-o", added.to_str().unwrap()]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("as the scan found them") && err.contains("junctions"), "{err}");
    let tables = |d: &Path| -> Vec<(String, Vec<u8>)> {
        let mut v: Vec<(String, Vec<u8>)> =
            fs::read_dir(d).unwrap().map(|e| e.unwrap().path()).map(|p| (p.file_name().unwrap().to_string_lossy().into_owned(), fs::read(&p).unwrap())).collect();
        v.sort();
        v
    };
    let (a, w) = (tables(&added), tables(&with));
    assert_eq!(a.iter().map(|t| &t.0).collect::<Vec<_>>(), w.iter().map(|t| &t.0).collect::<Vec<_>>());
    for ((name, x), (_, y)) in a.iter().zip(&w) {
        assert!(x == y, "{name} differs from the scan with the reads");
    }
    assert!(a.iter().any(|t| t.0 == "junctions.tsv") && a.iter().any(|t| t.0 == "reads.tsv"));
    // the plain run's tables have no read evidence, and the others are those of the scan with reads
    let p = tables(&plain);
    assert!(!p.iter().any(|t| t.0 == "junctions.tsv" || t.0 == "reads.tsv"));
    for (name, x) in &p {
        if name != "state.tsv" {
            assert!(w.iter().any(|(n, y)| n == name && y == x), "{name} changed with the reads");
        }
    }
    // read evidence replaced, not added: once more with the table
    mmom(&base, &["reads", added.to_str().unwrap(), "--kmers", "table", "--no-provenance"]);
    let state = fs::read_to_string(added.join("state.tsv")).unwrap();
    assert!(state.contains("--kmers=") && !state.contains("--reads="), "{state}");
    let reads = rows(&added.join("reads.tsv"));
    assert_eq!(reads[0]["source"], "table");
}

/// A tetraploid: the same random nucleus read from four haplotypes (each 0.2% from the first, the
/// assembly's) at a depth of 80 over all four, 8 NUMTs and 8 NUPTs, 70% of them on one to three
/// of the four and 10% in no read. Nothing tells mmom the ploidy: it must find four copies of each
/// place, and the haplotypes each transfer is on.
#[test]
fn a_tetraploids_transfers_are_counted_on_their_haplotypes() {
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("reads4");
    let _ = fs::remove_dir_all(&base);
    fs::create_dir_all(&base).unwrap();
    let mut r = Rng(0x0004_EAD5_2026);
    let mut fa = Vec::new();
    for (name, desc, n) in [("chr1", "", 250_000), ("chr2", "", 250_000), ("mt", " organelle: mitochondrion", 60_000), ("pt", " organelle: plastid:chloroplast", 50_000)] {
        fa.extend_from_slice(format!(">{name}{desc}\n").as_bytes());
        fa.extend_from_slice(&r.seq(n));
        fa.push(b'\n');
    }
    fs::write(base.join("source.fa"), fa).unwrap();
    #[rustfmt::skip]
    mmom(&base, &["simulate", "source.fa", "-o", ".", "--kinds", "numt,nupt", "-n", "8",
        "--length", "300-2500", "--identity", "92-100", "--spacing", "2500", "--seed", "4", "--no-provenance",
        "--reads", "80", "--ploidy", "4", "--organelle-depth", "4", "--read-length", "4k-8k", "--het", "0.002",
        "--some-haplotypes", "0.7", "--unread", "0.1"]);
    mmkt::Counter::new(31).unwrap().threads(2).count_files_to(&[base.join("reads.fa")], base.join("table"), Some(&mmkt::TableOptions::default())).unwrap();
    let truth = rows(&base.join("truth.tsv"));
    let count = |z: &str| truth.iter().filter(|t| t["reads"] == z).count();
    assert!(["1/4", "2/4", "3/4", "4/4"].iter().all(|z| count(z) >= 1), "{:?}", truth.iter().map(|t| &t["reads"]).collect::<Vec<_>>());
    for (flag, source) in [("--kmers", "table.ktab"), ("--reads", "reads.fa")] {
        let out = base.join(format!("scan{flag}"));
        let _ = fs::remove_dir_all(&out);
        mmom(&base, &["scan", "genome.fa", flag, source, "--no-provenance", "-o", out.to_str().unwrap()]);
        let reads = rows(&out.join("reads.tsv"));
        assert_eq!((reads[0]["ploidy"].as_str(), reads[0]["ploidy_from"].as_str()), ("4", "measured"), "{flag}: {reads:?}");
        let d: f64 = reads[0]["depth_all"].parse().unwrap();
        assert!((72.0..=84.0).contains(&d), "{flag}: {reads:?}");
        let events = rows(&out.join("events.tsv"));
        let junctions = rows(&out.join("junctions.tsv"));
        let (mut right, mut wrong) = (0, Vec::new());
        for t in &truth {
            let ev = &found(t, &events)["event"];
            let mine: Vec<&Row> = junctions.iter().filter(|j| &j["event"] == ev).collect();
            let support = mine[0]["support"].as_str();
            let haps: Vec<&str> = mine.iter().filter(|j| j["comp"] == "nuclear" && j["call"] != "no_join").map(|j| j["haplotypes"].as_str()).collect();
            let ok = match t["reads"].as_str() {
                "none" => support == "unsupported",
                "4/4" => support == "all_haplotypes" && haps.iter().all(|&h| h == "4/4"),
                z => support == "some_haplotypes" && haps.iter().all(|&h| h == z),
            };
            if ok {
                right += 1;
            } else {
                wrong.push(format!("{} {} reads {}: {support} {haps:?}", t["id"], t["kind"], t["reads"]));
            }
        }
        // the haplotypes of a transfer on some of four are read from k-mer counts a quarter apart: one
        // may fall between two
        assert!(wrong.len() <= 1, "{flag}: {right} right, wrong: {wrong:?}");
    }
}
