//! Reads across whole sites on planted transfers. Transfers are planted in a random genome (`mmom
//! simulate`), each changing its site (a deletion of host bases, or a duplication of those before
//! it), with reads made of it: some transfers on one of the nucleus's two haplotypes only, some in
//! no read, the haplotypes without a copy holding the site as it was. Scanned with the reads and
//! `--span`, each planted copy's stretch must come back on the haplotypes the reads have it on, or
//! absent; each donor's stretch, native, on all of them; and the other tables must not change.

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

/// The simulated genome and reads, made once, in the directory returned: a nucleus of two 250 kb
/// chromosomes, a 60 kb mitogenome and a 50 kb plastome; 5 each of NUMTs, NUPTs, MTPTs and nuclear
/// DNA in the mitochondrion, 300-2,500 bp at 92-100%, each changing up to 20 bases of its site;
/// reads of 6-10 kb at a depth of 60 over both haplotypes (organelles at 4 times it), 0.1% errors,
/// the haplotypes 0.1% apart, 30% of nuclear transfers on one haplotype and 20% of all in no read.
fn data() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("spans");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        let mut r = Rng(0x0005_AA45_2026);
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
            "--length", "300-2500", "--identity", "92-100", "--spacing", "3000", "--seed", "4", "--no-provenance",
            "--site-changes", "20", "--reads", "60", "--organelle-depth", "4", "--read-length", "6k-10k",
            "--het", "0.001", "--some-haplotypes", "0.3", "--unread", "0.2"]);
        base
    })
    .clone()
}

/// A scan of the simulated genome with the reads, into `dir` under the data: `--span` or not, on
/// `threads` threads.
fn scan(name: &str, span: bool, threads: &str) -> PathBuf {
    let base = data();
    let out = base.join(name);
    let _ = fs::remove_dir_all(&out);
    let mut args = vec!["scan", "genome.fa", "--reads", "reads.fa", "--no-provenance", "-t", threads, "-o", out.to_str().unwrap()];
    if span {
        args.push("--span");
    }
    mmom(&base, &args);
    out
}

/// What a stretch of a planted transfer should be called: the recipient's copy by the reads it is
/// in, the donor's stretch (native) on every copy.
fn expected(t: &Row, s: &Row) -> (&'static str, &'static str) {
    let copy = s["comp"] == t["recipient"] && s["seq"] == t["seq"];
    let nuclear = s["comp"] == "nuclear";
    match (copy, t["reads"].as_str(), nuclear) {
        (true, "none", _) => ("absent", "-"),
        (true, "1/2", _) => ("some_haplotypes", "1/2"),
        (_, _, true) => ("all_haplotypes", "2/2"),
        (_, _, false) => ("all_copies", "-"),
    }
}

#[test]
fn planted_copies_are_held_by_the_reads_that_have_them() {
    let base = data();
    let truth = rows(&base.join("truth.tsv"));
    assert_eq!(truth.len(), 20);
    let count = |z: &str| truth.iter().filter(|t| t["reads"] == z).count();
    assert!(count("none") >= 2 && count("1/2") >= 2, "{} {}", count("none"), count("1/2"));
    assert!(truth.iter().filter(|t| t["site"] != "-").count() >= 8, "site changes");
    let out = scan("span", true, "4");
    let events = rows(&out.join("events.tsv"));
    let spans = rows(&out.join("spans.tsv"));
    let (mut checked, mut wrong) = (0, Vec::new());
    for t in &truth {
        let ev = found(t, &events);
        let mine: Vec<&Row> = spans.iter().filter(|s| s["event"] == ev["event"]).collect();
        assert!(!mine.is_empty(), "{}: no stretch tested", t["id"]);
        for s in mine {
            let (call, haps) = expected(t, s);
            checked += 1;
            if s["call"] != call || s["haplotypes"] != haps {
                wrong.push(format!("{} ({} {} reads {} site {}) {} {}: {} {} (with {} without {} other {}, crossing {}, expected {})",
                    t["id"], t["kind"], t["length"], t["reads"], t["site"], s["comp"], s["start"], s["call"], s["haplotypes"],
                    s["with"], s["without"], s["other"], s["crossing"], s["expected"]));
            }
            // reads crossing a copy on every haplotype, about as many as expected
            if call == "all_haplotypes" {
                let (got, want): (f64, f64) = (s["crossing"].parse().unwrap(), s["expected"].parse().unwrap());
                assert!(got > 0.6 * want && got < 1.4 * want, "{} {}: {got} crossing, {want} expected", t["id"], s["comp"]);
            }
        }
    }
    assert!(wrong.is_empty(), "{} of {checked} stretches miscalled:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn spans_change_no_other_table_and_are_the_same_at_any_thread_count_and_rerun() {
    let base = data();
    let (with, without, one) = (scan("span4", true, "4"), scan("plain", false, "4"), scan("span1", true, "1"));
    let mut names: Vec<String> = fs::read_dir(&with).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
    names.sort();
    assert!(names.contains(&"spans.tsv".to_string()) && !without.join("spans.tsv").exists());
    for n in &names {
        let a = fs::read(with.join(n)).unwrap();
        // the state records the arguments, --span among them
        if n != "spans.tsv" && n != "state.tsv" {
            assert_eq!(a, fs::read(without.join(n)).unwrap(), "{n} changed with --span");
        }
        assert_eq!(a, fs::read(one.join(n)).unwrap(), "{n} differs at 1 thread");
    }
    // mmom reads on the run without spans gives the scan's
    let again = base.join("rerun");
    let _ = fs::remove_dir_all(&again);
    mmom(&base, &["reads", without.to_str().unwrap(), "--reads", "reads.fa", "--span", "--no-provenance", "-o", again.to_str().unwrap()]);
    assert_eq!(fs::read(again.join("spans.tsv")).unwrap(), fs::read(with.join("spans.tsv")).unwrap());
    // with a k-mer table, the reads are read for whole stretches only: the same spans (the k-mer
    // tables may differ, as the table counts every k-mer)
    let h = mmkt::Counter::new(31).unwrap().threads(2).count_files_to(&[base.join("reads.fa")], base.join("table"), Some(&mmkt::TableOptions::default())).unwrap();
    assert!(h.distinct() > 0);
    let both = base.join("both");
    let _ = fs::remove_dir_all(&both);
    mmom(&base, &["reads", without.to_str().unwrap(), "--kmers", "table.ktab", "--reads", "reads.fa", "--span", "--no-provenance", "-o", both.to_str().unwrap()]);
    let pick = |p: &Path| -> Vec<String> {
        // the depths differ a little with the k-mers' source: compare all but expected and depth
        rows(p).iter().map(|r| ["event", "side", "comp", "start", "end", "anchors_left", "anchors_right", "crossing", "with", "without", "other", "call", "haplotypes"].map(|c| r[c].clone()).join("\t")).collect()
    };
    assert_eq!(pick(&both.join("spans.tsv")), pick(&with.join("spans.tsv")));
    // a table alone gives no reads to cross with; a table and reads without --span is refused
    for args in [&["scan", "genome.fa", "--kmers", "table.ktab", "--span", "-o", "x"][..], &["scan", "genome.fa", "--kmers", "table.ktab", "--reads", "reads.fa", "-o", "x"]] {
        let out = Command::new(env!("CARGO_BIN_EXE_mmom")).current_dir(&base).args(args).output().unwrap();
        assert!(!out.status.success(), "{args:?}");
    }
}
