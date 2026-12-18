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
/// - plastid (15,000 bp): an inverted repeat, IRa 8,000..10,500 and IRb 12,500..15,000 = rc(IRa);
/// - mito (24,500 bp) holds plastid 3,000..4,500 at 15,000..16,500 (an MTPT), and a direct repeat:
///   14,500..16,500 again at 19,500..21,500, so the MTPT is there twice (its copy at 20,000..21,500);
/// - chr1 60,000..64,000 = mito 5,000..9,000 (+); chr1 114,000..116,000 = plastid 8,000..10,000 (+),
///   in IRa, so it matches IRb 13,000..15,000 (-) as well;
/// - chr2 50,000..51,500 = mito 12,000..13,500 (+), then 51,500..52,700 = mito 1,000..2,200 (-): a mosaic;
/// - chr3 40,000..41,800 = mito 23,500..24,500 then 0..800 (+): over the mitogenome's origin.
fn genome() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(write_genome).clone()
}

fn write_genome() -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted");
    let path = dir.join("genome.fa");
    let mut r = Rng(0x9E37_79B9_7F4A_7C15);
    let mut plastid = r.seq(8_000);
    let ira = r.seq(2_500);
    plastid.extend_from_slice(&ira);
    plastid.extend(r.seq(2_000));
    plastid.extend(rc(&ira));
    assert_eq!(plastid.len(), 15_000);
    let mut mito = r.seq(15_000);
    mito.extend_from_slice(&plastid[3000..4500]);
    mito.extend(r.seq(3_000));
    let repeat = mito[14500..16500].to_vec();
    mito.extend(repeat);
    mito.extend(r.seq(3_000));
    assert_eq!(mito.len(), 24_500);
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
    let mut over = mito[23500..24500].to_vec();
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

    // the organelles' repeats, each found once, from either side
    let reps: Vec<String> = run.folds.repeats.iter().map(|r| format!("{} {:?} {:?} {}", c.list[r.comp].name, r.first, r.second, r.reverse)).collect();
    assert_eq!(reps.len(), 2, "{reps:#?}");
    for (r, (comp, first, second, reverse)) in run.folds.repeats.iter().zip([("mito", (14_500, 16_500), (19_500, 21_500), false), ("plastid", (8_000, 10_500), (12_500, 15_000), true)]) {
        assert_eq!(c.list[r.comp].name, comp, "{reps:#?}");
        assert!(near(r.first.start, first.0) && near(r.first.end, first.1), "{reps:#?}");
        assert!(near(r.second.start, second.0) && near(r.second.end, second.1), "{reps:#?}");
        assert_eq!(r.reverse, reverse, "{reps:#?}");
        assert!(r.identity == 100.0, "{reps:#?}");
    }
    assert!(near(run.folds.folded_len(1), 22_500) && near(run.folds.folded_len(2), 12_500));

    // (host compartment, host sequence, start, end, pieces as (other compartment, start, end, reverse))
    type Want = (&'static str, &'static str, u64, u64, Vec<(&'static str, u64, u64, bool)>);
    let want: Vec<Want> = vec![
        ("nuclear", "chr1", 60_000, 64_000, vec![("mito", 5_000, 9_000, false)]),
        ("nuclear", "chr1", 114_000, 116_000, vec![("plastid", 8_000, 10_000, false)]),
        ("nuclear", "chr2", 50_000, 52_700, vec![("mito", 12_000, 13_500, false), ("mito", 1_000, 2_200, true)]),
        // the end of a piece over the origin is past the length (24,500 + 800)
        ("nuclear", "chr3", 40_000, 41_800, vec![("mito", 23_500, 25_300, false)]),
        ("mito", "mt", 15_000, 16_500, vec![("plastid", 3_000, 4_500, false)]),
        ("mito", "mt", 20_000, 21_500, vec![("plastid", 3_000, 4_500, false)]),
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

    // the NUPT in IRa: its match to IRb is the piece's alternative place, and the plastid
    // bases are counted on the folded plastid
    let nupt = &run.events[1];
    assert_eq!(nupt.alts.len(), 1);
    let (j, i) = nupt.alts[0];
    let alt = &run.matches[j];
    assert_eq!((i, alt.reverse), (nupt.pieces[0], true));
    assert!(near(alt.a.start, 13_000) && near(alt.a.end, 15_000), "{alt:?}");
    assert!(near(nupt.other_bp, 2_000) && (nupt.extent - 0.16).abs() < 0.005, "{} {}", nupt.other_bp, nupt.extent);
    // every other event has no alternative places
    assert_eq!(run.events.iter().map(|e| e.alts.len()).sum::<usize>(), 1);
    // the MTPT's second copy, in the mitochondrial repeat, is a copy of the first
    let copies: Vec<Option<usize>> = run.events.iter().map(|e| e.copy_of).collect();
    assert_eq!(copies, [None, None, None, None, None, Some(4)]);
}

#[test]
fn without_folding_the_repeats_count_twice() {
    // the same genome with no repeat close enough to fold: the gate above can fail
    let path = genome();
    let mut opts = Options::default();
    opts.fold_identity = 100.1;
    let run = mmom::scan(&Inputs::new(&path), &opts).unwrap();
    assert!(run.folds.repeats.is_empty());
    assert_eq!(run.events.len(), 6);
    let nupt = &run.events[1];
    assert_eq!((nupt.pieces.len(), nupt.alts.len()), (2, 0));
    assert!(near(nupt.other_bp, 4_000) && (nupt.extent - 4_000.0 / 15_000.0).abs() < 0.005);
    assert!(run.events.iter().all(|e| e.copy_of.is_none()));
}

fn mmom(args: &[&str]) -> std::process::Output {
    let out = Command::new(env!("CARGO_BIN_EXE_mmom")).args(args).output().unwrap();
    assert!(out.status.success(), "mmom {args:?}: {}", String::from_utf8_lossy(&out.stderr));
    out
}

#[test]
fn the_long_help_is_mmoms_own() {
    // 0.3.0's `--help` opened with the doc comment of mm-io's LogArgs, flattened into the command
    for flag in ["-h", "--help"] {
        let out = mmom(&[flag]);
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(text.starts_with("My minimal organelle mapper"), "mmom {flag}: {text}");
        assert!(!text.contains("Flatten them into the tool's arguments"), "mmom {flag}: {text}");
    }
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
        ["ages.tsv", "classes.tsv", "compartments.tsv", "events.mito.bed", "events.nuclear.bed", "events.tsv", "hits.tsv", "repeats.tsv", "state.tsv", "summary.tsv"]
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
    assert!(rows.contains(&"mito\tmt\t24500\ttrue\theader"), "{text}");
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

/// The run log (mm-io's): a start line, steps and a summary on stderr; `-q`
/// leaves only a failure's summary and error; `--log` keeps the steps in a
/// file whatever the level; the data are the same.
#[test]
fn the_run_log_follows_the_flags() {
    let path = genome();
    let g = path.to_str().unwrap();
    let run = |args: &[&str]| Command::new(env!("CARGO_BIN_EXE_mmom")).args(args).env_remove("MM_LOG").output().unwrap();
    let plain = run(&["check", g, "-t", "2"]);
    let err = String::from_utf8_lossy(&plain.stderr);
    assert!(err.starts_with("mmom ") && err.contains(" check · started ") && err.contains("2 threads"), "{err}");
    assert!(err.contains("mmom done in ") && err.contains("peak memory"), "{err}");
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("runlog");
    fs::create_dir_all(&dir).unwrap();
    let log = dir.join("run.log");
    let _ = fs::remove_file(&log);
    let quiet = run(&["check", g, "-q", "--log", log.to_str().unwrap()]);
    assert!(quiet.status.success() && quiet.stderr.is_empty(), "{}", String::from_utf8_lossy(&quiet.stderr));
    assert_eq!(quiet.stdout, plain.stdout);
    let text = fs::read_to_string(&log).unwrap();
    assert!(text.contains(" check · started ") && text.contains("done in "), "{text}");
    let failed = run(&["check", "-q", "/nonexistent/genome.fa"]);
    let err = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && err.contains("mmom failed after ") && err.contains("mmom: error: ") && !err.contains("started"), "{err}");
    // a log named as one of the inputs is refused, the input left as it was (mm-io 0.2.0 had
    // emptied it)
    let copy = dir.join("genome.fa");
    fs::copy(&path, &copy).unwrap();
    let before = fs::read(&copy).unwrap();
    let clash = run(&["check", copy.to_str().unwrap(), "--log", copy.to_str().unwrap()]);
    assert!(!clash.status.success(), "{}", String::from_utf8_lossy(&clash.stderr));
    assert_eq!(fs::read(&copy).unwrap(), before);
}

/// Rows of a TSV table after any `#` lines, as maps from column to value.
type Row = std::collections::HashMap<String, String>;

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

fn rows(text: &str) -> Vec<std::collections::HashMap<String, String>> {
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines.map(|l| head.iter().map(|h| h.to_string()).zip(l.split('\t').map(String::from)).collect()).collect()
}

#[test]
fn simulated_transfers_are_found() {
    // plant transfers in the planted genome, scan it, and find each one as bench/simulate/score.py
    // does: an event between the two compartments (hosted by one) covering at least half of the copy
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("sim");
    let _ = fs::remove_dir_all(&base);
    let (b, scan) = (base.to_str().unwrap(), base.join("scan"));
    #[rustfmt::skip]
    mmom(&["simulate", genome().to_str().unwrap(), "-o", b, "--kinds", "numt,nupt,mtpt,mosaic-numt", "-n", "4",
        "--length", "300-1500", "--identity", "92-100", "--spacing", "2500", "--seed", "3", "--no-provenance"]);
    // the mito read for mosaics, as in an animal (this genome has a plastid)
    #[rustfmt::skip]
    mmom(&["scan", base.join("genome.fa").to_str().unwrap(), "--no-provenance", "--mosaic-in", "mito,plastid", "-o", scan.to_str().unwrap()]);
    let truth = rows(&fs::read_to_string(base.join("truth.tsv")).unwrap());
    let events = rows(&fs::read_to_string(scan.join("events.tsv")).unwrap());
    let kinds: Vec<&str> = truth.iter().map(|t| t["kind"].as_str()).collect();
    assert_eq!(kinds.len(), 16, "{kinds:?}");
    for t in &truth {
        let ev = found(t, &events);
        // the mosaic line gives a mosaic NUMT its direction without genes. Its class is NUMT, or
        // NUMT+MTPT where a half was drawn from mito DNA holding an MTPT (this genome's own, or a
        // planted one), so the last step is checked
        if t["kind"] == "mosaic-numt" {
            assert_eq!(ev["class"].split('+').next(), Some("NUMT"), "{t:?} {ev:?}");
        }
    }
}

/// A simulated pair, made once: `genome.fa`, `relative.fa` and `truth.tsv` in the directory
/// returned. A relative split when copies were 95% identical: the transfers before it are in both
/// genomes, those after in this one only; the relative changed 3% of its bases.
fn pair() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("pair");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        // organelles big enough for 20 and 10 insertions 2.5 kb apart, in place of the fixture's
        let mut r = Rng(0x5151_2026);
        let (mt, pt) = (base.join("mt.fa"), base.join("pt.fa"));
        fs::write(&mt, [b">mtbig\n".to_vec(), r.seq(150_000), b"\n".to_vec()].concat()).unwrap();
        fs::write(&pt, [b">ptbig\n".to_vec(), r.seq(100_000), b"\n".to_vec()].concat()).unwrap();
        let (mt, pt) = (format!("mito={}", mt.display()), format!("plastid={}", pt.display()));
        #[rustfmt::skip]
        mmom(&["simulate", genome().to_str().unwrap(), "--organelle", &mt, "--organelle", &pt, "-o", base.to_str().unwrap(),
            "--kinds", "numt,nupt,mtpt,nuclear-in-mito,mito-in-plastid", "-n", "10", "--length", "300-1500", "--identity", "85-100",
            "--spacing", "2500", "--seed", "5", "--split-identity", "95", "--no-provenance"]);
        base
    })
    .clone()
}

#[test]
fn a_relative_dates_and_directs_simulated_transfers() {
    let base = pair();
    let scan = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("relative");
    let _ = fs::remove_dir_all(&scan);
    let relative = format!("{}=10", base.join("relative.fa").display());
    #[rustfmt::skip]
    mmom(&["scan", base.join("genome.fa").to_str().unwrap(), "--relative", &relative, "--no-provenance", "-o", scan.to_str().unwrap()]);
    let truth = rows(&fs::read_to_string(base.join("truth.tsv")).unwrap());
    let events = rows(&fs::read_to_string(scan.join("events.tsv")).unwrap());
    let rel = rows(&fs::read_to_string(scan.join("relative.tsv")).unwrap());
    assert_eq!(truth.len(), 50);
    let (mut right, mut none, mut wrong) = (0, 0, Vec::new());
    for t in &truth {
        let ev = found(t, &events);
        let r = rel.iter().find(|r| r["event"] == ev["event"]).unwrap();
        let want = if t["when"] == "after" { format!("{}>{}", t["donor"], t["recipient"]) } else { "older".to_string() };
        match r["call"].as_str() {
            c if c == want => right += 1,
            "-" => none += 1,
            c => wrong.push(format!("{} {} {}: {c}, {} {}", t["id"], t["kind"], t["when"], r["host_state"], r["other_state"])),
        }
        // with no gene sets, the relative line alone gives a later transfer its direction
        if t["when"] == "after" && r["call"] == want {
            assert_eq!(ev["class"], t["class"], "{t:?} {ev:?}");
            assert!(ev["evidence"].contains("relative relative:"), "{ev:?}");
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
    // one (P24) has no call: 296 bases from its sequence's start, it has no left anchor
    assert!(right >= 48, "{right} right, {none} without a call");
    // the split on the events' clock (from the 20 NUMTs and NUPTs, whose nucleus received the DNA):
    // copies 95% identical, a tenth of the changes indels, so near 0.046 substitutions per site
    let rels = rows(&fs::read_to_string(scan.join("relatives.tsv")).unwrap());
    let k: f64 = rels[0]["split_divergence"].parse().unwrap();
    assert!((0.03..0.07).contains(&k), "{rels:?}");
    let rate: f64 = rels[0]["implied_rate"].parse().unwrap();
    // both rounded in the table
    assert!((rate * 10e6 / k - 1.0).abs() < 0.01, "{rels:?}");
    // ages.tsv: the split is a bin edge; bins below it are after it, in units of it below one
    let ages = rows(&fs::read_to_string(scan.join("ages.tsv")).unwrap());
    let num = |x: &str| x.parse::<f64>().ok();
    assert!(ages.iter().any(|a| num(&a["divergence_from"]) == Some(k) || num(&a["divergence_to"]) == Some(k)), "{ages:?}");
    let mut after = 0;
    for a in &ages {
        let from = num(&a["divergence_from"]).unwrap();
        let is_after = from < k;
        assert_eq!(a["split"], if is_after { "relative:after" } else { "relative:before" }, "{a:?}");
        assert_eq!(a["splits_from"], format!("{:.2}", from / k), "{a:?}");
        assert!(num(&a["divergence_to"]).is_none_or(|to| !is_after || to <= k), "{a:?}");
        if is_after {
            after += a["events"].parse::<usize>().unwrap();
        }
    }
    let dated: Vec<f64> = events.iter().filter_map(|e| num(&e["divergence"])).collect();
    assert_eq!(ages.iter().map(|a| a["events"].parse::<usize>().unwrap()).sum::<usize>(), dated.len());
    // events.tsv rounds to 4 decimals, as the split is
    let (lo, hi) = (dated.iter().filter(|&&d| d < k - 1e-4).count(), dated.iter().filter(|&&d| d < k + 1e-4).count());
    assert!((lo..=hi).contains(&after), "{after} after the split, {lo}-{hi} by events.tsv");
    assert!(after >= 10 && after < dated.len(), "{after} of {}", dated.len());
}

#[test]
fn a_relative_added_to_a_finished_run_is_as_if_scanned_with_it() {
    let base = pair();
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("added");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let (plain, with, added) = (dir.join("plain"), dir.join("with"), dir.join("added"));
    let relative = format!("{}=10", base.join("relative.fa").display());
    // scanned from the pair's directory, the assembly named from there
    let scan_in = |args: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_mmom")).current_dir(&base).args(args).output().unwrap();
        assert!(out.status.success(), "mmom {args:?}: {}", String::from_utf8_lossy(&out.stderr));
    };
    scan_in(&["scan", "genome.fa", "--no-provenance", "-o", plain.to_str().unwrap()]);
    scan_in(&["scan", "genome.fa", "--relative", &relative, "--no-provenance", "-o", with.to_str().unwrap()]);
    let out = mmom(&["relative", plain.to_str().unwrap(), &relative, "--no-provenance", "-o", added.to_str().unwrap()]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("as the scan found them") && !err.contains("alignments kept"), "{err}");
    // the same tables, state.tsv too
    let (a, w) = (tables(&added), tables(&with));
    assert_eq!(a.iter().map(|t| &t.0).collect::<Vec<_>>(), w.iter().map(|t| &t.0).collect::<Vec<_>>());
    for ((name, x), (_, y)) in a.iter().zip(&w) {
        assert!(x == y, "{name} differs from the scan with the relative");
    }
    assert!(a.iter().any(|t| t.0 == "state.tsv") && a.iter().any(|t| t.0 == "relatives.tsv"));
    // without a relative, ages.tsv has no split
    let ages = rows(&fs::read_to_string(plain.join("ages.tsv")).unwrap());
    assert!(!ages.is_empty() && ages.iter().all(|a| a["split"] == "-" && a["splits_from"] == "-" && a["splits_to"] == "-"), "{ages:?}");
    // in place, the same relative dated again: replaced, not added
    let again = format!("{}=12", base.join("relative.fa").display());
    mmom(&["relative", added.to_str().unwrap(), &again, "--no-provenance"]);
    let rels = rows(&fs::read_to_string(added.join("relatives.tsv")).unwrap());
    assert_eq!((rels.len(), rels[0]["split_mya"].as_str()), (1, "12"), "{rels:?}");
    let state = fs::read_to_string(added.join("state.tsv")).unwrap();
    assert_eq!(state.lines().filter(|l| l.starts_with("arg\t--relative=")).count(), 1, "{state}");
    // no state, or another assembly at the scan's path: refused
    let no = Command::new(env!("CARGO_BIN_EXE_mmom")).args(["relative", dir.to_str().unwrap(), &relative]).output().unwrap();
    assert!(!no.status.success() && String::from_utf8_lossy(&no.stderr).contains("no state.tsv"));
    let copy = dir.join("copy.fa");
    fs::copy(base.join("genome.fa"), &copy).unwrap();
    let copied = dir.join("copied");
    mmom(&["scan", copy.to_str().unwrap(), "--no-provenance", "-o", copied.to_str().unwrap()]);
    let text = fs::read_to_string(&copy).unwrap();
    let at = text.find("\nACGT").map_or(text.len() / 2, |i| i + 1);
    let changed = format!("{}T{}", &text[..at], &text[at + 1..]);
    assert_ne!(changed, text);
    fs::write(&copy, changed).unwrap();
    let no = Command::new(env!("CARGO_BIN_EXE_mmom")).args(["relative", copied.to_str().unwrap(), &relative]).output().unwrap();
    let e = String::from_utf8_lossy(&no.stderr);
    assert!(!no.status.success() && e.contains("not the one scanned"), "{e}");
}

/// A simulated diploid, made once: `genome.fa` (the first haplotype, with the organelles),
/// `haplotype2.fa` (the second's nucleus, without the transfers it lacks) and `truth.tsv`. Half
/// the transfers into the nucleus are on the first haplotype only (`reads` 1/2), none in no read.
fn diploid() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("diploid");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        let mut r = Rng(0xD1_2026);
        let (mt, pt) = (base.join("mt.fa"), base.join("pt.fa"));
        fs::write(&mt, [b">mtbig\n".to_vec(), r.seq(150_000), b"\n".to_vec()].concat()).unwrap();
        fs::write(&pt, [b">ptbig\n".to_vec(), r.seq(100_000), b"\n".to_vec()].concat()).unwrap();
        let (mt, pt) = (format!("mito={}", mt.display()), format!("plastid={}", pt.display()));
        #[rustfmt::skip]
        mmom(&["simulate", genome().to_str().unwrap(), "--organelle", &mt, "--organelle", &pt, "-o", base.to_str().unwrap(),
            "--kinds", "numt,nupt,mtpt,nuclear-in-mito", "-n", "10", "--length", "300-1500", "--identity", "85-100",
            "--spacing", "2500", "--seed", "7", "--reads", "2", "--ploidy", "2", "--some-haplotypes", "0.5", "--unread", "0",
            "--haplotypes", "--no-provenance"]);
        base
    })
    .clone()
}

#[test]
fn another_haplotype_directs_the_insertions_on_one() {
    let base = diploid();
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("planted").join("haplotype");
    let _ = fs::remove_dir_all(&dir);
    let (plain, with, added, asrel) = (dir.join("plain"), dir.join("with"), dir.join("added"), dir.join("asrel"));
    let (genome, hap) = (base.join("genome.fa"), base.join("haplotype2.fa"));
    let (genome, hap) = (genome.to_str().unwrap(), hap.to_str().unwrap());
    let out = mmom(&["scan", genome, "--haplotype", hap, "--no-provenance", "-o", with.to_str().unwrap()]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("haplotype haplotype2: "), "{}", String::from_utf8_lossy(&out.stderr));
    let truth = rows(&fs::read_to_string(base.join("truth.tsv")).unwrap());
    let events = rows(&fs::read_to_string(with.join("events.tsv")).unwrap());
    let rel = rows(&fs::read_to_string(with.join("relative.tsv")).unwrap());
    assert_eq!(truth.len(), 40);
    let (mut one, mut directed, mut wrong) = (0, 0, Vec::new());
    for t in &truth {
        let ev = found(t, &events);
        let r = rel.iter().find(|r| r["event"] == ev["event"] && r["relative"] == "haplotype2").unwrap();
        let voted = ev["evidence"].contains("haplotype haplotype2:");
        if t["recipient"] == "nuclear" && t["reads"] == "1/2" {
            one += 1;
            let want = format!("{}>nuclear", t["donor"]);
            if r["call"] == want {
                directed += 1;
                // with no gene sets, the haplotype line alone gives it its direction
                assert!(voted && ev["evidence"].contains("nuclear site empty"), "{ev:?}");
                assert_eq!(ev["class"], t["class"], "{t:?} {ev:?}");
            } else if r["call"] != "-" {
                wrong.push(format!("{} {}: {} ({} {})", t["id"], t["kind"], r["call"], r["host_state"], r["other_state"]));
            }
        } else {
            // on both haplotypes, or into an organelle: nothing to say
            if !matches!(r["call"].as_str(), "older" | "-") || voted {
                wrong.push(format!("{} {} {}: {} {}", t["id"], t["kind"], t["reads"], r["call"], ev["evidence"]));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
    assert!(one >= 5 && directed * 10 >= one * 8, "{directed} of {one} on one haplotype directed");
    // its row in relatives.tsv: a haplotype, this genome's organelles, no split
    let rels = rows(&fs::read_to_string(with.join("relatives.tsv")).unwrap());
    assert_eq!(rels.len(), 1);
    let h = &rels[0];
    assert_eq!((h["kind"].as_str(), h["organelles"].as_str(), h["split_divergence"].as_str()), ("haplotype", "mito,plastid", "-"), "{h:?}");
    assert!(h["empty"].parse::<usize>().unwrap() >= directed, "{h:?}");
    // added to a finished run: the same tables as the scan with it
    mmom(&["scan", genome, "--no-provenance", "-o", plain.to_str().unwrap()]);
    mmom(&["relative", plain.to_str().unwrap(), "--haplotype", hap, "--no-provenance", "-o", added.to_str().unwrap()]);
    let (a, w) = (tables(&added), tables(&with));
    assert_eq!(a.iter().map(|t| &t.0).collect::<Vec<_>>(), w.iter().map(|t| &t.0).collect::<Vec<_>>());
    for ((name, x), (_, y)) in a.iter().zip(&w) {
        assert!(x == y, "{name} differs from the scan with the haplotype");
    }
    // the same file as a relative: no organelles, so it dates but directs nothing
    let out = mmom(&["scan", genome, "--relative", hap, "--no-provenance", "-o", asrel.to_str().unwrap()]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("no organelle named in its headers"));
    let rels = rows(&fs::read_to_string(asrel.join("relatives.tsv")).unwrap());
    assert_eq!((rels[0]["kind"].as_str(), rels[0]["organelles"].as_str(), rels[0]["to_host"].as_str()), ("relative", "-", "0"), "{rels:?}");
    let events = rows(&fs::read_to_string(asrel.join("events.tsv")).unwrap());
    assert!(events.iter().all(|e| !e["evidence"].contains("relative ")), "a relative without organelles voted");
}
