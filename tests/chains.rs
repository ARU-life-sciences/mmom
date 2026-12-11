//! Chains and organelle graphs on planted data.
//!
//! Isoform chains: MTPTs are planted in a random genome's mitochondrion, then copied into the
//! nucleus each joined to a mitochondrial stretch from elsewhere, as a recombination isoform
//! joins them (`mmom simulate --kinds numt+mtpt-isoform`, which writes the mitochondrion's graph
//! with those isoforms, and reads of each isoform's join). With the graph, every chain must carry
//! the isoform's junction and be called NUMT+MTPT; without it, none can. chains.tsv must put each
//! chain's would-be mitochondrial join where it was planted, found in the reads when the reads
//! hold the isoform and not when they don't; and asking for chains must change no other table.
//!
//! Side paths: a mitochondrial graph is made by hand with two low-depth side paths, one the
//! mutated middle of a NUMT in the nucleus (taken into the graph as an assembler takes in nuclear
//! reads), one bases no read holds. The first must come out a nuclear copy (at the nucleus's
//! depth, without a nuclear assembly), the second absent, from `mmom graph` and from `mmom scan
//! --graph` alike.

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

fn fasta(seqs: &[(&str, &str, &[u8])]) -> Vec<u8> {
    let mut fa = Vec::new();
    for (name, desc, s) in seqs {
        fa.extend_from_slice(format!(">{name}{desc}\n").as_bytes());
        for line in s.chunks(80) {
            fa.extend_from_slice(line);
            fa.push(b'\n');
        }
    }
    fa
}

fn table(dir: &Path, reads: &str, name: &str) {
    let h = mmkt::Counter::new(31)
        .unwrap()
        .threads(2)
        .count_files_to(&[dir.join(reads)], dir.join(name), Some(&mmkt::TableOptions::default()))
        .unwrap();
    assert!(h.distinct() > 0);
}

/// The planted isoform chains, made once: a nucleus of two 250 kb chromosomes, an 80 kb
/// mitogenome and a 50 kb plastome; 5 MTPTs, then 5 isoform chains, 300-1,500 bp a part at
/// 95-100%; reads at a depth of 40 over both haplotypes (organelles at 8 times it, each isoform at
/// half its organelle's depth), and a k-mer table of them; then the same reads without the
/// isoforms' (`noiso/reads.fa`).
fn chains_data() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("chains");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(base.join("noiso")).unwrap();
        let mut r = Rng(0x00C4_A125_2026);
        let (c1, c2, mt, pt) = (r.seq(250_000), r.seq(250_000), r.seq(80_000), r.seq(50_000));
        let fa = fasta(&[("chr1", "", &c1), ("chr2", "", &c2), ("mt", " organelle: mitochondrion", &mt), ("pt", " organelle: plastid:chloroplast", &pt)]);
        fs::write(base.join("source.fa"), fa).unwrap();
        #[rustfmt::skip]
        let args = ["simulate", "../source.fa", "-o", ".", "--kinds", "mtpt,numt+mtpt-isoform", "-n", "5",
            "--length", "300-1500", "--identity", "95-100", "--spacing", "2500", "--seed", "5", "--no-provenance",
            "--reads", "40", "--organelle-depth", "8", "--read-length", "4k-8k", "--het", "0",
            "--one-haplotype", "0", "--unread", "0"];
        let mut with = args.to_vec();
        with[1] = "source.fa";
        with.extend(["--isoform-depth", "0.5"]);
        mmom(&base, &with);
        let mut without = args.to_vec();
        without.extend(["--isoform-depth", "0"]);
        mmom(&base.join("noiso"), &without);
        assert_eq!(fs::read(base.join("genome.fa")).unwrap(), fs::read(base.join("noiso/genome.fa")).unwrap());
        table(&base, "reads.fa", "table");
        base
    })
    .clone()
}

/// The nuclear event holding a planted chain: the one whose host span covers most of the copy.
fn event_of<'a>(t: &Row, events: &'a [Row]) -> &'a Row {
    let (s, e): (u64, u64) = (t["start"].parse().unwrap(), t["end"].parse().unwrap());
    let (cov, ev) = events
        .iter()
        .filter(|ev| ev["host_comp"] == "nuclear" && ev["host_seq"] == t["seq"])
        .map(|ev| {
            let (a, b): (u64, u64) = (ev["host_start"].parse().unwrap(), ev["host_end"].parse().unwrap());
            (b.min(e).saturating_sub(a.max(s)), ev)
        })
        .max_by_key(|x| x.0)
        .unwrap_or_else(|| panic!("{} not found", t["id"]));
    assert!(cov * 2 >= e - s, "{} covered {cov} of {}", t["id"], e - s);
    ev
}

/// A planted chain's isoform join, walking the copy's host forward: (where it leaves the
/// mitochondrion, where it goes on), as chains.tsv writes them.
fn planted_join(t: &Row) -> (String, String) {
    let from: Vec<(u64, u64)> = t["from"]
        .split(',')
        .map(|f| {
            let (a, b) = f.split_once(':').unwrap().1.split_once('-').unwrap();
            (a.parse().unwrap(), b.parse().unwrap())
        })
        .collect();
    let (mtpt, other) = (from[0], from[1]);
    if t["strand"] == "+" {
        (format!("mt:{}:+", mtpt.1), format!("mt:{}:+", other.0))
    } else {
        // reverse complemented: the other stretch first, walked down, then the MTPT down from its end
        (format!("mt:{}:-", other.0), format!("mt:{}:-", mtpt.1))
    }
}

#[test]
fn isoform_chains_carry_their_junction_with_the_graph_only() {
    let base = chains_data();
    let truth: Vec<Row> = rows(&base.join("truth.tsv")).into_iter().filter(|t| t["kind"] == "numt+mtpt-isoform").collect();
    assert_eq!(truth.len(), 5);
    let (with, without) = (base.join("graph"), base.join("plain"));
    for d in [&with, &without] {
        let _ = fs::remove_dir_all(d);
    }
    mmom(&base, &["scan", "genome.fa", "--graph", "mito=mito.gfa", "--kmers", "table.ktab", "--no-provenance", "-o", with.to_str().unwrap()]);
    mmom(&base, &["scan", "genome.fa", "--kmers", "table.ktab", "--no-provenance", "-o", without.to_str().unwrap()]);
    let (ev_with, ev_without) = (rows(&with.join("events.tsv")), rows(&without.join("events.tsv")));
    let chains = rows(&with.join("chains.tsv"));
    for t in &truth {
        let e = event_of(t, &ev_with);
        assert_eq!(e["class"], "NUMT+MTPT", "{}: {e:?}", t["id"]);
        assert!(e["evidence"].contains("junction mito:mt:") && e["evidence"].contains(" isoform "), "{}: {}", t["id"], e["evidence"]);
        assert!(e["path"].split(',').any(|p| p == "plastid>mito>nuclear"), "{}: {}", t["id"], e["path"]);
        let e0 = event_of(t, &ev_without);
        assert!(!e0["evidence"].contains("junction"), "{}: {}", t["id"], e0["evidence"]);
        assert_ne!(e0["class"], "NUMT+MTPT", "{}", t["id"]);
        // its internal join, at the planted isoform's join
        let c: Vec<&Row> = chains.iter().filter(|c| c["event"] == e["event"]).collect();
        assert_eq!(c.len(), 1, "{}: {chains:?}", t["id"]);
        let (out, into) = planted_join(t);
        assert_eq!((c[0]["mito_join"].as_str(), c[0]["call"].as_str()), ("isoform", "isoform"), "{}: {:?}", t["id"], c[0]);
        assert_eq!((&c[0]["mito_out"], &c[0]["mito_into"]), (&out, &into), "{}", t["id"]);
    }
    // the graph: every segment on the assembled sequence, the links: the isoforms', no other, and no side path
    let graph = rows(&with.join("graph.tsv"));
    assert!(graph.iter().all(|s| s["placed"] != "-" && s["low"] == "false"), "{graph:?}");
    let links = rows(&with.join("links.tsv"));
    assert_eq!(links.iter().filter(|l| l["kind"] == "isoform").count(), 5);
    assert!(links.iter().all(|l| l["kind"] != "unplaced" && l["doubled"] == "false"));
    assert!(rows(&with.join("sidepaths.tsv")).is_empty());
    // without the graph, no graph tables
    assert!(!without.join("chains.tsv").exists() && !without.join("graph.tsv").exists());
}

#[test]
fn chains_read_the_would_be_join_and_change_no_other_table() {
    let base = chains_data();
    let truth: Vec<Row> = rows(&base.join("truth.tsv")).into_iter().filter(|t| t["kind"] == "numt+mtpt-isoform").collect();
    let (chained, plain, noiso) = (base.join("chained"), base.join("unchained"), base.join("noiso/chained"));
    for d in [&chained, &plain, &noiso] {
        let _ = fs::remove_dir_all(d);
    }
    mmom(&base, &["scan", "genome.fa", "--chains", "--kmers", "table.ktab", "--no-provenance", "-o", chained.to_str().unwrap()]);
    mmom(&base, &["scan", "genome.fa", "--kmers", "table.ktab", "--no-provenance", "-o", plain.to_str().unwrap()]);
    mmom(&base, &["scan", "genome.fa", "--chains", "--reads", "noiso/reads.fa", "--no-provenance", "-o", noiso.to_str().unwrap()]);
    let events = rows(&chained.join("events.tsv"));
    let (with, without) = (rows(&chained.join("chains.tsv")), rows(&noiso.join("chains.tsv")));
    for t in &truth {
        let e = event_of(t, &events);
        let (out, into) = planted_join(t);
        let c = with.iter().find(|c| c["event"] == e["event"]).unwrap_or_else(|| panic!("{}: no chain", t["id"]));
        assert_eq!(c["mito_join"], "unassembled", "{}: {c:?}", t["id"]);
        // where the two stretches agree, the join may lie a few bases either way: the same walk
        let place = |p: &str| -> (i64, String) {
            let f: Vec<&str> = p.split(':').collect();
            (f[1].parse().unwrap(), f[2].to_string())
        };
        let ((o, os), (i, is)) = (place(&c["mito_out"]), place(&c["mito_into"]));
        let ((to, tos), (ti, tis)) = (place(&out), place(&into));
        assert!(os == tos && is == tis && o - to == i - ti && (o - to).abs() <= 5, "{}: {c:?}, planted {out} {into}", t["id"]);
        // the isoform in the reads, above the nucleus's share
        assert_eq!(c["call"], "organelle_reads", "{}: {c:?}", t["id"]);
        assert_eq!(c["mito_missing"], "0", "{}: {c:?}", t["id"]);
        // and not, without its reads: the join is the nucleus's alone, or no molecule's
        let c = without.iter().find(|c| c["event"] == e["event"]).unwrap();
        assert!(matches!(c["call"].as_str(), "absent" | "nuclear_level"), "{}: {c:?}", t["id"]);
        assert_ne!(c["missing"], c["crossing"], "{}: {c:?}", t["id"]);
    }
    // every table but chains.tsv and the state as without --chains
    for f in fs::read_dir(&plain).unwrap() {
        let p = f.unwrap().path();
        let name = p.file_name().unwrap().to_string_lossy().into_owned();
        if name != "state.tsv" {
            assert!(fs::read(&p).unwrap() == fs::read(chained.join(&name)).unwrap(), "{name} changed with --chains");
        }
    }
    let state = fs::read_to_string(chained.join("state.tsv")).unwrap();
    assert!(state.contains("--chains") && !fs::read_to_string(plain.join("state.tsv")).unwrap().contains("--chains"));
}

/// Side paths, made once (see the module notes): a 200 kb nucleus holding a 2 kb NUMT of the 30 kb
/// mitogenome's 9,000-11,000, mutated (1 base in 12) between 9,600 and 10,400 only; a 20 kb
/// plastome; reads at a depth of 40 (organelles at 8 times it) and their table; and the
/// mitochondrion's graph: its sequence cut at 9,600 and 10,400 (depth 300, given as KC), a side
/// path through the NUMT's mutated middle (dp 5) and one of 800 random bases (DP 4), each from the
/// segment before the cut to the one after.
fn sidepath_data() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("sidepaths");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        let mut r = Rng(0x05ED_E9A7_2026);
        let (mut chr, mt, pt) = (r.seq(200_000), r.seq(30_000), r.seq(20_000));
        let mut numt = mt[9_000..11_000].to_vec();
        for i in (600..1_400).step_by(12) {
            numt[i] = match numt[i] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        chr.splice(100_000..100_000, numt.iter().copied());
        let fa = fasta(&[("chr1", "", &chr), ("mt", " organelle: mitochondrion", &mt), ("pt", " organelle: plastid:chloroplast", &pt)]);
        fs::write(base.join("source.fa"), fa).unwrap();
        fs::write(base.join("mt.fa"), fasta(&[("mt", "", &mt)])).unwrap();
        #[rustfmt::skip]
        mmom(&base, &["simulate", "source.fa", "-o", ".", "--kinds", "numt", "-n", "0", "--seed", "3", "--no-provenance",
            "--reads", "40", "--organelle-depth", "8", "--read-length", "4k-8k", "--het", "0"]);
        table(&base, "reads.fa", "table");
        let s = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        let kc = |b: &[u8]| 300 * b.len();
        let (a, b, c) = (&mt[..9_600], &mt[9_600..10_400], &mt[10_400..]);
        let side = &numt[600..1_400];
        let random = r.seq(800);
        let gfa = format!(
            "H\tVN:Z:1.0\nS\tA\t{}\tKC:i:{}\nS\tB\t{}\tKC:i:{}\nS\tC\t{}\tKC:i:{}\nS\tS\t{}\tdp:f:5\nS\tR\t{}\tDP:f:4\n\
             L\tA\t+\tB\t+\t0M\nL\tB\t+\tC\t+\t0M\nL\tC\t+\tA\t+\t0M\nL\tA\t+\tS\t+\t0M\nL\tS\t+\tC\t+\t0M\nL\tC\t-\tR\t-\t0M\nL\tR\t-\tA\t-\t0M\n",
            s(a),
            kc(a),
            s(b),
            kc(b),
            s(c),
            kc(c),
            s(side),
            s(&random),
        );
        fs::write(base.join("mito.gfa"), gfa).unwrap();
        base
    })
    .clone()
}

#[test]
fn side_paths_of_nuclear_dna_are_nuclear_copies_and_unread_ones_absent() {
    let base = sidepath_data();
    let (alone, scanned) = (base.join("graph"), base.join("scan"));
    for d in [&alone, &scanned] {
        let _ = fs::remove_dir_all(d);
    }
    mmom(&base, &["graph", "mito.gfa", "--assembled", "mt.fa", "--kmers", "table.ktab", "--no-provenance", "-o", alone.to_str().unwrap()]);
    mmom(&base, &["scan", "genome.fa", "--graph", "mito=mito.gfa", "--kmers", "table.ktab", "--no-provenance", "-o", scanned.to_str().unwrap()]);
    for (dir, nuclear) in [(&alone, "nuclear_depth"), (&scanned, "nuclear_copy")] {
        let p = rows(&dir.join("sidepaths.tsv"));
        assert_eq!(p.len(), 2, "{p:?}");
        assert_eq!((p[0]["segments"].as_str(), p[0]["embedded"].as_str(), p[0]["links"].as_str()), ("S", "true", "2"));
        assert_eq!(p[0]["verdict"], nuclear, "{:?}", p[0]);
        assert_eq!(p[0]["unsupported"], "0", "{:?}", p[0]);
        let d: f64 = p[0]["read_depth"].parse().unwrap();
        assert!((30.0..=50.0).contains(&d), "{:?}", p[0]);
        assert_eq!((p[1]["segments"].as_str(), p[1]["verdict"].as_str()), ("R", "absent"), "{:?}", p[1]);
        // the graph: A, B and C on the assembled sequence at its depth, S and R low and off it
        let g = rows(&dir.join("graph.tsv"));
        let placed: Vec<(&str, &str, &str)> = g.iter().map(|s| (s["segment"].as_str(), s["low"].as_str(), s["placed"].as_str())).collect();
        assert_eq!(placed, [("A", "false", "mt:0-9600:+"), ("B", "false", "mt:9600-10400:+"), ("C", "false", "mt:10400-30000:+"), ("S", "true", "-"), ("R", "true", "-")]);
        let links = rows(&dir.join("links.tsv"));
        assert_eq!(links.iter().filter(|l| l["kind"] == "assembled").count(), 3, "{links:?}");
        assert_eq!(links.iter().filter(|l| l["kind"] == "unplaced").count(), 4, "{links:?}");
    }
    // the nuclear share: all of S's own k-mers in the nucleus
    let p = rows(&scanned.join("sidepaths.tsv"));
    assert_eq!(p[0]["nuclear_share"], "1.000", "{:?}", p[0]);
}
