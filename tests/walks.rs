//! Reads across the side pieces of an organelle's graph. Pairs of recombining repeats are planted in
//! a random mitogenome (`mmom simulate --recombining`), whose recombinant forms the graph holds as
//! low side pieces with no k-mer of their own and the reads hold at a planted share of the
//! organelle's depth, or (for some pairs) not at all. `mmom graph --span` must find each read form's
//! molecules at about their share of those across the repeat (repeats.tsv's read_share: the
//! assembled form is read there too), and none of the others'; and leave the other tables as they
//! were.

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

/// The simulated genome, graph and reads, made once, in the directory returned: a nucleus of two
/// 250 kb chromosomes, an 80 kb mitogenome and a 50 kb plastome; 8 pairs of recombining repeats of
/// 150-800 bp, their recombinant forms read at 8-15% of the organelle's depth or (a third of them)
/// in no read; reads of 10-15 kb at a nuclear depth of 15, the organelles at 30 times it.
fn data() -> PathBuf {
    static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("walks");
        let _ = fs::remove_dir_all(&base);
        fs::create_dir_all(&base).unwrap();
        let mut r = Rng(0x0005_AA45_2027);
        let (mut fa, mut mt) = (Vec::new(), Vec::new());
        for (name, desc, n) in [("chr1", "", 250_000), ("chr2", "", 250_000), ("mt", " organelle: mitochondrion", 80_000), ("pt", " organelle: plastid:chloroplast", 50_000)] {
            let s = r.seq(n);
            if name == "mt" {
                mt = s.clone();
            }
            fa.extend_from_slice(format!(">{name}{desc}\n").as_bytes());
            for line in s.chunks(80) {
                fa.extend_from_slice(line);
                fa.push(b'\n');
            }
        }
        assert!(!mt.is_empty());
        fs::write(base.join("source.fa"), fa).unwrap();
        #[rustfmt::skip]
        mmom(&base, &["simulate", "source.fa", "-o", ".", "--kinds", "mtpt", "-n", "2", "--seed", "3", "--no-provenance",
            "--recombining", "8", "--repeat-length", "150-800", "--recombinant", "0.08-0.15",
            "--reads", "15", "--organelle-depth", "30", "--read-length", "10k-15k", "--unread", "0.33"]);
        // the edited mitogenome, as the graph's assembled sequence
        let text = fs::read_to_string(base.join("genome.fa")).unwrap();
        let rec = text.split('>').find(|r| r.starts_with("mt ")).unwrap();
        let seq: String = rec.lines().skip(1).collect();
        fs::write(base.join("mito.fa"), format!(">mt\n{seq}\n")).unwrap();
        base
    })
    .clone()
}

/// `mmom graph` on the simulated graph with the reads, into `name` under the data: `--span` or
/// not, on `threads` threads.
fn graph(name: &str, span: bool, threads: &str) -> PathBuf {
    let base = data();
    let out = base.join(name);
    let _ = fs::remove_dir_all(&out);
    let mut args = vec!["graph", "mito.gfa", "--assembled", "mito.fa", "--reads", "reads.fa", "--depth", "15", "--no-provenance", "-t", threads, "-o", out.to_str().unwrap()];
    if span {
        args.push("--span");
    }
    mmom(&base, &args);
    out
}

#[test]
fn side_pieces_are_read_at_their_planted_share_or_not_at_all() {
    let base = data();
    let repeats = rows(&base.join("repeats.tsv"));
    let count = |z: &str| repeats.iter().filter(|r| r["reads"] == z).count();
    assert!(repeats.len() >= 6 && count("none") >= 1 && count("all") >= 4, "{} repeats, {} unread", repeats.len(), count("none"));
    let out = graph("span", true, "4");
    let pieces = rows(&out.join("sidepaths.tsv"));
    let walks = rows(&out.join("sidespans.tsv"));
    let (mut checked, mut wrong) = (0, Vec::new());
    for r in &repeats {
        // about 50 reads hold each read walk here, so a seventh is one standard deviation
        let planted: f64 = r["read_share"].parse().unwrap();
        for name in r["pieces"].split(',') {
            let p = pieces.iter().find(|p| p["segments"] == name).unwrap_or_else(|| panic!("{name}: no piece"));
            assert_eq!(p["verdict"], "shared", "{name}");
            let mine: Vec<&Row> = walks.iter().filter(|w| w["piece"] == p["piece"]).collect();
            assert_eq!(mine.len(), 1, "{name}: one walk");
            let w = mine[0];
            checked += 1;
            let ok = match r["reads"].as_str() {
                "none" => w["call"] == "absent",
                _ => w["call"] == "minor_organelle" && w["share"].parse::<f64>().is_ok_and(|s| (s - planted).abs() <= 0.3 * planted),
            };
            if !ok {
                wrong.push(format!("{} {name} ({} bp, share {planted}, reads {}): {} share {} (crossing {}, with {} without {} other {}, anchors {} {})",
                    r["repeat"], r["length"], r["reads"], w["call"], w["share"], w["crossing"], w["with"], w["without"], w["other"], w["anchors_left"], w["anchors_right"]));
            }
        }
    }
    assert!(wrong.is_empty(), "{} of {checked} walks miscalled:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn a_piece_with_kmers_of_its_own_is_left_to_its_kmers() {
    // a low piece of random bases between two graph's-depth segments: its own k-mers test it (in
    // no read, absent), and it has no walk; the other walks are as they were
    let base = data();
    let gfa = fs::read_to_string(base.join("mito.gfa")).unwrap();
    let x = String::from_utf8(Rng(0x0005_AA45_2028).seq(1500)).unwrap();
    fs::write(base.join("mito_own.gfa"), format!("{gfa}S\tx1\t{x}\tDP:f:10\nL\ts1_1\t+\tx1\t+\t0M\nL\tx1\t+\ts1_3\t+\t0M\n")).unwrap();
    let out = base.join("own");
    let _ = fs::remove_dir_all(&out);
    mmom(&base, &["graph", "mito_own.gfa", "--assembled", "mito.fa", "--reads", "reads.fa", "--depth", "15", "--no-provenance", "--span", "-t", "4", "-o", out.to_str().unwrap()]);
    let p = rows(&out.join("sidepaths.tsv")).into_iter().find(|p| p["segments"] == "x1").expect("the piece");
    assert!(p["kmers"].parse::<u64>().unwrap() > 1000 && p["verdict"] == "absent", "{p:?}");
    let walks = rows(&out.join("sidespans.tsv"));
    assert!(!walks.is_empty() && walks.iter().all(|w| w["piece"] != p["piece"]));
    assert_eq!(fs::read(out.join("sidespans.tsv")).unwrap(), fs::read(graph("again", true, "4").join("sidespans.tsv")).unwrap());
}

#[test]
fn walks_change_no_other_table_and_are_the_same_at_any_thread_count() {
    let (with, without, one) = (graph("span4", true, "4"), graph("plain", false, "4"), graph("span1", true, "1"));
    assert!(with.join("sidespans.tsv").exists() && !without.join("sidespans.tsv").exists());
    for n in ["graph.tsv", "links.tsv", "sidepaths.tsv", "sidespans.tsv"] {
        let a = fs::read(with.join(n)).unwrap();
        if n != "sidespans.tsv" {
            assert_eq!(a, fs::read(without.join(n)).unwrap(), "{n} changed with --span");
        }
        assert_eq!(a, fs::read(one.join(n)).unwrap(), "{n} differs at 1 thread");
    }
    // a scan with the graph gives the same walks (its nuclear depth measured, not given: compare
    // what the reads hold)
    let base = data();
    let scan = base.join("scan");
    let _ = fs::remove_dir_all(&scan);
    mmom(&base, &["scan", "genome.fa", "--graph", "mito=mito.gfa", "--reads", "reads.fa", "--span", "--no-provenance", "-t", "4", "-o", scan.to_str().unwrap()]);
    let pick = |p: &Path| -> Vec<String> {
        rows(p).iter().map(|r| ["piece", "walk", "middle", "anchors_left", "anchors_right", "crossing", "placed", "with", "without", "other"].map(|c| r[c].clone()).join("\t")).collect()
    };
    assert_eq!(pick(&scan.join("sidespans.tsv")), pick(&with.join("sidespans.tsv")));
}
