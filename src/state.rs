//! A run's state: what a scan's slow steps found, kept in its directory as
//! [`FILE`] so a relative's genome can be added later without them
//! (`mmom relative RUN_DIR`).
//!
//! The slow steps are the gene calls on the organelles, the search, and the
//! gene calls on the nuclear sides of events. Everything after them (events,
//! two-way splits, directions, the tables) is quick and follows from them,
//! so a run rebuilt from its state with a relative added is the run a scan
//! with that relative would have made.
//!
//! The file is text: a header line, then one line per field or record, its
//! kind first:
//!
//! - `arg`: one argument of the scan (`--gap=2000`; the assembly last, after
//!   `--`), without the output directory and threads;
//! - `cwd`: the directory the scan ran in, which relative paths in the
//!   arguments are taken from;
//! - `compartment`: name, sequences, bases and a fingerprint of them
//!   (names, lengths, circularity, bases, other letters and soft-masking), so
//!   the assembly read again is known to be the same;
//! - `match`: an alignment as the search found it ([`Match`]);
//! - `gene`: a gene call ([`Gene`]).
//!
//! Compartments and sequences are named, and numbers written so they read
//! back exactly (floats as Rust's shortest exponent form).

use std::io::{self, BufRead, Write};
use std::path::{Path, PathBuf};

use crate::{Compartments, Error, Gene, Match, Result, Side};

/// The state's file name in a run's directory.
pub const FILE: &str = "state.tsv";

/// The header line's first field, and the format's version after it.
const HEADER: &str = "#mmom-state";
const VERSION: &str = "1";

/// A fingerprint of each compartment: (name, sequences, bases, hash).
pub fn fingerprints(comps: &Compartments) -> Vec<(String, usize, u64, u64)> {
    comps
        .list
        .iter()
        .map(|c| {
            let g = &c.genome;
            let mut h = Hash::default();
            for (s, &circular) in c.circular.iter().enumerate() {
                h.bytes(g.name(s).as_bytes());
                h.word(g.seq_len(s));
                h.word(circular as u64);
                for &w in g.words(s) {
                    h.word(w);
                }
                for r in g.runs(s) {
                    h.word(r.start);
                    h.word(r.end);
                    h.word(r.letter as u64);
                }
                for m in g.masked(s) {
                    h.word(m.start);
                    h.word(m.end);
                }
            }
            (c.name.clone(), g.len(), g.total_len(), h.0)
        })
        .collect()
}

/// A 64-bit hash for telling inputs apart (not for security).
struct Hash(u64);

impl Default for Hash {
    fn default() -> Hash {
        Hash(0x243F_6A88_85A3_08D3)
    }
}

impl Hash {
    fn word(&mut self, w: u64) {
        self.0 = (self.0.rotate_left(23) ^ w).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
    fn bytes(&mut self, b: &[u8]) {
        self.word(b.len() as u64);
        for c in b.chunks(8) {
            let mut x = [0u8; 8];
            x[..c.len()].copy_from_slice(c);
            self.word(u64::from_le_bytes(x));
        }
    }
}

/// Writes the state: the scan's arguments (`args`), the directory it ran in,
/// the compartments' fingerprints, the alignments as the search found them
/// (before any two-way split) and the gene calls.
pub fn write(w: &mut dyn Write, comps: &Compartments, args: &[String], cwd: &Path, matches: &[Match], genes: &[Gene]) -> io::Result<()> {
    writeln!(w, "{HEADER}\t{VERSION}\tmmom {}", env!("CARGO_PKG_VERSION"))?;
    for a in args {
        writeln!(w, "arg\t{}", escape(a))?;
    }
    writeln!(w, "cwd\t{}", escape(&cwd.to_string_lossy()))?;
    for (name, n, bp, h) in fingerprints(comps) {
        writeln!(w, "compartment\t{name}\t{n}\t{bp}\t{h:016x}")?;
    }
    let side = |s: &Side| format!("{}\t{}\t{}\t{}", comps.list[s.comp].name, escape(comps.list[s.comp].genome.name(s.seq)), s.start, s.end);
    for m in matches {
        writeln!(
            w,
            "match\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:e}\t{:e}",
            side(&m.a),
            side(&m.b),
            m.reverse as u8,
            m.matches,
            m.mismatches,
            m.gap_opens,
            m.columns,
            m.bits,
            m.evalue
        )?;
    }
    for g in genes {
        writeln!(
            w,
            "gene\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:e}\t{:e}",
            side(&g.place),
            g.reverse as u8,
            escape(&g.family),
            comps.list[g.set].name,
            g.model_len,
            g.hmm_from,
            g.hmm_to,
            g.bits,
            g.evalue
        )?;
    }
    Ok(())
}

/// Tabs, newlines and backslashes as `\t`, `\n`, `\\`.
fn escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('\t', "\\t").replace('\n', "\\n")
}

fn unescape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut it = s.chars();
    while let Some(c) = it.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match it.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some(o) => out.push(o),
            None => out.push('\\'),
        }
    }
    out
}

/// A state read from a file, its records not yet tied to compartments.
#[derive(Clone, Debug)]
pub struct Saved {
    /// The file.
    pub path: PathBuf,
    /// The scan's arguments.
    pub args: Vec<String>,
    /// The directory the scan ran in.
    pub cwd: PathBuf,
    compartments: Vec<(String, usize, u64, u64)>,
    matches: Vec<(usize, String)>,
    genes: Vec<(usize, String)>,
}

impl Saved {
    /// Reads a state file.
    pub fn read(path: &Path) -> Result<Saved> {
        let f = std::fs::File::open(path).map_err(|e| Error::Input { path: path.to_path_buf(), source: e.into() })?;
        Saved::from_reader(io::BufReader::new(f), path)
    }

    /// Reads a state from `r`, naming `path` in errors.
    pub fn from_reader(r: impl BufRead, path: &Path) -> Result<Saved> {
        let bad = |line: usize, what: String| Error::Input { path: path.to_path_buf(), source: anyhow::anyhow!("line {line}: {what}") };
        let mut s = Saved { path: path.to_path_buf(), args: Vec::new(), cwd: PathBuf::new(), compartments: Vec::new(), matches: Vec::new(), genes: Vec::new() };
        let mut cwd = None;
        for (i, line) in r.lines().enumerate() {
            let line = line.map_err(|e| Error::Input { path: path.to_path_buf(), source: e.into() })?;
            let n = i + 1;
            if n == 1 {
                let f: Vec<&str> = line.split('\t').collect();
                if f.first() != Some(&HEADER) {
                    return Err(bad(n, "not an mmom state file".into()));
                }
                if f.get(1) != Some(&VERSION) {
                    return Err(bad(n, format!("state format {} (this mmom reads {VERSION}): scan again", f.get(1).unwrap_or(&"?"))));
                }
                continue;
            }
            let (kind, rest) = line.split_once('\t').unwrap_or((line.as_str(), ""));
            match kind {
                "arg" => s.args.push(unescape(rest)),
                "cwd" => cwd = Some(PathBuf::from(unescape(rest))),
                "compartment" => {
                    let f: Vec<&str> = rest.split('\t').collect();
                    let parsed = (|| Some((f.first()?.to_string(), f.get(1)?.parse().ok()?, f.get(2)?.parse().ok()?, u64::from_str_radix(f.get(3)?, 16).ok()?)))();
                    s.compartments.push(parsed.ok_or_else(|| bad(n, format!("bad compartment line {rest:?}")))?);
                }
                "match" => s.matches.push((n, rest.to_string())),
                "gene" => s.genes.push((n, rest.to_string())),
                "" => {}
                k => return Err(bad(n, format!("unknown record {k:?}"))),
            }
        }
        s.cwd = cwd.ok_or_else(|| bad(0, "no cwd line".into()))?;
        Ok(s)
    }

    /// The alignments and gene calls, tied to `comps`, once they are known to
    /// be the scan's compartments (by their fingerprints).
    pub fn load(&self, comps: &Compartments) -> Result<(Vec<Match>, Vec<Gene>)> {
        let now = fingerprints(comps);
        if now != self.compartments {
            let was: Vec<String> = self.compartments.iter().map(|(c, n, bp, _)| format!("{c} {n} seqs {bp} bp")).collect();
            let is: Vec<String> = now.iter().map(|(c, n, bp, _)| format!("{c} {n} seqs {bp} bp")).collect();
            let what = if was == is { "the same sizes, other sequences".to_string() } else { format!("{} now, {} then", is.join(", "), was.join(", ")) };
            return Err(Error::Invalid(format!("{}: the assembly is not the one scanned ({what}): scan again", self.path.display())));
        }
        let bad = |line: usize, what: &str| Error::Input { path: self.path.clone(), source: anyhow::anyhow!("line {line}: {what}") };
        let comp = |name: &str| comps.list.iter().position(|c| c.name == name);
        let side = |f: &[&str]| -> Option<Side> {
            let c = comp(f[0])?;
            let seq = comps.list[c].genome.find(&unescape(f[1]))?;
            Some(Side { comp: c, seq, start: f[2].parse().ok()?, end: f[3].parse().ok()? })
        };
        let mut matches = Vec::with_capacity(self.matches.len());
        for (n, l) in &self.matches {
            let f: Vec<&str> = l.split('\t').collect();
            let m = (|| {
                if f.len() != 15 {
                    return None;
                }
                Some(Match {
                    a: side(&f[0..4])?,
                    b: side(&f[4..8])?,
                    reverse: f[8] == "1",
                    matches: f[9].parse().ok()?,
                    mismatches: f[10].parse().ok()?,
                    gap_opens: f[11].parse().ok()?,
                    columns: f[12].parse().ok()?,
                    bits: f[13].parse().ok()?,
                    evalue: f[14].parse().ok()?,
                })
            })();
            matches.push(m.ok_or_else(|| bad(*n, "bad match line"))?);
        }
        let mut genes = Vec::with_capacity(self.genes.len());
        for (n, l) in &self.genes {
            let f: Vec<&str> = l.split('\t').collect();
            let g = (|| {
                if f.len() != 12 {
                    return None;
                }
                Some(Gene {
                    place: side(&f[0..4])?,
                    reverse: f[4] == "1",
                    family: unescape(f[5]),
                    set: comp(f[6])?,
                    model_len: f[7].parse().ok()?,
                    hmm_from: f[8].parse().ok()?,
                    hmm_to: f[9].parse().ok()?,
                    bits: f[10].parse().ok()?,
                    evalue: f[11].parse().ok()?,
                })
            })();
            genes.push(g.ok_or_else(|| bad(*n, "bad gene line"))?);
        }
        Ok((matches, genes))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use mmat::Genome;

    fn comps(change: bool) -> Compartments {
        let nuc = Genome::from_seqs([("chr1", b"ACGTNNNNacgtACGTACGT".to_vec()), ("chr 2\tx", b"GGGGCCCCAAAATTTT".to_vec())]);
        let mt = Genome::from_seqs([("mt", if change { b"ACGTACGTACGTACGA".to_vec() } else { b"ACGTACGTACGTACGT".to_vec() })]);
        Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false, false], vec![Source::Header; 2]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
        ])
        .unwrap()
    }

    #[test]
    fn a_state_reads_back_exactly_and_only_for_the_same_assembly() {
        let c = comps(false);
        let side = |comp, seq, start, end| Side { comp, seq, start, end };
        let matches = vec![
            Match { a: side(1, 0, 2, 18), b: side(0, 1, 0, 16), reverse: true, matches: 14, mismatches: 2, gap_opens: 0, columns: 16, bits: 27.123456789012345, evalue: 1.5e-300 },
            Match { a: side(1, 0, 0, 10), b: side(0, 0, 3, 13), reverse: false, matches: 10, mismatches: 0, gap_opens: 1, columns: 11, bits: 83738.0, evalue: 0.0 },
        ];
        let genes = vec![Gene { place: side(1, 0, 14, 20), reverse: false, family: "rrn18\tx\\y".into(), set: 0, model_len: 1800, hmm_from: 1, hmm_to: 1799, bits: 1970.8, evalue: 3.55e-38 }];
        let args: Vec<String> = vec!["--gap=2000".into(), "--relative=a b\tc.fa=12.5".into(), "--".into(), "genome.fa".into()];
        let path = Path::new("run").join(FILE);
        let mut w = Vec::new();
        write(&mut w, &c, &args, Path::new("/some/where"), &matches, &genes).unwrap();
        let s = Saved::from_reader(&w[..], &path).unwrap();
        assert_eq!(s.args, args);
        assert_eq!(s.cwd, Path::new("/some/where"));
        let (m, g) = s.load(&c).unwrap();
        assert_eq!((m, g), (matches, genes));
        // one base of the mitochondrion changed: refused
        let e = s.load(&comps(true)).unwrap_err().to_string();
        assert!(e.contains("not the one scanned") && e.contains("the same sizes"), "{e}");
        // not a state file, or another version of one
        assert!(Saved::from_reader(&b"hit\tquery\n"[..], &path).unwrap_err().to_string().contains("not an mmom state file"));
        assert!(Saved::from_reader(&b"#mmom-state\t0\n"[..], &path).unwrap_err().to_string().contains("scan again"));
    }
}
