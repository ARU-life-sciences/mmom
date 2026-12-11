//! The search: organelles against the nucleus, and organelle against organelle,
//! with mmat's dc-megablast.

use mmat::Genome;
use mmat::search::{self, SearchOptions};

use crate::{Compartments, Options, Result};

/// One side of an alignment: a stretch of one sequence of one compartment,
/// 0-based and half-open on the forward strand. On a circular sequence `end`
/// can pass the sequence's length: the stretch then runs over the origin, to
/// `end - length`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Side {
    /// The compartment's index in [`Compartments::list`].
    pub comp: usize,
    /// The sequence's index in its compartment.
    pub seq: usize,
    /// First base.
    pub start: u64,
    /// One past the last base (past the length when the stretch crosses the origin).
    pub end: u64,
}

impl Side {
    /// Number of bases.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// True if the stretch has no bases.
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }

    /// The stretch as at most two pieces within a sequence of `len` bases:
    /// one, or two when it crosses the origin.
    pub fn pieces(&self, len: u64) -> impl Iterator<Item = (u64, u64)> {
        let (a, b) = if self.end <= len { ((self.start, self.end), None) } else { ((self.start, len), Some((0, self.end - len))) };
        std::iter::once(a).chain(b)
    }
}

/// One alignment between two compartments. `a` is the query side, `b` the
/// searched side, which is also the host of the event the alignment joins: the
/// nucleus, or of two organelles the mitochondrion (else the larger).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Match {
    /// The query side (an organelle).
    pub a: Side,
    /// The host side.
    pub b: Side,
    /// `a` aligns with the reverse strand of `b`.
    pub reverse: bool,
    /// Columns with the same base on both sides.
    pub matches: u64,
    /// Columns with different bases.
    pub mismatches: u64,
    /// Runs of gaps.
    pub gap_opens: u64,
    /// Alignment columns: matches, mismatches and gaps.
    pub columns: u64,
    /// Bit score.
    pub bits: f64,
    /// e-value.
    pub evalue: f64,
}

impl Match {
    /// The alignment cut in two at host position `p` (inside its host side):
    /// the part before `p` and the part from it. The other side is cut in
    /// proportion, as are the counts and the bit score; the e-value is kept.
    /// An approximation where the alignment has gaps near `p`.
    pub fn split_at_host(&self, p: u64) -> (Match, Match) {
        let f = (p - self.b.start) as f64 / self.b.len().max(1) as f64;
        let da = (f * self.a.len() as f64).round() as u64;
        let (a1, a2) = if self.reverse {
            (Side { start: self.a.end - da, ..self.a }, Side { end: self.a.end - da, ..self.a })
        } else {
            (Side { end: self.a.start + da, ..self.a }, Side { start: self.a.start + da, ..self.a })
        };
        let part = |x: u64| (x as f64 * f).round() as u64;
        let first = Match {
            a: a1,
            b: Side { end: p, ..self.b },
            matches: part(self.matches),
            mismatches: part(self.mismatches),
            gap_opens: part(self.gap_opens),
            columns: part(self.columns),
            bits: self.bits * f,
            ..*self
        };
        let second = Match {
            a: a2,
            b: Side { start: p, ..self.b },
            matches: self.matches - first.matches,
            mismatches: self.mismatches - first.mismatches,
            gap_opens: self.gap_opens - first.gap_opens,
            columns: self.columns - first.columns,
            bits: self.bits - first.bits,
            ..*self
        };
        (first, second)
    }

    /// Percent identity: matches over columns, as BLAST's `pident`.
    pub fn identity(&self) -> f64 {
        if self.columns == 0 { 0.0 } else { 100.0 * self.matches as f64 / self.columns as f64 }
    }
}

/// The host of two compartments: the nucleus; of two organelles, the
/// mitochondrion; else the larger, then the first.
pub fn host(comps: &Compartments, x: usize, y: usize) -> usize {
    let (cx, cy) = (&comps.list[x], &comps.list[y]);
    if cx.is_nuclear() {
        return x;
    }
    if cy.is_nuclear() {
        return y;
    }
    if cx.name == "mito" {
        return x;
    }
    if cy.name == "mito" {
        return y;
    }
    let (lx, ly) = (cx.genome.total_len(), cy.genome.total_len());
    if ly > lx || (ly == lx && y < x) { y } else { x }
}

/// The searches to run, as (query compartments, host compartment): every
/// organelle against the nucleus, then for each organelle the others it hosts.
pub fn plan(comps: &Compartments) -> Vec<(Vec<usize>, usize)> {
    let orgs: Vec<usize> = (1..comps.list.len()).collect();
    let mut out = vec![(orgs.clone(), 0)];
    for &h in &orgs {
        let q: Vec<usize> = orgs.iter().copied().filter(|&o| o != h && host(comps, o, h) == h).collect();
        if !q.is_empty() {
            out.push((q, h));
        }
    }
    out
}

/// Query sequences for one search, each circular one with its first bases
/// appended.
struct Queries {
    genome: Genome,
    /// Per query sequence: (compartment, sequence, length, circular).
    origin: Vec<(usize, usize, u64, bool)>,
}

fn queries(comps: &Compartments, which: &[usize], wrap: u64) -> Queries {
    let mut seqs = Vec::new();
    let mut origin = Vec::new();
    for &c in which {
        let comp = &comps.list[c];
        for s in 0..comp.genome.len() {
            let len = comp.genome.seq_len(s);
            let mut v = Vec::with_capacity(len as usize);
            comp.genome.letters(s, 0, len, &mut v);
            let circular = comp.circular[s];
            if circular {
                comp.genome.letters(s, 0, wrap.min(len), &mut v);
            }
            seqs.push((comp.genome.name(s).to_string(), v));
            origin.push((c, s, len, circular));
        }
    }
    Queries { genome: Genome::from_seqs(seqs), origin }
}

/// Runs every search of [`plan`] and returns the alignments kept: e-value at
/// most [`Options::evalue`], at least [`Options::min_len`] columns, and on a
/// circular query, none that only repeat part of another across the origin.
/// In search order: by search, query, then as mmat gives them.
pub fn find(comps: &Compartments, opts: &Options) -> Result<Vec<Match>> {
    let mut out = Vec::new();
    for (which, h) in plan(comps) {
        let q = queries(comps, &which, opts.wrap);
        let target = &comps.list[h].genome;
        let mut so = SearchOptions::default();
        so.evalue = opts.evalue;
        so.threads = opts.threads;
        // every place in every sequence, not blastn's 500 sequences per query
        so.max_target_seqs = target.len().max(1);
        search::search(&q.genome, target, &so, |qi, hits| {
            let (comp, seq, len, circular) = q.origin[qi];
            let mut kept: Vec<Match> = hits
                .iter()
                // an alignment wholly within the appended copy repeats one before it
                .filter(|hit| hit.aln.query.start < len)
                .filter_map(|hit| {
                    let n = hit.aln.counts(&q.genome, target);
                    let columns = n.columns();
                    (columns >= opts.min_len).then_some(Match {
                        a: Side { comp, seq, start: hit.aln.query.start, end: hit.aln.query.end },
                        b: Side { comp: h, seq: hit.aln.target.seq, start: hit.aln.target.start, end: hit.aln.target.end },
                        reverse: hit.aln.reverse,
                        matches: n.matches,
                        mismatches: n.mismatches,
                        gap_opens: n.gap_opens,
                        columns,
                        bits: hit.bits,
                        evalue: hit.evalue,
                    })
                })
                .collect();
            if circular {
                drop_repeats_across_origin(&mut kept, len);
            }
            out.extend(kept);
            Ok(())
        })?;
    }
    Ok(out)
}

/// On a circular query searched with its start appended, an alignment over the
/// origin can come with a second alignment of part of it: the same host bases
/// against the query's start (or its end). Drops each alignment whose host
/// side lies within another's on the same strand, and whose query side lies
/// within the other's, as it is or moved on by one length.
fn drop_repeats_across_origin(v: &mut Vec<Match>, len: u64) {
    let crossing: Vec<usize> = (0..v.len()).filter(|&i| v[i].a.end > len).collect();
    if crossing.is_empty() {
        return;
    }
    let within = |x: &Match, y: &Match| {
        x.b.seq == y.b.seq
            && x.reverse == y.reverse
            && y.b.start <= x.b.start
            && x.b.end <= y.b.end
            && ((y.a.start <= x.a.start && x.a.end <= y.a.end)
                || (y.a.start <= x.a.start + len && x.a.end + len <= y.a.end))
    };
    let mut keep = vec![true; v.len()];
    for i in 0..v.len() {
        if crossing.iter().any(|&j| j != i && keep[j] && within(&v[i], &v[j])) {
            keep[i] = false;
        }
    }
    let mut k = keep.into_iter();
    v.retain(|_| k.next().unwrap());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(a: (u64, u64), b: (u64, u64)) -> Match {
        Match {
            a: Side { comp: 1, seq: 0, start: a.0, end: a.1 },
            b: Side { comp: 0, seq: 0, start: b.0, end: b.1 },
            reverse: false,
            matches: 0,
            mismatches: 0,
            gap_opens: 0,
            columns: 0,
            bits: 0.0,
            evalue: 0.0,
        }
    }

    #[test]
    fn origin_repeats_dropped() {
        // a 1,000-base circle: an alignment over the origin (900..1,200, host 100..400) and
        // the same host stretch's end again against the query's start (0..200, host 200..400)
        let mut v = vec![m((900, 1200), (100, 400)), m((0, 200), (200, 400)), m((300, 500), (5000, 5200))];
        drop_repeats_across_origin(&mut v, 1000);
        assert_eq!(v, vec![m((900, 1200), (100, 400)), m((300, 500), (5000, 5200))]);
    }

    #[test]
    fn pieces_over_origin() {
        let s = Side { comp: 1, seq: 0, start: 900, end: 1200 };
        assert_eq!(s.pieces(1000).collect::<Vec<_>>(), vec![(900, 1000), (0, 200)]);
        let s = Side { comp: 1, seq: 0, start: 100, end: 200 };
        assert_eq!(s.pieces(1000).collect::<Vec<_>>(), vec![(100, 200)]);
    }
}
