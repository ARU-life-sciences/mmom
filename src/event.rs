//! Events: alignments merged on the host side.
//!
//! One rule, stated so a count can be redone another way: alignments whose
//! host sides lie on one sequence at most `gap` bases apart are one event.
//! Its pieces keep their own places on the other side, in host order, so a
//! mosaic of separate stretches of the mitogenome, or a nuclear locus with
//! mitochondrial and plastid pieces, is one event with several pieces.

use std::collections::BTreeMap;

use crate::{Compartments, Match};

/// Alignments merged on the host side.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Event {
    /// `E1`, `E2`, ... in output order (by host compartment, sequence, start).
    pub id: String,
    /// The host compartment.
    pub host: usize,
    /// The host sequence.
    pub seq: usize,
    /// First host base.
    pub start: u64,
    /// One past the last host base.
    pub end: u64,
    /// The alignments (indices into the matches), in host order.
    pub pieces: Vec<usize>,
    /// The compartments the pieces come from, in compartment order.
    pub others: Vec<usize>,
    /// Host bases under some piece.
    pub host_bp: u64,
    /// Bases of the other compartments under some piece.
    pub other_bp: u64,
    /// The largest share of one other compartment's bases under the pieces
    /// (1 when a piece set covers all of it).
    pub extent: f64,
    /// Matching columns over all pieces.
    pub matches: u64,
    /// Alignment columns over all pieces.
    pub columns: u64,
    /// The smallest e-value of a piece.
    pub evalue: f64,
}

impl Event {
    /// Host bases from the first to the last.
    pub fn span(&self) -> u64 {
        self.end - self.start
    }

    /// Percent identity over all pieces' columns.
    pub fn identity(&self) -> f64 {
        if self.columns == 0 { 0.0 } else { 100.0 * self.matches as f64 / self.columns as f64 }
    }
}

/// Bases under a set of half-open intervals.
pub fn union_len(mut v: Vec<(u64, u64)>) -> u64 {
    v.sort_unstable();
    let mut total = 0;
    let mut cur: Option<(u64, u64)> = None;
    for (s, e) in v {
        match cur {
            Some((cs, ce)) if s <= ce => cur = Some((cs, ce.max(e))),
            Some((cs, ce)) => {
                total += ce - cs;
                cur = Some((s, e));
            }
            None => cur = Some((s, e)),
        }
    }
    total + cur.map_or(0, |(s, e)| e - s)
}

/// The events of `matches`, merged on their host (`b`) sides with at most
/// `gap` bases between neighbours, ordered by host compartment, sequence and
/// start, and numbered in that order.
pub fn events(comps: &Compartments, matches: &[Match], gap: u64) -> Vec<Event> {
    let mut order: Vec<usize> = (0..matches.len()).collect();
    order.sort_by(|&i, &j| {
        let (x, y) = (&matches[i], &matches[j]);
        (x.b.comp, x.b.seq, x.b.start, x.b.end, x.a, x.reverse).cmp(&(y.b.comp, y.b.seq, y.b.start, y.b.end, y.a, y.reverse))
    });
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut end = 0;
    for i in order {
        let b = matches[i].b;
        match groups.last_mut() {
            Some(g) if {
                let f = matches[g[0]].b;
                (f.comp, f.seq) == (b.comp, b.seq) && b.start <= end + gap
            } =>
            {
                g.push(i);
                end = end.max(b.end);
            }
            _ => {
                groups.push(vec![i]);
                end = b.end;
            }
        }
    }
    groups
        .into_iter()
        .enumerate()
        .map(|(n, pieces)| {
            let first = matches[pieces[0]].b;
            let host_bp = union_len(pieces.iter().map(|&i| (matches[i].b.start, matches[i].b.end)).collect());
            let mut other: BTreeMap<(usize, usize), Vec<(u64, u64)>> = BTreeMap::new();
            for &i in &pieces {
                let a = matches[i].a;
                other.entry((a.comp, a.seq)).or_default().extend(a.pieces(comps.seq_len(a.comp, a.seq)));
            }
            let mut by_comp: BTreeMap<usize, u64> = BTreeMap::new();
            for ((c, _), v) in other {
                *by_comp.entry(c).or_default() += union_len(v);
            }
            let extent = by_comp.iter().map(|(&c, &bp)| bp as f64 / comps.list[c].genome.total_len() as f64).fold(0.0, f64::max);
            Event {
                id: format!("E{}", n + 1),
                host: first.comp,
                seq: first.seq,
                start: pieces.iter().map(|&i| matches[i].b.start).min().unwrap(),
                end: pieces.iter().map(|&i| matches[i].b.end).max().unwrap(),
                others: by_comp.keys().copied().collect(),
                host_bp,
                other_bp: by_comp.values().sum(),
                extent,
                matches: pieces.iter().map(|&i| matches[i].matches).sum(),
                columns: pieces.iter().map(|&i| matches[i].columns).sum(),
                evalue: pieces.iter().map(|&i| matches[i].evalue).fold(f64::INFINITY, f64::min),
                pieces,
            }
        })
        .collect()
}

/// For each match, the index of the event it is in.
pub fn event_of(events: &[Event], n_matches: usize) -> Vec<usize> {
    let mut v = vec![usize::MAX; n_matches];
    for (e, ev) in events.iter().enumerate() {
        for &i in &ev.pieces {
            v[i] = e;
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use crate::{Compartments, Side};
    use mmat::Genome;

    fn comps() -> Compartments {
        let nuc = Genome::from_seqs([("chr1", "A".repeat(100_000)), ("chr2", "A".repeat(100_000))]);
        let mt = Genome::from_seqs([("mt", "A".repeat(10_000))]);
        Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false; 2], vec![Source::Default; 2]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
        ])
        .unwrap()
    }

    fn m(seq: usize, b: (u64, u64), a: (u64, u64)) -> Match {
        Match {
            a: Side { comp: 1, seq: 0, start: a.0, end: a.1 },
            b: Side { comp: 0, seq, start: b.0, end: b.1 },
            reverse: false,
            matches: (b.1 - b.0) * 99 / 100,
            mismatches: 0,
            gap_opens: 0,
            columns: b.1 - b.0,
            bits: 0.0,
            evalue: 1e-50,
        }
    }

    #[test]
    fn union() {
        assert_eq!(union_len(vec![(0, 10), (5, 20), (30, 40), (40, 41)]), 31);
        assert_eq!(union_len(vec![]), 0);
    }

    #[test]
    fn merge_by_gap() {
        let c = comps();
        // two pieces 1,500 apart on chr1, one 5,000 further on, one on chr2
        let ms = vec![m(0, (1000, 2000), (0, 1000)), m(0, (3500, 4000), (5000, 5500)), m(0, (9000, 9500), (0, 500)), m(1, (1000, 1200), (100, 300))];
        let ev = events(&c, &ms, 2000);
        assert_eq!(ev.len(), 3);
        assert_eq!((ev[0].start, ev[0].end, ev[0].pieces.len()), (1000, 4000, 2));
        assert_eq!((ev[0].host_bp, ev[0].other_bp), (1500, 1500));
        assert_eq!(ev[1].pieces, vec![2]);
        assert_eq!((ev[2].seq, ev[2].id.as_str()), (1, "E3"));
        // a wider gap joins the first three
        assert_eq!(events(&c, &ms, 5000).len(), 2);
    }

    #[test]
    fn extent_over_origin() {
        let c = comps();
        // the whole 10 kb circle in two pieces, one over the origin
        let ms = vec![m(0, (0, 6000), (6000, 12000)), m(0, (6000, 10000), (2000, 6000))];
        let ev = events(&c, &ms, 0);
        assert_eq!(ev.len(), 1);
        assert_eq!(ev[0].other_bp, 10_000);
        assert!((ev[0].extent - 1.0).abs() < 1e-12);
    }
}
