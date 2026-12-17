//! Organelle repeats, folded onto one copy.
//!
//! A plastid's inverted repeat, or a repeat in a mitogenome, gives a copy
//! elsewhere two equally good places on the organelle. mmom aligns each
//! organelle with itself, and every repeat of at least
//! [`Options::fold_identity`](crate::Options::fold_identity) percent identity
//! and [`Options::min_len`](crate::Options::min_len) columns becomes a rule
//! mapping its later copy onto its earlier one (by sequence, then start). The
//! bases a piece covers are then counted once, and a piece found at both
//! copies is one piece with an alternative place.

use mmat::align::{self, AlignOptions};
use mmat::paf::CigarTag;

use crate::{Compartments, Options, Result, Side};

/// A stretch of one sequence of a compartment, 0-based and half-open.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Place {
    /// The sequence's index in its compartment.
    pub seq: usize,
    /// First base.
    pub start: u64,
    /// One past the last base.
    pub end: u64,
}

impl Place {
    /// Number of bases.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// True if the place has no bases.
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }

    /// Bases shared with `other`.
    pub fn overlap(&self, other: &Place) -> u64 {
        if self.seq != other.seq { 0 } else { self.end.min(other.end).saturating_sub(self.start.max(other.start)) }
    }
}

/// Two copies of one repeat in an organelle: `second` folds onto `first`,
/// which comes first by sequence and start.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Repeat {
    /// The compartment.
    pub comp: usize,
    /// The copy kept.
    pub first: Place,
    /// The copy folded onto it.
    pub second: Place,
    /// The copies are inverted (as a plastid's IRa and IRb).
    pub reverse: bool,
    /// Percent identity of the self-alignment.
    pub identity: f64,
    /// Its columns.
    pub columns: u64,
}

/// The repeats of every organelle, and the folded genomes they give.
#[derive(Clone, Debug, Default)]
pub struct Folds {
    /// Every repeat, by compartment, then first and second copy.
    pub repeats: Vec<Repeat>,
    /// Per compartment, its repeats' indices.
    by_comp: Vec<Vec<usize>>,
    /// Per compartment and sequence, bases folded onto another copy.
    folded_bp: Vec<Vec<u64>>,
    /// Per compartment, its length once folded.
    folded_len: Vec<u64>,
}

impl Folds {
    /// No repeats: every compartment as it is.
    pub fn none(comps: &Compartments) -> Folds {
        Folds::from_repeats(comps, Vec::new())
    }

    /// Folds from a list of repeats (any order; exact repeats of one are dropped).
    pub fn from_repeats(comps: &Compartments, mut repeats: Vec<Repeat>) -> Folds {
        // longest first, so a near-copy of one kept (found from the other copy's side) is dropped
        repeats.sort_by(|a, b| {
            (a.comp, std::cmp::Reverse(a.columns), a.first, a.second, a.reverse).cmp(&(b.comp, std::cmp::Reverse(b.columns), b.first, b.second, b.reverse))
        });
        let mut kept: Vec<Repeat> = Vec::with_capacity(repeats.len());
        for r in repeats {
            let same = |k: &Repeat| {
                k.comp == r.comp
                    && k.reverse == r.reverse
                    && k.first.overlap(&r.first) * 10 >= r.first.len() * 9
                    && k.second.overlap(&r.second) * 10 >= r.second.len() * 9
            };
            if !kept.iter().any(same) {
                kept.push(r);
            }
        }
        let mut repeats = kept;
        repeats.sort_by_key(|r| (r.comp, r.first, r.second, r.reverse));
        let n = comps.list.len();
        let mut by_comp = vec![Vec::new(); n];
        for (i, r) in repeats.iter().enumerate() {
            by_comp[r.comp].push(i);
        }
        let mut folded_bp = Vec::with_capacity(n);
        let mut folded_len = Vec::with_capacity(n);
        for (c, comp) in comps.list.iter().enumerate() {
            let per_seq: Vec<u64> = (0..comp.genome.len())
                .map(|s| places_len(&by_comp[c].iter().map(|&i| repeats[i].second).filter(|p| p.seq == s).collect::<Vec<_>>()))
                .collect();
            folded_len.push(comp.genome.total_len() - per_seq.iter().sum::<u64>());
            folded_bp.push(per_seq);
        }
        Folds { repeats, by_comp, folded_bp, folded_len }
    }

    /// True if compartment `comp` has repeats to fold.
    pub fn has_repeats(&self, comp: usize) -> bool {
        self.by_comp.get(comp).is_some_and(|v| !v.is_empty())
    }

    /// The repeats of compartment `comp`.
    pub fn of(&self, comp: usize) -> impl Iterator<Item = &Repeat> {
        self.by_comp.get(comp).into_iter().flatten().map(|&i| &self.repeats[i])
    }

    /// Bases of sequence `seq` of compartment `comp` that fold onto another copy.
    pub fn folded_bp(&self, comp: usize, seq: usize) -> u64 {
        self.folded_bp[comp][seq]
    }

    /// The length of compartment `comp` once folded: each repeat counted once.
    pub fn folded_len(&self, comp: usize) -> u64 {
        self.folded_len[comp]
    }

    /// `p`, on compartment `comp`, folded: the parts in a later repeat copy
    /// moved onto the first copy, as often as that takes. Sorted.
    pub fn fold(&self, comp: usize, p: Place) -> Vec<Place> {
        let rules = &self.by_comp[comp];
        if rules.is_empty() {
            return vec![p];
        }
        let mut todo = vec![p];
        let mut done = Vec::new();
        // each move takes bases to an earlier place (a first copy ends before its second
        // starts), so this ends; the bound only caps the work on odd nests of repeats
        let mut moves = 0;
        while let Some(x) = todo.pop() {
            let best = rules
                .iter()
                .map(|&i| &self.repeats[i])
                .filter(|r| r.second.overlap(&x) > 0)
                .max_by(|a, b| a.second.overlap(&x).cmp(&b.second.overlap(&x)).then(b.first.cmp(&a.first)));
            match best {
                Some(r) if moves < 100_000 => {
                    moves += 1;
                    let (s, e) = (x.start.max(r.second.start), x.end.min(r.second.end));
                    if x.start < s {
                        todo.push(Place { start: x.start, end: s, ..x });
                    }
                    if e < x.end {
                        todo.push(Place { start: e, end: x.end, ..x });
                    }
                    // the same offsets into the first copy (reflected when inverted), kept within it
                    let flen = r.first.len();
                    let (o1, o2) = ((s - r.second.start).min(flen), (e - r.second.start).min(flen));
                    let m = if r.reverse {
                        Place { seq: r.first.seq, start: r.first.end - o2, end: r.first.end - o1 }
                    } else {
                        Place { seq: r.first.seq, start: r.first.start + o1, end: r.first.start + o2 }
                    };
                    if !m.is_empty() {
                        todo.push(m);
                    }
                }
                _ => done.push(x),
            }
        }
        done.sort();
        done
    }
}

impl Folds {
    /// One side of an alignment folded: split at the origin if it crosses it,
    /// then each part folded. Sorted.
    pub fn fold_side(&self, comps: &Compartments, s: &Side) -> Vec<Place> {
        let mut v: Vec<Place> = s
            .pieces(comps.seq_len(s.comp, s.seq))
            .flat_map(|(start, end)| self.fold(s.comp, Place { seq: s.seq, start, end }))
            .collect();
        v.sort();
        v
    }
}

/// The places sorted, with overlapping and touching ones on a sequence joined.
fn merged(places: &[Place]) -> Vec<Place> {
    let mut v = places.to_vec();
    v.sort();
    let mut out: Vec<Place> = Vec::with_capacity(v.len());
    for p in v {
        match out.last_mut() {
            Some(q) if q.seq == p.seq && p.start <= q.end => q.end = q.end.max(p.end),
            _ => out.push(p),
        }
    }
    out
}

/// Bases under a set of places (on any sequences).
pub fn places_len(places: &[Place]) -> u64 {
    merged(places).iter().map(Place::len).sum()
}

/// Bases under both of two sets of places.
pub fn shared(a: &[Place], b: &[Place]) -> u64 {
    let (a, b) = (merged(a), merged(b));
    let (mut i, mut j, mut n) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        n += a[i].overlap(&b[j]);
        if (a[i].seq, a[i].end) < (b[j].seq, b[j].end) {
            i += 1;
        } else {
            j += 1;
        }
    }
    n
}

/// Aligns each organelle with itself, as FastGA does
/// ([`mmat::align::align_each`], which leaves out each sequence's alignment
/// with itself), and returns its repeats: two places that don't overlap,
/// aligned at [`Options::fold_identity`](crate::Options::fold_identity)
/// percent identity or more over [`Options::min_len`](crate::Options::min_len)
/// columns or more.
///
/// The sequences are aligned unwrapped, so a repeat copy across a circular
/// sequence's origin comes back as two repeats (often the plastid's IRb):
/// each base still folds once. FastGA's seeds miss some repeats near its
/// floor of 100 bases that a blastn search of the organelle against itself
/// finds (one of 63 in five pilot genomes' organelles, a 117 bp repeat; it
/// found one, of 135 bp, that the search missed); its cost grows with
/// length, where the search's grows faster (its tracebacks from tandem
/// repeats near the main diagonal each run the whole sequence).
pub fn find(comps: &Compartments, opts: &Options) -> Result<Folds> {
    let mut repeats = Vec::new();
    for (c, comp) in comps.list.iter().enumerate().filter(|(_, comp)| !comp.is_nuclear()) {
        let g = &comp.genome;
        let mut ao = AlignOptions::default();
        ao.threads = opts.threads;
        ao.cigar = CigarTag::Eqx;
        // mmat keeps alignments whose mean span is `align_min` or more; a repeat of `min_len`
        // columns spans fewer bases where it has indels, so cut below it and leave the cut to
        // the columns test that follows
        ao.align_min = (opts.min_len * 9 / 10).clamp(51, u32::MAX as u64) as u32;
        align::align_each(g, None, &ao, |a| {
            let q = Place { seq: a.query.seq, start: a.query.start, end: a.query.end };
            let t = Place { seq: a.target.seq, start: a.target.start, end: a.target.end };
            if q.overlap(&t) > 0 {
                return Ok(());
            }
            let n = a.cigar.as_ref().map(|x| x.counts()).unwrap_or_default();
            let columns = n.columns();
            let identity = 100.0 * n.matches as f64 / columns.max(1) as f64;
            if columns >= opts.min_len && identity >= opts.fold_identity {
                let (first, second) = if q < t { (q, t) } else { (t, q) };
                repeats.push(Repeat { comp: c, first, second, reverse: a.reverse, identity, columns });
            }
            Ok(())
        })?;
    }
    Ok(Folds::from_repeats(comps, repeats))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use mmat::Genome;

    fn comps(len: u64) -> Compartments {
        let nuc = Genome::from_seqs([("chr1", "A".repeat(1000))]);
        let pt = Genome::from_seqs([("pt", "A".repeat(len as usize))]);
        Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("plastid", pt, vec![true], vec![Source::Header]),
        ])
        .unwrap()
    }

    fn p(start: u64, end: u64) -> Place {
        Place { seq: 0, start, end }
    }

    fn rep(first: Place, second: Place, reverse: bool) -> Repeat {
        Repeat { comp: 1, first, second, reverse, identity: 100.0, columns: first.len() }
    }

    #[test]
    fn inverted_repeat() {
        // a 16 kb plastid: IRa 8,000..11,000, IRb 13,000..16,000 inverted
        let c = comps(16_000);
        let f = Folds::from_repeats(&c, vec![rep(p(8000, 11000), p(13000, 16000), true)]);
        assert_eq!(f.folded_len(1), 13_000);
        assert_eq!(f.folded_bp(1, 0), 3_000);
        // IRb's first 500 bases are IRa's last 500
        assert_eq!(f.fold(1, p(13000, 13500)), vec![p(10500, 11000)]);
        // a stretch over the SSC-IRb border: the SSC part stays, the IRb part folds
        assert_eq!(f.fold(1, p(12500, 13500)), vec![p(10500, 11000), p(12500, 13000)]);
        // outside the repeat, nothing moves
        assert_eq!(f.fold(1, p(100, 200)), vec![p(100, 200)]);
        // the whole plastid folds to 13 kb
        assert_eq!(places_len(&f.fold(1, p(0, 16000))), 13_000);
        // a side over the origin is split there first
        let s = Side { comp: 1, seq: 0, start: 15_000, end: 16_200 };
        assert_eq!(f.fold_side(&c, &s), vec![p(0, 200), p(8000, 9000)]);
    }

    #[test]
    fn near_copies_of_one_repeat() {
        // the same IR found from both sides, ending a few bases apart: one repeat
        let c = comps(16_000);
        let mut r2 = rep(p(8003, 11000), p(13000, 15997), true);
        r2.columns = 2994;
        let f = Folds::from_repeats(&c, vec![r2, rep(p(8000, 11000), p(13000, 16000), true)]);
        assert_eq!(f.repeats.len(), 1);
        assert_eq!(f.repeats[0].first, p(8000, 11000));
    }

    #[test]
    fn shared_bases() {
        let a = [p(0, 100), p(50, 150), Place { seq: 1, start: 0, end: 10 }];
        let b = [p(100, 300), Place { seq: 1, start: 5, end: 50 }];
        assert_eq!(places_len(&a), 160);
        assert_eq!(shared(&a, &b), 55);
        assert_eq!(shared(&a, &[]), 0);
    }

    #[test]
    fn three_copies() {
        // a direct repeat at 1,000, 5,000 and 9,000 (500 bp): all fold onto the first
        let c = comps(12_000);
        let (a, b, d) = (p(1000, 1500), p(5000, 5500), p(9000, 9500));
        let f = Folds::from_repeats(&c, vec![rep(a, b, false), rep(a, d, false), rep(b, d, false), rep(a, b, false)]);
        assert_eq!(f.repeats.len(), 3, "the exact duplicate is dropped");
        assert_eq!(f.folded_len(1), 11_000);
        assert_eq!(f.fold(1, p(9100, 9200)), vec![p(1100, 1200)]);
        assert_eq!(f.fold(1, p(5100, 5200)), vec![p(1100, 1200)]);
        // nuclear sequences never fold
        assert_eq!(f.fold(0, p(1000, 1500)), vec![p(1000, 1500)]);
    }
}
