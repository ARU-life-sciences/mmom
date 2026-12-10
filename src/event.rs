//! Events: alignments merged on the host side.
//!
//! One rule, stated so a count can be redone another way: alignments whose
//! host sides lie on one sequence at most `gap` bases apart are one event.
//! Its pieces keep their own places on the other side, in host order, so a
//! mosaic of separate stretches of the mitogenome, or a nuclear locus with
//! mitochondrial and plastid pieces, is one event with several pieces.
//!
//! Organelle repeats ([`Folds`]) are then taken into account in two ways. An
//! alignment that only repeats a piece at another copy of an organelle repeat
//! (the same host bases against IRb as well as IRa) is not a piece of its own
//! but the piece's alternative place ([`Event::alts`]). And organelle bases
//! are counted on the folded organelle, each repeat once.

use std::collections::BTreeMap;

use crate::direction::{Carried, Direction};
use crate::fold::{Folds, Place, places_len, shared};
use crate::{Compartments, Match};

/// Alignments merged on the host side.
#[derive(Clone, Debug, Default, PartialEq)]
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
    /// Alignments that repeat a piece at another copy of an organelle repeat,
    /// as (alignment, the piece it repeats), in host order. They count in the
    /// host side (the span and host bases) but not in the organelle bases,
    /// columns or e-value.
    pub alts: Vec<(usize, usize)>,
    /// On an organelle host, the event at the first copy of the organelle
    /// repeat this one lies in (its host place folds mostly into that
    /// event's), as an index into the events.
    pub copy_of: Option<usize>,
    /// The compartments the pieces come from, in compartment order.
    pub others: Vec<usize>,
    /// Host bases under some alignment (piece or alternative place).
    pub host_bp: u64,
    /// Bases of the other compartments under some piece, on the folded
    /// organelles (each repeat counted once).
    pub other_bp: u64,
    /// The largest share of one other compartment's folded length under the
    /// pieces (1 when they cover all of it).
    pub extent: f64,
    /// Matching columns over all pieces.
    pub matches: u64,
    /// Alignment columns over all pieces.
    pub columns: u64,
    /// Mismatching columns over all pieces.
    pub mismatches: u64,
    /// The smallest e-value of a piece.
    pub evalue: f64,
    /// The genes its pieces carry ([`direction::assign`](crate::direction::assign)).
    pub genes: Vec<Carried>,
    /// Which way it moved ([`direction::assign`](crate::direction::assign)).
    pub direction: Direction,
}

impl Event {
    /// Host bases from the first to the last.
    pub fn span(&self) -> u64 {
        self.end - self.start
    }

    /// Substitutions per site between the two copies, Jukes-Cantor corrected,
    /// from the pieces' aligned bases (gaps left out); `None` when saturated
    /// (3 in 4 aligned bases differ) or nothing is aligned. As a measure of
    /// age it counts the changes on both copies since the transfer.
    pub fn divergence(&self) -> Option<f64> {
        let aligned = self.matches + self.mismatches;
        if aligned == 0 {
            return None;
        }
        let p = self.mismatches as f64 / aligned as f64;
        let x = 1.0 - 4.0 * p / 3.0;
        (x > 0.0).then(|| -0.75 * x.ln())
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

/// Of one event's alignments (in host order), the pieces and the alternative
/// places: alignment `j` repeats a piece `i` when they come from one
/// compartment, one of them lies in a later repeat copy, `j`'s host side is
/// at least 90% within `i`'s, and `j`'s folded other side at least 90% within
/// `i`'s. Alignments are taken by bit score (then length, then place), so the
/// best of the copies is the piece.
fn split_alts(matches: &[Match], folded: &[Vec<Place>], moved: &[bool], all: &[usize]) -> (Vec<usize>, Vec<(usize, usize)>) {
    let mut order = all.to_vec();
    order.sort_by(|&i, &j| {
        let (x, y) = (&matches[i], &matches[j]);
        y.bits.total_cmp(&x.bits).then(y.columns.cmp(&x.columns)).then((x.a, x.reverse, i).cmp(&(y.a, y.reverse, j)))
    });
    let mut pieces: Vec<usize> = Vec::with_capacity(all.len());
    let mut alts = Vec::new();
    for j in order {
        let mj = &matches[j];
        let fj = places_len(&folded[j]);
        let of = pieces.iter().copied().find(|&i| {
            let mi = &matches[i];
            let host = mi.b.end.min(mj.b.end).saturating_sub(mi.b.start.max(mj.b.start));
            mi.a.comp == mj.a.comp
                && (moved[i] || moved[j])
                && host * 10 >= mj.b.len() * 9
                && shared(&folded[i], &folded[j]) * 10 >= fj * 9
        });
        match of {
            Some(i) => alts.push((j, i)),
            None => pieces.push(j),
        }
    }
    let rank: BTreeMap<usize, usize> = all.iter().enumerate().map(|(r, &i)| (i, r)).collect();
    pieces.sort_by_key(|i| rank[i]);
    alts.sort_by_key(|(j, _)| rank[j]);
    (pieces, alts)
}

/// The events of `matches`, merged on their host (`b`) sides with at most
/// `gap` bases between neighbours, ordered by host compartment, sequence and
/// start, and numbered in that order; with alternative places and organelle
/// bases taken from `folds`.
pub fn events(comps: &Compartments, folds: &Folds, matches: &[Match], gap: u64) -> Vec<Event> {
    events_with_breaks(comps, folds, matches, gap, &[])
}

/// [`events`], never joining alignments across a break, given as (host
/// compartment, sequence, position): one ending at or before it and one
/// starting at or after it are different events.
pub fn events_with_breaks(comps: &Compartments, folds: &Folds, matches: &[Match], gap: u64, breaks: &[(usize, usize, u64)]) -> Vec<Event> {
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
                (f.comp, f.seq) == (b.comp, b.seq)
                    && b.start <= end + gap
                    && !breaks.iter().any(|&(c, s, p)| (c, s) == (b.comp, b.seq) && end <= p && b.start >= p)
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
    // each alignment's other side on the folded organelle, and whether folding moved any of it
    let folded: Vec<Vec<Place>> = matches.iter().map(|m| folds.fold_side(comps, &m.a)).collect();
    let moved: Vec<bool> = matches
        .iter()
        .zip(&folded)
        .map(|(m, f)| {
            let plain: Vec<Place> = m.a.pieces(comps.seq_len(m.a.comp, m.a.seq)).map(|(start, end)| Place { seq: m.a.seq, start, end }).collect();
            places_len(&plain) != places_len(f) || shared(&plain, f) != places_len(&plain)
        })
        .collect();
    let mut evs: Vec<Event> = groups
        .into_iter()
        .enumerate()
        .map(|(n, all)| {
            let (pieces, alts) = split_alts(matches, &folded, &moved, &all);
            let first = matches[pieces[0]].b;
            // the host side: every alignment, alternative places included
            let host_bp = union_len(all.iter().map(|&i| (matches[i].b.start, matches[i].b.end)).collect());
            let mut other: BTreeMap<usize, Vec<Place>> = BTreeMap::new();
            for &i in &pieces {
                other.entry(matches[i].a.comp).or_default().extend(&folded[i]);
            }
            let by_comp: BTreeMap<usize, u64> = other.into_iter().map(|(c, v)| (c, places_len(&v))).collect();
            let extent = by_comp.iter().map(|(&c, &bp)| bp as f64 / folds.folded_len(c).max(1) as f64).fold(0.0, f64::max);
            Event {
                id: format!("E{}", n + 1),
                host: first.comp,
                seq: first.seq,
                start: all.iter().map(|&i| matches[i].b.start).min().unwrap(),
                end: all.iter().map(|&i| matches[i].b.end).max().unwrap(),
                others: by_comp.keys().copied().collect(),
                host_bp,
                other_bp: by_comp.values().sum(),
                extent,
                matches: pieces.iter().map(|&i| matches[i].matches).sum(),
                columns: pieces.iter().map(|&i| matches[i].columns).sum(),
                mismatches: pieces.iter().map(|&i| matches[i].mismatches).sum(),
                evalue: pieces.iter().map(|&i| matches[i].evalue).fold(f64::INFINITY, f64::min),
                pieces,
                alts,
                copy_of: None,
                genes: Vec::new(),
                direction: Direction::default(),
            }
        })
        .collect();
    // an event in a later copy of a repeat of its (organelle) host: the event at the first copy
    for e in 0..evs.len() {
        let ev = &evs[e];
        if comps.list[ev.host].is_nuclear() || !folds.has_repeats(ev.host) {
            continue;
        }
        let own = Place { seq: ev.seq, start: ev.start, end: ev.end };
        let f = folds.fold(ev.host, own);
        if f == [own] {
            continue;
        }
        let total = places_len(&f);
        let best = evs
            .iter()
            .enumerate()
            .filter(|&(o, x)| o != e && x.host == ev.host)
            .map(|(o, x)| (shared(&f, &[Place { seq: x.seq, start: x.start, end: x.end }]), o))
            .filter(|&(n, _)| n > 0 && n * 2 >= total)
            .max_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
        evs[e].copy_of = best.map(|(_, o)| o);
    }
    evs
}

/// For each match, the index of the event it is in.
pub fn event_of(events: &[Event], n_matches: usize) -> Vec<usize> {
    let mut v = vec![usize::MAX; n_matches];
    for (e, ev) in events.iter().enumerate() {
        for &i in ev.pieces.iter().chain(ev.alts.iter().map(|(j, _)| j)) {
            v[i] = e;
        }
    }
    v
}

/// For each match, the piece it repeats at another repeat copy, if it is an
/// alternative place.
pub fn repeat_of(events: &[Event], n_matches: usize) -> Vec<Option<usize>> {
    let mut v = vec![None; n_matches];
    for ev in events {
        for &(j, i) in &ev.alts {
            v[j] = Some(i);
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use crate::fold::Repeat;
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
            bits: (b.1 - b.0) as f64,
            evalue: 1e-50,
        }
    }

    fn none(c: &Compartments) -> Folds {
        Folds::none(c)
    }

    /// The 10 kb mitogenome with a 1 kb inverted repeat: 2,000..3,000 and 7,000..8,000.
    fn ir(c: &Compartments) -> Folds {
        let p = |start, end| Place { seq: 0, start, end };
        Folds::from_repeats(c, vec![Repeat { comp: 1, first: p(2000, 3000), second: p(7000, 8000), reverse: true, identity: 100.0, columns: 1000 }])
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
        let ev = events(&c, &none(&c), &ms, 2000);
        assert_eq!(ev.len(), 3);
        assert_eq!((ev[0].start, ev[0].end, ev[0].pieces.len()), (1000, 4000, 2));
        assert_eq!((ev[0].host_bp, ev[0].other_bp), (1500, 1500));
        assert_eq!(ev[1].pieces, vec![2]);
        assert_eq!((ev[2].seq, ev[2].id.as_str()), (1, "E3"));
        // a wider gap joins the first three
        assert_eq!(events(&c, &none(&c), &ms, 5000).len(), 2);
    }

    #[test]
    fn extent_over_origin() {
        let c = comps();
        // the whole 10 kb circle in two pieces, one over the origin
        let ms = vec![m(0, (0, 6000), (6000, 12000)), m(0, (6000, 10000), (2000, 6000))];
        let ev = events(&c, &none(&c), &ms, 0);
        assert_eq!(ev.len(), 1);
        assert_eq!(ev[0].other_bp, 10_000);
        assert!((ev[0].extent - 1.0).abs() < 1e-12);
    }

    #[test]
    fn repeat_copy_is_an_alternative_place() {
        let c = comps();
        let f = ir(&c);
        // chr1 1,000..1,800 matches 2,100..2,900 (+) and its inverted copy 7,100..7,900 (-);
        // chr1 5,000..5,500 matches 7,500..8,000 only
        let mut alt = m(0, (1000, 1800), (7100, 7900));
        alt.reverse = true;
        let ms = vec![alt, m(0, (1000, 1800), (2100, 2900)), m(0, (5000, 5500), (7500, 8000))];
        let ev = events(&c, &f, &ms, 5000);
        assert_eq!(ev.len(), 1);
        // equal scores: the place in the first copy is the piece
        assert_eq!(ev[0].pieces, vec![1, 2]);
        assert_eq!(ev[0].alts, vec![(0, 1)]);
        assert_eq!(repeat_of(&ev, 3), vec![Some(1), None, None]);
        assert_eq!(event_of(&ev, 3), vec![0, 0, 0]);
        // 2,100..2,900, and 7,500..8,000 folded onto 2,000..2,500: 900 bases of 9,000
        assert_eq!(ev[0].other_bp, 900);
        assert!((ev[0].extent - 900.0 / 9000.0).abs() < 1e-12);
        // with no folding, the same alignments are three pieces
        let ev = events(&c, &none(&c), &ms, 5000);
        assert_eq!((ev[0].pieces.len(), ev[0].alts.len(), ev[0].other_bp), (3, 0, 1700));
    }

    #[test]
    fn alternative_place_counts_on_the_host_side() {
        // found in Acer (E1848): the alternative place starts 4 host bases before its
        // piece, and the event's span and host bases include them
        let c = comps();
        let mut alt = m(0, (996, 1800), (7100, 7904));
        alt.reverse = true;
        alt.bits = 700.0;
        let ms = vec![alt, m(0, (1000, 1800), (2100, 2900))];
        let ev = events(&c, &ir(&c), &ms, 2000);
        assert_eq!((ev[0].pieces.clone(), ev[0].alts.clone()), (vec![1], vec![(0, 1)]));
        assert_eq!((ev[0].start, ev[0].end, ev[0].host_bp), (996, 1800, 804));
        // the organelle side counts the piece only
        assert_eq!(ev[0].other_bp, 800);
    }

    #[test]
    fn same_place_twice_without_a_repeat_stays() {
        // two alignments of one host stretch to different places, neither in a repeat
        let c = comps();
        let ms = vec![m(0, (1000, 1800), (100, 900)), m(0, (1000, 1800), (4100, 4900))];
        let ev = events(&c, &ir(&c), &ms, 2000);
        assert_eq!((ev[0].pieces.len(), ev[0].alts.len()), (2, 0));
    }

    #[test]
    fn divergence_is_jukes_cantor_over_aligned_bases() {
        let e = |matches, mismatches, columns| Event { matches, mismatches, columns, ..Event::default() };
        // 10% of aligned bases differ, gaps aside: -3/4 ln(1 - 4/3 x 0.1)
        let d = e(900, 100, 1100).divergence().unwrap();
        assert!((d - 0.107326).abs() < 1e-5, "{d}");
        assert_eq!(e(1000, 0, 1000).divergence(), Some(0.0));
        assert_eq!(e(250, 750, 1000).divergence(), None);
        assert_eq!(e(0, 0, 0).divergence(), None);
    }
}
