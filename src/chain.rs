//! Chains: plastid DNA that reached the nucleus through the mitochondrion,
//! told apart from two inserts that happen to lie side by side.
//!
//! A nuclear event holding both mitochondrial and plastid pieces has, inside
//! it, places where a plastid stretch meets mitochondrial DNA: its **internal
//! joins** ([`find`]). If the plastid DNA came through the mitochondrion (an
//! MTPT carried into the nucleus with its mitochondrial surroundings, a
//! NUMT+MTPT), the mitochondrion holds the same join: on its assembled
//! sequence, in one of its isoforms ([`crate::graph`]), or at least in some
//! of its molecules, which the reads hold. If a NUPT and a NUMT went in
//! separately and lie side by side, the join is the nucleus's own and no
//! mitochondrial molecule has it.
//!
//! Each join is read two ways. On the nucleus, the k-mers crossing it (as in
//! [`crate::reads`]) must be in the reads, or the join is the assembly's
//! making. On the mitochondrion, the would-be join is found from the
//! mitochondrial pieces each side of it: one alignment running across it
//! (the join is the assembled sequence's), two whose mitochondrial ends meet
//! within [`crate::Options::min_len`] (likewise), two that an isoform join of
//! the graph puts together, or two that nothing assembled puts together; the
//! mitochondrion's bases across that join are then counted in the reads. A
//! join the assembly, the graph or the reads (above the nucleus's share)
//! give to the mitochondrion says the chain was carried as a unit; one at the
//! nucleus's depth or absent says nothing of the kind. The read counts give
//! no direction vote: only the alignments do (the junction line).
//!
//! Positions on the organelle side are mapped from the host side in
//! proportion along an alignment, so they are approximate where it has gaps.

use crate::graph::{Join, Point, near};
use crate::reads::{Profile, fetch, median};
use crate::{Compartments, Event, Match, Options};

/// Bases each side of a join in its windows, past the k-mer.
const PAD: usize = 0;

/// What the mitochondrion holds of an internal join.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum OrganelleJoin {
    /// One alignment runs across it, or two meet on the assembled sequence:
    /// the assembled mitochondrion has it.
    Assembled,
    /// An isoform join of the graph puts the two mitochondrial pieces
    /// together (the link, as `u8+>u10-`).
    Isoform(String),
    /// Nothing assembled puts the two together.
    Unassembled,
    /// The mitochondrion has no piece on the plastid side: a plastid stretch
    /// beside mitochondrial DNA, not carried in it.
    NoMtpt,
}

impl OrganelleJoin {
    /// The name in `chains.tsv`.
    pub fn name(&self) -> &'static str {
        match self {
            OrganelleJoin::Assembled => "assembled",
            OrganelleJoin::Isoform(_) => "isoform",
            OrganelleJoin::Unassembled => "unassembled",
            OrganelleJoin::NoMtpt => "no_mtpt",
        }
    }
}

/// One internal join of a nuclear event.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Chain {
    /// The event (an index into the events).
    pub event: usize,
    /// The join on the host: between bases `pos - 1` and `pos`.
    pub pos: u64,
    /// The plastid stretch lies before the join on the host (else after it).
    pub plastid_before: bool,
    /// What the mitochondrion holds of it.
    pub join: OrganelleJoin,
    /// The would-be mitochondrial join, walking the host forward: where the
    /// piece before it arrives and where the piece after it goes on.
    pub mito: Option<(Point, Point)>,
    /// What the reads say ([`assess`]), with reads.
    pub reads: Option<ChainReads>,
}

/// K-mer counts across one join.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Counts {
    /// Crossing k-mers of a/c/g/t.
    pub crossing: usize,
    /// Of them, absent from the reads.
    pub missing: usize,
    /// Their median count in the reads.
    pub cross: Option<f64>,
    /// Their median copies in the nucleus, and in the mitochondrion.
    pub copies: (Option<f64>, Option<f64>),
}

/// What the reads say of an internal join.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ChainReads {
    /// Across the join on the nucleus.
    pub nuclear: Counts,
    /// Across the would-be join on the mitochondrion.
    pub organelle: Option<Counts>,
    /// The nucleus's depth over all its copies.
    pub depth: f64,
    /// The nucleus's copies of each place (its ploidy).
    pub ploidy: u32,
    /// The call.
    pub call: ChainCall,
}

/// What an internal join is, by the alignments and the reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ChainCall {
    /// The nucleus's join is not in the reads: the assembly made it.
    Unsupported,
    /// In the reads below half of one nuclear haplotype's depth (a quarter
    /// of the nucleus's in a diploid).
    Low,
    /// The mitochondrion's assembled sequence holds the join: carried as a unit.
    Assembled,
    /// An isoform of the mitochondrion's graph holds it: carried as a unit.
    Isoform,
    /// Mitochondrial molecules the assembly lacks hold it, read above the
    /// nucleus's share: carried as a unit, in an isoform the graph lacks.
    OrganelleReads,
    /// The mitochondrion's would-be join is read at the nucleus's depth only:
    /// no sign the mitochondrion holds it.
    NuclearLevel,
    /// No read holds the mitochondrion's would-be join: two inserts side by
    /// side, or a join the mitochondrion has since lost.
    Absent,
    /// The mitochondrion has no piece on the plastid side.
    NoMtpt,
}

impl ChainCall {
    /// Every call, in table order.
    pub const ALL: [ChainCall; 8] = [
        ChainCall::Assembled,
        ChainCall::Isoform,
        ChainCall::OrganelleReads,
        ChainCall::NuclearLevel,
        ChainCall::Absent,
        ChainCall::NoMtpt,
        ChainCall::Low,
        ChainCall::Unsupported,
    ];

    /// The name in `chains.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            ChainCall::Unsupported => "unsupported",
            ChainCall::Low => "low",
            ChainCall::Assembled => "assembled",
            ChainCall::Isoform => "isoform",
            ChainCall::OrganelleReads => "organelle_reads",
            ChainCall::NuclearLevel => "nuclear_level",
            ChainCall::Absent => "absent",
            ChainCall::NoMtpt => "no_mtpt",
        }
    }
}

/// The internal joins of every nuclear event with both mitochondrial and
/// plastid pieces, the would-be mitochondrial join of each read against
/// `isoforms` (the graphs' joins). Joins lie at least
/// [`Options::min_len`]/2 bases inside the event, with mitochondrial DNA at
/// least as long beyond the plastid stretch; plastid pieces within
/// [`Options::min_len`] of one another count as one stretch.
pub fn find(comps: &Compartments, matches: &[Match], events: &[Event], isoforms: &[Join], opts: &Options) -> Vec<Chain> {
    let mut out = Vec::new();
    let (Some(mt), Some(pt)) = (comps.find("mito"), comps.find("plastid")) else { return out };
    let (tol, flank) = (opts.min_len, (opts.min_len / 2).max(1));
    let isoforms: Vec<Join> = isoforms.iter().filter(|j| j.comp == mt).flat_map(|j| [j.clone(), j.reversed()]).collect();
    for (n, e) in events.iter().enumerate() {
        if !comps.list[e.host].is_nuclear() || !e.others.contains(&mt) || !e.others.contains(&pt) {
            continue;
        }
        let mito: Vec<&Match> = e.pieces.iter().map(|&i| &matches[i]).filter(|m| m.a.comp == mt).collect();
        // the plastid stretches on the host
        let mut stretches: Vec<(u64, u64)> = e.pieces.iter().map(|&i| &matches[i]).filter(|m| m.a.comp == pt).map(|m| (m.b.start, m.b.end)).collect();
        stretches.sort_unstable();
        let mut merged: Vec<(u64, u64)> = Vec::new();
        for (s, x) in stretches {
            match merged.last_mut() {
                Some(last) if s <= last.1 + tol => last.1 = last.1.max(x),
                _ => merged.push((s, x)),
            }
        }
        for &(s, x) in &merged {
            // the plastid stretch's two ends, each with the mitochondrial DNA beyond it
            for (pos, plastid_before) in [(s, false), (x, true)] {
                if pos < e.start + flank || pos + flank > e.end {
                    continue;
                }
                // mitochondrial pieces reaching the join from before and going on after it
                let before: Vec<&&Match> = mito.iter().filter(|m| m.b.start + flank <= pos && m.b.end + tol >= pos).collect();
                let after: Vec<&&Match> = mito.iter().filter(|m| m.b.end >= pos + flank && m.b.start <= pos + tol).collect();
                // the outer side must be mitochondrial
                let outer = if plastid_before { !after.is_empty() } else { !before.is_empty() };
                if !outer {
                    continue;
                }
                let inner = if plastid_before { !before.is_empty() } else { !after.is_empty() };
                if !inner {
                    out.push(Chain { event: n, pos, plastid_before, join: OrganelleJoin::NoMtpt, mito: None, reads: None });
                    continue;
                }
                let across = mito.iter().any(|m| m.b.start + flank <= pos && pos + flank <= m.b.end);
                let x = before.iter().max_by_key(|m| (m.b.end, std::cmp::Reverse(m.b.start))).expect("a piece before");
                let y = after.iter().min_by_key(|m| (m.b.start, std::cmp::Reverse(m.b.end))).expect("a piece after");
                let (mut arrive, mut go_on) = if across { (map(comps, x, pos), map(comps, x, pos)) } else { meet(comps, e, x, y) };
                let circular = |q: usize| comps.list[mt].circular[q];
                let join = if across || near(arrive, go_on, tol, comps.seq_len(mt, arrive.seq), circular(arrive.seq)) {
                    OrganelleJoin::Assembled
                } else if let Some(j) = isoforms.iter().find(|j| {
                    near(arrive, j.out, tol, comps.seq_len(mt, j.out.seq), circular(j.out.seq))
                        && near(go_on, j.into, tol, comps.seq_len(mt, j.into.seq), circular(j.into.seq))
                }) {
                    // the graph's join is exact
                    (arrive, go_on) = (j.out, j.into);
                    OrganelleJoin::Isoform(j.label.clone())
                } else {
                    OrganelleJoin::Unassembled
                };
                out.push(Chain { event: n, pos, plastid_before, join, mito: Some((arrive, go_on)), reads: None });
            }
        }
    }
    out
}

/// The organelle side of alignment `m` at host position `pos`, walking the
/// host forward: in proportion along the alignment.
fn map(comps: &Compartments, m: &Match, pos: u64) -> Point {
    let d = pos.clamp(m.b.start, m.b.end) - m.b.start;
    let off = (d as f64 * m.a.len() as f64 / m.b.len().max(1) as f64).round() as u64;
    let len = comps.seq_len(m.a.comp, m.a.seq);
    let circular = comps.list[m.a.comp].circular[m.a.seq];
    let norm = |x: u64| if circular && len > 0 { x % len } else { x };
    if m.reverse {
        Point { seq: m.a.seq, pos: norm(m.a.end - off.min(m.a.len())), forward: false }
    } else {
        Point { seq: m.a.seq, pos: norm(m.a.start + off), forward: true }
    }
}

/// A walk's place moved `s` bases along it (back for a negative `s`).
fn shift(comps: &Compartments, comp: usize, p: Point, s: i64) -> Point {
    let len = comps.seq_len(comp, p.seq) as i64;
    let circular = comps.list[comp].circular[p.seq];
    let x = if p.forward { p.pos as i64 + s } else { p.pos as i64 - s };
    let x = if circular && len > 0 { x.rem_euclid(len) } else { x.clamp(0, len) };
    Point { pos: x as u64, ..p }
}

/// Where the walk through alignment `x` then alignment `y` (one after the
/// other on the host, walking it forward) leaves `x`'s organelle stretch and
/// goes on in `y`'s. Their host ends rarely meet exactly: an alignment runs
/// on while bases agree by chance, or stops short of a few that differ. The
/// join is put at the host place between `x`'s end and `y`'s start (either
/// way round) where the host's bases agree best with `x`'s organelle
/// stretch carried on before it and with `y`'s carried back after it; where
/// the two stretches agree, any place gives the same walk.
fn meet(comps: &Compartments, e: &Event, x: &Match, y: &Match) -> (Point, Point) {
    let comp = x.a.comp;
    let end = if x.reverse { Point { seq: x.a.seq, pos: x.a.start, forward: false } } else { Point { seq: x.a.seq, pos: x.a.end, forward: true } };
    let start = if y.reverse { Point { seq: y.a.seq, pos: y.a.end, forward: false } } else { Point { seq: y.a.seq, pos: y.a.start, forward: true } };
    let norm = |p: Point| shift(comps, comp, p, 0);
    let (end, start) = (norm(end), norm(start));
    let (hx, hy) = (x.b.end as i64, y.b.start as i64);
    if hx == hy {
        return (end, start);
    }
    let (lo, hi) = (hx.min(hy), hx.max(hy));
    let n = (hi - lo) as usize;
    let host = fetch(comps, e.host, e.seq, lo, hi);
    // the organelle bases each alignment carried over the host stretch
    let xb = walk(comps, comp, shift(comps, comp, end, lo - hx), n, false);
    let yb = walk(comps, comp, shift(comps, comp, start, lo - hy), n, false);
    let mut best = (0usize, 0usize);
    // score of a join after host base lo + h: x's bases before, y's from there
    let mut score: usize = (0..n).filter(|&i| host[i] < 4 && host[i] == yb[i]).count();
    best.1 = score;
    for h in 1..=n {
        let i = h - 1;
        let (a, b) = (host[i] < 4 && host[i] == xb[i], host[i] < 4 && host[i] == yb[i]);
        score = score + a as usize - b as usize;
        if score > best.1 {
            best = (h, score);
        }
    }
    let h = lo + best.0 as i64;
    (shift(comps, comp, end, h - hx), shift(comps, comp, start, h - hy))
}

/// The two-bit bases a walk reads before arriving at `p` (`k` of them) when
/// `arriving`, else after going on from it.
fn walk(comps: &Compartments, comp: usize, p: Point, k: usize, arriving: bool) -> Vec<u8> {
    let (pos, k) = (p.pos as i64, k as i64);
    // forward and arriving, or backward and going on: the bases below the place
    let below = p.forward == arriving;
    let bases = if below { fetch(comps, comp, p.seq, pos - k, pos) } else { fetch(comps, comp, p.seq, pos, pos + k) };
    if p.forward { bases } else { bases.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 }).collect() }
}

/// The windows whose k-mers [`assess`] needs counted, for k-mers of `k`:
/// per join, the host's bases across it, then (where the mitochondrion has
/// pieces both sides) the mitochondrion's across its would-be join.
pub fn windows(comps: &Compartments, events: &[Event], chains: &[Chain], k: usize) -> Vec<Vec<u8>> {
    let mt = comps.find("mito");
    let mut out = Vec::new();
    for c in chains {
        let e = &events[c.event];
        let w = (k + PAD) as i64;
        out.push(fetch(comps, e.host, e.seq, c.pos as i64 - w, c.pos as i64 + w));
        if let (Some((a, b)), Some(mt)) = (c.mito, mt) {
            let mut v = walk(comps, mt, a, k + PAD, true);
            v.extend(walk(comps, mt, b, k + PAD, false));
            out.push(v);
        }
    }
    out
}

/// The counts of the k-mers crossing the middle of a window of `2 * (k +
/// PAD)` bases: those holding its two middle bases.
fn counts(p: &Profile, k: usize, nuclear: usize, mt: Option<usize>) -> Counts {
    let at = k + PAD;
    let idx: Vec<usize> = ((at + 1).saturating_sub(k)..at).filter(|&i| p.reads.get(i).copied().flatten().is_some()).collect();
    let mut cross: Vec<f64> = idx.iter().map(|&i| p.reads[i].unwrap_or(0) as f64).collect();
    let missing = cross.iter().filter(|&&c| c == 0.0).count();
    let mut nuc: Vec<f64> = idx.iter().map(|&i| p.copies_at(i)[nuclear] as f64).collect();
    let mut org: Vec<f64> = idx.iter().filter_map(|&i| mt.map(|m| p.copies_at(i)[m] as f64)).collect();
    Counts { crossing: idx.len(), missing, cross: median(&mut cross), copies: (median(&mut nuc), median(&mut org)) }
}

/// Sets each chain's read evidence from the [`Profile`]s of [`windows`] (in
/// that order), at k-mer length `k`, the nucleus's depth `depth` over its
/// `ploidy` copies.
pub fn assess(comps: &Compartments, chains: &mut [Chain], profiles: &[Profile], k: usize, depth: f64, ploidy: u32) {
    let mt = comps.find("mito");
    let nuclear = comps.list.iter().position(|c| c.is_nuclear()).expect("a nucleus");
    let mut it = profiles.iter();
    for c in chains {
        let n = counts(it.next().expect("a window per join"), k, nuclear, mt);
        let o = c.mito.map(|_| counts(it.next().expect("a window per mitochondrial join"), k, nuclear, mt));
        let call = call(&c.join, &n, o.as_ref(), depth, ploidy);
        c.reads = Some(ChainReads { nuclear: n, organelle: o, depth, ploidy, call });
    }
}

/// An internal join's call (see [`ChainCall`]).
pub fn call(join: &OrganelleJoin, n: &Counts, o: Option<&Counts>, depth: f64, ploidy: u32) -> ChainCall {
    if n.crossing == 0 || n.missing * 4 >= n.crossing {
        return ChainCall::Unsupported;
    }
    if n.cross.unwrap_or(0.0) < 0.5 * depth / ploidy.max(1) as f64 {
        return ChainCall::Low;
    }
    match join {
        OrganelleJoin::Assembled => ChainCall::Assembled,
        OrganelleJoin::Isoform(_) => ChainCall::Isoform,
        OrganelleJoin::NoMtpt => ChainCall::NoMtpt,
        OrganelleJoin::Unassembled => {
            let Some(o) = o.filter(|o| o.crossing > 0) else { return ChainCall::Absent };
            if o.missing * 4 >= o.crossing {
                return ChainCall::Absent;
            }
            let copies = o.copies.0.unwrap_or(0.0).round().max(1.0);
            if o.cross.unwrap_or(0.0) > 1.5 * copies * depth { ChainCall::OrganelleReads } else { ChainCall::NuclearLevel }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts(crossing: usize, missing: usize, cross: f64, nuc: f64) -> Counts {
        Counts { crossing, missing, cross: Some(cross), copies: (Some(nuc), Some(0.0)) }
    }

    #[test]
    fn calls_read_the_nucleus_then_the_mitochondrion() {
        use ChainCall::*;
        let d = 40.0;
        let good = counts(30, 0, 40.0, 1.0);
        assert_eq!(call(&OrganelleJoin::Assembled, &counts(30, 10, 40.0, 1.0), None, d, 2), Unsupported);
        assert_eq!(call(&OrganelleJoin::Assembled, &counts(30, 0, 5.0, 1.0), None, d, 2), Low);
        // under half of one haplotype's depth is low: in a tetraploid a join on one haplotype of
        // four is read at a quarter of the depth
        assert_eq!(call(&OrganelleJoin::Assembled, &counts(30, 0, 8.0, 1.0), None, d, 2), Low);
        assert_eq!(call(&OrganelleJoin::Assembled, &counts(30, 0, 8.0, 1.0), None, d, 4), Assembled);
        assert_eq!(call(&OrganelleJoin::Assembled, &good, None, d, 2), Assembled);
        assert_eq!(call(&OrganelleJoin::Isoform("a+>b+".into()), &good, None, d, 2), Isoform);
        assert_eq!(call(&OrganelleJoin::NoMtpt, &good, None, d, 2), NoMtpt);
        let un = OrganelleJoin::Unassembled;
        assert_eq!(call(&un, &good, Some(&counts(30, 0, 400.0, 0.0)), d, 2), OrganelleReads);
        assert_eq!(call(&un, &good, Some(&counts(30, 0, 40.0, 0.0)), d, 2), NuclearLevel);
        // the would-be join is the nuclear copy's own, read at its two copies' depth
        assert_eq!(call(&un, &good, Some(&counts(30, 0, 80.0, 2.0)), d, 2), NuclearLevel);
        assert_eq!(call(&un, &good, Some(&counts(30, 30, 0.0, 0.0)), d, 2), Absent);
        assert_eq!(call(&un, &good, None, d, 2), Absent);
    }
}
