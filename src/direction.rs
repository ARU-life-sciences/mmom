//! Which way each event's DNA moved: donor, recipient, path and grade, from
//! named lines of evidence.
//!
//! Each line votes for one side of the event: the other compartments (the
//! pieces came from them into the host) or the host (it gave the stretch to
//! them). The lines:
//!
//! - **Genes.** The pieces carry genes (tRNAs left out), on either side,
//!   that one side's set explains best ([`crate::genes`]): the other
//!   compartments' (their own genes, or copies of them in the host) or the
//!   host's. Each side scores its genes' bits times the share of each gene
//!   carried; a side wins with at least twice the other's score. When each
//!   side carries only its own genes, below [`Options::homology_identity`]
//!   percent identity, the stretch is a native gene in both compartments:
//!   ancient homology (the organelles' `atp1` and `atpA`, the nucleus's 18S
//!   rRNA and an organelle's), not a transfer, and the event is graded so.
//!   A gene within [`Options::min_len`] bases of a piece that the set of the
//!   compartment at the alignment's other end explains best counts too,
//!   whole ("beside"): part of the same insertion, too short to align (the
//!   carrot plastid's 79-base piece of mitochondrial `cox1`, beside its
//!   1.3 kb of mitochondrial DNA).
//! - **Extent.** The pieces cover at least [`Options::extent_min`] of a
//!   compartment's folded length, and twice the share they cover of the
//!   other side's: a large part of a genome, up to all of it, can only come
//!   from that genome.
//! - **Mosaic.** The host locus is built from pieces of one other
//!   compartment that lie apart there (on different sequences, strands, out
//!   of order, or more than [`Options::gap`] bases apart): the other
//!   compartment is the donor.
//! - **Copies.** On the nucleus, a stretch of an organelle shared by at least
//!   [`Options::copies_min`] nuclear events and carrying none of the
//!   organelle's genes: a nuclear repeat family, of which the organelle has
//!   one copy, so the nucleus is the donor.
//! - **Junction.** A nuclear event whose mitochondrial piece spans the end of
//!   a plastid stretch in the mitochondrion (an event of the mitochondrion
//!   with the plastid) by at least [`Options::min_len`]/2 bases each side: it
//!   carries the plastid-mitochondrion junction, so its plastid DNA came
//!   through the mitochondrion, and the organelles are its donors.
//!
//! The grade counts the lines that agree: none is unresolved, one weak, two
//! moderate, three or more strong; lines that disagree make it conflicting,
//! with no donor. An unresolved event is a valid answer (a young, identical,
//! gene-free copy), not a failure.
//!
//! When the other compartments are the donors and there are several (a
//! nuclear stretch matching both the plastid and a plastid stretch in the
//! mitochondrion), a compartment is a donor if its pieces cover at least
//! [`Options::min_len`] host bases no other compartment's do, or match
//! better (by more than half a point of identity) than the one covering the
//! same bases. One that does neither came through the one covering it if an
//! event between the two shows that transfer there (an MTPT holding that
//! plastid stretch, for plastid DNA that came through the mitochondrion), or
//! the junction line says so: its path runs through that compartment.
//! Otherwise it only shares the covering compartment's DNA and is no donor
//! (the mitochondrion matching a NUPT because it holds the same plastid DNA).
//! Events between organelles are decided first, so that these routes, and
//! the junctions, can rest on their directions.
//!
//! ## Names
//!
//! [`Direction::class`] names an event in the usual terms, one per step of
//! its paths: a **NUMT** (nuclear mitochondrial DNA: mitochondrion to
//! nucleus), a **NUPT** (nuclear plastid DNA: plastid to nucleus) or an
//! **MTPT** (mitochondrial plastid DNA: plastid to mitochondrion). Steps with
//! no established name are `DONOR-in-RECIPIENT`: `mito-in-plastid` (carrot's
//! plastid inverted repeat), `nuclear-in-mito` (nuclear retroelement
//! fragments in plant mitochondria), `nuclear-in-plastid`. Steps join with
//! `+`, the last step first: `NUMT+MTPT` is a NUMT that carries an MTPT,
//! plastid DNA that reached the nucleus through the mitochondrion
//! (`plastid>mito>nuclear`), not a NUPT; `NUMT+NUPT` is mitochondrial and
//! plastid DNA in one nuclear locus, each from its own organelle. Events
//! with no direction are `homology`, `unresolved` or `conflicting`. An event
//! is one locus, not necessarily one transfer: pieces within
//! [`Options::gap`] bases on the host are one event, and a transfer copied
//! within the nucleus afterwards is several.

use std::collections::BTreeSet;

use crate::fold::Place;
use crate::event::union_len;
use crate::genes::overlap;
use crate::{Compartments, Event, Folds, Gene, Match, NUCLEAR, Options, Side};

/// How many lines of evidence agree.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Grade {
    /// No line says anything.
    #[default]
    Unresolved,
    /// Lines point both ways.
    Conflicting,
    /// One line.
    Weak,
    /// Two lines.
    Moderate,
    /// Three or more.
    Strong,
    /// Not a transfer: the stretch is a native gene in both compartments.
    Homology,
}

impl Grade {
    /// The word in the tables.
    pub fn name(self) -> &'static str {
        match self {
            Grade::Unresolved => "unresolved",
            Grade::Conflicting => "conflicting",
            Grade::Weak => "weak",
            Grade::Moderate => "moderate",
            Grade::Strong => "strong",
            Grade::Homology => "homology",
        }
    }
}

/// A line of evidence.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Line {
    /// Genes of one compartment in the stretch.
    Genes,
    /// A large share of one compartment.
    Extent,
    /// A host locus built from separate pieces of the donor.
    Mosaic,
    /// Many nuclear copies of an organelle stretch.
    Copies,
    /// A plastid-mitochondrion junction carried into the nucleus.
    Junction,
}

impl Line {
    /// The word in the tables.
    pub fn name(self) -> &'static str {
        match self {
            Line::Genes => "genes",
            Line::Extent => "extent",
            Line::Mosaic => "mosaic",
            Line::Copies => "copies",
            Line::Junction => "junction",
        }
    }
}

/// One line's vote.
#[derive(Clone, Debug, PartialEq)]
pub struct Vote {
    /// The line.
    pub line: Line,
    /// True if it says the host is the donor; false if the other
    /// compartments are.
    pub host_donor: bool,
    /// What it saw, for the tables.
    pub detail: String,
}

/// An event's direction.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Direction {
    /// The donor compartments (none when unresolved or conflicting).
    pub donors: Vec<usize>,
    /// The recipient compartment.
    pub recipient: Option<usize>,
    /// Each donor's path to the recipient, donor first.
    pub paths: Vec<Vec<usize>>,
    /// How many lines agree.
    pub grade: Grade,
    /// Every vote cast.
    pub votes: Vec<Vote>,
}

impl Direction {
    /// What the event is called: `NUMT`, `NUPT`, `MTPT`, steps joined such as
    /// `NUMT+MTPT`, `DONOR-in-RECIPIENT` for steps with no established name,
    /// or `homology`, `unresolved`, `conflicting` (see the module notes).
    pub fn class(&self, comps: &Compartments) -> String {
        match self.grade {
            Grade::Homology | Grade::Unresolved | Grade::Conflicting => return self.grade.name().to_string(),
            _ => {}
        }
        let mut parts: Vec<String> = Vec::new();
        for p in &self.paths {
            for w in p.windows(2).rev() {
                let name = transfer(comps, w[0], w[1]);
                if !parts.contains(&name) {
                    parts.push(name);
                }
            }
        }
        if parts.is_empty() { "-".to_string() } else { parts.join("+") }
    }
}

/// The name of one step, `donor` to `recipient`: NUMT, NUPT, MTPT, or
/// `DONOR-in-RECIPIENT`.
pub fn transfer(comps: &Compartments, donor: usize, recipient: usize) -> String {
    match (comps.list[donor].name.as_str(), comps.list[recipient].name.as_str()) {
        ("mito", NUCLEAR) => "NUMT".into(),
        ("plastid", NUCLEAR) => "NUPT".into(),
        ("plastid", "mito") => "MTPT".into(),
        (d, r) => format!("{d}-in-{r}"),
    }
}

/// A gene the pieces of an event carry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Carried {
    /// The gene (an index into the run's genes).
    pub gene: usize,
    /// Bases of it under the pieces.
    pub bp: u64,
    /// On the host side (else the other side).
    pub host_side: bool,
    /// Beside the pieces, not under them: a gene of another compartment's
    /// set within [`Options::min_len`] bases.
    pub beside: bool,
}

/// Finds the genes each event carries and gives every event its direction.
pub fn assign(comps: &Compartments, folds: &Folds, matches: &[Match], genes: &[Gene], events: &mut [Event], opts: &Options) {
    for e in events.iter_mut() {
        e.genes = carried(comps, matches, genes, e, opts);
    }
    let gene: Vec<(Option<Vote>, Option<String>)> = events.iter().map(|e| gene_vote(comps, genes, e, opts)).collect();
    let homology: Vec<bool> = gene.iter().map(|g| g.1.is_some()).collect();
    let copies = copies(comps, folds, matches, events);
    // events between organelles first: the nuclear events' junctions and routes rest on them
    for nuclear in [false, true] {
        let (junctions, held) = if nuclear {
            (junctions(comps, matches, events, &homology, opts), held(comps, matches, events))
        } else {
            (vec![None; events.len()], Vec::new())
        };
        let decided: Vec<(usize, Direction)> = events
            .iter()
            .enumerate()
            .filter(|(_, e)| comps.list[e.host].is_nuclear() == nuclear)
            .map(|(n, e)| {
                let mut votes = Vec::new();
                votes.extend(gene[n].0.clone());
                votes.extend(extent_vote(comps, folds, e, opts));
                votes.extend(mosaic_vote(comps, matches, e, opts));
                votes.extend(copies_vote(comps, genes, e, copies[n], opts));
                if let Some((_, detail)) = &junctions[n] {
                    votes.push(Vote { line: Line::Junction, host_donor: false, detail: detail.clone() });
                }
                let d = match &gene[n].1 {
                    Some(detail) => Direction {
                        grade: Grade::Homology,
                        votes: vec![Vote { line: Line::Genes, host_donor: false, detail: detail.clone() }],
                        ..Direction::default()
                    },
                    None => decide(comps, matches, e, votes, junctions[n].as_ref().map(|j| j.0), &held, opts),
                };
                (n, d)
            })
            .collect();
        for (n, d) in decided {
            events[n].direction = d;
        }
    }
}

/// A transfer between organelles that one of their events shows, piece by
/// piece: donor, recipient, and the recipient's stretch holding the donor's
/// DNA.
type Held = (usize, usize, Side);

/// The transfers the events between organelles show (once decided).
fn held(comps: &Compartments, matches: &[Match], events: &[Event]) -> Vec<Held> {
    let mut out = Vec::new();
    for t in events.iter().filter(|t| !comps.list[t.host].is_nuclear()) {
        let d = &t.direction;
        if !matches!(d.grade, Grade::Weak | Grade::Moderate | Grade::Strong) {
            continue;
        }
        for m in t.pieces.iter().map(|&i| &matches[i]) {
            if d.donors.contains(&t.host) {
                out.push((t.host, m.a.comp, m.a));
            } else if d.donors.contains(&m.a.comp) {
                out.push((m.a.comp, t.host, m.b));
            }
        }
    }
    out
}

/// Genes under the pieces, on either side. A gene counts when the pieces
/// cover [`Options::min_len`] of its bases or half of it; one of the set of
/// the compartment at the alignment's other end (the host's beside the other
/// side, an other's beside the host side) also when it lies within
/// [`Options::min_len`] bases of a piece (`beside`).
fn carried(comps: &Compartments, matches: &[Match], genes: &[Gene], e: &Event, opts: &Options) -> Vec<Carried> {
    let mut out: Vec<Carried> = Vec::new();
    let mut add = |side: &Side, host_side: bool, far: usize| {
        let len = comps.seq_len(side.comp, side.seq);
        let circular = comps.list[side.comp].circular[side.seq];
        for (g, gene) in genes.iter().enumerate() {
            if gene.place.comp != side.comp || gene.place.seq != side.seq {
                continue;
            }
            let bp = overlap(&gene.place, side, len);
            let near = gene.set == far && distance(&gene.place, side, len, circular) <= opts.min_len;
            if bp == 0 && !near {
                continue;
            }
            match out.iter_mut().find(|c| c.gene == g && c.host_side == host_side) {
                Some(c) => {
                    c.bp = (c.bp + bp).min(gene.place.len());
                    c.beside |= near;
                }
                None => out.push(Carried { gene: g, bp, host_side, beside: near }),
            }
        }
    };
    for &i in &e.pieces {
        add(&matches[i].a, false, matches[i].b.comp);
        add(&matches[i].b, true, matches[i].a.comp);
    }
    out.retain_mut(|c| {
        let under = c.bp >= opts.min_len || 2 * c.bp >= genes[c.gene].place.len();
        if under {
            c.beside = false;
        }
        under || c.beside
    });
    out.sort_by_key(|c| (c.host_side, c.gene));
    out
}

/// Bases between two stretches of one sequence of `len` bases (0 if they
/// overlap or touch), round the origin too if it is circular.
fn distance(a: &Side, b: &Side, len: u64, circular: bool) -> u64 {
    let mut d = u64::MAX;
    for (s1, e1) in a.pieces(len) {
        for (s2, e2) in b.pieces(len) {
            let x = if e1 < s2 {
                let x = s2 - e1;
                if circular { x.min(s1 + len - e2) } else { x }
            } else if e2 < s1 {
                let x = s1 - e2;
                if circular { x.min(s2 + len - e1) } else { x }
            } else {
                0
            };
            d = d.min(x);
        }
    }
    d
}

/// The genes line's vote, or (second) the homology it found instead.
fn gene_vote(comps: &Compartments, genes: &[Gene], e: &Event, opts: &Options) -> (Option<Vote>, Option<String>) {
    // [0]: the other compartments' sets; [1]: the host's
    let mut score = [0.0f64; 2];
    let mut names: [BTreeSet<String>; 2] = Default::default();
    // genes on their own side, and copies on the other side
    let (mut own, mut copy) = ([false; 2], false);
    for c in &e.genes {
        let g = &genes[c.gene];
        if g.is_trna() {
            continue;
        }
        let k = if g.set == e.host {
            1
        } else if e.others.contains(&g.set) {
            0
        } else {
            continue;
        };
        let share = if c.beside { 1.0 } else { c.bp as f64 / g.place.len().max(1) as f64 };
        score[k] += g.bits * share;
        names[k].insert(format!("{}:{}{}", comps.list[g.set].name, g.family, if c.beside { "(beside)" } else { "" }));
        if c.host_side == (k == 1) {
            own[k] = true;
        } else {
            copy = true;
        }
    }
    let list = |k: usize| names[k].iter().cloned().collect::<Vec<_>>().join(",");
    if own[0] && own[1] && !copy && e.identity() < opts.homology_identity {
        return (None, Some(format!("homology {} with {} at {:.1}%", list(0), list(1), e.identity())));
    }
    let (other, host) = (score[0], score[1]);
    let host_donor = if other > 0.0 && other >= 2.0 * host {
        false
    } else if host > 0.0 && host >= 2.0 * other {
        true
    } else {
        return (None, None);
    };
    (Some(Vote { line: Line::Genes, host_donor, detail: format!("genes {}", list(host_donor as usize)) }), None)
}

fn extent_vote(comps: &Compartments, folds: &Folds, e: &Event, opts: &Options) -> Option<Vote> {
    let other = e.extent;
    let host = if comps.list[e.host].is_nuclear() { 0.0 } else { e.host_bp as f64 / folds.folded_len(e.host).max(1) as f64 };
    let (host_donor, share, comp) = if other >= opts.extent_min && other >= 2.0 * host {
        (false, other, e.others.iter().map(|&c| comps.list[c].name.as_str()).collect::<Vec<_>>().join(","))
    } else if host >= opts.extent_min && host >= 2.0 * other {
        (true, host, comps.list[e.host].name.clone())
    } else {
        return None;
    };
    Some(Vote { line: Line::Extent, host_donor, detail: format!("extent {share:.2} of {comp}") })
}

/// The pieces from one other compartment, host-disjoint (in host order,
/// skipping any that overlaps the last kept by half the shorter), counted in
/// runs that continue each other on the other side.
fn mosaic_vote(comps: &Compartments, matches: &[Match], e: &Event, opts: &Options) -> Option<Vote> {
    let mut best: Option<(usize, usize, usize)> = None; // (places, pieces, compartment)
    for &c in &e.others {
        let mut kept: Vec<&Match> = Vec::new();
        let mut ps: Vec<&Match> = e.pieces.iter().map(|&i| &matches[i]).filter(|m| m.a.comp == c).collect();
        ps.sort_by_key(|m| (m.b.start, m.b.end));
        for m in ps {
            if let Some(last) = kept.last() {
                let ov = m.b.end.min(last.b.end).saturating_sub(m.b.start.max(last.b.start));
                if 2 * ov >= m.b.len().min(last.b.len()) {
                    continue;
                }
            }
            kept.push(m);
        }
        let mut places = usize::from(!kept.is_empty());
        for w in kept.windows(2) {
            let (p, q) = (w[0], w[1]);
            let continues = p.a.seq == q.a.seq
                && p.reverse == q.reverse
                && if p.reverse {
                    q.a.end <= p.a.start + opts.min_len && p.a.start.saturating_sub(q.a.end) <= opts.gap
                } else {
                    q.a.start + opts.min_len >= p.a.end && q.a.start.saturating_sub(p.a.end) <= opts.gap
                };
            if !continues {
                places += 1;
            }
        }
        if places >= 2 && best.is_none_or(|b| places > b.0) {
            best = Some((places, kept.len(), c));
        }
    }
    let (places, pieces, c) = best?;
    Some(Vote {
        line: Line::Mosaic,
        host_donor: false,
        detail: format!("mosaic of {pieces} pieces from {places} places in {}", comps.list[c].name),
    })
}

/// Per event on the nucleus: the most nuclear events (itself included) that
/// share one of its pieces' organelle stretches, each covering at least half
/// of it (on the folded organelle); 0 for other events.
fn copies(comps: &Compartments, folds: &Folds, matches: &[Match], events: &[Event]) -> Vec<usize> {
    let mut out = vec![0; events.len()];
    for c in 0..comps.list.len() {
        if comps.list[c].is_nuclear() {
            continue;
        }
        // (place on the folded organelle, event)
        let mut items: Vec<(Place, usize)> = Vec::new();
        for (n, e) in events.iter().enumerate() {
            if comps.list[e.host].name != NUCLEAR {
                continue;
            }
            for &i in &e.pieces {
                if matches[i].a.comp == c {
                    items.extend(folds.fold_side(comps, &matches[i].a).into_iter().map(|p| (p, n)));
                }
            }
        }
        items.sort_by_key(|(p, n)| (*p, *n));
        let longest = items.iter().map(|(p, _)| p.len()).max().unwrap_or(0);
        for (p, n) in &items {
            let from = items.partition_point(|(q, _)| (q.seq, q.start) < (p.seq, p.start.saturating_sub(longest)));
            let to = items.partition_point(|(q, _)| (q.seq, q.start) < (p.seq, p.end));
            let mut sharing: BTreeSet<usize> = BTreeSet::new();
            for (q, m) in &items[from..to] {
                if 2 * p.overlap(q) >= p.len() {
                    sharing.insert(*m);
                }
            }
            out[*n] = out[*n].max(sharing.len());
        }
    }
    out
}

fn copies_vote(comps: &Compartments, genes: &[Gene], e: &Event, copies: usize, opts: &Options) -> Option<Vote> {
    if copies < opts.copies_min || e.genes.iter().any(|c| !c.host_side && !genes[c.gene].is_trna() && genes[c.gene].set != e.host) {
        return None;
    }
    let others: Vec<&str> = e.others.iter().map(|&c| comps.list[c].name.as_str()).collect();
    Some(Vote { line: Line::Copies, host_donor: true, detail: format!("copies {copies} nuclear loci share a stretch of {}", others.join(",")) })
}

/// Per event: the plastid-mitochondrion junction a nuclear event carries, as
/// (the mitochondrion's index, what it is), if any. Events of the
/// mitochondrion with the plastid that are `homology`, or that the
/// mitochondrion gave, have no junctions.
fn junctions(comps: &Compartments, matches: &[Match], events: &[Event], homology: &[bool], opts: &Options) -> Vec<Option<(usize, String)>> {
    let mut out = vec![None; events.len()];
    let (Some(mt), Some(pt)) = (comps.find("mito"), comps.find("plastid")) else { return out };
    // the ends of the plastid stretches in the mitochondrion: (seq, position, event)
    let mut ends: Vec<(usize, u64, usize)> = Vec::new();
    for (n, e) in events.iter().enumerate() {
        if e.host == mt && e.others.contains(&pt) && !homology[n] && !e.direction.donors.contains(&mt) {
            ends.push((e.seq, e.start, n));
            ends.push((e.seq, e.end, n));
        }
    }
    let flank = (opts.min_len / 2).max(1);
    for (n, e) in events.iter().enumerate() {
        if !comps.list[e.host].is_nuclear() || !e.others.contains(&pt) || !e.others.contains(&mt) {
            continue;
        }
        'pieces: for &i in &e.pieces {
            let a = &matches[i].a;
            if a.comp != mt {
                continue;
            }
            let len = comps.seq_len(mt, a.seq);
            for &(seq, pos, t) in &ends {
                if seq != a.seq {
                    continue;
                }
                // the end, inside the piece with `flank` bases each side (over the origin too)
                for (s, x) in a.pieces(len) {
                    if pos >= s + flank && pos + flank <= x {
                        out[n] = Some((mt, format!("junction {}:{}:{} of {}", comps.list[mt].name, comps.seq_name(mt, seq), pos, events[t].id)));
                        break 'pieces;
                    }
                }
            }
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn decide(comps: &Compartments, matches: &[Match], e: &Event, votes: Vec<Vote>, via: Option<usize>, held: &[Held], opts: &Options) -> Direction {
    let lines = |host: bool| votes.iter().filter(|v| v.host_donor == host).map(|v| v.line).collect::<BTreeSet<_>>().len();
    let (to_other, to_host) = (lines(false), lines(true));
    let grade = match (to_other, to_host) {
        (0, 0) => Grade::Unresolved,
        (a, b) if a > 0 && b > 0 => Grade::Conflicting,
        (a, b) => match a.max(b) {
            1 => Grade::Weak,
            2 => Grade::Moderate,
            _ => Grade::Strong,
        },
    };
    let mut d = Direction { grade, votes, ..Direction::default() };
    if matches!(grade, Grade::Unresolved | Grade::Conflicting) {
        return d;
    }
    if to_other > 0 {
        d.recipient = Some(e.host);
        let routes = donors(comps, matches, e, held, opts);
        let pt = comps.find("plastid");
        for (c, through) in routes {
            // the junction line puts the plastid's path through the mitochondrion
            let through = if Some(c) == pt && via.is_some() { via } else { through };
            match through {
                Some(t) => d.paths.push(vec![c, t, e.host]),
                None => {
                    d.donors.push(c);
                    d.paths.push(vec![c, e.host]);
                }
            }
        }
        if let Some(t) = via
            && !d.donors.contains(&t)
            && e.others.contains(&t)
        {
            d.donors.push(t);
            d.paths.push(vec![t, e.host]);
        }
        d.donors.sort_unstable();
        d.paths.sort();
    } else {
        d.donors = vec![e.host];
        d.recipient = e.others.first().copied();
        d.paths = e.others.iter().map(|&c| vec![e.host, c]).collect();
    }
    d
}

/// Of an event's other compartments, the donors: each, and the compartment
/// it came through (`None` for a donor of its own); one that only shares
/// another's DNA is left out. See the module notes.
fn donors(comps: &Compartments, matches: &[Match], e: &Event, held: &[Held], opts: &Options) -> Vec<(usize, Option<usize>)> {
    if e.others.len() < 2 {
        return e.others.iter().map(|&c| (c, None)).collect();
    }
    #[derive(Clone, Copy, PartialEq)]
    enum Status {
        Own,
        Through(usize),
        Shares(usize),
    }
    let pieces = |c: usize| e.pieces.iter().map(|&i| &matches[i]).filter(move |m| m.a.comp == c);
    let host = |c: usize| -> Vec<(u64, u64)> { pieces(c).map(|m| (m.b.start, m.b.end)).collect() };
    let identity = |c: usize| -> f64 {
        let (n, d) = pieces(c).fold((0u64, 0u64), |(n, d), m| (n + m.matches, d + m.columns));
        100.0 * n as f64 / d.max(1) as f64
    };
    // host bases under both `c` and the set of intervals `rest`
    let common = |c: &[(u64, u64)], rest: &[(u64, u64)]| -> u64 {
        let mut both = c.to_vec();
        both.extend_from_slice(rest);
        union_len(c.to_vec()) + union_len(rest.to_vec()) - union_len(both)
    };
    // `o` holds DNA of `c` where this event's pieces of `o` lie, by an event between them
    let holds = |c: usize, o: usize| -> bool {
        pieces(o).any(|m| {
            let len = comps.seq_len(o, m.a.seq);
            held.iter().any(|(d, r, s)| *d == c && *r == o && s.seq == m.a.seq && 2 * overlap(s, &m.a, len) >= opts.min_len)
        })
    };
    let mut status: Vec<(usize, Status)> = Vec::new();
    for &c in &e.others {
        let hc = host(c);
        let rest: Vec<(u64, u64)> = e.others.iter().filter(|&&o| o != c).flat_map(|&o| host(o)).collect();
        if union_len(hc.clone()) - common(&hc, &rest) >= opts.min_len {
            status.push((c, Status::Own));
            continue;
        }
        // the compartment covering most of its host bases
        let cover = e.others.iter().filter(|&&o| o != c).max_by_key(|&&o| (common(&hc, &host(o)), std::cmp::Reverse(o))).copied();
        status.push((
            c,
            match cover {
                Some(o) if identity(c) <= identity(o) + 0.5 => {
                    if holds(c, o) {
                        Status::Through(o)
                    } else {
                        Status::Shares(o)
                    }
                }
                _ => Status::Own,
            },
        ));
    }
    // a route through a compartment that is no donor itself: the DNA came from its source
    let own = |st: &[(usize, Status)], o: usize| st.iter().any(|&(x, s)| x == o && s == Status::Own);
    let snapshot = status.clone();
    for (_, s) in status.iter_mut() {
        if let Status::Through(o) = *s
            && !own(&snapshot, o)
        {
            *s = Status::Own;
        }
    }
    // sharing with a compartment that is no donor either (each covers the other): both are
    let snapshot = status.clone();
    for (_, s) in status.iter_mut() {
        if let Status::Shares(o) = *s
            && !own(&snapshot, o)
        {
            *s = Status::Own;
        }
    }
    status
        .into_iter()
        .filter_map(|(c, s)| match s {
            Status::Own => Some((c, None)),
            Status::Through(o) => Some((c, Some(o))),
            Status::Shares(_) => None,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use crate::event::events;
    use mmat::Genome;

    const NUC: usize = 0;
    const MT: usize = 1;
    const PT: usize = 2;

    /// A 100 kb chromosome, a 10 kb mitogenome and an 8 kb plastome, both circular.
    fn comps() -> Compartments {
        let nuc = Genome::from_seqs([("chr1", "A".repeat(100_000))]);
        let mt = Genome::from_seqs([("mt", "A".repeat(10_000))]);
        let pt = Genome::from_seqs([("pt", "A".repeat(8_000))]);
        Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
            Compartment::new("plastid", pt, vec![true], vec![Source::Header]),
        ])
        .unwrap()
    }

    /// An alignment of `a` on compartment `ac` with `b` on host `bc`, at `identity` percent.
    fn m(ac: usize, a: (u64, u64), bc: usize, b: (u64, u64), identity: u64) -> Match {
        let columns = b.1 - b.0;
        Match {
            a: Side { comp: ac, seq: 0, start: a.0, end: a.1 },
            b: Side { comp: bc, seq: 0, start: b.0, end: b.1 },
            reverse: false,
            matches: columns * identity / 100,
            mismatches: 0,
            gap_opens: 0,
            columns,
            bits: columns as f64,
            evalue: 1e-50,
        }
    }

    /// A gene on `comp` that the set of `set` explains best.
    fn g(comp: usize, place: (u64, u64), set: usize, family: &str, bits: f64) -> Gene {
        Gene {
            place: Side { comp, seq: 0, start: place.0, end: place.1 },
            reverse: false,
            family: family.into(),
            set,
            model_len: (place.1 - place.0) as usize,
            hmm_from: 1,
            hmm_to: (place.1 - place.0) as usize,
            bits,
            evalue: 1e-30,
        }
    }

    fn run(c: &Compartments, ms: &[Match], genes: &[Gene]) -> Vec<Event> {
        let f = Folds::none(c);
        let mut ev = events(c, &f, ms, 2000);
        assign(c, &f, ms, genes, &mut ev, &Options::default());
        ev
    }

    fn lines(e: &Event) -> Vec<(Line, bool)> {
        e.direction.votes.iter().map(|v| (v.line, v.host_donor)).collect()
    }

    #[test]
    fn own_genes_on_both_sides_below_identity_are_homology() {
        let c = comps();
        let ms = [m(MT, (1000, 2000), NUC, (5000, 6000), 75)];
        // the mito's rrn18, and the nuclear stretch best explained by the nucleus's 18S
        let genes = [g(NUC, (5000, 6000), NUC, "18S_rRNA", 900.0), g(MT, (1000, 2000), MT, "rrn18", 400.0)];
        let ev = run(&c, &ms, &genes);
        assert_eq!(ev[0].direction.grade, Grade::Homology);
        assert_eq!(ev[0].direction.class(&c), "homology");
        assert!(ev[0].direction.donors.is_empty() && ev[0].direction.recipient.is_none());
        // well above the identity floor, the scores decide instead: the nucleus's
        let ms = [m(MT, (1000, 2000), NUC, (5000, 6000), 95)];
        let ev = run(&c, &ms, &genes);
        assert_eq!(lines(&ev[0]), vec![(Line::Genes, true)]);
        assert_eq!((ev[0].direction.grade, ev[0].direction.donors.clone()), (Grade::Weak, vec![NUC]));
        assert_eq!(ev[0].direction.class(&c), "nuclear-in-mito");
    }

    #[test]
    fn copy_of_an_organelle_gene_is_a_transfer_whatever_its_score() {
        let c = comps();
        let ms = [m(MT, (1000, 2000), NUC, (5000, 6000), 75)];
        // the nuclear stretch is best explained by the mito's set: an old NUMT, not 18S
        let genes = [g(NUC, (5000, 6000), MT, "rrn18", 300.0), g(MT, (1000, 2000), MT, "rrn18", 400.0)];
        let ev = run(&c, &ms, &genes);
        let d = &ev[0].direction;
        assert_eq!(lines(&ev[0]), vec![(Line::Genes, false)]);
        assert_eq!((d.grade, d.donors.clone(), d.recipient), (Grade::Weak, vec![MT], Some(NUC)));
        assert_eq!(d.paths, vec![vec![MT, NUC]]);
        assert_eq!(d.class(&c), "NUMT");
    }

    #[test]
    fn trnas_say_nothing() {
        let c = comps();
        let ms = [m(PT, (1000, 1200), MT, (3000, 3200), 99)];
        let genes = [g(PT, (1050, 1122), PT, "trnD-GUC", 90.0), g(MT, (3050, 3122), PT, "trnD-GUC", 90.0)];
        let ev = run(&c, &ms, &genes);
        // carried on both sides, but no vote and no homology
        assert_eq!(ev[0].genes.len(), 2);
        assert_eq!(ev[0].direction.grade, Grade::Unresolved);
        assert_eq!(ev[0].direction.class(&c), "unresolved");
        assert!(ev[0].direction.votes.is_empty());
    }

    #[test]
    fn gene_of_another_set_beside_a_piece_counts() {
        let c = comps();
        // 1.3 kb of the mito in the plastid at 98.7%, with an 80-base piece of mito cox1 40 bases before it
        let ms = [m(PT, (3000, 4300), MT, (6000, 7300), 99)];
        let cox1 = g(PT, (2880, 2960), MT, "cox1", 63.0);
        let ev = run(&c, &ms, std::slice::from_ref(&cox1));
        let d = &ev[0].direction;
        assert!(ev[0].genes[0].beside && !ev[0].genes[0].host_side);
        assert_eq!(lines(&ev[0]), vec![(Line::Genes, true)]);
        assert_eq!((d.donors.clone(), d.recipient, d.paths.clone()), (vec![MT], Some(PT), vec![vec![MT, PT]]));
        assert!(d.votes[0].detail.contains("mito:cox1(beside)"), "{}", d.votes[0].detail);
        assert_eq!(d.class(&c), "mito-in-plastid");
        // 200 bases away it is not part of the insertion
        let far = g(PT, (2720, 2800), MT, "cox1", 63.0);
        let ev = run(&c, &ms, &[far]);
        assert!(ev[0].genes.is_empty());
        assert_eq!(ev[0].direction.grade, Grade::Unresolved);
        // nor is a plastid gene beside it, nor one of a third set: only the host's counts beside the other side
        let own = g(PT, (2880, 2960), PT, "psbA", 63.0);
        assert!(run(&c, &ms, &[own])[0].genes.is_empty());
        let third = g(PT, (2880, 2960), NUC, "18S_rRNA", 63.0);
        assert!(run(&c, &ms, &[third])[0].genes.is_empty());
        // a nuclear event's mito piece beside a plastid gene in the mito (an MTPT next to it) carries nothing
        let ms = [m(MT, (3000, 4000), NUC, (5000, 6000), 99)];
        assert!(run(&c, &ms, &[g(MT, (2900, 2980), PT, "rps7", 300.0)])[0].genes.is_empty());
    }

    #[test]
    fn beside_works_round_the_origin() {
        let c = comps();
        // the piece starts at the plastome's base 30; the gene ends 20 bases before its end
        let ms = [m(PT, (30, 1000), MT, (6000, 6970), 99)];
        let ev = run(&c, &ms, &[g(PT, (7900, 7980), MT, "cox1", 63.0)]);
        assert!(ev[0].genes.first().is_some_and(|x| x.beside), "{:?}", ev[0].genes);
    }

    #[test]
    fn homology_has_no_junction_and_an_mtpt_has_one() {
        let c = comps();
        let ms = [
            // an MTPT: plastid psbA in the mito at 99%, mito 4,000..5,000
            m(PT, (1000, 2000), MT, (4000, 5000), 99),
            // the organelles' atpA and atp1 at 70%, mito 8,000..8,600
            m(PT, (5000, 5600), MT, (8000, 8600), 70),
            // a NUPT whose mito piece spans the MTPT's start (4,000)
            m(MT, (3500, 4500), NUC, (10_000, 11_000), 99),
            m(PT, (1000, 1500), NUC, (11_000, 11_500), 99),
            // one whose mito piece spans the homology's start (8,000)
            m(MT, (7500, 8300), NUC, (50_000, 50_800), 99),
            m(PT, (5000, 5300), NUC, (50_800, 51_100), 99),
        ];
        let genes = [
            g(MT, (4000, 5000), PT, "psbA", 1300.0),
            g(PT, (1000, 2000), PT, "psbA", 1300.0),
            g(MT, (8000, 8600), MT, "atp1", 500.0),
            g(PT, (5000, 5600), PT, "atpA", 500.0),
        ];
        let ev = run(&c, &ms, &genes);
        let by = |host: usize, start: u64| ev.iter().find(|e| e.host == host && e.start == start).unwrap();
        assert_eq!(by(MT, 8000).direction.grade, Grade::Homology);
        let mtpt = by(MT, 4000);
        assert_eq!((mtpt.direction.donors.clone(), mtpt.direction.recipient), (vec![PT], Some(MT)));
        assert_eq!(mtpt.direction.class(&c), "MTPT");
        let numt = by(NUC, 10_000);
        assert!(lines(numt).contains(&(Line::Junction, false)), "{:?}", numt.direction.votes);
        // the plastid DNA came through the mito: its path runs through it
        assert_eq!(numt.direction.donors, vec![MT]);
        assert_eq!(numt.direction.paths, vec![vec![MT, NUC], vec![PT, MT, NUC]]);
        assert_eq!(numt.direction.class(&c), "NUMT+MTPT");
        let other = by(NUC, 50_000);
        assert!(!lines(other).iter().any(|l| l.0 == Line::Junction), "{:?}", other.direction.votes);
    }

    #[test]
    fn plastid_inside_a_numt_came_through_the_mito_only_where_it_holds_an_mtpt() {
        let c = comps();
        // mito 100..1100 at 99% in the nucleus, with plastid 3,000..3,500 at 97% inside it
        let numt = [m(MT, (100, 1100), NUC, (20_000, 21_000), 99), m(PT, (3000, 3500), NUC, (20_200, 20_700), 97)];
        let genes = [g(MT, (0, 300), MT, "cox1", 1200.0), g(MT, (300, 800), PT, "psbA", 600.0), g(PT, (3000, 3500), PT, "psbA", 600.0)];
        // no MTPT at mito 300..800: the plastid match is only shared, and this is a NUMT
        let nuc = |ev: &[Event]| ev.iter().find(|e| e.host == NUC).unwrap().direction.clone();
        let d = nuc(&run(&c, &numt, &genes));
        assert_eq!((d.donors.clone(), d.paths.clone(), d.class(&c)), (vec![MT], vec![vec![MT, NUC]], "NUMT".to_string()));
        // with that MTPT, the plastid DNA came through the mito
        let mut ms = numt.to_vec();
        ms.push(m(PT, (3000, 3500), MT, (300, 800), 99));
        let ev = run(&c, &ms, &genes);
        assert_eq!(ev.iter().find(|e| e.host == MT).unwrap().direction.class(&c), "MTPT");
        let d = nuc(&ev);
        assert_eq!((d.donors.clone(), d.paths.clone(), d.class(&c)), (vec![MT], vec![vec![MT, NUC], vec![PT, MT, NUC]], "NUMT+MTPT".to_string()));
        // when the plastid piece matches better, it is a donor of its own
        let ms = [m(MT, (100, 1100), NUC, (20_000, 21_000), 95), m(PT, (3000, 3500), NUC, (20_200, 20_700), 99)];
        let d = nuc(&run(&c, &ms, &genes));
        assert_eq!((d.donors.clone(), d.paths.clone()), (vec![MT, PT], vec![vec![MT, NUC], vec![PT, NUC]]));
        assert_eq!(d.class(&c), "NUMT+NUPT");
    }

    #[test]
    fn mito_inside_a_nupt_only_shares_it_unless_the_plastid_holds_mito_dna() {
        let c = comps();
        // plastid 3,000..4,000 at 99% in the nucleus, with mito 500..1,000 at 98% inside it
        let nupt = [m(PT, (3000, 4000), NUC, (20_000, 21_000), 99), m(MT, (500, 1000), NUC, (20_200, 20_700), 98)];
        let genes = [g(PT, (3000, 3150), PT, "psbA", 1300.0)];
        let nuc = |ev: &[Event]| ev.iter().find(|e| e.host == NUC).unwrap().direction.clone();
        let d = nuc(&run(&c, &nupt, &genes));
        assert_eq!((d.donors.clone(), d.paths.clone(), d.class(&c)), (vec![PT], vec![vec![PT, NUC]], "NUPT".to_string()));
        // the plastid holding that mito DNA (as carrot's does: a mito cox1 piece beside it), the mito DNA came through it
        let mut ms = nupt.to_vec();
        ms.push(m(PT, (3200, 3700), MT, (500, 1000), 99));
        let genes = [genes[0].clone(), g(PT, (3150, 3195), MT, "cox1", 63.0)];
        let ev = run(&c, &ms, &genes);
        assert_eq!(ev.iter().find(|e| e.host == MT).unwrap().direction.class(&c), "mito-in-plastid");
        let d = nuc(&ev);
        assert_eq!((d.donors.clone(), d.paths.clone()), (vec![PT], vec![vec![MT, PT, NUC], vec![PT, NUC]]));
        assert_eq!(d.class(&c), "NUPT+mito-in-plastid");
    }

    #[test]
    fn extent_and_mosaic() {
        let c = comps();
        // 3 kb of the 8 kb plastome (0.375) in three pieces from places out of order
        let ms = [
            m(PT, (5000, 6000), NUC, (30_000, 31_000), 99),
            m(PT, (1000, 2000), NUC, (31_000, 32_000), 99),
            m(PT, (3000, 4000), NUC, (32_000, 33_000), 99),
        ];
        let ev = run(&c, &ms, &[]);
        assert_eq!(lines(&ev[0]), vec![(Line::Extent, false), (Line::Mosaic, false)]);
        assert_eq!((ev[0].direction.grade, ev[0].direction.donors.clone()), (Grade::Moderate, vec![PT]));
        assert_eq!(ev[0].direction.class(&c), "NUPT");
        // pieces that continue each other on the plastome are no mosaic (and 950 bases, 0.12 of it, no extent)
        let ms = [m(PT, (1000, 1500), NUC, (30_000, 30_500), 99), m(PT, (1550, 2000), NUC, (30_600, 31_050), 99)];
        assert!(run(&c, &ms, &[])[0].direction.votes.is_empty());
    }
}
