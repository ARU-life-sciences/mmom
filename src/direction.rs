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
//!   compartment is the donor. Only for compartments that keep their order
//!   ([`Options::mosaic_in`]: plastids and animal mitochondria; plant
//!   mitochondria rearrange, so nuclear DNA they took up and later split
//!   looks the same). Places of a nuclear repeat family (an organelle
//!   stretch shared by [`Options::copies_min`] nuclear events) are no
//!   separate sources and are left out: a nuclear repeat whose parts lie at
//!   several places in a mitochondrion is no mosaic, in a plant's or in an
//!   animal's whose assembly holds nuclear DNA. They are counted in the
//!   organelles the copies line reads, and in the others where the stretch
//!   carries under [`Options::min_len`] bases of the organelle's own genes
//!   (tRNAs aside), so is no organelle DNA: a NUMT the nucleus copied many
//!   times keeps its mosaic.
//! - **Copies.** On the nucleus, a stretch of an organelle shared by at least
//!   [`Options::copies_min`] nuclear events, and by at least
//!   [`Options::copies_background`] times the organelle's background (the
//!   median, over its folded bases, of the nuclear events covering a base),
//!   and carrying none of the organelle's genes: a nuclear repeat family, of
//!   which the organelle has one copy, so the nucleus gave it to that
//!   organelle. A large plant nucleus can hold tens of copies of most of its
//!   mitochondrion (NUMTs copied with its repeats), so there every stretch is
//!   shared by `copies_min` events, NUMTs' too; only a stretch shared far
//!   beyond that background is a repeat family. Only for the organelles in
//!   [`Options::copies_in`]: by default the mitochondrion of an assembly with
//!   a plastid. Elsewhere such a stretch is more likely organelle DNA copied
//!   within the nucleus after it arrived (plastids almost never take up
//!   nuclear DNA, animal mitochondria don't).
//! - **Junction.** A nuclear event whose mitochondrial piece spans the end of
//!   a plastid stretch in the mitochondrion (an event of the mitochondrion
//!   with the plastid) by at least [`Options::min_len`]/2 bases each side: it
//!   carries the plastid-mitochondrion junction, so its plastid DNA came
//!   through the mitochondrion, and the organelles are its donors. With the
//!   mitochondrion's assembly graph ([`crate::graph`]), the junction may also
//!   be one of an isoform the assembled sequence lacks: two mitochondrial
//!   pieces one after the other on the host (within [`Options::min_len`]),
//!   the first arriving where an isoform join leaves the assembled sequence
//!   and the second going on where it goes on (each within
//!   [`Options::min_len`]), with a plastid stretch of the mitochondrion
//!   reaching that join from one side ([`assign_full`]).
//! - **Relative** and **haplotype** ([`crate::relative`]): a relative's
//!   genome has the recipient's site empty and the donor's filled; another
//!   haplotype of this individual has the nuclear site empty, so the nucleus
//!   received the DNA. Their votes come in through [`assign_with`].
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
//! ## Transfers both ways
//!
//! One alignment can hold two transfers that meet: milkweed's plastid holds
//! mitochondrial DNA (an rpl2 fragment) beside its rpoC2, and its
//! mitochondrion holds that rpoC2 region of plastid DNA beside the rpl2, so
//! one alignment runs over both. [`split_two_way`] cuts such events where the
//! genes of the two ways meet, before directions are given.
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
    /// A relative's genome has one site empty and the other filled ([`crate::relative`]).
    Relative,
    /// Another haplotype of this individual has the nuclear site empty
    /// ([`crate::relative`]): the nucleus received the DNA.
    Haplotype,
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
            Line::Relative => "relative",
            Line::Haplotype => "haplotype",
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
    /// For an unresolved event between two compartments, the way it most
    /// likely went when one of them seldom takes up DNA, as (donor,
    /// recipient): a plastid gives (plastids almost never take up DNA), and a
    /// mitochondrion gives to the nucleus in an assembly without a plastid
    /// (animal mitochondria take up none). A note, not a call.
    pub probable: Option<(usize, usize)>,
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

/// Where an event holds transfers both ways: the host position between them.
/// Its carried genes (tRNAs and genes beside the pieces left out, and only
/// those it carries at least [`Options::min_len`] bases of) are put on the
/// host, the other side's through their alignment; those of the host's set
/// say the host gave, those of another compartment's set that it did. When
/// the two kinds lie apart along the host (overlapping by under
/// `min_len`), as in milkweed (Asclepias syriaca: mitochondrial rpl2 in the
/// plastid beside plastid rpoC2 in the mitochondrion, one alignment), the
/// event holds two transfers that meet there.
fn two_way(comps: &Compartments, matches: &[Match], genes: &[Gene], e: &Event, opts: &Options) -> Option<u64> {
    let mut host: Vec<(u64, u64)> = Vec::new();
    let mut other: Vec<(u64, u64)> = Vec::new();
    for c in carried(comps, matches, genes, e, opts) {
        let g = &genes[c.gene];
        if g.is_trna() || c.beside || c.bp < opts.min_len {
            continue;
        }
        let to = if g.set == e.host {
            &mut host
        } else if e.others.contains(&g.set) {
            &mut other
        } else {
            continue;
        };
        let at = if c.host_side {
            Some((g.place.start.max(e.start), g.place.end.min(e.end)))
        } else {
            project(comps, matches, e, &g.place)
        };
        to.extend(at.filter(|(a, b)| a < b));
    }
    let span = |v: &[(u64, u64)]| (v.iter().map(|x| x.0).min().unwrap(), v.iter().map(|x| x.1).max().unwrap());
    if host.is_empty() || other.is_empty() {
        return None;
    }
    let ((h0, h1), (o0, o1)) = (span(&host), span(&other));
    let p = if h1 <= o0 + opts.min_len {
        (h1 + o0) / 2
    } else if o1 <= h0 + opts.min_len {
        (o1 + h0) / 2
    } else {
        return None;
    };
    (p >= e.start + opts.min_len && p + opts.min_len <= e.end).then_some(p)
}

/// The host stretch that a stretch of an other side maps to through the
/// event's pieces (in proportion along each alignment), if any.
fn project(comps: &Compartments, matches: &[Match], e: &Event, place: &Side) -> Option<(u64, u64)> {
    let mut out: Option<(u64, u64)> = None;
    for &i in &e.pieces {
        let m = &matches[i];
        if m.a.comp != place.comp || m.a.seq != place.seq {
            continue;
        }
        let len = comps.seq_len(m.a.comp, m.a.seq);
        // the place as is, and moved by a length (an alignment over the origin runs past it)
        for shift in [0, len] {
            let (s, t) = ((place.start + shift).max(m.a.start), (place.end + shift).min(m.a.end));
            if s >= t {
                continue;
            }
            let f = |x: u64| (x - m.a.start) as f64 / m.a.len().max(1) as f64 * m.b.len() as f64;
            let (x, y) = if m.reverse {
                (m.b.end - f(t).round() as u64, m.b.end - f(s).round() as u64)
            } else {
                (m.b.start + f(s).round() as u64, m.b.start + f(t).round() as u64)
            };
            out = Some(out.map_or((x, y), |(a, b)| (a.min(x), b.max(y))));
        }
    }
    out
}

/// Splits the events that hold transfers both ways where the
/// two meet, cutting the alignments over that place in two (appending the
/// second parts to `matches`) and forming the events again with breaks
/// there. Returns how many events were split. Run it before [`assign`].
pub fn split_two_way(comps: &Compartments, folds: &Folds, matches: &mut Vec<Match>, genes: &[Gene], events: &mut Vec<Event>, opts: &Options) -> usize {
    let cuts: Vec<(usize, u64)> = events.iter().enumerate().filter_map(|(n, e)| two_way(comps, matches, genes, e, opts).map(|p| (n, p))).collect();
    if cuts.is_empty() {
        return 0;
    }
    let mut breaks = Vec::new();
    for &(n, p) in &cuts {
        let e = &events[n];
        breaks.push((e.host, e.seq, p));
        let all: Vec<usize> = e.pieces.iter().copied().chain(e.alts.iter().map(|&(j, _)| j)).collect();
        for i in all {
            if matches[i].b.start < p && p < matches[i].b.end {
                let (first, second) = matches[i].split_at_host(p);
                matches[i] = first;
                matches.push(second);
            }
        }
    }
    *events = crate::event::events_with_breaks(comps, folds, matches, opts.gap, &breaks);
    cuts.len()
}

/// Finds the genes each event carries and gives every event its direction.
pub fn assign(comps: &Compartments, folds: &Folds, matches: &[Match], genes: &[Gene], events: &mut [Event], opts: &Options) {
    assign_with(comps, folds, matches, genes, events, &[], opts);
}

/// [`assign`], with more votes for each event (as `events`; empty for none):
/// the relative and haplotype lines' ([`crate::relative::votes`]). They are dropped for an
/// event whose organelle stretch enough nuclear events share for the copies line to speak
/// ([`Options::copies_min`], [`Options::copies_background`]): each nuclear copy's site
/// dates that copy, not the transfer.
pub fn assign_with(comps: &Compartments, folds: &Folds, matches: &[Match], genes: &[Gene], events: &mut [Event], extra: &[Vec<Vote>], opts: &Options) {
    assign_full(comps, folds, matches, genes, events, extra, &[], opts);
}

/// [`assign_with`], with the isoform joins of the organelles' assembly graphs
/// ([`crate::graph::Graph::joins`]) for the junction line.
#[allow(clippy::too_many_arguments)]
pub fn assign_full(
    comps: &Compartments,
    folds: &Folds,
    matches: &[Match],
    genes: &[Gene],
    events: &mut [Event],
    extra: &[Vec<Vote>],
    isoforms: &[crate::graph::Join],
    opts: &Options,
) {
    for e in events.iter_mut() {
        e.genes = carried(comps, matches, genes, e, opts);
    }
    // a gene another event on the same host compartment carries is that event's, not one beside
    // this one's pieces (the halves of a split event meet there)
    let mut owner: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
    for (n, e) in events.iter().enumerate() {
        for c in e.genes.iter().filter(|c| !c.beside) {
            owner.entry((c.gene, e.host)).or_insert(n);
        }
    }
    for (n, e) in events.iter_mut().enumerate() {
        let host = e.host;
        e.genes.retain(|c| !c.beside || owner.get(&(c.gene, host)).is_none_or(|&o| o == n));
    }
    let gene: Vec<(Option<Vote>, Option<String>)> = events.iter().map(|e| gene_vote(comps, genes, e, opts)).collect();
    let homology: Vec<bool> = gene.iter().map(|g| g.1.is_some()).collect();
    let Copies { events: copies, shared, limits } = copies(comps, folds, matches, genes, events, opts);
    // events between organelles first: the nuclear events' junctions and routes rest on them
    for nuclear in [false, true] {
        let (junctions, held) = if nuclear {
            (junctions(comps, matches, events, &homology, isoforms, opts), held(comps, matches, events))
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
                votes.extend(mosaic_vote(comps, matches, e, &shared, opts));
                votes.extend(copies_vote(comps, genes, e, copies[n], &limits));
                if let Some((_, detail, _)) = &junctions[n] {
                    votes.push(Vote { line: Line::Junction, host_donor: false, detail: detail.clone() });
                }
                if copies[n].is_none_or(|(k, c)| k < limits[c].min) {
                    votes.extend(extra.get(n).into_iter().flatten().cloned());
                }
                let d = match &gene[n].1 {
                    Some(detail) => Direction {
                        grade: Grade::Homology,
                        votes: vec![Vote { line: Line::Genes, host_donor: false, detail: detail.clone() }],
                        ..Direction::default()
                    },
                    None => decide(comps, matches, e, votes, junctions[n].as_ref().map(|j| (j.0, j.2)), copies[n].map(|c| c.1), &held, opts),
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
/// `shared`: per alignment, the nuclear events sharing its organelle stretch
/// (see [`copies`]). A place shared by the copies line's number of them is a
/// member of a nuclear repeat family, not a separate source, and is left out.
fn mosaic_vote(comps: &Compartments, matches: &[Match], e: &Event, shared: &[usize], opts: &Options) -> Option<Vote> {
    let mut best: Option<(usize, usize, usize)> = None; // (places, pieces, compartment)
    let scope = mosaic_scope(comps, opts);
    for &c in e.others.iter().filter(|c| scope.contains(c)) {
        let mut kept: Vec<&Match> = Vec::new();
        let mut ps: Vec<&Match> =
            e.pieces.iter().filter(|&&i| shared[i] < opts.copies_min).map(|&i| &matches[i]).filter(|m| m.a.comp == c).collect();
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

/// The compartments the mosaic line reads as donors ([`Options::mosaic_in`]).
pub fn mosaic_scope(comps: &Compartments, opts: &Options) -> Vec<usize> {
    let plant = comps.find("plastid").is_some();
    match &opts.mosaic_in {
        Some(names) => names.iter().filter_map(|n| comps.find(&crate::compartment::canonical(n))).collect(),
        None => (0..comps.list.len()).filter(|&c| !comps.list[c].is_nuclear() && !(plant && comps.list[c].name == "mito")).collect(),
    }
}

/// The probable way of an unresolved event ([`Direction::probable`]).
fn probable(comps: &Compartments, e: &Event) -> Option<(usize, usize)> {
    let [o] = e.others[..] else { return None };
    let (h, other) = (comps.list[e.host].name.as_str(), comps.list[o].name.as_str());
    let plant = comps.find("plastid").is_some();
    match (h, other) {
        (_, "plastid") => Some((o, e.host)),
        (NUCLEAR, "mito") if !plant => Some((o, e.host)),
        _ => None,
    }
}

/// The organelles the copies line looks in ([`Options::copies_in`]).
pub fn copies_scope(comps: &Compartments, opts: &Options) -> Vec<usize> {
    match &opts.copies_in {
        Some(names) => names
            .iter()
            .filter_map(|n| comps.find(&crate::compartment::canonical(n)))
            .filter(|&c| !comps.list[c].is_nuclear())
            .collect(),
        None if comps.find("plastid").is_some() => comps.find("mito").into_iter().collect(),
        None => Vec::new(),
    }
}

/// Per event on the nucleus: the most nuclear events (itself included) that
/// share one of its pieces' stretches of an organelle in the copies line's
/// scope, each covering at least half of it (on the folded organelle), and
/// that organelle; `None` for other events. Per alignment, the most
/// nuclear events sharing its stretch so (for the mosaic line, which leaves
/// a repeat family's places out): in the copies line's organelles, and in
/// the others where the stretch carries under [`Options::min_len`] bases of
/// the organelle's own genes (tRNAs aside), so is no organelle DNA (nuclear DNA in an animal's
/// mitochondrion), while a NUMT or NUPT the nucleus copied many times keeps
/// its mosaic (shared by at most `copies_min` there, else 0 where not counted).
/// And per compartment, the copies line's [`Limit`] there.
fn copies(comps: &Compartments, folds: &Folds, matches: &[Match], genes: &[Gene], events: &[Event], opts: &Options) -> Copies {
    let mut out: Vec<Option<(usize, usize)>> = vec![None; events.len()];
    let mut shared = vec![0usize; matches.len()];
    let mut limits = vec![Limit { background: 0, min: opts.copies_min }; comps.list.len()];
    let scope = copies_scope(comps, opts);
    for c in (0..comps.list.len()).filter(|&c| !comps.list[c].is_nuclear()) {
        let in_scope = scope.contains(&c);
        let own: Vec<&Gene> = genes.iter().filter(|g| g.place.comp == c && g.set == c && !g.is_trna()).collect();
        let len_of = |s: usize| comps.seq_len(c, s);
        // (place on the folded organelle, event, alignment)
        let mut items: Vec<(Place, usize, usize)> = Vec::new();
        for (n, e) in events.iter().enumerate() {
            if comps.list[e.host].name != NUCLEAR {
                continue;
            }
            for &i in &e.pieces {
                let a = &matches[i].a;
                if a.comp == c && (in_scope || !own.iter().any(|g| g.place.seq == a.seq && overlap(&g.place, a, len_of(a.seq)) >= opts.min_len)) {
                    items.extend(folds.fold_side(comps, &matches[i].a).into_iter().map(|p| (p, n, i)));
                }
            }
        }
        items.sort_by_key(|(p, n, i)| (*p, *n, *i));
        if in_scope {
            let background = background(&items, folds.folded_len(c));
            let scaled = (opts.copies_background.max(0.0) * background as f64).ceil() as usize;
            limits[c] = Limit { background, min: opts.copies_min.max(scaled) };
        }
        let longest = items.iter().map(|(p, _, _)| p.len()).max().unwrap_or(0);
        // outside the copies line only the mosaic line asks, and only whether a place has
        // `copies_min` sharers: counting all of them is quadratic where a nuclear repeat family
        // lies over one stretch (100,000 events over nuclear DNA in an animal's mitochondrion)
        let cap = if in_scope { usize::MAX } else { opts.copies_min.max(1) };
        for (p, n, i) in &items {
            let from = items.partition_point(|(q, _, _)| (q.seq, q.start) < (p.seq, p.start.saturating_sub(longest)));
            let to = items.partition_point(|(q, _, _)| (q.seq, q.start) < (p.seq, p.end));
            let mut sharing: BTreeSet<usize> = BTreeSet::new();
            if cap == usize::MAX {
                for (q, m, _) in &items[from..to] {
                    if 2 * p.overlap(q) >= p.len() {
                        sharing.insert(*m);
                    }
                }
            } else {
                // a place covering half of `p` covers its middle, so starts at or before it; the
                // nearest starts are the likeliest, so walk back from there
                let mid = p.start + p.len() / 2;
                let upto = items.partition_point(|(q, _, _)| (q.seq, q.start) <= (p.seq, mid));
                for (q, m, _) in items[from..upto.max(from)].iter().rev() {
                    if 2 * p.overlap(q) >= p.len() {
                        sharing.insert(*m);
                        if sharing.len() >= cap {
                            break;
                        }
                    }
                }
            }
            shared[*i] = shared[*i].max(sharing.len());
            if in_scope && out[*n].is_none_or(|(k, _)| sharing.len() > k) {
                out[*n] = Some((sharing.len(), c));
            }
        }
    }
    Copies { events: out, shared, limits }
}

/// What [`copies`] finds: per event, the most nuclear events sharing a stretch and the
/// organelle; per alignment, the most sharing its stretch; per compartment, the [`Limit`].
struct Copies {
    events: Vec<Option<(usize, usize)>>,
    shared: Vec<usize>,
    limits: Vec<Limit>,
}

/// The copies line on one organelle: the nucleus's `background` of copies of
/// it (the median, over its folded bases, of the nuclear events covering a
/// base), and the nuclear events that must share a stretch of it, `min`:
/// [`Options::copies_min`], or [`Options::copies_background`] times the
/// background if more.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Limit {
    background: usize,
    min: usize,
}

/// The median, over an organelle's `folded_len` folded bases, of the nuclear
/// events covering a base (each event once, however many of its pieces lie
/// there), from the events' folded places on it as [`copies`] gathers them.
fn background(items: &[(Place, usize, usize)], folded_len: u64) -> usize {
    if folded_len == 0 {
        return 0;
    }
    // each event's places merged, then where its cover starts and ends
    let mut by_event: Vec<(usize, Place)> = items.iter().map(|&(p, n, _)| (n, p)).collect();
    by_event.sort_unstable();
    let mut edges: Vec<(usize, u64, i64)> = Vec::with_capacity(2 * by_event.len());
    let mut cur: Option<(usize, Place)> = None;
    for &(n, p) in &by_event {
        match &mut cur {
            Some((m, q)) if *m == n && q.seq == p.seq && p.start <= q.end => q.end = q.end.max(p.end),
            _ => {
                if let Some((_, q)) = cur {
                    edges.extend([(q.seq, q.start, 1), (q.seq, q.end, -1)]);
                }
                cur = Some((n, p));
            }
        }
    }
    if let Some((_, q)) = cur {
        edges.extend([(q.seq, q.start, 1), (q.seq, q.end, -1)]);
    }
    edges.sort_unstable();
    // bases at each depth above 0
    let mut at: std::collections::BTreeMap<usize, u64> = std::collections::BTreeMap::new();
    let (mut depth, mut last) = (0i64, (usize::MAX, 0u64));
    for (seq, pos, d) in edges {
        if depth > 0 && seq == last.0 && pos > last.1 {
            *at.entry(depth as usize).or_default() += pos - last.1;
        }
        depth += d;
        last = (seq, pos);
    }
    let mut seen = folded_len.saturating_sub(at.values().sum());
    if 2 * seen >= folded_len {
        return 0;
    }
    for (d, bp) in at {
        seen += bp;
        if 2 * seen >= folded_len {
            return d;
        }
    }
    0
}

fn copies_vote(comps: &Compartments, genes: &[Gene], e: &Event, copies: Option<(usize, usize)>, limits: &[Limit]) -> Option<Vote> {
    let (n, c) = copies?;
    let Limit { background, min } = limits[c];
    if n < min || e.genes.iter().any(|c| !c.host_side && !genes[c.gene].is_trna() && genes[c.gene].set != e.host) {
        return None;
    }
    Some(Vote {
        line: Line::Copies,
        host_donor: true,
        detail: format!("copies {n} nuclear loci share a stretch of {} (background {background})", comps.list[c].name),
    })
}

/// Per event: the plastid-mitochondrion junction a nuclear event carries, as
/// (the mitochondrion's index, what it is, whether it is an isoform's), if
/// any: on the assembled sequence, else at one of `isoforms` (see the module
/// notes). Events of the mitochondrion with the plastid that are `homology`,
/// or that the mitochondrion gave, have no junctions.
fn junctions(
    comps: &Compartments,
    matches: &[Match],
    events: &[Event],
    homology: &[bool],
    isoforms: &[crate::graph::Join],
    opts: &Options,
) -> Vec<Option<(usize, String, bool)>> {
    let mut out = vec![None; events.len()];
    let (Some(mt), Some(pt)) = (comps.find("mito"), comps.find("plastid")) else { return out };
    // the ends of the plastid stretches in the mitochondrion: (seq, position, event)
    let mut ends: Vec<(usize, u64, usize)> = Vec::new();
    // the stretches themselves: (seq, start, end, event)
    let mut stretches: Vec<(usize, u64, u64, usize)> = Vec::new();
    for (n, e) in events.iter().enumerate() {
        if e.host == mt && e.others.contains(&pt) && !homology[n] && !e.direction.donors.contains(&mt) {
            ends.push((e.seq, e.start, n));
            ends.push((e.seq, e.end, n));
            stretches.push((e.seq, e.start, e.end, n));
        }
    }
    let isoforms: Vec<crate::graph::Join> = isoforms.iter().filter(|j| j.comp == mt).flat_map(|j| [j.clone(), j.reversed()]).collect();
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
                        out[n] = Some((mt, format!("junction {}:{}:{} of {}", comps.list[mt].name, comps.seq_name(mt, seq), pos, events[t].id), false));
                        break 'pieces;
                    }
                }
            }
        }
        if out[n].is_none() && !isoforms.is_empty() {
            out[n] = isoform_junction(comps, matches, e, mt, &stretches, &isoforms, events, opts).map(|d| (mt, d, true));
        }
    }
    out
}

/// A nuclear event's junction at an isoform join (see the module notes):
/// what it is, if any.
#[allow(clippy::too_many_arguments)]
fn isoform_junction(
    comps: &Compartments,
    matches: &[Match],
    e: &Event,
    mt: usize,
    stretches: &[(usize, u64, u64, usize)],
    isoforms: &[crate::graph::Join],
    events: &[Event],
    opts: &Options,
) -> Option<String> {
    use crate::graph::{Point, near};
    let (tol, flank) = (opts.min_len, (opts.min_len / 2).max(1));
    let mut ps: Vec<&Match> = e.pieces.iter().map(|&i| &matches[i]).filter(|m| m.a.comp == mt).collect();
    ps.sort_by_key(|m| (m.b.start, m.b.end));
    let circular = |seq: usize| comps.list[mt].circular[seq];
    let norm = |seq: usize, x: u64| {
        let len = comps.seq_len(mt, seq);
        if circular(seq) && len > 0 { x % len } else { x }
    };
    // a plastid stretch of the mitochondrion reaching a place from the side the walk is on
    let plastid_beside = |p: Point, arriving: bool| -> Option<usize> {
        stretches.iter().find_map(|&(seq, s, x, t)| {
            if seq != p.seq {
                return None;
            }
            // the walk's bases next to the place: before it arriving forward or leaving backward
            let before = p.forward == arriving;
            let ok = if before { s + flank <= p.pos && x + tol >= p.pos } else { s <= p.pos + tol && x >= p.pos + flank };
            ok.then_some(t)
        })
    };
    for (i, x) in ps.iter().enumerate() {
        for y in &ps[i + 1..] {
            if y.b.start > x.b.end + tol {
                break;
            }
            if y.b.start + tol < x.b.end {
                continue;
            }
            let arrive = if x.reverse {
                Point { seq: x.a.seq, pos: norm(x.a.seq, x.a.start), forward: false }
            } else {
                Point { seq: x.a.seq, pos: norm(x.a.seq, x.a.end), forward: true }
            };
            let go_on = if y.reverse {
                Point { seq: y.a.seq, pos: norm(y.a.seq, y.a.end), forward: false }
            } else {
                Point { seq: y.a.seq, pos: norm(y.a.seq, y.a.start), forward: true }
            };
            for j in isoforms {
                let (lo, li) = (comps.seq_len(mt, j.out.seq), comps.seq_len(mt, j.into.seq));
                if !near(arrive, j.out, tol, lo, circular(j.out.seq)) || !near(go_on, j.into, tol, li, circular(j.into.seq)) {
                    continue;
                }
                if let Some(t) = plastid_beside(j.out, true).or_else(|| plastid_beside(j.into, false)) {
                    return Some(format!(
                        "junction {}:{}:{} isoform {} of {}",
                        comps.list[mt].name,
                        comps.seq_name(mt, j.out.seq),
                        j.out.pos,
                        j.label,
                        events[t].id
                    ));
                }
            }
        }
    }
    None
}

/// `via`: the junction line's compartment, and whether its junction is an
/// isoform's; `copied`: the organelle the copies line found the nuclear
/// stretch in, the only recipient when that line alone says the host gave.
/// A junction at an isoform's join routes the plastid's pieces through the
/// mitochondrion even where they only share its DNA (its MTPT undecided):
/// the join is found only where an MTPT reaches it.
#[allow(clippy::too_many_arguments)]
fn decide(
    comps: &Compartments,
    matches: &[Match],
    e: &Event,
    votes: Vec<Vote>,
    via: Option<(usize, bool)>,
    copied: Option<usize>,
    held: &[Held],
    opts: &Options,
) -> Direction {
    let (via, isoform) = (via.map(|v| v.0), via.is_some_and(|v| v.1));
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
    if grade == Grade::Unresolved {
        d.probable = probable(comps, e);
    }
    if matches!(grade, Grade::Unresolved | Grade::Conflicting) {
        return d;
    }
    if to_other > 0 {
        d.recipient = Some(e.host);
        let mut routes = donors(comps, matches, e, held, opts);
        let pt = comps.find("plastid");
        if let (true, Some(p)) = (isoform, pt)
            && e.others.contains(&p)
            && !routes.iter().any(|r| r.0 == p)
        {
            routes.push((p, via));
        }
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
        let only_copies = d.votes.iter().filter(|v| v.host_donor).all(|v| v.line == Line::Copies);
        let to: Vec<usize> = match copied {
            Some(c) if only_copies => vec![c],
            _ => e.others.clone(),
        };
        d.donors = vec![e.host];
        d.recipient = to.first().copied();
        d.paths = to.iter().map(|&c| vec![e.host, c]).collect();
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
    // the best identity of `o`'s pieces lying over the host intervals `at`
    let best = |o: usize, at: &[(u64, u64)]| -> f64 {
        pieces(o)
            .filter(|m| at.iter().any(|&(s, e)| m.b.start < e && s < m.b.end))
            .map(|m| m.identity())
            .fold(0.0, f64::max)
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
                // against `o`'s best piece where it covers `c`, not the whole event
                Some(o) if identity(c) <= best(o, &hc) + 0.5 => {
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
        run_with(c, ms, genes, &Options::default())
    }

    fn run_with(c: &Compartments, ms: &[Match], genes: &[Gene], opts: &Options) -> Vec<Event> {
        let f = Folds::none(c);
        let mut ev = events(c, &f, ms, 2000);
        assign(c, &f, ms, genes, &mut ev, opts);
        ev
    }

    /// Ten nuclear loci, 10 kb apart, sharing `comp`'s stretch 2,000..2,500 at 75%.
    fn ten_copies(comp: usize) -> Vec<Match> {
        (0..10).map(|k| m(comp, (2000, 2500), NUC, (k * 10_000, k * 10_000 + 500), 75)).collect()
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

    #[test]
    fn copies_line_is_for_a_plant_mitochondrion_by_default() {
        let c = comps();
        let ev = run(&c, &ten_copies(MT), &[]);
        assert!(ev.iter().all(|e| e.direction.class(&c) == "nuclear-in-mito"), "{:?}", ev[0].direction);
        assert!(ev[0].direction.votes[0].detail.starts_with("copies 10 nuclear loci share a stretch of mito"));
        // nine are not enough
        assert_eq!(run(&c, &ten_copies(MT)[..9], &[])[0].direction.grade, Grade::Unresolved);
        // a plastid stretch shared by ten loci is more likely a NUPT copied within the nucleus
        assert!(run(&c, &ten_copies(PT), &[]).iter().all(|e| e.direction.grade == Grade::Unresolved));
        // unless asked for
        let opts = Options { copies_in: Some(vec!["plastid".into()]), ..Options::default() };
        assert_eq!(run_with(&c, &ten_copies(PT), &[], &opts)[0].direction.class(&c), "nuclear-in-plastid");
        // an animal's mitochondrion: no copies line
        let nuc = Genome::from_seqs([("chr1", "A".repeat(100_000))]);
        let mt = Genome::from_seqs([("mt", "A".repeat(10_000))]);
        let animal = Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
        ])
        .unwrap();
        assert!(run(&animal, &ten_copies(MT), &[]).iter().all(|e| e.direction.grade == Grade::Unresolved));
    }

    #[test]
    fn copies_line_needs_more_than_the_nuclear_background() {
        // a nucleus holding four copies of the whole mitogenome: every mito base has a
        // background of four nuclear loci, so a stretch needs max(10, 5 x 4) = 20 sharers
        let nuc = Genome::from_seqs([("chr1", "A".repeat(400_000))]);
        let mt = Genome::from_seqs([("mt", "A".repeat(10_000))]);
        let pt = Genome::from_seqs([("pt", "A".repeat(8_000))]);
        let c = Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
            Compartment::new("plastid", pt, vec![true], vec![Source::Header]),
        ])
        .unwrap();
        let numts = (0..4u64).map(|k| m(MT, (0, 10_000), NUC, (k * 20_000, k * 20_000 + 10_000), 95));
        let with = |n: u64| -> Vec<Match> {
            numts.clone().chain((0..n).map(|k| m(MT, (2000, 2500), NUC, (100_000 + k * 5_000, 100_000 + k * 5_000 + 500), 75))).collect()
        };
        let at_copies = |ev: &[Event]| ev.iter().filter(|e| e.start >= 100_000).map(|e| e.direction.class(&c)).collect::<BTreeSet<_>>();
        // ten loci (fourteen with the NUMTs) are within the background: no copies line
        let ev = run(&c, &with(10), &[]);
        assert_eq!(at_copies(&ev), BTreeSet::from(["unresolved".to_string()]), "{:?}", ev.last().unwrap().direction);
        assert!(ev.iter().filter(|e| e.start < 100_000).all(|e| e.direction.class(&c) == "NUMT"));
        // without the background they would be nuclear DNA in the mitochondrion
        let off = Options { copies_background: 0.0, ..Options::default() };
        assert_eq!(at_copies(&run_with(&c, &with(10), &[], &off)), BTreeSet::from(["nuclear-in-mito".to_string()]));
        // twenty loci (24 sharers) are five times the background
        let ev = run(&c, &with(20), &[]);
        assert_eq!(at_copies(&ev), BTreeSet::from(["nuclear-in-mito".to_string()]));
        let e = ev.iter().find(|e| e.start >= 100_000).unwrap();
        assert_eq!(e.direction.votes[0].detail, "copies 24 nuclear loci share a stretch of mito (background 4)");
    }

    #[test]
    fn background_is_the_median_cover_of_the_folded_organelle() {
        let p = |seq: usize, start: u64, end: u64| Place { seq, start, end };
        // nothing: 0
        assert_eq!(background(&[], 1000), 0);
        assert_eq!(background(&[(p(0, 0, 10), 0, 0)], 0), 0);
        // one event over 400 of 1,000 bases: most bases have none
        assert_eq!(background(&[(p(0, 0, 400), 0, 0)], 1000), 0);
        // two events over 600 bases, a third over 100: the median base has two
        let items = [(p(0, 0, 600), 0, 0), (p(0, 0, 600), 1, 1), (p(0, 0, 100), 2, 2)];
        assert_eq!(background(&items, 1000), 2);
        // one event's overlapping pieces count once; its pieces on another sequence too
        let items = [(p(0, 0, 600), 0, 0), (p(0, 300, 700), 0, 1), (p(1, 0, 500), 0, 2)];
        assert_eq!(background(&items, 1500), 1);
    }

    #[test]
    fn copies_line_names_only_the_organelle_it_saw() {
        let c = comps();
        // each locus also matches a plastid stretch of its own, next to the shared mito one
        let mut ms = ten_copies(MT);
        for k in 0..10u64 {
            ms.push(m(PT, (k * 600, k * 600 + 200), NUC, (k * 10_000 + 600, k * 10_000 + 800), 90));
        }
        let ev = run(&c, &ms, &[]);
        let d = &ev[0].direction;
        assert_eq!((d.donors.clone(), d.recipient, d.paths.clone()), (vec![NUC], Some(MT), vec![vec![NUC, MT]]));
        assert_eq!(d.class(&c), "nuclear-in-mito");
    }

    #[test]
    fn a_covering_compartment_is_compared_where_it_covers() {
        // found by tests/planted.rs simulated_transfers_are_found: a mosaic NUMT, one half
        // holding an MTPT with no direction. Mito 100..1,100 at 99% with plastid 3,000..3,500 at
        // 98% inside it; mito 5,000..5,800 at 76% beside them (over the whole event the mito is
        // 88.8% identical); and mito 6,000..6,500 at 91% over the plastid piece too (a second
        // MTPT of that plastid stretch; over the plastid piece the mito averages 95%)
        let c = comps();
        let ms = [
            m(MT, (100, 1100), NUC, (20_000, 21_000), 99),
            m(PT, (3000, 3500), NUC, (20_200, 20_700), 98),
            m(MT, (5000, 5800), NUC, (21_500, 22_300), 76),
            m(MT, (6000, 6500), NUC, (20_200, 20_700), 91),
        ];
        let genes = [g(MT, (100, 400), MT, "cox1", 1200.0)];
        let ev = run(&c, &ms, &genes);
        let d = &ev.iter().find(|e| e.host == NUC).unwrap().direction;
        assert_eq!((d.donors.clone(), d.class(&c)), (vec![MT], "NUMT".to_string()), "{d:?}");
    }

    #[test]
    fn places_of_a_nuclear_repeat_family_make_no_mosaic() {
        // found in Cucurbita pepo (1,351 events) and Asclepias syriaca (68): mosaic against copies.
        // Each nuclear locus holds mito 2,000..2,500 then mito 5,000..5,500
        let c = comps();
        let loci = |n: u64| -> Vec<Match> {
            (0..n)
                .flat_map(|k| [m(MT, (2000, 2500), NUC, (k * 10_000, k * 10_000 + 500), 75), m(MT, (5000, 5500), NUC, (k * 10_000 + 500, k * 10_000 + 1000), 75)])
                .collect()
        };
        // the mito's places read as a mosaic (by default they aren't in an assembly with a plastid)
        let opts = Options { mosaic_in: Some(vec!["mito".into()]), ..Options::default() };
        // nine: a mosaic of two mito places, so a NUMT
        let ev = run_with(&c, &loci(9), &[], &opts);
        assert!(ev.iter().all(|e| e.direction.class(&c) == "NUMT"), "{:?}", ev[0].direction);
        // ten: both places belong to a nuclear repeat family, so the copies line alone speaks
        let ev = run_with(&c, &loci(10), &[], &opts);
        assert!(ev.iter().all(|e| e.direction.class(&c) == "nuclear-in-mito"), "{:?}", ev[0].direction);
        assert!(ev.iter().all(|e| e.direction.votes.len() == 1));
    }

    #[test]
    fn a_repeat_family_in_an_animal_mitochondrion_makes_no_mosaic() {
        // found planting nuclear DNA in the red squirrel's mitochondrion: each copy of a nuclear repeat
        // matching the planted stretch at two places read as a mosaic, a NUMT, by the tens of thousands
        let nuc = Genome::from_seqs([("chr1", "A".repeat(200_000))]);
        let mt = Genome::from_seqs([("mt", "A".repeat(17_000))]);
        let c = Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
        ])
        .unwrap();
        let loci = |n: u64| -> Vec<Match> {
            (0..n)
                .flat_map(|k| [m(MT, (2000, 2500), NUC, (k * 10_000, k * 10_000 + 500), 85), m(MT, (5000, 5500), NUC, (k * 10_000 + 500, k * 10_000 + 1000), 85)])
                .collect()
        };
        // no copies line in an animal; the mosaic line reads its mitochondrion by default
        assert!(copies_scope(&c, &Options::default()).is_empty());
        // nine loci: a mosaic of two places, a NUMT
        let ev = run(&c, &loci(9), &[]);
        assert!(ev.iter().all(|e| e.direction.class(&c) == "NUMT"), "{:?}", ev[0].direction);
        // ten: a repeat family; nothing else speaks, so unresolved (a NUMT only as the probable way)
        let ev = run(&c, &loci(10), &[]);
        assert_eq!(ev.len(), 10);
        assert!(ev.iter().all(|e| e.direction.votes.is_empty() && e.direction.class(&c) == "unresolved"), "{:?}", ev[0].direction);
        assert!(ev.iter().all(|e| e.direction.probable.is_some()));
        // but where the shared stretch carries the mitochondrion's own gene it is mitochondrial
        // DNA: a NUMT the nucleus copied ten times (human's) keeps its mosaic, with its genes
        let genes = [g(MT, (2100, 2400), MT, "COX1", 300.0), g(MT, (5100, 5400), MT, "ND1", 300.0)];
        let ev = run(&c, &loci(10), &genes);
        assert!(ev.iter().all(|e| e.direction.class(&c) == "NUMT"), "{:?}", ev[0].direction);
        assert!(ev.iter().all(|e| lines(e) == [(Line::Genes, false), (Line::Mosaic, false)]), "{:?}", lines(&ev[0]));
    }

    #[test]
    fn a_plant_mitochondrion_makes_no_mosaic_and_unresolved_events_say_what_is_probable() {
        let c = comps();
        // one nuclear locus from two plastid places: a mosaic, so a NUPT
        let pt = [m(PT, (1000, 1500), NUC, (20_000, 20_500), 90), m(PT, (6000, 6500), NUC, (20_500, 21_000), 90)];
        assert_eq!(run(&c, &pt, &[])[0].direction.class(&c), "NUPT");
        // the same from two places of a plant mitochondrion: unresolved, and nothing probable
        let mt = [m(MT, (1000, 1500), NUC, (20_000, 20_500), 90), m(MT, (6000, 6500), NUC, (20_500, 21_000), 90)];
        let d = &run(&c, &mt, &[])[0].direction;
        assert_eq!((d.grade, d.probable), (Grade::Unresolved, None));
        // one plastid piece, no genes: unresolved, probably a NUPT; plastid in the mito: an MTPT
        let d = &run(&c, &pt[..1], &[])[0].direction;
        assert_eq!((d.grade, d.probable), (Grade::Unresolved, Some((PT, NUC))));
        let d = &run(&c, &[m(PT, (1000, 1500), MT, (3000, 3500), 90)], &[])[0].direction;
        assert_eq!((d.grade, d.probable), (Grade::Unresolved, Some((PT, MT))));
        // an animal: the mito's two places are a mosaic, and one gene-free piece is probably a NUMT
        let nuc = Genome::from_seqs([("chr1", "A".repeat(100_000))]);
        let animal = Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", Genome::from_seqs([("mt", "A".repeat(10_000))]), vec![true], vec![Source::Header]),
        ])
        .unwrap();
        assert_eq!(run(&animal, &mt, &[])[0].direction.class(&animal), "NUMT");
        let d = &run(&animal, &mt[..1], &[])[0].direction;
        assert_eq!((d.grade, d.probable), (Grade::Unresolved, Some((MT, NUC))));
    }

    #[test]
    fn an_alignment_holding_transfers_both_ways_is_split_where_they_meet() {
        // as in milkweed: plastid 3,000..5,000 in the mito at 6,000..8,000, one alignment; its
        // first 300 bp are mito rpl2 (in the mito, and copied into the plastid), the rest plastid
        // rpoC2 (in the plastid, and copied into the mito)
        let c = comps();
        let mut ms = vec![m(PT, (3000, 5000), MT, (6000, 8000), 92)];
        let genes = [
            g(MT, (6000, 6300), MT, "rpl2", 400.0),
            g(PT, (3000, 3300), MT, "rpl2", 380.0),
            g(MT, (6500, 7900), PT, "rpoC2", 2000.0),
            g(PT, (3500, 4900), PT, "rpoC2", 2500.0),
        ];
        let f = Folds::none(&c);
        let opts = Options::default();
        let mut ev = events(&c, &f, &ms, 2000);
        assert_eq!(split_two_way(&c, &f, &mut ms, &genes, &mut ev, &opts), 1);
        assign(&c, &f, &ms, &genes, &mut ev, &opts);
        let got: Vec<(u64, u64, String)> = ev.iter().map(|e| (e.start, e.end, e.direction.class(&c))).collect();
        assert_eq!(got, [(6000, 6400, "mito-in-plastid".to_string()), (6400, 8000, "MTPT".to_string())]);
        // the alignment's halves: the plastid side cut in proportion, counts shared
        assert_eq!((ms[0].a.start, ms[0].a.end, ms[1].a.start, ms[1].a.end), (3000, 3400, 3400, 5000));
        assert_eq!(ms[0].columns + ms[1].columns, 2000);
        // one way only: no split
        let mut ms = vec![m(PT, (3000, 5000), MT, (6000, 8000), 92)];
        let mut ev = events(&c, &f, &ms, 2000);
        assert_eq!(split_two_way(&c, &f, &mut ms, &genes[2..], &mut ev, &opts), 0);
        assert_eq!((ev.len(), ms.len()), (1, 1));
        // reverse strand: the plastid side's halves swap ends
        let mut ms = vec![m(PT, (3000, 5000), MT, (6000, 8000), 92)];
        ms[0].reverse = true;
        let genes = [g(MT, (6000, 6300), MT, "rpl2", 400.0), g(PT, (4700, 5000), MT, "rpl2", 380.0), g(MT, (6500, 7900), PT, "rpoC2", 2000.0)];
        let mut ev = events(&c, &f, &ms, 2000);
        assert_eq!(split_two_way(&c, &f, &mut ms, &genes, &mut ev, &opts), 1);
        assert_eq!((ms[0].a.start, ms[0].a.end, ms[1].a.start, ms[1].a.end), (4600, 5000, 3000, 4600));
    }
}
