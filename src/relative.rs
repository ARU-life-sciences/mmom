//! A relative's genome: which way each event went, and when.
//!
//! An insertion changes the recipient's site and leaves the donor's as it
//! was. A relative that split from this genome's lineage before the
//! insertion has the recipient's site without the insert ("empty") and the
//! donor's stretch where it belongs ("filled"); one that split after has
//! both filled. So for each event the relative is asked about two sites, the
//! host stretch and the other side's, and:
//!
//! - host empty, other filled: the host received the DNA after the split;
//! - host filled, other empty: the other side received it;
//! - both filled: the transfer is older than the split.
//!
//! The other side is the event's largest piece, or where its pieces lie in
//! two organelles (a NUMT of mitochondrial DNA that the plastid holds too),
//! the largest piece in an organelle whose site is filled, if one is: the
//! DNA was somewhere at the split, so an empty host received it after, and a
//! filled host is called older rather than a donor.
//!
//! This is the sixth line of [`crate::direction`], *relative*. It doesn't
//! vote for an event whose organelle stretch many nuclear events share (the
//! copies line's families): each nuclear copy's site dates that copy, not
//! the transfer.
//!
//! ## Site states
//!
//! The relative is aligned to this genome as FastGA aligns genomes
//! (`mmat::align`): the nucleus only in windows of [`WINDOW`] bases around
//! its events (merged), which is most of the work spared, and each organelle
//! with the relative's of the same name (circular ones doubled, so sites
//! over the origin have both flanks). Anchors are alignments with at least
//! [`ANCHOR`] aligned bases outside the site, within [`WINDOW`] of it; the
//! pair nearest the site on one sequence and strand of the relative gives
//! its edges there (projected along the anchors, then over any unaligned
//! bases to the edge). Then the site is:
//!
//! - **filled**: half its bases or more align between those edges;
//! - **empty**: a fifth of its bases or fewer align there, the edges lie
//!   under half the site's length apart (or within [`JOIN`] bases plus a
//!   tenth of it), and the relative's bases between them share fewer than
//!   [`SHARED`] 16-mers with the site's: the relative has the place without
//!   the insert, though often with other DNA (an indel where the insert went
//!   in, or a later insertion; a 14 kb NUMT in a squirrel has 5 kb of other
//!   DNA at its place in the other squirrel);
//! - **diverged**: the edges lie at least half the site's length apart but
//!   under half of it aligns (another insertion there, or a decayed copy);
//! - **unclear** otherwise; **one** or **none** when one side, or neither,
//!   has anchors.
//!
//! A relative can have lost an old insert, which reads as empty: one
//! relative doesn't tell an insertion here from a loss there (a precise loss
//! of the insert alone is unlikely; an outgroup tells them apart).
//!
//! ## The split on the events' clock
//!
//! Nuclear events younger than the split have empty sites, older ones filled
//! sites, so the share empty falls with an event's divergence
//! ([`crate::Event::divergence`]). That holds where the nucleus received the
//! DNA: where it gave it (nuclear DNA in an organelle) its site is filled
//! however young, so [`Compared::fit`] leaves out events whose host is a
//! donor, by their direction or by the relative's call, and so runs once
//! directions are given. A logistic fit of empty against filled on
//! the log of divergence gives where that share is one half: the split, `K*`,
//! in the events' own units, with a bootstrap interval. The fit needs
//! [`SPLIT_MIN`] events of each kind and a split among the events'
//! divergences, not past them; an end of the interval that lies past the
//! youngest or oldest event is open (the events don't bound it), and both are
//! where more than 2.5% of resamples place no split. An event of
//! divergence `K` is `K / K*` splits old, and with the split's date `T`
//! about `T K / K*` years: the relative's implied rate, `K* / T`, stands in
//! for [`Options::rate`](crate::Options::rate) when that isn't given.
//!
//! A relative's assembly that names no organelle still dates the events: its
//! nuclear sites place the split. With no organelle site filled, it directs
//! none.
//!
//! ## Another haplotype
//!
//! Another haplotype of the same individual ([`Relative::haplotype`]: a
//! diploid's second, as ToL releases it beside the first) is compared the
//! same way, as a relative that split no time ago, with three differences.
//! Its organelles are this genome's, as the cells hold one set, so an
//! organelle site counts as filled and its file needs none (ToL puts them
//! in the first haplotype only). There is no split to place. And it is a
//! line of its own, *haplotype*, beside the relative line: a nuclear site
//! empty on the other haplotype is an insertion on this one, so the nucleus
//! received the DNA; a filled one says nothing. As for a relative, an
//! insertion here can't be told from a loss there, and a nuclear repeat
//! family's copies are left out.
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::time::Instant;

use mmat::Genome;
use mmat::align::{self, AlignOptions};

use crate::direction::{Line, Vote};
use crate::{Compartment, Compartments, Error, Event, Inputs, Match, Options, Result};

/// Bases either side of a site searched for anchors, and of a nuclear event
/// aligned.
pub const WINDOW: u64 = 20_000;
/// Aligned bases an anchor needs outside the site.
pub const ANCHOR: u64 = 500;
/// How far apart an empty site's edges may lie in the relative, plus a tenth
/// of the site's length, however short the site (else under half its length).
pub const JOIN: u64 = 100;
/// Distinct 16-mers (either strand) that the relative's bases between an
/// empty site's edges may share with the site's, less one: at this many it
/// holds some of the insert, unaligned (a partial or decayed copy), and the
/// site is unclear.
pub const SHARED: usize = 10;
/// The k-mer length for [`SHARED`].
const K: usize = 16;

/// A relative's genome, as given: `PATH`, or `PATH=MYA` with the split's
/// date in millions of years; or another haplotype of this individual.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Relative {
    /// Its name in the tables: the file's name without `.gz`, `.fa` and the like.
    pub name: String,
    /// The assembly (organelles labelled in the headers, as INSDC's are).
    pub path: PathBuf,
    /// When the two lineages split, in millions of years, if known.
    pub split_mya: Option<f64>,
    /// Another haplotype of this individual, not a relative (see the module
    /// notes): its organelles are this genome's, and it votes on the
    /// haplotype line.
    pub haplotype: bool,
}

impl Relative {
    /// Reads `PATH` or `PATH=MYA`.
    pub fn parse(spec: &str) -> Result<Relative> {
        let (path, mya) = match spec.rsplit_once('=') {
            Some((p, t)) => match t.parse::<f64>() {
                Ok(t) if t > 0.0 && t.is_finite() => (p, Some(t)),
                _ => return Err(Error::Invalid(format!("relative {spec}: the split's date after '=' must be millions of years above 0"))),
            },
            None => (spec, None),
        };
        Ok(Relative { name: name_of(Path::new(path)), path: path.into(), split_mya: mya, haplotype: false })
    }

    /// A relative at `path`, split at `split_mya` million years if known.
    pub fn new(path: impl Into<PathBuf>, split_mya: Option<f64>) -> Relative {
        let path = path.into();
        Relative { name: name_of(&path), path, split_mya, haplotype: false }
    }

    /// Another haplotype of this individual, at `path`.
    pub fn haplotype(path: impl Into<PathBuf>) -> Relative {
        let path = path.into();
        Relative { name: name_of(&path), path, split_mya: None, haplotype: true }
    }

    /// What it is, in the tables: `relative` or `haplotype`.
    pub fn kind(&self) -> &'static str {
        if self.haplotype { "haplotype" } else { "relative" }
    }
}

/// The file's name less compression and FASTA extensions.
fn name_of(p: &Path) -> String {
    let mut n = p.file_name().map_or_else(|| p.display().to_string(), |x| x.to_string_lossy().into_owned());
    for ext in [".gz", ".bgz", ".zst", ".fa", ".fasta", ".fna", ".fas", ".gb", ".gbk", ".embl"] {
        if let Some(s) = n.strip_suffix(ext) {
            n = s.to_string();
        }
    }
    n
}

/// A site's state in the relative (see the module notes).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum State {
    /// The relative has the stretch at the same place.
    Filled,
    /// The relative has the place without it (other DNA there, if any, shorter
    /// than half the stretch and not like it).
    Empty,
    /// The relative has something else there, at least half as long.
    Diverged,
    /// Anchored on both sides, but none of the above.
    Unclear,
    /// Anchored on one side only.
    One,
    /// Anchored on neither side (or the relative lacks the compartment).
    None,
}

impl State {
    /// All states, in table order.
    pub const ALL: [State; 6] = [State::Filled, State::Empty, State::Diverged, State::Unclear, State::One, State::None];

    /// The word in the tables.
    pub fn name(self) -> &'static str {
        match self {
            State::Filled => "filled",
            State::Empty => "empty",
            State::Diverged => "diverged",
            State::Unclear => "unclear",
            State::One => "one",
            State::None => "none",
        }
    }
}

/// What the two states say.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Call {
    /// Host empty, other filled: the host received the DNA after the split.
    ToHost,
    /// Host filled, other empty: the other side received it.
    ToOther,
    /// Both filled: older than the split.
    Older,
    /// Anything else.
    None,
}

impl Call {
    fn of(host: State, other: State) -> Call {
        match (host, other) {
            (State::Empty, State::Filled) => Call::ToHost,
            (State::Filled, State::Empty) => Call::ToOther,
            (State::Filled, State::Filled) => Call::Older,
            _ => Call::None,
        }
    }
}

/// One event's sites in one relative.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Sites {
    /// The host stretch's state.
    pub host: State,
    /// The compartment of the other side tested (see the module notes).
    pub other_comp: usize,
    /// Its state.
    pub other: State,
    /// What they say.
    pub call: Call,
}

/// Where the split falls on the events' clock: the divergence at which half
/// the nuclear sites are empty.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Step {
    /// The divergence `K*`.
    pub at: f64,
    /// Its 95% bootstrap interval's lower end; `None` (open) where it falls
    /// below the youngest event in the fit, as the events don't bound it.
    pub low: Option<f64>,
    /// Its upper end; `None` (open) where it falls past the oldest event.
    pub high: Option<f64>,
    /// The events in the fit (nuclear, empty or filled, with a divergence).
    pub events: usize,
}

/// One relative compared with the run.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Compared {
    /// The relative.
    pub relative: Relative,
    /// Per event (as [`crate::Run::events`]), its sites.
    pub sites: Vec<Sites>,
    /// The organelles of the run the relative also has.
    pub organelles: Vec<usize>,
    /// The anchors' median differences per aligned column: substitutions and
    /// bases facing a gap, as FastGA counts them, between this genome and the
    /// relative near the nuclear events. Not on the events' clock (gaps
    /// count, and both lineages changed).
    pub flank_divergence: Option<f64>,
    /// The split on the events' clock ([`Compared::fit`]).
    pub step: Option<Step>,
    /// Bases of the nucleus aligned (the windows).
    pub window_bp: u64,
    /// Seconds taken.
    pub seconds: f64,
}

impl Compared {
    /// Places the split on the events' clock ([`Step`]), from the nuclear
    /// events whose nucleus received the DNA (see the module notes): run it
    /// once the events have their directions.
    pub fn fit(&mut self, comps: &Compartments, events: &[Event]) {
        // another haplotype has no split to place
        self.step = if self.relative.haplotype { None } else { step(comps, events, &self.sites) };
    }

    /// Substitutions per site per year that the split implies (`K* / T`), when dated.
    pub fn implied_rate(&self) -> Option<f64> {
        Some(self.step?.at / (self.relative.split_mya? * 1e6))
    }

    /// An event's age in splits (`K / K*`).
    pub fn age_in_splits(&self, e: &Event) -> Option<f64> {
        Some(e.divergence()? / self.step?.at)
    }
}

/// One alignment of this genome (query) to the relative, query coordinates
/// on this genome's sequence (doubled for a circular organelle).
#[derive(Clone, Copy, Debug)]
struct Al {
    qs: u64,
    qe: u64,
    reverse: bool,
    /// the relative's sequence (in the relative's compartment of the same name)
    tseq: usize,
    ts: u64,
    te: u64,
    /// differences per column
    dv: f64,
}

impl Al {
    /// The relative's position facing `x` (projected linearly).
    fn bpos(&self, x: u64) -> f64 {
        let f = (x as f64 - self.qs as f64) / (self.qe - self.qs).max(1) as f64;
        let w = (self.te - self.ts) as f64;
        if self.reverse { self.te as f64 - f * w } else { self.ts as f64 + f * w }
    }
}

/// The alignments of each (compartment, sequence) of this genome, by start,
/// with the longest's length.
#[derive(Default)]
struct Index {
    by: HashMap<(usize, usize), (Vec<Al>, u64)>,
}

impl Index {
    fn add(&mut self, comp: usize, seq: usize, al: Al) {
        let e = self.by.entry((comp, seq)).or_default();
        e.1 = e.1.max(al.qe - al.qs);
        e.0.push(al);
    }

    fn sort(&mut self) {
        for (v, _) in self.by.values_mut() {
            v.sort_by_key(|a| (a.qs, a.qe));
        }
    }

    /// The state of `s..t` of sequence `seq` of compartment `comp`, with the
    /// anchors' divergence; `holds(tseq, lo, hi)` says whether the relative's
    /// bases `lo..hi` of `tseq` hold some of the site (asked only of a site
    /// that would otherwise be empty).
    fn state(&self, comp: usize, seq: usize, s: u64, t: u64, holds: impl Fn(usize, u64, u64) -> bool) -> (State, Option<f64>) {
        let Some((v, longest)) = self.by.get(&(comp, seq)) else { return (State::None, None) };
        let span = t - s;
        let from = s.saturating_sub(WINDOW + longest);
        let i0 = v.partition_point(|a| a.qs < from);
        let near: Vec<&Al> = v[i0..].iter().take_while(|a| a.qs < t + WINDOW).filter(|a| a.qe + WINDOW > s).collect();
        // anchors, nearest the site first, then longest; at most 64 a side
        let mut left: Vec<&Al> = near.iter().copied().filter(|a| a.qs + ANCHOR <= s && a.qe + WINDOW >= s).collect();
        let mut right: Vec<&Al> = near.iter().copied().filter(|a| a.qe >= t + ANCHOR && a.qs <= t + WINDOW).collect();
        left.sort_by_key(|a| (s - a.qe.min(s), std::cmp::Reverse(a.qe - a.qs)));
        right.sort_by_key(|a| (a.qs.max(t) - t, std::cmp::Reverse(a.qe - a.qs)));
        left.truncate(64);
        right.truncate(64);
        let mut best: Option<Pair> = None;
        for l in &left {
            for r in &right {
                if l.tseq != r.tseq || l.reverse != r.reverse {
                    continue;
                }
                let d = if l.reverse { -1.0 } else { 1.0 };
                let (la, ra) = (l.qe.min(s), r.qs.max(t));
                let bl = l.bpos(la) + d * (s - la) as f64;
                let br = r.bpos(ra) - d * (ra - t) as f64;
                let gap = d * (br - bl);
                if gap < -1000.0 || gap > (span + WINDOW) as f64 {
                    continue;
                }
                let key = ((s - la) + (ra - t), std::cmp::Reverse((l.qe - l.qs).min(r.qe - r.qs)));
                if best.as_ref().is_none_or(|b| key < b.key) {
                    best = Some(Pair { key, tseq: l.tseq, reverse: l.reverse, bl, br, gap, dv: (l.dv + r.dv) / 2.0 });
                }
            }
        }
        let Some(Pair { tseq, reverse, bl, br, gap, dv, .. }) = best else {
            return (if left.is_empty() && right.is_empty() { State::None } else { State::One }, None);
        };
        let (lo, hi) = (bl.min(br) - 1000.0, bl.max(br) + 1000.0);
        let mut iv: Vec<(u64, u64)> = near
            .iter()
            .filter(|a| a.tseq == tseq && a.reverse == reverse && a.qs < t && a.qe > s && (a.ts as f64) < hi && (a.te as f64) > lo)
            .map(|a| (a.qs.max(s), a.qe.min(t)))
            .collect();
        iv.sort_unstable();
        let (mut covered, mut end) = (0, s);
        for (x, y) in iv {
            let x = x.max(end);
            if y > x {
                covered += y - x;
                end = y;
            }
        }
        // room for under half the site (or a short site's JOIN), holding none of it
        let room = gap <= (JOIN + span / 10) as f64 || 2.0 * gap < span as f64;
        let state = if 2 * covered >= span {
            State::Filled
        } else if 5 * covered <= span && room && !(gap >= K as f64 && holds(tseq, bl.min(br).max(0.0) as u64, bl.max(br).ceil() as u64)) {
            State::Empty
        } else if gap >= span as f64 / 2.0 {
            State::Diverged
        } else {
            State::Unclear
        };
        (state, Some(dv))
    }
}

/// The anchors chosen for a site: nearest first, then longest; the
/// relative's sequence and strand, the site's edges there, how far apart they
/// are, and the anchors' divergence.
struct Pair {
    key: (u64, std::cmp::Reverse<u64>),
    tseq: usize,
    reverse: bool,
    bl: f64,
    br: f64,
    gap: f64,
    dv: f64,
}

/// A sequence's letters, twice over when circular.
fn letters(g: &Genome, seq: usize, circular: bool) -> Vec<u8> {
    let n = g.seq_len(seq);
    let mut v = Vec::with_capacity(n as usize * if circular { 2 } else { 1 });
    g.letters(seq, 0, n, &mut v);
    if circular {
        g.letters(seq, 0, n, &mut v);
    }
    v
}

/// Appends bases `start..end` of sequence `seq`: round the origin of a
/// circular one (on a doubled sequence's coordinates, at most once round),
/// cut at the end of a linear one.
fn read(c: &Compartment, seq: usize, start: u64, end: u64, out: &mut Vec<u8>) {
    let n = c.genome.seq_len(seq);
    if n == 0 {
        return;
    }
    let end = if c.circular[seq] { end.min(start + n) } else { end.min(n) };
    let mut x = start;
    while x < end {
        let p = x % n;
        let y = (p + (end - x)).min(n);
        c.genome.letters(seq, p, y, out);
        x += y - p;
    }
}

/// Whether bases `lo..hi` of the relative's sequence `tseq` share at least
/// [`SHARED`] distinct 16-mers, either strand, with `s..t` of this genome's
/// sequence `seq`.
#[allow(clippy::too_many_arguments)]
fn shares(a: &Compartment, seq: usize, s: u64, t: u64, b: &Compartment, tseq: usize, lo: u64, hi: u64) -> bool {
    let mut v = Vec::new();
    read(a, seq, s, t, &mut v);
    let mine: HashSet<u32> = kmers(&v).collect();
    v.clear();
    read(b, tseq, lo, hi, &mut v);
    let mut seen = HashSet::new();
    kmers(&v).filter(|k| mine.contains(k)).any(|k| seen.insert(k) && seen.len() >= SHARED)
}

/// The [`K`]-mers of `v`, each the lesser of its two strands (2 bits a
/// base), skipping any with a letter other than A, C, G or T.
fn kmers(v: &[u8]) -> impl Iterator<Item = u32> + '_ {
    let (mut f, mut r, mut n) = (0u32, 0u32, 0usize);
    v.iter().filter_map(move |&c| {
        let x = match c {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => {
                n = 0;
                return None;
            }
        };
        f = (f << 2) | x;
        r = (r >> 2) | ((3 - x) << (2 * K - 2));
        n += 1;
        (n >= K).then(|| f.min(r))
    })
}

/// Windows of [`WINDOW`] bases around the nuclear events, merged: (sequence, start, end).
fn windows(comps: &Compartments, events: &[Event]) -> Vec<(usize, u64, u64)> {
    let mut w: Vec<(usize, u64, u64)> = events
        .iter()
        .filter(|e| comps.list[e.host].is_nuclear())
        .map(|e| (e.seq, e.start.saturating_sub(WINDOW), (e.end + WINDOW).min(comps.seq_len(e.host, e.seq))))
        .collect();
    w.sort_unstable();
    let mut out: Vec<(usize, u64, u64)> = Vec::new();
    for (s, a, b) in w {
        match out.last_mut() {
            Some(l) if l.0 == s && a <= l.2 => l.2 = l.2.max(b),
            _ => out.push((s, a, b)),
        }
    }
    out
}

/// The site to test for a stretch of compartment `comp`: on a circular
/// sequence (doubled for the alignment) moved by a length when it starts in
/// the first half, so both flanks lie on the doubled sequence.
fn site(comps: &Compartments, comp: usize, seq: usize, start: u64, end: u64) -> (u64, u64) {
    let c = &comps.list[comp];
    let len = c.genome.seq_len(seq);
    if c.circular[seq] && start < len / 2 && end + len <= 2 * len { (start + len, end + len) } else { (start, end) }
}

/// Compares the run's events with a relative: reads it, aligns, and gives
/// each event's sites their states.
pub fn compare(comps: &Compartments, matches: &[Match], events: &[Event], relative: &Relative, opts: &Options) -> Result<Compared> {
    let t0 = Instant::now();
    let rel = Compartments::read_other(&Inputs::new(&relative.path), opts.threads)?;
    // another haplotype shares this genome's organelles: their sites are filled
    let shared = |comp: usize| relative.haplotype && !comps.list[comp].is_nuclear();
    let mut ao = AlignOptions::default();
    ao.threads = opts.threads;
    let mut index = Index::default();
    // the relative's compartment for each of this genome's aligned to it
    let mut partner: HashMap<usize, usize> = HashMap::new();
    let dv = |a: &align::GenomeAlignment| a.diffs as f64 / a.block_len().max(1) as f64;
    // the nucleus, in windows
    let mut window_bp = 0;
    if let (Some(n), Some(rn)) = (comps.find(crate::NUCLEAR), rel.find(crate::NUCLEAR)) {
        partner.insert(n, rn);
        let w = windows(comps, events);
        let g = &comps.list[n].genome;
        let seqs: Vec<(String, Vec<u8>)> = w
            .iter()
            .enumerate()
            .map(|(i, &(s, a, b))| {
                let mut v = Vec::with_capacity((b - a) as usize);
                g.letters(s, a, b, &mut v);
                (format!("w{i}"), v)
            })
            .collect();
        window_bp = w.iter().map(|x| x.2 - x.1).sum();
        if !seqs.is_empty() {
            let wg = Genome::from_seqs(seqs.iter().map(|(n, v)| (n.as_bytes(), v.as_slice())));
            drop(seqs);
            align::align_each(&wg, Some(&rel.list[rn].genome), &ao, |a| {
                let (s, off, _) = w[a.query.seq];
                let al = Al { qs: a.query.start + off, qe: a.query.end + off, reverse: a.reverse, tseq: a.target.seq, ts: a.target.start, te: a.target.end, dv: dv(&a) };
                index.add(n, s, al);
                Ok(())
            })?;
        }
    }
    // each organelle with the relative's of the same name (another haplotype's are these)
    let mut organelles = Vec::new();
    for (c, comp) in comps.list.iter().enumerate().filter(|(_, x)| !x.is_nuclear()) {
        if relative.haplotype {
            organelles.push(c);
            continue;
        }
        let Some(rc) = rel.find(&comp.name) else { continue };
        partner.insert(c, rc);
        organelles.push(c);
        let r = &rel.list[rc];
        let a = Genome::from_seqs((0..comp.genome.len()).map(|s| (comp.genome.name(s).as_bytes().to_vec(), letters(&comp.genome, s, comp.circular[s]))));
        let b = Genome::from_seqs((0..r.genome.len()).map(|s| (r.genome.name(s).as_bytes().to_vec(), letters(&r.genome, s, r.circular[s]))));
        let mut o = ao.clone();
        o.threads = 1;
        align::align_each(&a, Some(&b), &o, |x| {
            let al = Al { qs: x.query.start, qe: x.query.end, reverse: x.reverse, tseq: x.target.seq, ts: x.target.start, te: x.target.end, dv: dv(&x) };
            index.add(c, x.query.seq, al);
            Ok(())
        })?;
    }
    index.sort();
    // whether the relative's bases between a site's edges hold some of it
    let holds = |comp: usize, seq: usize, s: u64, t: u64| {
        let partner = &partner;
        let rel = &rel;
        move |tseq: usize, lo: u64, hi: u64| partner.get(&comp).is_some_and(|&rc| shares(&comps.list[comp], seq, s, t, &rel.list[rc], tseq, lo, hi))
    };
    let mut anchors = Vec::new();
    let sites: Vec<Sites> = events
        .iter()
        .map(|e| {
            let (hs, ht) = site(comps, e.host, e.seq, e.start, e.end);
            let (host, dv) = if shared(e.host) { (State::Filled, None) } else { index.state(e.host, e.seq, hs, ht, holds(e.host, e.seq, hs, ht)) };
            if comps.list[e.host].is_nuclear() {
                anchors.extend(dv);
            }
            // the largest piece in each organelle, largest first; a filled one if any
            let mut largest: Vec<&Match> = Vec::new();
            for m in e.pieces.iter().map(|&i| &matches[i]) {
                match largest.iter_mut().find(|l| l.a.comp == m.a.comp) {
                    Some(l) if l.a.len() >= m.a.len() => {}
                    Some(l) => *l = m,
                    None => largest.push(m),
                }
            }
            largest.sort_by_key(|m| std::cmp::Reverse(m.a.len()));
            let tested: Vec<(usize, State)> = largest
                .iter()
                .map(|m| {
                    if shared(m.a.comp) {
                        return (m.a.comp, State::Filled);
                    }
                    let (os, ot) = site(comps, m.a.comp, m.a.seq, m.a.start, m.a.end);
                    (m.a.comp, index.state(m.a.comp, m.a.seq, os, ot, holds(m.a.comp, m.a.seq, os, ot)).0)
                })
                .collect();
            let (other_comp, other) = tested.iter().copied().find(|t| t.1 == State::Filled).unwrap_or(tested[0]);
            Sites { host, other_comp, other, call: Call::of(host, other) }
        })
        .collect();
    anchors.sort_by(f64::total_cmp);
    let flank_divergence = (!anchors.is_empty()).then(|| anchors[anchors.len() / 2]);
    Ok(Compared { relative: relative.clone(), sites, organelles, flank_divergence, step: None, window_bp, seconds: t0.elapsed().as_secs_f64() })
}

/// The relative line's votes for each event, one per relative that makes a
/// call either way, and the haplotype line's, one per other haplotype (see
/// the module notes for the events left out, which [`crate::direction`]
/// drops).
pub fn votes(comps: &Compartments, events: &[Event], compared: &[Compared]) -> Vec<Vec<Vote>> {
    events
        .iter()
        .enumerate()
        .map(|(n, e)| {
            compared
                .iter()
                .filter_map(|c| {
                    let s = &c.sites[n];
                    let host_donor = match s.call {
                        Call::ToHost => false,
                        Call::ToOther => true,
                        _ => return None,
                    };
                    if c.relative.haplotype {
                        // the organelle side is this genome's own: only the nuclear site says anything
                        let nuclear = if host_donor { s.other_comp } else { e.host };
                        let detail = format!("haplotype {}: {} site empty", c.relative.name, comps.list[nuclear].name);
                        return Some(Vote { line: Line::Haplotype, host_donor, detail });
                    }
                    let detail = format!(
                        "relative {}: {} site {}, {} site {}",
                        c.relative.name,
                        comps.list[e.host].name,
                        s.host.name(),
                        comps.list[s.other_comp].name,
                        s.other.name()
                    );
                    Some(Vote { line: Line::Relative, host_donor, detail })
                })
                .collect()
        })
        .collect()
}

/// Bootstrap resamples for the step's interval.
const RESAMPLES: usize = 200;

/// The fewest empty sites, and the fewest filled ones, to place the split:
/// fewer and a logistic fit says nothing (a pair of sister bats, with 2 empty
/// sites of 28, gave an interval two hundredfold wide).
pub const SPLIT_MIN: usize = 5;

/// The split on the events' clock: a logistic fit of empty (against filled)
/// nuclear sites on the log of the events' divergence, where it is one half;
/// events whose host gave the DNA left out.
fn step(comps: &Compartments, events: &[Event], sites: &[Sites]) -> Option<Step> {
    let data: Vec<(f64, bool)> = events
        .iter()
        .zip(sites)
        .filter(|(e, s)| comps.list[e.host].is_nuclear() && e.copy_of.is_none() && matches!(s.host, State::Empty | State::Filled))
        .filter(|(e, s)| s.call != Call::ToOther && !e.direction.donors.contains(&e.host))
        .filter_map(|(e, s)| Some((e.divergence()?.max(1e-3).ln(), s.host == State::Empty)))
        .collect();
    fit(&data)
}

/// The split from (log divergence, empty) points, with its bootstrap
/// interval, each end open where it lies outside the events' divergences,
/// and both where more than 2.5% of resamples place no split; `None` with
/// fewer than [`SPLIT_MIN`] of either class, or where the split itself lies
/// outside the events (the fit would only extrapolate).
fn fit(data: &[(f64, bool)]) -> Option<Step> {
    let empty = data.iter().filter(|d| d.1).count();
    if empty.min(data.len() - empty) < SPLIT_MIN {
        return None;
    }
    let (lo, hi) = data.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), d| (a.min(d.0), b.max(d.0)));
    let (lo, hi) = (lo.exp(), hi.exp());
    let at = half(data).filter(|&k| (lo..=hi).contains(&k))?;
    let mut rng = crate::simulate::Rng::new(0x5eed);
    let mut boot: Vec<f64> = (0..RESAMPLES)
        .filter_map(|_| {
            let d: Vec<(f64, bool)> = (0..data.len()).map(|_| data[rng.below(data.len() as u64) as usize]).collect();
            half(&d)
        })
        .collect();
    let open = 40 * (RESAMPLES - boot.len()) > RESAMPLES;
    boot.sort_by(f64::total_cmp);
    let q = |p: f64| boot.get(((boot.len() as f64 - 1.0) * p).round() as usize).copied().unwrap_or(at);
    let within = |k: f64| (!open && (lo..=hi).contains(&k)).then_some(k);
    Some(Step { at, low: within(q(0.025)), high: within(q(0.975)), events: data.len() })
}

/// Where a logistic fit of `y` on `x` (Newton's method, a touch of ridge)
/// crosses one half, as `exp(x)`, if the share of `y` falls with `x`; `None`
/// for fewer than 20 points, one class only, or no fall.
fn half(data: &[(f64, bool)]) -> Option<f64> {
    let ones = data.iter().filter(|d| d.1).count();
    if data.len() < 20 || ones == 0 || ones == data.len() {
        return None;
    }
    let (mut b0, mut b1) = (0.0f64, 0.0f64);
    for _ in 0..50 {
        let (mut g0, mut g1, mut h00, mut h01, mut h11) = (0.0, 0.0, 1e-6, 0.0, 1e-6);
        for &(x, y) in data {
            let p = 1.0 / (1.0 + (-(b0 + b1 * x)).exp());
            let r = f64::from(u8::from(y)) - p;
            let w = (p * (1.0 - p)).max(1e-12);
            g0 += r;
            g1 += r * x;
            h00 += w;
            h01 += w * x;
            h11 += w * x * x;
        }
        let det = h00 * h11 - h01 * h01;
        if det.abs() < 1e-18 {
            return None;
        }
        let (d0, d1) = ((h11 * g0 - h01 * g1) / det, (h00 * g1 - h01 * g0) / det);
        b0 += d0;
        b1 += d1;
        if d0.abs() + d1.abs() < 1e-9 {
            break;
        }
    }
    (b1 < 0.0 && b0.is_finite() && b1.is_finite()).then(|| (-b0 / b1).exp()).filter(|k| k.is_finite())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn al(qs: u64, qe: u64, ts: u64, te: u64, reverse: bool) -> Al {
        Al { qs, qe, reverse, tseq: 0, ts, te, dv: 0.05 }
    }

    fn index(v: Vec<Al>) -> Index {
        let mut i = Index::default();
        for a in v {
            i.add(0, 0, a);
        }
        i.sort();
        i
    }

    #[test]
    fn site_states() {
        // site 10,000..12,000 of this genome
        let (s, t) = (10_000, 12_000);
        let no = |_: usize, _: u64, _: u64| false;
        // one alignment through it: filled
        assert_eq!(index(vec![al(5000, 17_000, 105_000, 117_000, false)]).state(0, 0, s, t, no).0, State::Filled);
        // flanks that meet in the relative: empty, on either strand
        let empty = index(vec![al(5000, 10_000, 105_000, 110_000, false), al(12_000, 17_000, 110_030, 115_030, false)]);
        assert_eq!(empty.state(0, 0, s, t, no), (State::Empty, Some(0.05)));
        let rev = index(vec![al(5000, 10_000, 205_000, 210_000, true), al(12_000, 17_000, 200_000, 205_000, true)]);
        assert_eq!(rev.state(0, 0, s, t, no).0, State::Empty);
        // flanks 2 kb apart with nothing aligning between: diverged; with the site there: filled
        let gap = vec![al(5000, 10_000, 105_000, 110_000, false), al(12_000, 17_000, 112_000, 117_000, false)];
        assert_eq!(index(gap.clone()).state(0, 0, s, t, no).0, State::Diverged);
        let mut with = gap;
        with.push(al(10_100, 11_900, 110_100, 111_900, false));
        assert_eq!(index(with).state(0, 0, s, t, no).0, State::Filled);
        // the site elsewhere in the relative is no help: flanks meet here, so empty
        let mut away = vec![al(5000, 10_000, 105_000, 110_000, false), al(12_000, 17_000, 110_000, 115_000, false)];
        away.push(al(10_000, 12_000, 900_000, 902_000, false));
        assert_eq!(index(away).state(0, 0, s, t, no).0, State::Empty);
        // flanks on different sequences or strands, or one flank: one; no alignment: none
        let mut two = index(vec![al(5000, 10_000, 105_000, 110_000, false)]);
        two.add(0, 0, Al { tseq: 1, ..al(12_000, 17_000, 110_000, 115_000, false) });
        two.sort();
        assert_eq!(two.state(0, 0, s, t, no).0, State::One);
        assert_eq!(index(vec![al(12_000, 17_000, 110_000, 115_000, true)]).state(0, 0, s, t, no).0, State::One);
        assert_eq!(index(vec![]).state(0, 0, s, t, no).0, State::None);
        // anchors too short (under 500 aligned bases outside the site) don't count
        assert_eq!(index(vec![al(9600, 10_000, 109_600, 110_000, false), al(12_000, 17_000, 110_000, 115_000, false)]).state(0, 0, s, t, no).0, State::One);
        // 800 bases of other DNA between the flanks: room for under half the site, so empty,
        // unless they hold some of it (unclear); 1000 or more: diverged
        let other = |b: u64| index(vec![al(5000, 10_000, 105_000, 110_000, false), al(12_000, 17_000, 110_000 + b, 115_000 + b, false)]);
        assert_eq!(other(800).state(0, 0, s, t, no).0, State::Empty);
        let asked = std::cell::Cell::new(None);
        let held = |tseq: usize, lo: u64, hi: u64| {
            asked.set(Some((tseq, lo, hi)));
            true
        };
        assert_eq!(other(800).state(0, 0, s, t, held).0, State::Unclear);
        assert_eq!(asked.get(), Some((0, 110_000, 110_800)));
        assert_eq!(other(999).state(0, 0, s, t, no).0, State::Empty);
        assert_eq!(other(1000).state(0, 0, s, t, no).0, State::Diverged);
        // a short site keeps JOIN plus a tenth: 120 bases for 200
        let short = |b: u64| index(vec![al(5000, 10_000, 105_000, 110_000, false), al(10_200, 15_000, 110_000 + b, 114_800 + b, false)]);
        assert_eq!(short(120).state(0, 0, s, s + 200, no).0, State::Empty);
        assert_eq!(short(121).state(0, 0, s, s + 200, no).0, State::Diverged);
    }

    #[test]
    fn shared_kmers_find_an_unaligned_copy() {
        let mut rng = crate::simulate::Rng::new(3);
        let mut random = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect() };
        let insert = random(2000);
        // 400 bases of it with one base in ten changed, at random
        let mut copy: Vec<u8> = insert[300..700].to_vec();
        let mut flip = crate::simulate::Rng::new(4);
        for c in copy.iter_mut() {
            if flip.unit() < 0.1 {
                *c = if *c == b'A' { b'C' } else { b'A' };
            }
        }
        let rc = |v: &[u8]| -> Vec<u8> { v.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect() };
        let other = random(3000);
        let comp = |seqs: Vec<Vec<u8>>, circular: bool| {
            let n = seqs.len();
            let g = Genome::from_seqs(seqs.iter().enumerate().map(|(i, v)| (format!("s{i}").into_bytes(), v.as_slice())));
            Compartment::new("nuclear", g, vec![circular; n], vec![crate::compartment::Source::Default; n])
        };
        let a = comp(vec![[random(500), insert.clone(), random(500)].concat()], false);
        // the relative: other DNA, the copy, its reverse, soft-masked, then 24 and 25 bases of the insert
        let b = comp(vec![[other.clone(), copy.clone(), rc(&copy), copy.to_ascii_lowercase(), insert[1000..1024].to_vec(), insert[1000..1025].to_vec()].concat()], false);
        assert!(!shares(&a, 0, 500, 2500, &b, 0, 0, 3000));
        assert!(shares(&a, 0, 500, 2500, &b, 0, 2900, 3400));
        assert!(shares(&a, 0, 500, 2500, &b, 0, 3400, 3800));
        assert!(shares(&a, 0, 500, 2500, &b, 0, 3800, 4200));
        // too little of it: 9 distinct 16-mers is not enough, 10 is
        assert!(!shares(&a, 0, 500, 2500, &b, 0, 4200, 4224));
        assert!(shares(&a, 0, 500, 2500, &b, 0, 4224, 4249));
        // N breaks k-mers
        let nn: Vec<u8> = copy.iter().enumerate().map(|(i, &c)| if i % 12 == 0 { b'N' } else { c }).collect();
        assert!(!shares(&a, 0, 500, 2500, &comp(vec![nn], false), 0, 0, 400));
        // reading round a circular sequence's origin, and stopping at a linear one's end
        let ring = comp(vec![b"ACGTTTGCA".to_vec()], true);
        let mut v = Vec::new();
        read(&ring, 0, 7, 12, &mut v);
        assert_eq!(v, b"CAACG");
        v.clear();
        read(&ring, 0, 9, 40, &mut v);
        assert_eq!(v, b"ACGTTTGCA");
        let line = comp(vec![b"ACGTTTGCA".to_vec()], false);
        v.clear();
        read(&line, 0, 7, 12, &mut v);
        assert_eq!(v, b"CA");
        // the k-mers of a sequence and its reverse complement are the same
        let x: HashSet<u32> = kmers(&insert).collect();
        assert_eq!(x, kmers(&rc(&insert)).collect::<HashSet<u32>>());
        assert_eq!(kmers(&insert).count(), insert.len() - K + 1);
    }

    #[test]
    fn calls_and_relatives() {
        assert_eq!(Call::of(State::Empty, State::Filled), Call::ToHost);
        assert_eq!(Call::of(State::Filled, State::Empty), Call::ToOther);
        assert_eq!(Call::of(State::Filled, State::Filled), Call::Older);
        assert_eq!(Call::of(State::Empty, State::Empty), Call::None);
        assert_eq!(Call::of(State::Diverged, State::Filled), Call::None);
        let r = Relative::parse("/data/GCA_954870605.1.fa.gz=20").unwrap();
        assert_eq!((r.name.as_str(), r.split_mya), ("GCA_954870605.1", Some(20.0)));
        assert_eq!(Relative::parse("maple.fasta").unwrap().split_mya, None);
        assert!(Relative::parse("maple.fa=soon").is_err());
        assert!(Relative::parse("maple.fa=-3").is_err());
    }

    #[test]
    fn the_split_is_where_half_the_sites_are_empty() {
        // events below divergence 0.05 empty, above filled, with a little noise
        let mut rng = crate::simulate::Rng::new(9);
        let data: Vec<(f64, bool)> = (0..2000)
            .map(|_| {
                let k = (0.002f64.ln() + rng.unit() * (0.4f64.ln() - 0.002f64.ln())).exp();
                let p = 1.0 / (1.0 + (8.0 * (k.ln() - 0.05f64.ln())).exp());
                (k.ln(), rng.unit() < p)
            })
            .collect();
        let k = half(&data).unwrap();
        assert!((k - 0.05).abs() < 0.005, "{k}");
        // rising instead of falling, too few, or one class: none
        let up: Vec<(f64, bool)> = data.iter().map(|&(x, y)| (x, !y)).collect();
        assert_eq!(half(&up), None);
        assert_eq!(half(&data[..10]), None);
        assert_eq!(half(&data.iter().map(|&(x, _)| (x, true)).collect::<Vec<_>>()), None);
        // the fit with its interval; none with too few empty sites, however many filled
        let st = fit(&data).unwrap();
        assert!(st.low.unwrap() < st.at && st.at < st.high.unwrap() && (st.at - k).abs() < 1e-12 && st.events == data.len(), "{st:?}");
        let mut few: Vec<(f64, bool)> = data.iter().filter(|d| !d.1).copied().collect();
        few.extend(data.iter().filter(|d| d.1).take(SPLIT_MIN - 1));
        assert!(half(&few).is_some() && fit(&few).is_none());
        few.extend(data.iter().filter(|d| d.1).skip(SPLIT_MIN - 1).take(1));
        assert!(fit(&few).is_some());
        // events only up to below the split: it lies past the oldest event, so none
        let younger: Vec<(f64, bool)> = data.iter().filter(|d| d.0 < 0.045f64.ln()).copied().collect();
        assert!(half(&younger).is_some_and(|k| k > 0.045) && fit(&younger).is_none(), "{:?}", half(&younger));
        // green-veined against small white: 29 empty, 6 filled, the split near the oldest event,
        // and its interval's upper end past it: open
        let empty = [
            0.0013, 0.0028, 0.0237, 0.0389, 0.0404, 0.0423, 0.0448, 0.0487, 0.0509, 0.0698, 0.0802, 0.0808, 0.0812, 0.0839, 0.0856, 0.0935, 0.0999, 0.1073,
            0.1136, 0.1270, 0.1429, 0.1463, 0.1585, 0.1703, 0.1788, 0.1795, 0.1850, 0.2090, 0.2216,
        ];
        let filled = [0.0985, 0.1001, 0.1532, 0.1585, 0.1615, 0.3138];
        let pieris: Vec<(f64, bool)> = empty.iter().map(|&k: &f64| (k.ln(), true)).chain(filled.iter().map(|&k: &f64| (k.ln(), false))).collect();
        let st = fit(&pieris).unwrap();
        assert!((st.at - 0.2625).abs() < 1e-3 && st.low.is_some_and(|l| (0.15..0.17).contains(&l)) && st.high.is_none(), "{st:?}");
    }
}
