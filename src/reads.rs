//! Read evidence without mapping: do the reads hold each event's joins?
//!
//! Where an inserted stretch meets its host's flank, the k-mers that cross
//! the join occur only in reads from that place. Their count in the reads is
//! the nuclear depth over both haplotypes for an insert on both, half that
//! for an insert on one, and nothing for a join the assembly made that no
//! molecule has (a misassembly, or an organelle read or contig taken into a
//! nuclear scaffold). mmom counts them in a k-mer table of the reads
//! ([`Source::Table`], FastK's or mmkt's `.ktab`; ToL keeps a HiFi k31 table
//! for every species) or straight from the reads ([`Source::Reads`]: only
//! the k-mers needed are counted, with mmkt's
//! [`Counter::count_set`](mmkt::Counter::count_set)). No read is mapped.
//!
//! An event is tested where its DNA went in, on its recipient's side: the
//! event's two ends on the host sequence, or each piece's two ends in the
//! other compartment; with no recipient (unresolved, homology), on both
//! sides. At each end ([`Junction`]):
//!
//! - the breakpoint is where the two copies stop matching: the alignment's
//!   end, moved on while the bases past it go on matching (+1 a match, -2 a
//!   mismatch, the best score, at most [`EXTEND`] bases; [`Junction::moved`]);
//! - the k - 1 k-mers that cross it are counted in the reads, and so are
//!   [`SIDE`] k-mers on each side beyond a margin of [`MARGIN`] bases (the
//!   flank's and the insert's median count), and the crossing and flank
//!   k-mers' copies in the assembly, by compartment: a copy in another
//!   compartment adds that compartment's depth to what the reads should hold
//!   ([`Junction::elsewhere`]; a plastid's join inside a NUPT is counted with
//!   the nucleus's reads too), and the call is made on what is left;
//! - the step in the counts nearest the breakpoint, where they change at least
//!   two-fold, is given as a check ([`Junction::step`]): a young insert,
//!   counted with its organelle's reads, steps up right at the join.
//!
//! The nuclear depth over both haplotypes comes from the peaks of the reads'
//! k-mer histogram (the table's `.hist`, [`depth_of`]: mmkt's depth of one
//! copy, times the multiple of it that is the genome's own), else from the
//! counts of a sample of the assembly's single-copy nuclear k-mers, which
//! peak in the same places; an organelle's depth is the median count of its
//! k-mers. [`Call`] then says what one end's counts mean, and [`Support`] what
//! an event's ends say together. The reads' evidence is kept apart from the
//! direction: it says whether a join is real and on how many haplotypes, not
//! which way the DNA went.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::prelude::*;

use crate::{Compartments, Error, Event, Match, Result};

/// Bases next to the breakpoint that no side k-mer touches.
pub const MARGIN: usize = 20;
/// K-mers in each side's window (the flank's, the insert's).
pub const SIDE: usize = 100;
/// The breakpoint moves at most this far past an alignment's end.
pub const EXTEND: u64 = 50;
/// Nuclear k-mers sampled for the depth when there is no histogram.
pub const SAMPLE: usize = 200_000;
/// One k-mer every this many bases of an organelle, for its depth.
const ORGANELLE_STEP: u64 = 50;

/// Where the read k-mers come from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Source {
    /// A k-mer table of the reads, FastK's or mmkt's (`NAME.ktab`, with its
    /// histogram `NAME.hist` beside it if there is one).
    Table(PathBuf),
    /// The reads: FASTA, FASTQ, SAM, BAM or CRAM, plain or compressed. Only
    /// the k-mers needed are counted.
    Reads(Vec<PathBuf>),
}

/// The reads to test the events' joins with.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Reads {
    /// The table or the reads.
    pub source: Source,
    /// The k-mer length for [`Source::Reads`] (a table has its own).
    pub k: usize,
    /// The nuclear depth over both haplotypes, if known; else it is found.
    pub depth: Option<f64>,
}

impl Reads {
    /// A k-mer table of the reads.
    pub fn table(path: impl Into<PathBuf>) -> Reads {
        Reads { source: Source::Table(path.into()), k: 31, depth: None }
    }

    /// Read files, counted at k = 31.
    pub fn files<P: Into<PathBuf>>(paths: impl IntoIterator<Item = P>) -> Reads {
        Reads { source: Source::Reads(paths.into_iter().map(Into::into).collect()), k: 31, depth: None }
    }

    /// The files read: the table (its `.ktab`), or the reads.
    pub fn paths(&self) -> Vec<PathBuf> {
        match &self.source {
            Source::Table(p) => vec![ktab(p)],
            Source::Reads(v) => v.clone(),
        }
    }
}

/// The table's `.ktab` file, whether its name was given with the extension or without.
fn ktab(p: &Path) -> PathBuf {
    if p.extension().is_some_and(|e| e == "ktab") { p.to_path_buf() } else { p.with_extension("ktab") }
}

/// Which side of an event a junction is on.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum On {
    /// The host sequence: the event's ends.
    Host,
    /// The other compartment: a piece's ends there.
    Other,
}

impl On {
    /// The name in `junctions.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            On::Host => "host",
            On::Other => "other",
        }
    }
}

/// Which end of a stretch.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum End {
    /// The start: the flank lies before it.
    Left,
    /// The end: the flank lies after it.
    Right,
}

impl End {
    /// The name in `junctions.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            End::Left => "left",
            End::Right => "right",
        }
    }
}

/// What one junction's counts say.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Call {
    /// In the nucleus, on both haplotypes: the crossing k-mers as deep as the
    /// flank, which is at the depth of both.
    Both,
    /// In the nucleus, the insert on one haplotype: the crossing k-mers about
    /// half as deep as the flank (at most 0.65 of it).
    OneInsert,
    /// In the nucleus, the whole region on one haplotype: flank and crossing
    /// k-mers alike at about half the depth of both.
    OneRegion,
    /// Repeated: the compartment holds the crossing k-mers N times and the
    /// reads as often (at least 0.75 × what the N copies and any elsewhere
    /// should give), or copies elsewhere would give over twice this
    /// compartment's count and the reads hold them all, or the reads more than
    /// 1.5 times the depth, or as many as a table counts (32,767).
    Repeated,
    /// More copies in the assembly than in the reads: crossing k-mers N times
    /// in the nucleus (or mostly in another compartment), under 0.75 × what
    /// they should give in the reads (a possible false duplication, as Merqury
    /// judges them; a duplication on the assembled haplotype alone looks the
    /// same). Not for N copies in an organelle, whose assembly may hold one
    /// molecule's isoforms.
    ExcessCopies,
    /// In an organelle, as deep as the organelle: every copy of it has the join.
    AllCopies,
    /// In an organelle, under 0.75 of its depth: some copies have the join (an
    /// isoform, heteroplasmy, or nuclear DNA taken into the organelle's assembly).
    SomeCopies,
    /// Between one haplotype and both (0.65-0.75 of the flank).
    Unclear,
    /// Present, under a quarter of the depth.
    Low,
    /// A quarter or more of the crossing k-mers absent from the reads: no
    /// molecule has this join.
    Unsupported,
    /// No join to test: the stretch reaches a sequence's end or a run of N.
    NoJoin,
}

impl Call {
    /// The name in `junctions.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            Call::Both => "both",
            Call::OneInsert => "one_insert",
            Call::OneRegion => "one_region",
            Call::Repeated => "repeated",
            Call::ExcessCopies => "excess_copies",
            Call::AllCopies => "all_copies",
            Call::SomeCopies => "some_copies",
            Call::Unclear => "unclear",
            Call::Low => "low",
            Call::Unsupported => "unsupported",
            Call::NoJoin => "no_join",
        }
    }

    /// Every call, in table order.
    pub const ALL: [Call; 11] = [
        Call::Both,
        Call::OneInsert,
        Call::OneRegion,
        Call::Repeated,
        Call::ExcessCopies,
        Call::AllCopies,
        Call::SomeCopies,
        Call::Unclear,
        Call::Low,
        Call::Unsupported,
        Call::NoJoin,
    ];
}

/// What an event's junctions say together.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Support {
    /// Every nuclear junction on both haplotypes.
    BothHaplotypes,
    /// Every nuclear junction on one haplotype (the insert's, or its region's).
    OneHaplotype,
    /// Every nuclear junction repeated, as the assembly has it.
    Repeated,
    /// A junction has more copies in the assembly than in the reads.
    ExcessCopies,
    /// Organelle junctions only, each in every copy of the organelle.
    AllCopies,
    /// An organelle junction in some copies only.
    SomeCopies,
    /// The junctions disagree (one end on both haplotypes, the other on one,
    /// or unclear).
    Mixed,
    /// A junction present at under a quarter of the depth.
    Low,
    /// A junction no read holds: the event is not in the reads as assembled.
    Unsupported,
    /// No junction could be tested.
    Untested,
}

impl Support {
    /// The name in `junctions.tsv` and `reads.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            Support::BothHaplotypes => "both_haplotypes",
            Support::OneHaplotype => "one_haplotype",
            Support::Repeated => "repeated",
            Support::ExcessCopies => "excess_copies",
            Support::AllCopies => "all_copies",
            Support::SomeCopies => "some_copies",
            Support::Mixed => "mixed",
            Support::Low => "low",
            Support::Unsupported => "unsupported",
            Support::Untested => "untested",
        }
    }

    /// Every value, in table order.
    pub const ALL: [Support; 10] = [
        Support::BothHaplotypes,
        Support::OneHaplotype,
        Support::Repeated,
        Support::ExcessCopies,
        Support::AllCopies,
        Support::SomeCopies,
        Support::Mixed,
        Support::Low,
        Support::Unsupported,
        Support::Untested,
    ];

    /// What the calls of one event's junctions say together, as (nuclear
    /// junction?, call). Any unsupported junction makes the event
    /// unsupported, then any with excess copies; an organelle junction in
    /// some copies only marks the event so; otherwise the nuclear junctions
    /// give the haplotypes (all alike, or mixed), and with none the
    /// organelle's.
    pub fn of(calls: &[(bool, Call)]) -> Support {
        let tested: Vec<(bool, Call)> = calls.iter().copied().filter(|c| c.1 != Call::NoJoin).collect();
        let any = |c: Call| tested.iter().any(|x| x.1 == c);
        if tested.is_empty() {
            return Support::Untested;
        }
        if any(Call::Unsupported) {
            return Support::Unsupported;
        }
        if any(Call::ExcessCopies) {
            return Support::ExcessCopies;
        }
        if any(Call::SomeCopies) {
            return Support::SomeCopies;
        }
        if any(Call::Low) {
            return Support::Low;
        }
        let nuclear: Vec<Call> = tested.iter().filter(|x| x.0).map(|x| x.1).collect();
        if nuclear.is_empty() {
            return if tested.iter().all(|x| matches!(x.1, Call::AllCopies | Call::Repeated)) { Support::AllCopies } else { Support::Mixed };
        }
        if nuclear.iter().all(|&c| c == Call::Both) {
            Support::BothHaplotypes
        } else if nuclear.iter().all(|&c| matches!(c, Call::OneInsert | Call::OneRegion)) {
            Support::OneHaplotype
        } else if nuclear.iter().all(|&c| c == Call::Repeated) {
            Support::Repeated
        } else {
            Support::Mixed
        }
    }
}

/// One end of a stretch an event joined to its host, and what the reads say of it.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Junction {
    /// The event (index into the events).
    pub event: usize,
    /// The host side or the other.
    pub on: On,
    /// The compartment.
    pub comp: usize,
    /// The sequence.
    pub seq: usize,
    /// Which end.
    pub end: End,
    /// The breakpoint: the join lies between base `at - 1` and base `at`
    /// (modulo the length on a circular sequence).
    pub at: u64,
    /// Bases the breakpoint moved past the alignment's end, where the two
    /// copies go on matching.
    pub moved: u64,
    /// The median read count of the flank's k-mers.
    pub flank: Option<f64>,
    /// The median read count of the crossing k-mers.
    pub cross: Option<f64>,
    /// Crossing k-mers counted (k - 1, less any touching another letter than a/c/g/t).
    pub crossing: usize,
    /// Of them, absent from the reads.
    pub missing: usize,
    /// The median read count of the insert's k-mers (none for an insert
    /// shorter than k plus the margin).
    pub insert: Option<f64>,
    /// The median copies of the crossing k-mers in this compartment.
    pub copies: Option<f64>,
    /// The median read count the crossing k-mers' copies in other
    /// compartments should give, each at its compartment's depth (0 with
    /// none).
    pub elsewhere: Option<f64>,
    /// Where the counts step at least two-fold, nearest the breakpoint, in
    /// bases from it (positive: past it, into the insert at a left end, the
    /// flank at a right end).
    pub step: Option<i64>,
    /// The depth the call is made against: the nucleus's over both
    /// haplotypes, or the organelle's.
    pub depth: f64,
    /// What the counts say.
    pub call: Call,
}

/// The nuclear depth over both haplotypes, and where it came from.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Depth {
    /// Read k-mer count of single-copy nuclear sequence on both haplotypes.
    pub both: f64,
    /// `histogram` (the table's), `sample` (single-copy assembly k-mers),
    /// `sample, histogram unclear` (the same, the table's histogram set aside
    /// by [`histogram_depth`]) or `given`.
    pub from: &'static str,
    /// The peaks found, as (count, height relative to the highest).
    pub peaks: Vec<(u32, f64)>,
}

/// What the reads say of a run's events.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Evidence {
    /// The reads.
    pub reads: Reads,
    /// The k-mer length.
    pub k: usize,
    /// The nuclear depth.
    pub depth: Depth,
    /// Each organelle's depth (median read count of its k-mers), by
    /// compartment; `None` for the nucleus.
    pub organelle_depth: Vec<Option<f64>>,
    /// Every junction tested, by event, side and place.
    pub junctions: Vec<Junction>,
    /// Per event, what its junctions say together.
    pub support: Vec<Support>,
    /// Seconds taken (not in the tables, which stay the same run to run).
    pub seconds: f64,
}

/// A stretch whose two ends are tested: (compartment, sequence, start, end;
/// the end past the length on a circular sequence when it runs over the
/// origin), with the alignment whose ends they are.
struct Stretch {
    on: On,
    comp: usize,
    seq: usize,
    /// The alignments reaching each end: (at the start, at the end).
    ends: (usize, usize),
    start: u64,
    end: u64,
}

/// The stretches of event `e` to test: on its recipient's side, or both with none.
fn stretches(matches: &[Match], e: &Event) -> Vec<Stretch> {
    let host = match e.direction.recipient {
        Some(r) => r == e.host,
        None => true,
    };
    let other = match e.direction.recipient {
        Some(r) => r != e.host,
        None => true,
    };
    let mut v = Vec::new();
    if host {
        let all: Vec<usize> = e.pieces.iter().copied().chain(e.alts.iter().map(|a| a.0)).collect();
        let first = all.iter().copied().min_by_key(|&i| (matches[i].b.start, i)).expect("an event has pieces");
        let last = all.iter().copied().max_by_key(|&i| (matches[i].b.end, std::cmp::Reverse(i))).expect("an event has pieces");
        v.push(Stretch { on: On::Host, comp: e.host, seq: e.seq, ends: (first, last), start: e.start, end: e.end });
    }
    if other {
        for &i in &e.pieces {
            let m = &matches[i];
            if e.direction.recipient.is_some_and(|r| r != m.a.comp) {
                continue;
            }
            v.push(Stretch { on: On::Other, comp: m.a.comp, seq: m.a.seq, ends: (i, i), start: m.a.start, end: m.a.end });
        }
    }
    v
}

/// The two-bit code of a letter, 4 for any other.
#[inline]
pub(crate) fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Bases `from..to` of a sequence as two-bit codes, 4 for another letter or
/// a place off a linear sequence's ends; a circular sequence wraps.
pub(crate) fn fetch(comps: &Compartments, comp: usize, seq: usize, from: i64, to: i64) -> Vec<u8> {
    let c = &comps.list[comp];
    fetch_seq(&c.genome, c.circular[seq], seq, from, to)
}

/// [`fetch`] from a genome's sequence, `circular` or not.
pub(crate) fn fetch_seq(genome: &mmat::Genome, circular: bool, seq: usize, from: i64, to: i64) -> Vec<u8> {
    let len = genome.seq_len(seq) as i64;
    let mut out = vec![4u8; (to - from).max(0) as usize];
    if len == 0 {
        return out;
    }
    let mut letters = Vec::new();
    let mut p = from;
    while p < to {
        let (q, n) = if circular {
            let q = p.rem_euclid(len);
            (q, (len - q).min(to - p))
        } else if p < 0 {
            p = 0.min(to);
            continue;
        } else if p >= len {
            break;
        } else {
            (p, (len - p).min(to - p))
        };
        letters.clear();
        genome.letters(seq, q as u64, (q + n) as u64, &mut letters);
        let o = (p - from) as usize;
        for (x, &b) in out[o..o + n as usize].iter_mut().zip(&letters) {
            *x = code(b);
        }
        p += n;
    }
    out
}

/// One base past an alignment's end on each side, and which way to go:
/// (compartment, sequence, first position, step) for the side the stretch
/// is on and for the other, and whether the other is read complemented.
type Track = (usize, usize, i64, i64);

/// How far past an alignment's end the two copies go on matching: +1 a
/// match, -2 anything else, the place of the best score, stopping 6 below it
/// or at [`EXTEND`] bases.
fn extend(comps: &Compartments, x: Track, y: Track, complement: bool) -> u64 {
    let get = |t: Track| {
        let n = EXTEND as i64;
        if t.3 > 0 {
            fetch(comps, t.0, t.1, t.2, t.2 + n)
        } else {
            let mut v = fetch(comps, t.0, t.1, t.2 - n + 1, t.2 + 1);
            v.reverse();
            v
        }
    };
    let (a, mut b) = (get(x), get(y));
    if complement {
        for c in &mut b {
            if *c < 4 {
                *c = 3 - *c;
            }
        }
    }
    let (mut score, mut best, mut at) = (0i64, 0i64, 0u64);
    for (i, (&p, &q)) in a.iter().zip(&b).enumerate() {
        score += if p < 4 && p == q { 1 } else { -2 };
        if score > best {
            (best, at) = (score, i as u64 + 1);
        }
        if score < best - 6 {
            break;
        }
    }
    at
}

/// The breakpoints of a stretch's two ends, moved on where the copies go on
/// matching: (start, moved), (end, moved).
fn breakpoints(comps: &Compartments, matches: &[Match], s: &Stretch) -> ((i64, u64), (i64, u64)) {
    let (ml, mr) = (&matches[s.ends.0], &matches[s.ends.1]);
    let left = |m: &Match| -> u64 {
        let (a, b) = (m.a, m.b);
        match (s.on, m.reverse) {
            (On::Host, false) => extend(comps, (b.comp, b.seq, b.start as i64 - 1, -1), (a.comp, a.seq, a.start as i64 - 1, -1), false),
            (On::Host, true) => extend(comps, (b.comp, b.seq, b.start as i64 - 1, -1), (a.comp, a.seq, a.end as i64, 1), true),
            (On::Other, false) => extend(comps, (a.comp, a.seq, a.start as i64 - 1, -1), (b.comp, b.seq, b.start as i64 - 1, -1), false),
            (On::Other, true) => extend(comps, (a.comp, a.seq, a.start as i64 - 1, -1), (b.comp, b.seq, b.end as i64, 1), true),
        }
    };
    let right = |m: &Match| -> u64 {
        let (a, b) = (m.a, m.b);
        match (s.on, m.reverse) {
            (On::Host, false) => extend(comps, (b.comp, b.seq, b.end as i64, 1), (a.comp, a.seq, a.end as i64, 1), false),
            (On::Host, true) => extend(comps, (b.comp, b.seq, b.end as i64, 1), (a.comp, a.seq, a.start as i64 - 1, -1), true),
            (On::Other, false) => extend(comps, (a.comp, a.seq, a.end as i64, 1), (b.comp, b.seq, b.end as i64, 1), false),
            (On::Other, true) => extend(comps, (a.comp, a.seq, a.end as i64, 1), (b.comp, b.seq, b.start as i64 - 1, -1), true),
        }
    };
    let (l, r) = (left(ml), right(mr));
    let len = comps.seq_len(s.comp, s.seq) as i64;
    let circular = comps.list[s.comp].circular[s.seq];
    // a linear sequence's ends bound the moves
    let l = if circular { l } else { l.min(s.start) };
    let r = if circular { r } else { r.min((len - s.end as i64).max(0) as u64) };
    ((s.start as i64 - l as i64, l), (s.end as i64 + r as i64, r))
}

/// One end to test: its junction (counts to come), its window of bases, and
/// the window's k-mer starts for the crossing k-mers, the flank and the insert.
struct Site {
    j: Junction,
    nuclear: bool,
    /// Two-bit codes, 4 for anything else.
    bases: Vec<u8>,
    /// The breakpoint's index in `bases`.
    b: usize,
    /// K-mer starts (indices into `bases`) of the flank and the insert.
    flank: std::ops::Range<usize>,
    insert: std::ops::Range<usize>,
}

/// The canonical code of the k-mer at `bases[s..s + k]`, if every base is a/c/g/t.
pub(crate) fn canonical_at(bases: &[u8], s: usize, k: usize) -> Option<u128> {
    let w = bases.get(s..s + k)?;
    let (mut f, mut r) = (0u128, 0u128);
    for (i, &c) in w.iter().enumerate() {
        if c > 3 {
            return None;
        }
        f = (f << 2) | c as u128;
        r |= ((3 - c) as u128) << (2 * i);
    }
    Some(f.min(r))
}

/// The sites of every event's ends, in event order.
fn sites(comps: &Compartments, matches: &[Match], events: &[Event], k: usize) -> Vec<Site> {
    let per: Vec<Vec<Site>> = events
        .par_iter()
        .enumerate()
        .map(|(n, e)| {
            let mut out = Vec::new();
            for s in stretches(matches, e) {
                let ((lp, lm), (rp, rm)) = breakpoints(comps, matches, &s);
                let nuclear = comps.list[s.comp].is_nuclear();
                for (end, p, moved) in [(End::Left, lp, lm), (End::Right, rp, rm)] {
                    let lo = p - (MARGIN + k + SIDE - 1) as i64;
                    let hi = p + (MARGIN + SIDE + k - 1) as i64;
                    let bases = fetch(comps, s.comp, s.seq, lo, hi);
                    let b = (p - lo) as usize;
                    let left = b - MARGIN - k - SIDE + 1..b - MARGIN - k + 1;
                    let right = b + MARGIN..b + MARGIN + SIDE;
                    // the insert's k-mers lie wholly within the stretch
                    let (flank, insert) = match end {
                        End::Left => {
                            let last = (rp - lo).max(0) as usize;
                            (left, right.start..right.end.min((last + 1).saturating_sub(k)).max(right.start))
                        }
                        End::Right => {
                            let first = (lp - lo).max(0) as usize;
                            (right, left.start.max(first).min(left.end)..left.end)
                        }
                    };
                    let len = comps.seq_len(s.comp, s.seq) as i64;
                    let at = if comps.list[s.comp].circular[s.seq] { p.rem_euclid(len.max(1)) } else { p } as u64;
                    let j = Junction {
                        event: n,
                        on: s.on,
                        comp: s.comp,
                        seq: s.seq,
                        end,
                        at,
                        moved,
                        flank: None,
                        cross: None,
                        crossing: 0,
                        missing: 0,
                        insert: None,
                        copies: None,
                        elsewhere: None,
                        step: None,
                        depth: 0.0,
                        call: Call::NoJoin,
                    };
                    out.push(Site { j, nuclear, bases, b, flank, insert });
                }
            }
            out
        })
        .collect();
    per.into_iter().flatten().collect()
}

/// How often each of `keys` (canonical codes, sorted, distinct) occurs in
/// each compartment of the assembly, both strands (a circular sequence's
/// k-mers over its origin too): key `i`'s count in compartment `c` at
/// `i * compartments + c`.
fn assembly_counts(comps: &Compartments, keys: &[u128], k: usize, threads: usize) -> Result<Vec<u32>> {
    let genomes: Vec<(&mmat::Genome, &[bool])> = comps.list.iter().map(|c| (&c.genome, &c.circular[..])).collect();
    genome_counts(&genomes, keys, k, threads)
}

/// Bases of a sequence handed to mmkt in one piece: longer ones are cut into
/// pieces overlapping by k - 1 bases, so each k-mer is in one.
const PIECE: u64 = 1 << 26;
/// Bases handed to mmkt at a time, held as letters beside the genome.
const BATCH: u64 = 1 << 28;

/// [`assembly_counts`] in any genomes, each with its sequences' circularity:
/// key `i`'s count in genome `g` at `i * genomes + g`. Counted by mmkt's
/// [`count_set_seqs`](mmkt::Counter::count_set_seqs) on each genome's
/// sequences, a batch of [`BATCH`] bases at a time, with the k-mers over a
/// circular sequence's origin as a piece of their own. A count stops at
/// [`mmkt::MAX_COUNT`] in each batch (a satellite's k-mers).
pub(crate) fn genome_counts(genomes: &[(&mmat::Genome, &[bool])], keys: &[u128], k: usize, threads: usize) -> Result<Vec<u32>> {
    genome_counts_in(genomes, keys, k, threads, PIECE, BATCH)
}

fn genome_counts_in(genomes: &[(&mmat::Genome, &[bool])], keys: &[u128], k: usize, threads: usize, piece: u64, batch: u64) -> Result<Vec<u32>> {
    let nc = genomes.len();
    let mut out = vec![0u32; keys.len() * nc];
    if keys.is_empty() {
        return Ok(out);
    }
    let list = mmkt::list::KmerList::from_kmers(k, keys.iter().map(|&x| (mmkt::Kmer::from_bits(x, k), 1u16)))
        .map_err(|e| Error::Invalid(format!("k-mers to count: {e}")))?;
    debug_assert!(list.iter().map(|(x, _)| x.bits()).eq(keys.iter().copied()));
    let counter = mmkt::Counter::new(k).map_err(|e| Error::Invalid(format!("k = {k}: {e}")))?.threads(threads);
    let count = |held: &mut Vec<Vec<u8>>, out: &mut [u32], c: usize| -> Result<()> {
        if held.is_empty() {
            return Ok(());
        }
        let counts = counter
            .count_set_seqs(mmkt::matrix::KmerSet::List(&list), held.iter())
            .map_err(|e| Error::Invalid(format!("counting the assembly's k-mers: {e}")))?;
        for (i, n) in counts.into_iter().enumerate() {
            out[i * nc + c] += n as u32;
        }
        held.clear();
        Ok(())
    };
    for (c, &(genome, circular)) in genomes.iter().enumerate() {
        let mut held: Vec<Vec<u8>> = Vec::new();
        let mut bases = 0u64;
        for (s, &circular) in circular.iter().enumerate().take(genome.len()) {
            let len = genome.seq_len(s);
            let mut p = 0;
            while p < len {
                let mut v = Vec::new();
                genome.letters(s, p, (p + piece + k as u64 - 1).min(len), &mut v);
                bases += v.len() as u64;
                held.push(v);
                p += piece;
                if bases >= batch {
                    count(&mut held, &mut out, c)?;
                    bases = 0;
                }
            }
            if circular && len > 0 {
                // the k-mers over the origin: the last k - 1 bases and the first k - 1
                let m = (k as u64 - 1).min(len);
                let mut v = Vec::new();
                genome.letters(s, len - m, len, &mut v);
                genome.letters(s, 0, m, &mut v);
                bases += v.len() as u64;
                held.push(v);
            }
            if bases >= batch {
                count(&mut held, &mut out, c)?;
                bases = 0;
            }
        }
        count(&mut held, &mut out, c)?;
    }
    Ok(out)
}

/// Least height of a peak, over the highest's, for its multiple of the depth
/// of one copy to count as the genome's own copies (a lower peak at a higher
/// multiple is its duplicated k-mers).
pub const ALL_COPIES: f64 = 0.25;

/// The depth over all of a genome's copies and the histogram's peaks, as
/// (count, height relative to the highest), from mmkt's
/// [`copy_depth`](mmkt::Histogram::copy_depth): the depth of one copy times
/// the highest multiple of it whose peak is at least [`ALL_COPIES`] as high
/// as the highest. In a heterozygous diploid that is the k-mers on both
/// haplotypes, at twice the heterozygous peak, whichever of the two is the
/// higher. `None` with no peak: when the peaks have merged into a slope, or
/// the error tail hides them.
pub fn depth_of(h: &mmkt::Histogram) -> Option<(f64, Vec<(u32, f64)>)> {
    h.copy_depth().map(|cd| summary(&cd))
}

fn summary(cd: &mmkt::peaks::CopyDepth) -> (f64, Vec<(u32, f64)>) {
    (cd.depth * cd.highest_multiple(ALL_COPIES) as f64, cd.peaks.iter().map(|(p, _)| (p.count, p.height)).collect())
}

/// A histogram's k-mer instances (count x k-mers) in all, and those above its
/// error valley (past the first count whose next is no lower).
fn instances(h: &mmkt::Histogram) -> (f64, f64) {
    let mut u = h.clone();
    u.set_unique(true);
    let n = |c: u32| u.get(c).max(0) as f64;
    let mut valley = u.low().max(1);
    while valley < u.high() && n(valley + 1) < n(valley) && n(valley + 1) > 0.0 {
        valley += 1;
    }
    let all: f64 = u.iter().map(|(c, x)| c as f64 * x.max(0) as f64).sum();
    let solid: f64 = u.iter().filter(|&(c, _)| c > valley).map(|(c, x)| c as f64 * x.max(0) as f64).sum();
    (all, solid)
}

/// Least share of a histogram's k-mer instances (count x k-mers) above its
/// error valley for its peaks to give the depth. Where the reads are too few
/// for the single-copy k-mers to stand clear of the errors, the counts fall
/// from 1 without a valley, and what lies past the first rise is repeats
/// (a 10.5 Gb fern at about 6-fold: 16% above; ToL genomes at 30 to 80-fold:
/// 88 to 98%).
pub const SOLID_SHARE: f64 = 0.5;

/// Furthest the depth from a histogram's peaks may lie from its k-mer
/// instances above the error valley over the nuclear assembly's length (as
/// a ratio either way). Repeats collapsed in the assembly and organelle
/// k-mers raise that ratio a little (to 1.15 in the pilot's genomes).
pub const SIZE_RATIO: f64 = 2.0;

/// The depth over all copies from a histogram ([`depth_of`]) and its peaks,
/// or why it gives none: fewer than [`SOLID_SHARE`] of its k-mer instances
/// lie above the error valley, it has no peak, or, with the nuclear
/// assembly's length `size`, none of the peaks lies within [`SIZE_RATIO`] of
/// the instances above the valley over it (the depth if within, else the
/// highest peak that is: its multiple of the depth of one copy, or its top
/// if on none).
pub fn histogram_depth(h: &mmkt::Histogram, size: Option<u64>) -> std::result::Result<(f64, Vec<(u32, f64)>), String> {
    let (all, solid) = instances(h);
    if all <= 0.0 || solid < SOLID_SHARE * all {
        return Err(format!("only {:.0}% of its k-mer instances lie above its error valley, so it has no clear peak", 100.0 * solid / all.max(1.0)));
    }
    let cd = h.copy_depth().ok_or_else(|| "it has no peak".to_string())?;
    let (d, p) = summary(&cd);
    let Some(size) = size.filter(|&s| s > 0) else {
        return Ok((d, p));
    };
    let expect = solid / size as f64;
    let near = |x: f64| x <= SIZE_RATIO * expect && x * SIZE_RATIO >= expect;
    if near(d) {
        return Ok((d, p));
    }
    let at = cd.peaks.iter().map(|(q, m)| (m.map_or(q.at, |m| cd.depth * m as f64), q.height));
    match at.filter(|x| near(x.0)).max_by(|a, b| a.1.total_cmp(&b.1)) {
        Some((x, _)) => Ok((x, p)),
        None => Err(format!("its peaks ({}) lie more than {SIZE_RATIO}-fold from its k-mers over the assembly's length ({expect:.1})", p.iter().map(|q| q.0.to_string()).collect::<Vec<_>>().join(", "))),
    }
}

/// A histogram of `k`-mers made in memory from (count, distinct k-mers)
/// pairs (counts of 0 left out), through mmkt's reader of FastK's `.hist`
/// layout: `k`, `low` (1), `high` (one past the highest count), the
/// instances of the two end entries, then the k-mers at each count.
pub(crate) fn histogram_of(k: usize, counts: impl IntoIterator<Item = (u32, i64)>) -> mmkt::Histogram {
    const HIGH: u32 = mmkt::MAX_COUNT as u32;
    let mut by: BTreeMap<u32, i64> = BTreeMap::new();
    for (c, n) in counts {
        if c > 0 && n > 0 {
            *by.entry(c.min(HIGH)).or_default() += n;
        }
    }
    let high = by.keys().next_back().map_or(2, |&c| (c + 1).clamp(2, HIGH));
    let n = |c: u32| by.get(&c).copied().unwrap_or(0);
    let mut buf = Vec::with_capacity(28 + 8 * high as usize);
    buf.extend_from_slice(&(k as i32).to_le_bytes());
    buf.extend_from_slice(&1i32.to_le_bytes());
    buf.extend_from_slice(&(high as i32).to_le_bytes());
    buf.extend_from_slice(&n(1).to_le_bytes());
    buf.extend_from_slice(&(by.range(high..).map(|(&c, &x)| c as i64 * x).sum::<i64>()).to_le_bytes());
    for c in 1..=high {
        buf.extend_from_slice(&n(c).to_le_bytes());
    }
    mmkt::Histogram::read_from(&mut buf.as_slice()).expect("a histogram in FastK's layout")
}

/// The median of some counts.
pub(crate) fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    Some(if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 })
}

/// What a junction's counts say (see [`Call`]). `depth` is the nucleus's over
/// both haplotypes for a nuclear junction, the organelle's for an organelle's;
/// `copies` the crossing k-mers' in the junction's compartment, and
/// `elsewhere` the count their copies in other compartments should give, of
/// the crossing k-mers and of the flank's.
pub fn call(nuclear: bool, cross: f64, flank: Option<f64>, copies: f64, elsewhere: [f64; 2], missing_most: bool, depth: f64) -> Call {
    if missing_most || cross <= 0.0 {
        return Call::Unsupported;
    }
    if cross >= mmkt::MAX_COUNT as f64 {
        // as many as a table counts (a satellite's): too many to say fewer
        return Call::Repeated;
    }
    let d = depth.max(1e-9);
    let own = copies.round().max(1.0) * d;
    let all = cross >= 0.75 * (own + elsewhere[0]);
    if (nuclear && copies >= 1.5) || elsewhere[0] > 2.0 * own {
        return if all { Call::Repeated } else { Call::ExcessCopies };
    }
    if copies >= 1.5 && all {
        return Call::Repeated;
    }
    // an organelle's copies in its assembly need not be copies in each
    // molecule (a sub-circle, an arrangement across a repeat, another contig
    // of the same DNA): short of them all, the join is judged on its own
    // what is left for this compartment's copy
    let cross = cross - elsewhere[0];
    let flank = flank.map(|f| f - elsewhere[1]);
    let r = cross / d;
    if !nuclear {
        // against the flank where it is the organelle's depth, else the depth
        let denom = flank.filter(|&f| (0.5..=2.0).contains(&(f / d))).unwrap_or(d);
        return if r > 1.5 && cross / denom > 1.5 {
            Call::Repeated
        } else if cross / denom >= 0.75 {
            Call::AllCopies
        } else {
            Call::SomeCopies
        };
    }
    if r < 0.25 {
        return Call::Low;
    }
    if r > 1.5 {
        return Call::Repeated;
    }
    let f = flank.unwrap_or(d) / d;
    if (0.25..=0.65).contains(&f) && flank.is_some_and(|fl| cross / fl >= 0.75) {
        return Call::OneRegion;
    }
    // against the flank where it is single-copy on both haplotypes: the same
    // reads cover both, so the ratio is far steadier than against the depth
    let denom = if (0.75..=1.5).contains(&f) { flank.unwrap_or(d) } else { d };
    let x = cross / denom;
    if x >= 0.75 {
        Call::Both
    } else if x <= 0.65 {
        Call::OneInsert
    } else {
        Call::Unclear
    }
}

/// Where the counts step at least two-fold nearest the breakpoint `b`, in
/// bases from it. For each k-mer start t, the mean of the 5 counts before it
/// against the 5 from it: a rise puts the join at t (the first k-mer past it
/// starts there), a fall at t + k - 1 (the last k-mer before it ends just
/// before). The largest step within 40 bases, or of those within a tenth of
/// it the nearest.
fn step(counts: &[Option<u32>], b: usize, k: usize) -> Option<i64> {
    const W: usize = 5;
    let mean = |r: std::ops::Range<usize>| -> Option<f64> {
        let v: Vec<f64> = counts.get(r)?.iter().filter_map(|c| c.map(|x| x as f64)).collect();
        (v.len() >= 3).then(|| v.iter().sum::<f64>() / v.len() as f64)
    };
    let lo = (b as i64 - 40 - k as i64 + 1).max(W as i64) as usize;
    let hi = (b + 40).min(counts.len().saturating_sub(W));
    let mut found: Vec<(f64, i64)> = Vec::new();
    for t in lo..=hi {
        let (Some(l), Some(r)) = (mean(t - W..t), mean(t..t + W)) else { continue };
        let ratio = l.max(r) / l.min(r).max(1.0);
        if ratio < 2.0 {
            continue;
        }
        let p = if r > l { t } else { t + k - 1 } as i64;
        let off = p - b as i64;
        if off.abs() <= 40 {
            found.push((ratio, off));
        }
    }
    let top = found.iter().map(|x| x.0).fold(0.0, f64::max);
    found.into_iter().filter(|x| x.0 * 1.1 >= top).min_by_key(|x| (x.1.abs(), x.1)).map(|x| x.1)
}

/// The k-mer counts for `keys` (sorted, distinct canonical codes) from the reads.
pub(crate) fn read_counts(reads: &Reads, table: Option<&mmkt::Table>, keys: &[u128], k: usize, threads: usize, pool: &rayon::ThreadPool) -> Result<Vec<u16>> {
    use mmkt::KmerCounts;
    match (&reads.source, table) {
        (Source::Table(_), Some(t)) => {
            let mut out = vec![0u16; keys.len()];
            pool.install(|| {
                keys.par_chunks(1 << 14).zip(out.par_chunks_mut(1 << 14)).for_each(|(x, o)| t.count_many(x, o));
            });
            Ok(out)
        }
        (Source::Reads(paths), _) => {
            let list = mmkt::list::KmerList::from_kmers(k, keys.iter().map(|&x| (mmkt::Kmer::from_bits(x, k), 1u16)))
                .map_err(|e| Error::Invalid(format!("k-mers to count: {e}")))?;
            let counter = mmkt::Counter::new(k).map_err(|e| Error::Invalid(format!("k = {k}: {e}")))?.threads(threads);
            let path = paths.first().cloned().unwrap_or_default();
            let counts = counter
                .count_set(mmkt::matrix::KmerSet::List(&list), paths)
                .map_err(|e| Error::Input { path, source: anyhow::Error::new(e) })?;
            debug_assert!(list.iter().map(|(x, _)| x.bits()).eq(keys.iter().copied()));
            Ok(counts)
        }
        (Source::Table(p), None) => Err(Error::Invalid(format!("{}: no table open", p.display()))),
    }
}

/// What the reads and the assembly hold of the k-mers of a window of bases
/// ([`gather_with`]): per k-mer start in the window, its count in the reads
/// and its copies in each compartment.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Profile {
    /// Per k-mer start: the count in the reads, `None` where the k-mer
    /// touches another letter than a/c/g/t.
    pub reads: Vec<Option<u32>>,
    /// Per k-mer start, its copies in each compartment, [`Profile::compartments`]
    /// to a k-mer (0 where `reads` is `None`).
    pub copies: Vec<u32>,
    /// Compartments per k-mer in `copies`.
    pub compartments: usize,
}

impl Profile {
    /// The copies of the k-mer starting at `i` in each compartment.
    pub fn copies_at(&self, i: usize) -> &[u32] {
        &self.copies[i * self.compartments..(i + 1) * self.compartments]
    }
}

/// A thread pool of `threads` (0: the default).
pub(crate) fn pool(threads: usize) -> Result<(usize, rayon::ThreadPool)> {
    let threads = if threads == 0 { mmat::default_threads() } else { threads };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| Error::Invalid(format!("can't start {threads} threads: {e}")))?;
    Ok((threads, pool))
}

/// The reads' table (and its histogram, if beside it), or none for read
/// files; and the k-mer length.
pub(crate) fn open(reads: &Reads) -> Result<(Option<mmkt::Table>, Option<mmkt::Histogram>, usize)> {
    let (table, hist) = match &reads.source {
        Source::Table(p) => {
            let path = ktab(p);
            let t = mmkt::Table::open(&path).map_err(|e| Error::Input { path: path.clone(), source: anyhow::Error::new(e) })?;
            let hpath = path.with_extension("hist");
            let h = if hpath.exists() {
                Some(mmkt::Histogram::open(&hpath).map_err(|e| Error::Input { path: hpath.clone(), source: anyhow::Error::new(e) })?)
            } else {
                None
            };
            (Some(t), h)
        }
        Source::Reads(paths) => {
            if paths.is_empty() {
                return Err(Error::Invalid("no read files given".into()));
            }
            (None, None)
        }
    };
    let k = table.as_ref().map_or(reads.k, |t| t.k());
    if !(mmkt::MIN_K..=mmkt::MAX_K.min(64)).contains(&k) {
        return Err(Error::Invalid(format!("k = {k}: mmom counts k-mers of {} to 64 bases", mmkt::MIN_K)));
    }
    Ok((table, hist, k))
}

/// The [`Profile`]s of some windows (made by `windows` for the reads' k-mer
/// length) against the reads and `genomes` (each with its sequences'
/// circularity; the profiles' copies are by genome), without an assembly's
/// events: for an organelle graph read without a nuclear assembly. Returns
/// the k-mer length, the nucleus's depth ([`Reads::depth`], else from the
/// table's histogram) and the profiles.
pub fn profiles(
    reads: &Reads,
    genomes: &[(&mmat::Genome, &[bool])],
    windows: &dyn Fn(usize) -> Vec<Vec<u8>>,
    threads: usize,
) -> Result<(usize, Depth, Vec<Profile>)> {
    let (threads, pool) = pool(threads)?;
    let (table, hist, k) = open(reads)?;
    let depth = if let Some(d) = reads.depth {
        Depth { both: d, from: "given", peaks: Vec::new() }
    } else if let Some(h) = &hist {
        let (both, p) = histogram_depth(h, None).map_err(|why| Error::Invalid(format!("the reads' k-mer histogram gives no depth: {why}; give the depth")))?;
        Depth { both, from: "histogram", peaks: p }
    } else {
        return Err(Error::Invalid("without a nuclear assembly the nuclear depth comes from the table's histogram: give a table with its .hist, or the depth".into()));
    };
    let windows = windows(k);
    let mut keys: Vec<u128> = windows.iter().flat_map(|w| (0..w.len().saturating_sub(k - 1)).filter_map(|i| canonical_at(w, i, k))).collect();
    pool.install(|| keys.par_sort_unstable());
    keys.dedup();
    let counts = read_counts(reads, table.as_ref(), &keys, k, threads, &pool)?;
    let copies = genome_counts(genomes, &keys, k, threads)?;
    let nc = genomes.len();
    let profiles = windows
        .iter()
        .map(|w| {
            let n = w.len().saturating_sub(k - 1);
            let mut p = Profile { reads: Vec::with_capacity(n), copies: vec![0; n * nc], compartments: nc };
            for i in 0..n {
                let x = canonical_at(w, i, k);
                let at = x.and_then(|x| keys.binary_search(&x).ok());
                p.reads.push(x.map(|_| at.map_or(0, |j| counts[j] as u32)));
                if let Some(j) = at {
                    p.copies[i * nc..(i + 1) * nc].copy_from_slice(&copies[j * nc..(j + 1) * nc]);
                }
            }
            p
        })
        .collect();
    Ok((k, depth, profiles))
}

/// The k-mer length the reads are counted at: the table's, else [`Reads::k`].
pub fn k_of(reads: &Reads) -> Result<usize> {
    open(reads).map(|x| x.2)
}

/// Tests every event's joins against the reads.
pub fn gather(comps: &Compartments, matches: &[Match], events: &[Event], reads: &Reads, threads: usize) -> Result<Evidence> {
    gather_with(comps, matches, events, reads, threads, &[]).map(|x| x.0)
}

/// [`gather`], and in the same pass over the reads the [`Profile`] of each of
/// `windows` (bases as two-bit codes, 4 for another letter): what the reads
/// and the assembly hold of their k-mers. The evidence is the same with
/// windows as without.
pub fn gather_with(comps: &Compartments, matches: &[Match], events: &[Event], reads: &Reads, threads: usize, windows: &[Vec<u8>]) -> Result<(Evidence, Vec<Profile>)> {
    let t0 = Instant::now();
    let (threads, pool) = pool(threads)?;
    let (table, hist, k) = open(reads)?;
    let mut sites = pool.install(|| sites(comps, matches, events, k));

    // the depth from the histogram, if it gives one
    let from_hist = match (&reads.depth, &hist) {
        (None, Some(h)) => Some(histogram_depth(h, Some(comps.nuclear().genome.total_len()))),
        _ => None,
    };
    if let Some(Err(why)) = &from_hist {
        eprintln!("mmom: the reads' k-mer histogram gives no depth: {why}; the depth comes from the assembly's single-copy k-mers");
    }

    // the depth samples: nuclear k-mers spread evenly (for the depth without a
    // histogram's, kept where single-copy in the assembly), and each organelle's
    let need_sample = reads.depth.is_none() && !matches!(from_hist, Some(Ok(_)));
    let mut nuclear_sample: Vec<u128> = Vec::new();
    if need_sample {
        let g = &comps.nuclear().genome;
        let total = g.total_len();
        let every = (total / SAMPLE as u64).max(1);
        let mut buf = Vec::new();
        for s in 0..g.len() {
            let len = g.seq_len(s);
            let mut p = (every / 2).min(len.saturating_sub(1));
            while p + k as u64 <= len {
                buf.clear();
                g.letters(s, p, p + k as u64, &mut buf);
                let codes: Vec<u8> = buf.iter().map(|&b| code(b)).collect();
                if let Some(x) = canonical_at(&codes, 0, k) {
                    nuclear_sample.push(x);
                }
                p += every;
            }
        }
    }
    let mut organelle_sample: Vec<Vec<u128>> = vec![Vec::new(); comps.list.len()];
    for (c, comp) in comps.list.iter().enumerate().filter(|(_, c)| !c.is_nuclear()) {
        for s in 0..comp.genome.len() {
            let len = comp.genome.seq_len(s) as i64;
            let codes = fetch(comps, c, s, 0, len + if comp.circular[s] { k as i64 - 1 } else { 0 });
            let mut p = 0usize;
            while p + k <= codes.len() {
                if let Some(x) = canonical_at(&codes, p, k) {
                    organelle_sample[c].push(x);
                }
                p += ORGANELLE_STEP as usize;
            }
        }
    }

    // every k-mer to count in the reads, and those to count in the assembly
    let mut keys: Vec<u128> = Vec::new();
    let mut asm_keys: Vec<u128> = nuclear_sample.clone();
    for s in &sites {
        for i in 0..s.bases.len().saturating_sub(k - 1) {
            if let Some(x) = canonical_at(&s.bases, i, k) {
                keys.push(x);
                if (i + k > s.b && i < s.b) || s.flank.contains(&i) {
                    asm_keys.push(x);
                }
            }
        }
    }
    for w in windows {
        for i in 0..w.len().saturating_sub(k - 1) {
            if let Some(x) = canonical_at(w, i, k) {
                keys.push(x);
                asm_keys.push(x);
            }
        }
    }
    keys.extend(&nuclear_sample);
    keys.extend(organelle_sample.iter().flatten());
    pool.install(|| keys.par_sort_unstable());
    keys.dedup();
    asm_keys.sort_unstable();
    asm_keys.dedup();
    let counts = read_counts(reads, table.as_ref(), &keys, k, threads, &pool)?;
    let nc = comps.list.len();
    let copies = assembly_counts(comps, &asm_keys, k, threads)?;
    let count_of = |x: u128| keys.binary_search(&x).ok().map(|i| counts[i] as u32);
    let copies_of = |x: u128| asm_keys.binary_search(&x).ok().map(|i| &copies[i * nc..(i + 1) * nc]);

    // the depths
    let depth = if let Some(d) = reads.depth {
        Depth { both: d, from: "given", peaks: Vec::new() }
    } else if let Some(Ok((both, p))) = from_hist {
        Depth { both, from: "histogram", peaks: p }
    } else {
        let mut by: HashMap<u32, i64> = HashMap::new();
        for &x in &nuclear_sample {
            if copies_of(x).is_some_and(|v| v.iter().sum::<u32>() == 1) {
                let c = count_of(x).unwrap_or(0);
                *by.entry(c).or_default() += 1;
            }
        }
        let (both, p) = depth_of(&histogram_of(k, by)).ok_or_else(|| Error::Invalid("the sampled nuclear k-mers' counts have no peak: give the depth".into()))?;
        // where the histogram had a say and was set aside, the table says so
        Depth { both, from: if from_hist.is_some() { "sample, histogram unclear" } else { "sample" }, peaks: p }
    };
    let organelle_depth: Vec<Option<f64>> = organelle_sample
        .iter()
        .enumerate()
        .map(|(c, v)| {
            if comps.list[c].is_nuclear() {
                return None;
            }
            let mut x: Vec<f64> = v.iter().map(|&y| count_of(y).unwrap_or(0) as f64).collect();
            median(&mut x)
        })
        .collect();

    // each compartment's depth, for what copies there give
    let depth_in: Vec<f64> = (0..nc).map(|c| if comps.list[c].is_nuclear() { depth.both } else { organelle_depth[c].unwrap_or(0.0) }).collect();
    // a k-mer's copies in compartment `c`, and the count its copies elsewhere should give
    let here_and_elsewhere = |x: u128, c: usize| -> (f64, f64) {
        let v = copies_of(x).expect("counted in the assembly");
        let other: f64 = v.iter().enumerate().filter(|&(o, _)| o != c).map(|(o, &n)| n as f64 * depth_in[o]).sum();
        (v[c] as f64, other)
    };

    // each site's counts and call
    pool.install(|| {
        sites.par_iter_mut().for_each(|s| {
            let n = s.bases.len().saturating_sub(k - 1);
            let prof: Vec<Option<u32>> = (0..n).map(|i| canonical_at(&s.bases, i, k).map(|x| count_of(x).unwrap_or(0))).collect();
            let take = |r: std::ops::Range<usize>| -> Vec<f64> { r.filter_map(|i| prof.get(i).copied().flatten()).map(|c| c as f64).collect() };
            let crossing: Vec<usize> = (s.b + 1 - k..s.b).filter(|&i| prof.get(i).copied().flatten().is_some()).collect();
            let j = &mut s.j;
            j.crossing = crossing.len();
            j.depth = if s.nuclear { depth.both } else { organelle_depth[j.comp].unwrap_or(0.0) };
            if crossing.len() * 2 < k - 1 {
                j.call = Call::NoJoin;
                return;
            }
            let mut cross: Vec<f64> = crossing.iter().map(|&i| prof[i].unwrap() as f64).collect();
            j.missing = cross.iter().filter(|&&c| c == 0.0).count();
            j.cross = median(&mut cross);
            j.flank = median(&mut take(s.flank.clone()));
            j.insert = median(&mut take(s.insert.clone()));
            let (mut cp, mut away): (Vec<f64>, Vec<f64>) = crossing.iter().map(|&i| here_and_elsewhere(canonical_at(&s.bases, i, k).expect("a k-mer"), j.comp)).unzip();
            j.copies = median(&mut cp);
            j.elsewhere = median(&mut away);
            let mut flank_away: Vec<f64> = s
                .flank
                .clone()
                .filter_map(|i| prof.get(i).copied().flatten().and(canonical_at(&s.bases, i, k)))
                .map(|x| here_and_elsewhere(x, j.comp).1)
                .collect();
            let flank_away = median(&mut flank_away).unwrap_or(0.0);
            j.step = step(&prof, s.b, k);
            // a real join misses none in a genome's reads (12,195 of 12,196 in
            // three pilot genomes); a quarter catches a false one with the
            // breakpoint placed up to 22 bases off it
            let missing_most = j.missing * 4 >= j.crossing;
            j.call = call(s.nuclear, j.cross.unwrap_or(0.0), j.flank, j.copies.unwrap_or(1.0), [j.elsewhere.unwrap_or(0.0), flank_away], missing_most, j.depth);
        })
    });
    let junctions: Vec<Junction> = sites.into_iter().map(|s| s.j).collect();
    let mut by_event: Vec<Vec<(bool, Call)>> = vec![Vec::new(); events.len()];
    for j in &junctions {
        by_event[j.event].push((comps.list[j.comp].is_nuclear(), j.call));
    }
    let support = by_event.iter().map(|v| Support::of(v)).collect();
    let profiles = windows
        .iter()
        .map(|w| {
            let n = w.len().saturating_sub(k - 1);
            let mut p = Profile { reads: Vec::with_capacity(n), copies: vec![0; n * nc], compartments: nc };
            for i in 0..n {
                let x = canonical_at(w, i, k);
                p.reads.push(x.map(|x| count_of(x).unwrap_or(0)));
                if let Some(v) = x.and_then(copies_of) {
                    p.copies[i * nc..(i + 1) * nc].copy_from_slice(v);
                }
            }
            p
        })
        .collect();
    let ev = Evidence { reads: reads.clone(), k, depth, organelle_depth, junctions, support, seconds: t0.elapsed().as_secs_f64() };
    Ok((ev, profiles))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_codes_are_mmkts() {
        let mut x = 0x1234_5678_9abc_def0_u64;
        for k in [5usize, 21, 31, 32, 33, 63] {
            for _ in 0..50 {
                let bases: Vec<u8> = (0..k)
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 7;
                        x ^= x << 17;
                        (x % 4) as u8
                    })
                    .collect();
                let letters: Vec<u8> = bases.iter().map(|&c| b"ACGT"[c as usize]).collect();
                let theirs = mmkt::Kmer::from_bytes(&letters).unwrap().canonical().bits();
                assert_eq!(canonical_at(&bases, 0, k), Some(theirs), "k {k}");
            }
        }
        assert_eq!(canonical_at(&[0, 1, 4, 2], 0, 4), None);
    }

    /// A histogram with Poisson-like peaks at `means`, of heights `heights`, over an error tail.
    fn hist(means: &[f64], heights: &[f64]) -> mmkt::Histogram {
        histogram_of(
            31,
            (1..2000u32).map(|c| {
                let x = c as f64;
                let err = 1e7 * (-x / 1.5).exp();
                let peaks: f64 = means.iter().zip(heights).map(|(&m, &h)| h * (-(x - m).powi(2) / (2.0 * m)).exp()).sum();
                (c, (err + peaks) as i64)
            }),
        )
    }

    /// Whether a depth is within half a count of `want`.
    fn about(got: Option<f64>, want: f64) -> bool {
        got.is_some_and(|d| (d - want).abs() <= 0.5)
    }

    #[test]
    fn a_histogram_made_in_memory_is_the_one_given() {
        let h = histogram_of(31, [(1, 10), (2, 4), (40, 7), (0, 5), (3, 0)]);
        assert_eq!((h.k(), h.low(), h.high()), (31, 1, 41));
        assert_eq!(h.iter().filter(|x| x.1 > 0).collect::<Vec<_>>(), [(1, 10), (2, 4), (40, 7)]);
        assert_eq!((h.distinct(), h.instances()), (21, 10 + 8 + 280));
    }

    #[test]
    fn depth_from_peaks_as_in_the_pilot_genomes() {
        let depth = |h: &mmkt::Histogram| depth_of(h).map(|x| x.0);
        // inbred Arabidopsis: one peak, at 78
        assert!(about(depth(&hist(&[78.0], &[1e6])), 78.0));
        // carrot, 1.5% heterozygous: 26 the highest, 52 about half as high: both haplotypes at 52
        let h = hist(&[26.0, 52.0], &[1e6, 5.3e5]);
        let p = depth_of(&h).unwrap().1;
        assert_eq!(p.iter().map(|x| x.0).collect::<Vec<_>>(), [26, 52], "{p:?}");
        assert!(about(depth(&h), 52.0), "{:?}", depth(&h));
        // Rhinanthus: 36 the highest, a small duplication peak at 70: 36
        assert!(about(depth(&hist(&[36.0, 70.0], &[1e6, 6.6e4])), 36.0));
        // sycamore: 16 and 31 nearly as high, duplications at 62: 31
        assert!(about(depth(&hist(&[16.0, 31.0, 62.0], &[1e6, 9.5e5, 8.6e4])), 31.0), "{:?}", depth(&hist(&[16.0, 31.0, 62.0], &[1e6, 9.5e5, 8.6e4])));
        // a tetraploid with a peak on every copy, the four-copy peak the highest: 4 x 20
        assert!(about(depth(&hist(&[20.0, 40.0, 60.0, 80.0], &[3e5, 3e5, 3e5, 1e6])), 80.0));
        // the errors alone: no peak
        assert_eq!(depth(&hist(&[], &[])), None);
    }

    /// The assembly length at which a histogram's k-mers above its error
    /// valley give `depth`.
    fn size_for(h: &mmkt::Histogram, depth: f64) -> u64 {
        (instances(h).1 / depth) as u64
    }

    #[test]
    fn a_histogram_without_a_clear_peak_gives_no_depth() {
        // the pilot genomes as before, with and without their assembly's length
        for (means, heights, d) in [(&[78.0][..], &[1e6][..], 78.0), (&[26.0, 52.0], &[1e6, 5.3e5], 52.0), (&[16.0, 31.0, 62.0], &[1e6, 9.5e5, 8.6e4], 31.0)] {
            let h = hist(means, heights);
            assert!(about(histogram_depth(&h, None).ok().map(|x| x.0), d));
            assert!(about(histogram_depth(&h, Some(size_for(&h, 1.15 * d))).ok().map(|x| x.0), d));
        }
        // a fern read at about 6-fold (Vandenboschia): the counts fall from 1
        // as errors and single-copy k-mers merge, and the first rise is a
        // repeat family's at 176, holding few of the k-mers
        // (its first 40 counts, in millions of k-mers, falling as the full counts
        // do, then a falling tail)
        let first = [
            5373, 2583, 1313, 643, 315, 166, 96, 62, 44, 33, 26, 21, 17, 15, 13, 11, 10, 8, 7, 7, 6, 5, 5, 5, 4, 4, 4, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2,
        ];
        let fern = histogram_of(
            31,
            (1..2000u32).map(|c| {
                let x = c as f64;
                let base = if c <= 40 { first[c as usize - 1] as f64 * 1e6 - 1e3 * x } else { 2e6 * (40.0 / x).powi(2) };
                (c, (base + 2e5 * (-(x - 176.0).powi(2) / 352.0).exp()) as i64)
            }),
        );
        let why = histogram_depth(&fern, None).unwrap_err();
        assert!(why.contains("error valley"), "{why}");
        // two peaks, the highest a quarter of the other's count and on no
        // multiple of it: the assembly's length picks the one its k-mers give
        let h = hist(&[19.0, 72.0], &[1e6, 7e5]);
        assert!(about(depth_of(&h).map(|x| x.0), 19.0));
        assert!(about(histogram_depth(&h, Some(size_for(&h, 75.0))).ok().map(|x| x.0), 72.0));
        assert!(about(histogram_depth(&h, Some(size_for(&h, 25.0))).ok().map(|x| x.0), 19.0));
        // no peak near what the k-mers over the assembly give
        let why = histogram_depth(&h, Some(size_for(&h, 300.0))).unwrap_err();
        assert!(why.contains("19, 72"), "{why}");
    }

    #[test]
    fn assembly_counts_are_each_k_mer_once_whatever_the_pieces() {
        // random sequences with lowercase and an N run, two circular (one shorter than k), and
        // a tandem repeat, counted in pieces of 50 bases and batches of 120 against a plain count
        let k = 11;
        let mut seed = 11u64;
        let mut rnd = |n: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) % n
        };
        let mut seq = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGTacgt"[rnd(8) as usize]).collect() };
        let mut a = seq(400);
        a[100..105].fill(b'N');
        let (b, c) = (seq(37), seq(5));
        let repeat = b"ACGTTGCAACG".repeat(30);
        let absent = seq(k);
        let g1 = mmat::Genome::from_seqs([("a", a.clone()), ("b", b.clone()), ("c", c.clone())]);
        let g2 = mmat::Genome::from_seqs([("r", repeat.clone())]);
        let genomes: [(&mmat::Genome, &[bool]); 2] = [(&g1, &[false, true, true]), (&g2, &[false])];
        let plain = |s: &[u8], circular: bool, out: &mut HashMap<u128, u32>| {
            let mut v: Vec<u8> = s.iter().map(|&x| code(x)).collect();
            if circular {
                v.extend(v[..(k - 1).min(s.len())].to_vec());
            }
            for i in 0..v.len().saturating_sub(k - 1) {
                if let Some(x) = canonical_at(&v, i, k) {
                    *out.entry(x).or_default() += 1;
                }
            }
        };
        let mut want: [HashMap<u128, u32>; 2] = Default::default();
        plain(&a, false, &mut want[0]);
        plain(&b, true, &mut want[0]);
        plain(&c, true, &mut want[0]);
        plain(&repeat, false, &mut want[1]);
        let mut keys: Vec<u128> = want.iter().flat_map(|m| m.keys().copied()).collect();
        let x = canonical_at(&absent.iter().map(|&x| code(x)).collect::<Vec<_>>(), 0, k).unwrap();
        if !want.iter().any(|m| m.contains_key(&x)) {
            keys.push(x);
        }
        keys.sort_unstable();
        keys.dedup();
        assert!(want[1].values().any(|&n| n >= 20), "the repeat's k-mers occur many times");
        let got = genome_counts_in(&genomes, &keys, k, 2, 50, 120).unwrap();
        for (i, x) in keys.iter().enumerate() {
            for g in 0..2 {
                assert_eq!(got[i * 2 + g], want[g].get(x).copied().unwrap_or(0), "key {i} in genome {g}");
            }
        }
        assert_eq!(genome_counts(&genomes, &keys, k, 1).unwrap(), got);
        assert_eq!(genome_counts(&genomes, &[], k, 1).unwrap(), Vec::<u32>::new());
    }

    #[test]
    fn calls_follow_the_counts() {
        let d = 40.0;
        assert_eq!(call(true, 0.0, Some(40.0), 1.0, [0.0, 0.0], true, d), Call::Unsupported);
        assert_eq!(call(true, 3.0, Some(40.0), 1.0, [0.0, 0.0], true, d), Call::Unsupported);
        assert_eq!(call(true, 39.0, Some(41.0), 1.0, [0.0, 0.0], false, d), Call::Both);
        // the flank deeper than average here: against the flank
        assert_eq!(call(true, 28.0, Some(56.0), 1.0, [0.0, 0.0], false, d), Call::OneInsert);
        assert_eq!(call(true, 21.0, Some(40.0), 1.0, [0.0, 0.0], false, d), Call::OneInsert);
        assert_eq!(call(true, 20.0, Some(19.0), 1.0, [0.0, 0.0], false, d), Call::OneRegion);
        assert_eq!(call(true, 28.0, Some(40.0), 1.0, [0.0, 0.0], false, d), Call::Unclear);
        assert_eq!(call(true, 6.0, Some(40.0), 1.0, [0.0, 0.0], false, d), Call::Low);
        assert_eq!(call(true, 120.0, Some(40.0), 1.0, [0.0, 0.0], false, d), Call::Repeated);
        // a satellite's: a table's counts stop at 32,767
        assert_eq!(call(true, 32767.0, Some(40.0), 1000.0, [0.0, 0.0], false, d), Call::Repeated);
        // two copies in the assembly: twice the depth in the reads, or not (Rhinanthus's pair: 1.4 times)
        assert_eq!(call(true, 80.0, Some(40.0), 2.0, [0.0, 0.0], false, d), Call::Repeated);
        assert_eq!(call(true, 57.0, Some(40.0), 2.0, [0.0, 0.0], false, d), Call::ExcessCopies);
        // an organelle at 3,000: a join in every copy, or at nuclear depth in a few
        assert_eq!(call(false, 2900.0, Some(3100.0), 1.0, [0.0, 0.0], false, 3000.0), Call::AllCopies);
        assert_eq!(call(false, 40.0, Some(3000.0), 1.0, [0.0, 0.0], false, 3000.0), Call::SomeCopies);
        assert_eq!(call(false, 0.0, Some(3000.0), 1.0, [0.0, 0.0], true, 3000.0), Call::Unsupported);
        // a plastid's join (at 231) inside a NUPT (60 more, crossing k-mers and flank alike)
        assert_eq!(call(false, 276.0, Some(282.5), 1.0, [0.0, 0.0], false, 231.0), Call::AllCopies);
        // two copies in an organelle's assembly: the plastid's inverted repeat, twice as deep, or
        // carrot's two mitochondrial circles holding the same DNA, as deep as the rest
        assert_eq!(call(false, 6000.0, Some(6100.0), 2.0, [0.0, 0.0], false, 3016.0), Call::Repeated);
        assert_eq!(call(false, 1210.0, Some(1215.0), 2.0, [0.0, 0.0], false, 1096.0), Call::AllCopies);
        assert_eq!(call(false, 300.0, Some(1215.0), 2.0, [0.0, 0.0], false, 1096.0), Call::SomeCopies);
        assert_eq!(call(false, 276.0, Some(282.5), 1.0, [60.0, 60.0], false, 231.0), Call::AllCopies);
        // in the organelle at nuclear depth, the rest the NUPT's
        assert_eq!(call(false, 100.0, Some(290.0), 1.0, [60.0, 60.0], false, 231.0), Call::SomeCopies);
        // a nuclear join in a NUMT whose crossing k-mers are also in a mitogenome at 3,000
        assert_eq!(call(true, 3030.0, Some(40.0), 1.0, [3000.0, 0.0], false, d), Call::Repeated);
        assert_eq!(call(true, 1500.0, Some(40.0), 1.0, [3000.0, 0.0], false, d), Call::ExcessCopies);
        // a nuclear join with a copy in a low-copy organelle (20): what is left is the nucleus's
        assert_eq!(call(true, 58.0, Some(40.0), 1.0, [20.0, 0.0], false, d), Call::Both);
        assert_eq!(call(true, 40.0, Some(40.0), 1.0, [20.0, 0.0], false, d), Call::OneInsert);
    }

    #[test]
    fn an_events_junctions_together() {
        use Call::*;
        assert_eq!(Support::of(&[(true, Both), (true, Both), (false, AllCopies)]), Support::BothHaplotypes);
        assert_eq!(Support::of(&[(true, OneInsert), (true, OneRegion)]), Support::OneHaplotype);
        assert_eq!(Support::of(&[(true, OneInsert), (true, Both)]), Support::Mixed);
        assert_eq!(Support::of(&[(true, Both), (true, Unsupported)]), Support::Unsupported);
        assert_eq!(Support::of(&[(true, Both), (true, NoJoin)]), Support::BothHaplotypes);
        assert_eq!(Support::of(&[(true, NoJoin)]), Support::Untested);
        assert_eq!(Support::of(&[(false, AllCopies), (false, Repeated)]), Support::AllCopies);
        assert_eq!(Support::of(&[(true, Both), (false, SomeCopies)]), Support::SomeCopies);
        assert_eq!(Support::of(&[(true, ExcessCopies), (true, Both)]), Support::ExcessCopies);
    }

    #[test]
    fn steps_are_found_where_the_counts_change() {
        let k = 31;
        // 30 at the flank, 3,000 from base 200 on: k-mers starting at 200 or later are the insert's
        let prof: Vec<Option<u32>> = (0..400).map(|i| Some(if i >= 200 { 3000 } else { 30 })).collect();
        assert_eq!(step(&prof, 200, k), Some(0));
        assert_eq!(step(&prof, 195, k), Some(5));
        // the insert before the join (a right end): its last k-mer starts at 169
        let fall: Vec<Option<u32>> = (0..400).map(|i| Some(if i + k <= 200 { 3000 } else { 30 })).collect();
        assert_eq!(step(&fall, 200, k), Some(0));
        // a false join: the crossing k-mers absent, both sides present
        let gap: Vec<Option<u32>> = (0..400).map(|i| Some(if i + k <= 200 || i >= 200 { 30 } else { 0 })).collect();
        assert_eq!(step(&gap, 203, k), Some(-3));
        let flat: Vec<Option<u32>> = vec![Some(30); 400];
        assert_eq!(step(&flat, 200, k), None);
    }
}
