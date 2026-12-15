//! Reads across a whole site: which haplotypes hold each insert.
//!
//! The k-mer evidence ([`crate::reads`]) counts the k-mers crossing each
//! join, which a repeat shared with other places, or a copy elsewhere,
//! clouds. A read that crosses the whole site, from one flank to the other,
//! says directly whether its molecule holds the insert. So for each tested
//! stretch (the ends [`crate::reads`] tests, the same breakpoints; once for
//! a stretch several events share):
//!
//! - **anchors**: one k-mer in [`EVERY`] (chosen by a hash of the k-mer, so the
//!   reads' k-mers are chosen alike) in the [`ANCHOR`] bases of flank on each
//!   side, at least [`GAP`] bases from the breakpoint (a moved breakpoint, or
//!   bases the insertion deleted or duplicated, lie between), kept where
//!   single-copy in the stretch's compartment and where copies in others
//!   would bring at most [`ELSEWHERE`] of its depth in reads (nuclear copies
//!   of a mitochondrial flank, read at the nuclear depth beside the
//!   mitochondrion's hundreds; never an organelle's copy of a nuclear flank).
//!   Those reads cross the stretch too, as the copy has it, and the call
//!   allows for them ([`Span::elsewhere`]);
//! - **recruit**: one pass over the reads (FASTA or FASTQ). A read crosses a site
//!   when it holds at least [`MIN_ANCHORS`] of its anchors on each side, the
//!   same way round. A read shorter at the site than the assembly (one
//!   without the insert) must reach past its anchors by as much as a read
//!   with the insert would need to, so that both are drawn alike from reads
//!   of every length; for each site the [`MAX_READS`] crossing reads with the
//!   lowest hashes of their names are placed, the same ones whatever the
//!   order the reads are read in;
//! - **place**: the read's bases between its anchors nearest the insert are
//!   compared ([`edit_distance`]) with the assembly's between the same
//!   anchors (`with` the insert) and with the insert cut out (`without`): the
//!   nearer, within [`SLACK`] bases and [`TOLERANCE`] of its length, or `other`
//!   (another allele, an arrangement neither has);
//! - **call** ([`call`]): the share of placed reads holding the insert, in
//!   the nucleus as haplotypes ([`crate::reads::haplotypes_of`], M of the P
//!   copies of the place), in an organelle as copies; `absent` where none
//!   does, whatever the others hold (a stretch can reach past the insert into
//!   sequence the reads have, so that reads without it are `other`).
//!
//! Fewer than [`MIN_READS`] placed is `too_long` where the reads' lengths
//! and the depth give fewer than that crossing the stretch even with it on
//! every copy ([`Span::expected`]), and `too_few` where they give more. No
//! read holding the insert where far fewer cross than expected
//! ([`UNSUPPORTED`]) is `unsupported`: no read holds the assembly here (a
//! stretch inside a larger one no molecule has, a misassembly), and those
//! crossing came from a copy elsewhere.
//!
//! A side's anchors must leave a read [`MIN_ANCHORS`] whatever one base of
//! it differs from the assembly ([`spared`]): anchors packed together beside a
//! repeat would be lost together from the reads of a haplotype differing
//! there, and the reads left would be those of the haplotype assembled. Where
//! a side holds too few single-copy anchors so within [`ANCHOR`] bases (a repeat beside the
//! stretch, an organelle's repeats such as the plastid's inverted repeat),
//! the stretch's anchors are looked for
//! again within [`FAR`] bases ([`Anchoring`]), on a circle not across its
//! origin farther than the first look (a sequence marked circular need not be
//! read across its origin) nor round onto itself: on each side, single-copy ones
//! where there are enough, reads then having to reach farther (fewer do, and
//! the expectation follows the anchors), or else ones up to [`MAX_COPIES`]
//! times in the compartment. A read crosses a site with repeated anchors
//! between the last left anchor before a right one, as across a walk. With
//! one side single-copy the site is one place still. With both sides
//! repeated a read crosses only at the site's length, or at its length
//! without the stretch, and the reads cross each copy of the site, the copies
//! being tested together: those holding the stretch as assembled, and those
//! without it, are counted from the k-mers across its breakpoints and across
//! the site without it ([`Span::copies`]), and the call weighs the share of
//! reads holding it against theirs ([`call`]). Paralogues too
//! diverged to share a k-mer across the site are crossed and placed all the
//! same (those placed as neither then count as lacking the stretch), so
//! wherever a side is repeated, one side single-copy too, the copies are
//! as many as the reads crossing bring reads for where that is more. A site
//! whose reads mostly hold neither arrangement is absent only where they are
//! its own (single-copy anchors on both sides, or its copies read together).
//!
//! An organelle graph's shared side paths (pieces with no k-mer of their
//! own, which k-mers cannot test) are tested in the same pass. Each walk
//! from a segment at the graph's depth through such a piece into another
//! ([`Graph::walks`]) is a site laid out as a stretch's, its middle the
//! repeat the piece switches across (or the piece's own bases). Its anchors
//! need only be once in its flanks, not in its middle, and at most
//! [`WALK_COPIES`] times in the assembled sequences with the low segments
//! masked ([`Graph::masked`]): the segments either side of a piece are
//! often repeats. A read crosses a walk only from one flank to the other at
//! the walk's length, or at its length without the middle, between the last
//! left anchor before a right one. The reads placed holding it, scaled to
//! those crossing and to the reads long enough to cross, give the depth of
//! the molecules holding it, against the organelle's ([`walk_call`]).

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::path::PathBuf;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use rayon::prelude::*;

use crate::graph::{Assessment, Graph, Walk};
use crate::reads::{self, On};
use crate::{Compartments, Error, Event, Match, Result};

/// Bases of flank on each side searched for anchors.
pub const ANCHOR: u64 = 1000;
/// Bases of flank on each side searched again where [`ANCHOR`]'s hold too
/// few anchors on a side ([`Anchoring`]).
pub const FAR: u64 = 5000;
/// Bases next to each breakpoint that no anchor touches.
pub const GAP: u64 = 50;
/// One k-mer in this many is an anchor (by its hash).
pub const EVERY: u64 = 8;
/// Anchors a read must hold on each side.
pub const MIN_ANCHORS: usize = 2;
/// Placed reads needed for a call.
pub const MIN_READS: usize = 5;
/// Reads placed per site, at most.
pub const MAX_READS: usize = 200;
/// Stretches longer than this are `too_long` without a look.
pub const MAX_INSERT: u64 = 100_000;
/// An anchor's copies in other compartments may bring at most this share of
/// its own compartment's depth (so at least two thirds of the reads crossing
/// a stretch are its own; the call allows for the rest, [`Span::elsewhere`]).
pub const ELSEWHERE: f64 = 0.5;
/// A read is placed as the nearer of the two within [`SLACK`] bases and
/// this share of its length (read errors, variants).
pub const TOLERANCE: f64 = 0.025;
/// A walk's anchor k-mer may be in its compartment's assembled sequences
/// (the low segments masked) at most this many times: repeats, and the
/// overlaps an assembler's contigs may write twice, are anchors too, since
/// a read crosses a walk only from one flank to the other at the walk's
/// length; past this, a simple repeat a read holds anywhere.
pub const WALK_COPIES: u32 = 8;
/// A stretch's anchor may be in its compartment this many times where a side
/// holds too few single-copy ones within [`FAR`] ([`Anchoring::Repeated`],
/// [`Anchoring::Copies`]); past this, a simple repeat a read holds anywhere.
pub const MAX_COPIES: u32 = 8;
/// Bases of [`TOLERANCE`]'s allowance whatever the length: the bases an
/// insertion deleted or duplicated at its site, which the site without the
/// insert has as it was (up to about 20).
pub const SLACK: u32 = 30;
/// No placed read holding the insert, with at least this many times
/// [`MIN_READS`] expected and fewer than [`THIN`] of them found crossing
/// (or fewer than [`MIN_READS`]), is `unsupported`.
pub const UNSUPPORTED: f64 = 4.0;
/// See [`UNSUPPORTED`]: the reads crossing a stretch as assembled are its
/// own whether it holds the insert or not, so far fewer than expected means
/// the reads don't hold its flanks as assembled; those found then came from
/// a copy elsewhere.
pub const THIN: f64 = 0.25;
/// Bases of reads read before they are placed, in parallel.
const BATCH: usize = 1 << 26;
/// Width of the read-length histogram's bins.
const BIN: usize = 100;

/// What the reads across a stretch say.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum SpanCall {
    /// In the nucleus, on all the haplotypes (both of a diploid).
    AllHaplotypes,
    /// In the nucleus, on M of the P haplotypes.
    SomeHaplotypes,
    /// In the nucleus, between two numbers of haplotypes; or most reads hold
    /// neither the assembly's arrangement nor the one without the insert, and
    /// some hold the insert or a side's anchors are repeated (the reads
    /// holding neither may be another copy's).
    Unclear,
    /// In the nucleus, held by under half of one haplotype's share of the reads.
    Low,
    /// No placed read holds the insert: no molecule has it as assembled
    /// (those placed hold the site without it, or another arrangement: a
    /// stretch reaching past the insert into sequence the reads have). Where
    /// most hold another arrangement, only with single-copy anchors on both
    /// sides, or the site's copies read together: then the reads are the
    /// site's own.
    Absent,
    /// In an organelle, held by at least 0.75 of the reads.
    AllCopies,
    /// In an organelle, held by fewer: some copies lack it.
    SomeCopies,
    /// Fewer than [`MIN_READS`] reads placed where more were expected.
    TooFew,
    /// No read holding the insert, and far fewer crossing than expected
    /// ([`UNSUPPORTED`]): no read holds the assembly here.
    Unsupported,
    /// The stretch is too long for the reads to cross often enough.
    TooLong,
    /// Too few anchors on a side within [`FAR`], single-copy or repeated up
    /// to [`MAX_COPIES`] times, to leave a read [`MIN_ANCHORS`] whatever one
    /// base of it differs (a long repeat, a sequence end, a run of N).
    NoAnchors,
}

impl SpanCall {
    /// The name in `spans.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            SpanCall::AllHaplotypes => "all_haplotypes",
            SpanCall::SomeHaplotypes => "some_haplotypes",
            SpanCall::Unclear => "unclear",
            SpanCall::Low => "low",
            SpanCall::Absent => "absent",
            SpanCall::AllCopies => "all_copies",
            SpanCall::SomeCopies => "some_copies",
            SpanCall::TooFew => "too_few",
            SpanCall::Unsupported => "unsupported",
            SpanCall::TooLong => "too_long",
            SpanCall::NoAnchors => "no_anchors",
        }
    }

    /// Every call, in table order.
    pub const ALL: [SpanCall; 11] = [
        SpanCall::AllHaplotypes,
        SpanCall::SomeHaplotypes,
        SpanCall::Unclear,
        SpanCall::Low,
        SpanCall::Absent,
        SpanCall::AllCopies,
        SpanCall::SomeCopies,
        SpanCall::TooFew,
        SpanCall::Unsupported,
        SpanCall::TooLong,
        SpanCall::NoAnchors,
    ];
}

/// How a stretch's anchors were found.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Anchoring {
    /// Single-copy, within [`ANCHOR`] bases of the stretch on each side.
    Near,
    /// Single-copy, within [`FAR`] bases on each side.
    Far,
    /// Repeated (up to [`MAX_COPIES`] times in the compartment) on one side,
    /// single-copy on the other: one place still.
    Repeated,
    /// Repeated on both sides: the site's copies, read together
    /// ([`Span::copies`]).
    Copies,
}

impl Anchoring {
    /// The name in `spans.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            Anchoring::Near => "near",
            Anchoring::Far => "far",
            Anchoring::Repeated => "repeated",
            Anchoring::Copies => "copies",
        }
    }
}

/// One tested stretch and what the reads across it say.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Span {
    /// The event (index into the events).
    pub event: usize,
    /// The host side or the other.
    pub on: On,
    /// The compartment.
    pub comp: usize,
    /// The sequence.
    pub seq: usize,
    /// The left breakpoint (as `junctions.tsv`'s; modulo the length on a
    /// circular sequence).
    pub start: u64,
    /// The right breakpoint, likewise.
    pub end: u64,
    /// Bases between them: the insert.
    pub length: u64,
    /// Anchors on each side (left, right).
    pub anchors: [usize; 2],
    /// How they were found.
    pub anchoring: Anchoring,
    /// Reads expected to cross the stretch with it on every copy: the depth
    /// (times the site's copies) times the share of read bases in reads long
    /// enough to reach its anchors.
    pub expected: f64,
    /// Reads found crossing.
    pub crossing: u64,
    /// Of the placed reads (at most [`MAX_READS`]), those holding the insert.
    pub with: u32,
    /// Those holding the site without it.
    pub without: u32,
    /// Those holding neither.
    pub other: u32,
    /// The depth the expectation is made against: the nucleus's over all its
    /// copies, or the organelle's.
    pub depth: f64,
    /// The depth of the reads its anchors' copies in other compartments
    /// bring (the mean over its anchors; under [`ELSEWHERE`] of `depth`).
    /// Those reads cross it too, as the copy elsewhere has it, so the share
    /// holding an insert on every copy here is `depth / (depth + elsewhere)`.
    pub elsewhere: f64,
    /// The site's copies in its compartment read together, as (those holding
    /// the stretch as assembled, all): (1, 1) unless a side's anchors are
    /// repeated. With both repeated ([`Anchoring::Copies`]) the copies are
    /// those of the k-mers across its breakpoints and of the k-mer across the
    /// site without it; with either, all are at least as many as the reads
    /// crossing bring reads for (to [`MAX_COPIES`]), from [`MIN_READS`]
    /// expected of one copy and crossing.
    pub copies: (u32, u32),
    /// What the reads say.
    pub call: SpanCall,
    /// For [`SpanCall::AllHaplotypes`] and [`SpanCall::SomeHaplotypes`], the
    /// haplotypes holding the insert, of the ploidy (of the ploidy times the
    /// site's copies where several are read together).
    pub haplotypes: Option<u32>,
}

impl Span {
    /// Reads placed.
    pub fn placed(&self) -> u32 {
        self.with + self.without + self.other
    }
}

/// What the reads across every tested stretch say.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Spans {
    /// One per tested stretch, in event order.
    pub spans: Vec<Span>,
    /// One per walk through a graph's side paths, by graph and piece.
    pub walks: Vec<WalkSpan>,
    /// The nucleus's copies of each place, the haplotypes counted.
    pub ploidy: u32,
    /// Reads read.
    pub reads: u64,
    /// Their bases.
    pub bases: u64,
    /// Seconds taken.
    pub seconds: f64,
}

/// What the reads across a walk through a side path say: how deep the
/// molecules holding it are read, judged as [`crate::graph::verdict`] judges
/// a piece's own k-mers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum WalkCall {
    /// At half the organelle's depth or more: as common as its main forms.
    Organelle,
    /// Above 1.5 times the nucleus's depth, below half the organelle's: a
    /// minor form of the organelle (a recombinant across a short repeat,
    /// heteroplasmy).
    MinorOrganelle,
    /// At the nucleus's depth or less: a nuclear copy holding the piece, or
    /// an organelle form as rare as one.
    NuclearDepth,
    /// Under half of one nuclear haplotype's depth.
    Low,
    /// No placed read holds it where one nuclear haplotype's depth would
    /// give [`MIN_READS`] crossing: no molecule has it, the graph made it.
    Absent,
    /// Most placed reads hold neither the walk nor its middle cut out.
    Unclear,
    /// No read holds it, but too few would cross at one nuclear haplotype's
    /// depth to say it is absent.
    TooFew,
    /// Even at the organelle's depth, fewer than [`MIN_READS`] would cross.
    TooLong,
    /// Under [`MIN_ANCHORS`] anchors on a side.
    NoAnchors,
}

impl WalkCall {
    /// The name in `sidespans.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            WalkCall::Organelle => "organelle",
            WalkCall::MinorOrganelle => "minor_organelle",
            WalkCall::NuclearDepth => "nuclear_depth",
            WalkCall::Low => "low",
            WalkCall::Absent => "absent",
            WalkCall::Unclear => "unclear",
            WalkCall::TooFew => "too_few",
            WalkCall::TooLong => "too_long",
            WalkCall::NoAnchors => "no_anchors",
        }
    }

    /// Every call, in table order.
    pub const ALL: [WalkCall; 9] = [
        WalkCall::Organelle,
        WalkCall::MinorOrganelle,
        WalkCall::NuclearDepth,
        WalkCall::Low,
        WalkCall::Absent,
        WalkCall::Unclear,
        WalkCall::TooFew,
        WalkCall::TooLong,
        WalkCall::NoAnchors,
    ];
}

/// One walk through a graph's side path and what the reads across its
/// middle say.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct WalkSpan {
    /// The graph (an index into the run's graphs).
    pub graph: usize,
    /// The piece (an index into its [`Graph::pieces`]).
    pub piece: usize,
    /// The walk's segments, oriented: `u174-,u10+,u61-`.
    pub walk: String,
    /// Bases in its middle ([`Walk::middle`]).
    pub middle: u64,
    /// Anchors on each side (left, right).
    pub anchors: [usize; 2],
    /// Reads expected to cross it were it at the organelle's depth.
    pub expected: f64,
    /// Reads found crossing.
    pub crossing: u64,
    /// Of those placed, the ones holding the walk.
    pub with: u32,
    /// Those holding its middle cut out.
    pub without: u32,
    /// Those holding neither.
    pub other: u32,
    /// The depth of the molecules holding it: the reads holding it (of those
    /// crossing, the share placed holding it) over the share of read bases
    /// in reads long enough to cross it.
    pub depth: f64,
    /// The organelle's depth (the median read count of its graph-depth
    /// segments' k-mers).
    pub organelle: f64,
    /// The nucleus's, over all its copies.
    pub nuclear: f64,
    /// What the reads say.
    pub call: WalkCall,
}

impl WalkSpan {
    /// Reads placed.
    pub fn placed(&self) -> u32 {
        self.with + self.without + self.other
    }
}

/// What the reads across a walk say (see [`WalkCall`]), and the depth of the
/// molecules holding it: `middle` its bases, `anchors` on each side,
/// `crossing` the reads found crossing and `with`, `without` and `other`
/// those placed; `reach` the share of read bases in reads long enough to
/// cross it; `organelle` the organelle's depth and `nuclear` the nucleus's
/// over its `ploidy` copies.
#[allow(clippy::too_many_arguments)]
pub fn walk_call(middle: u64, anchors: [usize; 2], crossing: u64, with: u32, without: u32, other: u32, reach: f64, organelle: f64, nuclear: f64, ploidy: u32) -> (WalkCall, f64) {
    if middle > MAX_INSERT {
        return (WalkCall::TooLong, 0.0);
    }
    if anchors.iter().any(|&a| a < MIN_ANCHORS) {
        return (WalkCall::NoAnchors, 0.0);
    }
    if organelle * reach < MIN_READS as f64 {
        return (WalkCall::TooLong, 0.0);
    }
    let placed = with + without + other;
    let holding = if placed > 0 { with as f64 * crossing as f64 / placed as f64 } else { 0.0 };
    let depth = holding / reach;
    let haplotype = nuclear / ploidy.max(1) as f64;
    if with == 0 {
        return (if haplotype * reach >= MIN_READS as f64 { WalkCall::Absent } else { WalkCall::TooFew }, 0.0);
    }
    if 2 * other > placed {
        return (WalkCall::Unclear, depth);
    }
    let call = if depth < 0.5 * haplotype {
        WalkCall::Low
    } else if depth <= 1.5 * nuclear {
        WalkCall::NuclearDepth
    } else if depth >= 0.5 * organelle {
        WalkCall::Organelle
    } else {
        WalkCall::MinorOrganelle
    };
    (call, depth)
}

/// What the reads across a stretch say (see [`SpanCall`]): `spared` its
/// anchors on each side a read keeps whatever one base differs, `repeated`
/// whether a side's anchors are repeated ([`Anchoring`]), `crossing` the
/// reads found crossing it, `with`, `without` and `other` those placed;
/// `expected` the reads expected to cross it with it on every copy; `full`
/// the share of reads holding it then (under 1 where copies elsewhere bring
/// reads of their own, [`Span::elsewhere`]); `ploidy` the nucleus's copies
/// of each place; `copies` the site's copies read together, those holding
/// the stretch and all ([`Span::copies`]): the haplotypes are counted over
/// the ploidy times all of them, and it is on all the haplotypes when on as
/// many as the copies holding it as assembled have.
#[allow(clippy::too_many_arguments)]
pub fn call(nuclear: bool, length: u64, spared: [usize; 2], repeated: bool, crossing: u64, with: u32, without: u32, other: u32, expected: f64, full: f64, ploidy: u32, copies: (u32, u32)) -> (SpanCall, Option<u32>) {
    if length > MAX_INSERT {
        return (SpanCall::TooLong, None);
    }
    if spared.iter().any(|&a| a < MIN_ANCHORS) {
        return (SpanCall::NoAnchors, None);
    }
    let placed = with + without + other;
    let thin = (crossing as f64) < (THIN * expected).max(MIN_READS as f64);
    if with == 0 && thin && expected >= UNSUPPORTED * MIN_READS as f64 {
        return (SpanCall::Unsupported, None);
    }
    if (placed as usize) < MIN_READS {
        return (if expected < MIN_READS as f64 { SpanCall::TooLong } else { SpanCall::TooFew }, None);
    }
    let (holding, all) = (copies.0.max(1), copies.1.max(copies.0).max(1));
    // reads holding neither, where the site's copies are read together, are
    // those of copies too diverged to place: they lack it as assembled
    let neither = 2 * other > placed && all == 1;
    // none holding the insert: no molecule has it as assembled, but where
    // most hold neither, only if they are the site's own (with a side's
    // anchors repeated they may be another copy's, or paired across one)
    if with == 0 && !(neither && repeated) {
        return (SpanCall::Absent, None);
    }
    if neither {
        return (SpanCall::Unclear, None);
    }
    let share = (with as f64 / placed as f64 / full.clamp(0.5, 1.0)).min(1.0);
    if !nuclear {
        return (if share >= 0.75 * holding as f64 / all as f64 { SpanCall::AllCopies } else { SpanCall::SomeCopies }, None);
    }
    let p = ploidy.max(1) * all;
    if share < 0.5 / p as f64 {
        return (SpanCall::Low, None);
    }
    match reads::haplotypes_of(share, p) {
        Some(m) if m >= ploidy.max(1) * holding => (SpanCall::AllHaplotypes, Some(ploidy.max(1) * holding)),
        Some(m) => (SpanCall::SomeHaplotypes, Some(m)),
        None => (SpanCall::Unclear, None),
    }
}

/// The Levenshtein distance of `a` and `b` (two-bit codes; any other code
/// matches nothing): Myers' bit-vector algorithm, in blocks of 64 rows of
/// `a` (Hyyrö's), O(|a| |b| / 64).
pub fn edit_distance(a: &[u8], b: &[u8]) -> u32 {
    let (m, n) = (a.len(), b.len());
    if m == 0 || n == 0 {
        return (m + n) as u32;
    }
    let blocks = m.div_ceil(64);
    // per letter and block, the rows of `a` holding the letter
    let mut peq = vec![0u64; 4 * blocks];
    for (i, &c) in a.iter().enumerate() {
        if c < 4 {
            peq[c as usize * blocks + i / 64] |= 1 << (i % 64);
        }
    }
    // the column's vertical steps up (pv) and down (mv); each block's bottom row's value
    let mut pv = vec![!0u64; blocks];
    let mut mv = vec![0u64; blocks];
    let mut bottom: Vec<i64> = (1..=blocks).map(|b| 64 * b as i64).collect();
    for &c in b {
        // the top row is 0, 1, 2...: one more each column
        let mut hin: i64 = 1;
        for blk in 0..blocks {
            let eq = if c < 4 { peq[c as usize * blocks + blk] } else { 0 };
            let (p, q) = (pv[blk], mv[blk]);
            let neg = (hin < 0) as u64;
            let xv = eq | q;
            let e = eq | neg;
            let xh = ((e & p).wrapping_add(p) ^ p) | e;
            let mut ph = q | !(xh | p);
            let mut mh = p & xh;
            let hout = (ph >> 63) as i64 - (mh >> 63) as i64;
            ph = (ph << 1) | (hin > 0) as u64;
            mh = (mh << 1) | neg;
            pv[blk] = mh | !(xv | ph);
            mv[blk] = ph & xv;
            bottom[blk] += hout;
            hin = hout;
        }
    }
    // the last block's top, then its rows down to a's last
    let last = blocks - 1;
    let top = if last == 0 { n as i64 } else { bottom[last - 1] };
    let rows = m - 64 * last;
    let mask = if rows == 64 { !0 } else { (1u64 << rows) - 1 };
    (top + (pv[last] & mask).count_ones() as i64 - (mv[last] & mask).count_ones() as i64) as u32
}

/// splitmix64's finaliser.
#[inline]
fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// A k-mer's hash.
#[inline]
fn kmer_hash(x: u128) -> u64 {
    mix(x as u64 ^ ((x >> 64) as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
}

/// Whether a k-mer (a canonical code) is one of the anchors' kind.
#[inline]
fn sampled(x: u128) -> bool {
    kmer_hash(x).is_multiple_of(EVERY)
}

/// A read name's hash (FNV-1a, mixed): the order reads are placed in.
fn name_hash(name: &[u8]) -> u64 {
    let mut h = 0xCBF2_9CE4_8422_2325u64;
    for &b in name {
        h = (h ^ b as u64).wrapping_mul(0x0100_0000_01B3);
    }
    mix(h)
}

/// A hasher for k-mers.
#[derive(Default)]
struct KmerHasher(u64);

impl Hasher for KmerHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ b as u64).wrapping_mul(0x0100_0000_01B3);
        }
    }
    fn write_u128(&mut self, x: u128) {
        self.0 = kmer_hash(x);
    }
}

/// The canonical code of the k-mer at `bases[s..s + k]` and whether it is
/// the forward strand's, if every base is a/c/g/t.
fn kmer_at(bases: &[u8], s: usize, k: usize) -> Option<(u128, bool)> {
    let w = bases.get(s..s + k)?;
    let (mut f, mut r) = (0u128, 0u128);
    for (i, &c) in w.iter().enumerate() {
        if c > 3 {
            return None;
        }
        f = (f << 2) | c as u128;
        r |= ((3 - c) as u128) << (2 * i);
    }
    Some(if f <= r { (f, true) } else { (r, false) })
}

/// Whether a site of `len` bases fits a far look ([`FAR`] either side) on a
/// sequence of `n` bases: on a circle the look must not reach round onto
/// itself (as the near look within [`ANCHOR`]).
fn far_fits(circular: bool, n: u64, len: usize) -> bool {
    !circular || (len as u64 + 2 * FAR) < n
}

/// A far look's bases from `from` on a circle of `n` bases, made code 4
/// where they lie across its origin outside `near` (the near look's reach,
/// which may cross it): a sequence marked circular need not be read across
/// its origin (its join may be no molecule's), so the far look stops there,
/// as at a linear sequence's end.
fn stop_at_origin(bases: &mut [u8], from: i64, n: i64, near: std::ops::Range<i64>) {
    for (p, b) in (from..).zip(bases.iter_mut()) {
        if (p < 0 || p >= n) && !near.contains(&p) {
            *b = 4;
        }
    }
}

/// One stretch to test.
struct Site {
    span: Span,
    nuclear: bool,
    /// Two-bit codes from `flank` bases before the left breakpoint to as far
    /// past the right one; empty for a stretch not looked at.
    bases: Vec<u8>,
    /// Bases of flank either side in `bases`: [`ANCHOR`], or [`FAR`] where
    /// its anchors were looked for again.
    flank: usize,
    /// The insert's length.
    len: usize,
    /// The first site of the same stretch (itself for the first): several
    /// events can share one (a repeat's copies, each matched to an insert),
    /// which is tested once and its verdict copied.
    first: usize,
    /// A graph walk's: its anchors need only be once in its flanks, not in
    /// its middle, and at most [`WALK_COPIES`] times in its compartment, as
    /// its flanks are read from the graph's segments: the segments either
    /// side of a piece are often repeats, and the assembled sequences may
    /// hold their ends twice (an overlap written out twice) or not at all.
    /// A read crosses one only from one flank to the other at the walk's
    /// length, or at its length without the middle.
    own: bool,
    /// A stretch with a side's anchors repeated ([`Anchoring::Repeated`],
    /// [`Anchoring::Copies`]): a read crosses it between the last left anchor
    /// before a right one, as it crosses a walk, and with both sides repeated
    /// only at its length or its length without the stretch.
    repeated: bool,
    /// Its anchors on each side a read keeps whatever one base of it differs
    /// ([`spared`]; [`MIN_ANCHORS`] needed, as a walk needs [`MIN_ANCHORS`]
    /// anchors).
    spared: [usize; 2],
    /// Where its anchors were looked for again, the bases past each
    /// breakpoint a read must reach to hold [`MIN_ANCHORS`] of them (else as
    /// for anchors from [`GAP`] on, one in [`EVERY`]).
    reach: Option<[u64; 2]>,
}

/// A site, and the bases to fetch for it (none for a stretch not looked at).
type Unfetched = (Site, Option<(i64, i64)>);

/// The sites of every event's tested stretches, in event order.
fn sites(comps: &Compartments, matches: &[Match], events: &[Event]) -> Vec<Site> {
    let per: Vec<Vec<Unfetched>> = events
        .par_iter()
        .enumerate()
        .map(|(n, e)| {
            let mut out = Vec::new();
            for s in reads::stretches(matches, e) {
                let ((lp, _), (rp, _)) = reads::breakpoints(comps, matches, &s);
                let len = (rp - lp).max(0);
                let seq_len = comps.seq_len(s.comp, s.seq) as i64;
                let circular = comps.list[s.comp].circular[s.seq];
                let at = |p: i64| if circular { p.rem_euclid(seq_len.max(1)) } else { p } as u64;
                let a = ANCHOR as i64;
                let look = len as u64 <= MAX_INSERT && !(circular && len + 2 * a >= seq_len);
                let span = Span {
                    event: n,
                    on: s.on,
                    comp: s.comp,
                    seq: s.seq,
                    start: at(lp),
                    end: at(rp),
                    length: len as u64,
                    anchors: [0, 0],
                    anchoring: Anchoring::Near,
                    expected: 0.0,
                    crossing: 0,
                    with: 0,
                    without: 0,
                    other: 0,
                    depth: 0.0,
                    elsewhere: 0.0,
                    copies: (1, 1),
                    call: SpanCall::NoAnchors,
                    haplotypes: None,
                };
                let site = Site {
                    span,
                    nuclear: comps.list[s.comp].is_nuclear(),
                    bases: Vec::new(),
                    flank: ANCHOR as usize,
                    len: len as usize,
                    first: 0,
                    own: false,
                    repeated: false,
                    reach: None,
                    spared: [0, 0],
                };
                out.push((site, look.then_some((lp - a, rp + a))));
            }
            out
        })
        .collect();
    let mut all: Vec<Unfetched> = per.into_iter().flatten().collect();
    let mut seen: HashMap<(usize, usize, u64, u64), usize> = HashMap::new();
    for (i, (s, _)) in all.iter_mut().enumerate() {
        s.first = *seen.entry((s.span.comp, s.span.seq, s.span.start, s.span.length)).or_insert(i);
    }
    all.par_iter_mut().enumerate().for_each(|(i, (s, fetch))| {
        if let (true, Some((from, to))) = (s.first == i, *fetch) {
            s.bases = reads::fetch(comps, s.span.comp, s.span.seq, from, to);
        }
    });
    all.into_iter().map(|x| x.0).collect()
}

/// An anchor of a site: its side, strand and k-mer start in the site's bases.
#[derive(Clone, Copy, Debug)]
struct Anchor {
    site: u32,
    right: bool,
    /// The k-mer's canonical code is the assembly's forward strand.
    forward: bool,
    off: u32,
}

/// A read's k-mer at an anchor.
#[derive(Clone, Copy, Debug)]
struct Hit {
    site: u32,
    right: bool,
    /// The read runs the assembly's way.
    same: bool,
    off: u32,
    /// The k-mer's start in the read.
    pos: u32,
}

/// The placement of one read.
const WITH: u8 = 0;
const WITHOUT: u8 = 1;
const OTHER: u8 = 2;

/// The read pass's state: the anchors, and per site the reads found
/// crossing and those kept (name hash, placement), with the highest hash
/// kept once full.
struct Pass<'a> {
    sites: &'a [Site],
    k: usize,
    table: HashMap<u128, (u32, u32), BuildHasherDefault<KmerHasher>>,
    anchors: Vec<Anchor>,
    crossing: Vec<AtomicU64>,
    kept: Vec<Mutex<Vec<(u64, u8)>>>,
    bar: Vec<AtomicU64>,
}

impl Pass<'_> {
    /// Finds the sites `seq` crosses and places it at each.
    fn read(&self, name: &[u8], seq: &[u8], hits: &mut Vec<Hit>) {
        hits.clear();
        let k = self.k;
        let mask = if k >= 64 { !0u128 } else { (1u128 << (2 * k)) - 1 };
        let shift = 2 * (k - 1);
        let (mut f, mut r, mut valid) = (0u128, 0u128, 0usize);
        for (i, &b) in seq.iter().enumerate() {
            let c = reads::code(b);
            if c > 3 {
                valid = 0;
                continue;
            }
            f = ((f << 2) | c as u128) & mask;
            r = (r >> 2) | (((3 - c) as u128) << shift);
            valid += 1;
            if valid < k {
                continue;
            }
            let (x, forward) = if f <= r { (f, true) } else { (r, false) };
            if !sampled(x) {
                continue;
            }
            if let Some(&(from, n)) = self.table.get(&x) {
                for a in &self.anchors[from as usize..(from + n) as usize] {
                    hits.push(Hit { site: a.site, right: a.right, same: a.forward == forward, off: a.off, pos: (i + 1 - k) as u32 });
                }
            }
        }
        if hits.is_empty() {
            return;
        }
        hits.sort_unstable_by_key(|h| h.site);
        for g in hits.chunk_by(|a, b| a.site == b.site) {
            self.cross(g, name, seq);
        }
    }

    /// Places a read at a site, given its anchors there.
    fn cross(&self, g: &[Hit], name: &[u8], seq: &[u8]) {
        let same = g.iter().filter(|h| h.same).count();
        if 2 * same == g.len() {
            return;
        }
        let way = 2 * same > g.len();
        let (mut nl, mut nr) = (0usize, 0usize);
        let (mut left, mut right): (Option<Hit>, Option<Hit>) = (None, None);
        for &h in g.iter().filter(|h| h.same == way) {
            if h.right {
                nr += 1;
                if right.is_none_or(|x| h.off < x.off) {
                    right = Some(h);
                }
            } else {
                nl += 1;
                if left.is_none_or(|x| h.off > x.off) {
                    left = Some(h);
                }
            }
        }
        let (n, k) = (seq.len(), self.k);
        let site = &self.sites[g[0].site as usize];
        if site.own || site.repeated {
            // a walk's flanks can each be in a read twice, where the
            // molecule is a circle shorter than the read (two copies of a
            // repeat close together, a piece joining one's end to the
            // other's start), and a repeated anchor of a stretch's in a read
            // holding two of its copies: the read crosses between the last
            // left anchor before a right one and that right one
            let at = |h: &Hit| if way { h.pos as usize } else { n - k - h.pos as usize };
            let mut v: Vec<Hit> = g.iter().filter(|h| h.same == way).copied().collect();
            v.sort_unstable_by_key(|h| (at(h), h.right, h.off));
            match v.windows(2).find(|w| !w[0].right && w[1].right) {
                Some(w) => (left, right) = (Some(w[0]), Some(w[1])),
                None => return,
            }
        }
        let (Some(l), Some(r)) = (left, right) else { return };
        if nl < MIN_ANCHORS || nr < MIN_ANCHORS {
            return;
        }
        // the anchors' places in the read as it runs along the assembly
        let (pl, pr) = if way { (l.pos as usize, r.pos as usize) } else { (n - k - l.pos as usize, n - k - r.pos as usize) };
        if pr <= pl {
            return;
        }
        let site = l.site as usize;
        // a walk's flanks can lie in one molecule far apart (two places a
        // read's length apart), and so can a stretch's anchors where both
        // sides are repeated: a read whose bases between its anchors are as
        // long as neither the site's nor those with its middle cut out holds
        // another arrangement, and does not cross it (a stretch with one side
        // single-copy is read at its one place, whatever lies between)
        let s = &self.sites[site];
        let (ours, theirs) = (r.off as usize + k - l.off as usize, pr + k - pl);
        if s.own || s.span.anchoring == Anchoring::Copies {
            let most = SLACK as usize + (TOLERANCE * ours as f64) as usize;
            if theirs.abs_diff(ours) > most && theirs.abs_diff(ours - s.len) > most {
                return;
            }
        }
        // a read shorter here than the assembly must reach as far past its
        // anchors as one with the insert would have to
        let short = ours.saturating_sub(theirs);
        if pl < short / 2 || n - (pr + k) < short - short / 2 {
            return;
        }
        self.crossing[site].fetch_add(1, Ordering::Relaxed);
        let h = name_hash(name);
        if h >= self.bar[site].load(Ordering::Relaxed) {
            return;
        }
        let part: Vec<u8> = if way {
            seq[pl..pr + k].iter().map(|&b| reads::code(b)).collect()
        } else {
            seq[n - (pr + k)..n - pl]
                .iter()
                .rev()
                .map(|&b| match reads::code(b) {
                    c @ 0..=3 => 3 - c,
                    c => c,
                })
                .collect()
        };
        let placed = self.place(site, &part, l.off as usize, r.off as usize + k);
        let mut kept = self.kept[site].lock().expect("a site's reads");
        kept.push((h, placed));
        if kept.len() > MAX_READS {
            let worst = (0..kept.len()).max_by_key(|&i| kept[i].0).expect("reads kept");
            kept.swap_remove(worst);
        }
        if kept.len() == MAX_READS {
            self.bar[site].store(kept.iter().map(|x| x.0).max().expect("reads kept"), Ordering::Relaxed);
        }
    }

    /// Whether a read's bases between two anchors (`from..to` of the site's
    /// bases) hold the insert, the site without it, or neither.
    fn place(&self, site: usize, part: &[u8], from: usize, to: usize) -> u8 {
        let s = &self.sites[site];
        let a = s.flank;
        let with = &s.bases[from..to];
        let mut without = Vec::with_capacity(to - from - s.len);
        without.extend_from_slice(&s.bases[from..a]);
        without.extend_from_slice(&s.bases[a + s.len..to]);
        let near = |x: &[u8]| -> Option<u32> {
            let most = SLACK + (TOLERANCE * x.len() as f64) as u32;
            if part.len().abs_diff(x.len()) as u32 > most {
                return None;
            }
            Some(edit_distance(part, x)).filter(|&d| d <= most)
        };
        match (near(with), near(&without)) {
            (Some(d), Some(e)) if d < e => WITH,
            (Some(d), Some(e)) if e < d => WITHOUT,
            (Some(_), None) => WITH,
            (None, Some(_)) => WITHOUT,
            _ => OTHER,
        }
    }
}

/// The share of read bases in reads that cross `s` bases, the sum of
/// max(0, l - s + 1) over the sum of l, from the histogram of read lengths
/// (count, bases) in bins of [`BIN`].
fn crossing_share(hist: &[(u64, u64)], s: u64) -> f64 {
    let total: u64 = hist.iter().map(|x| x.1).sum();
    if total == 0 {
        return 0.0;
    }
    let mut over = 0.0;
    for (b, &(n, bases)) in hist.iter().enumerate() {
        if ((b + 1) * BIN) as u64 <= s {
            continue;
        }
        over += (bases as f64 - n as f64 * (s as f64 - 1.0)).max(0.0);
    }
    over / total as f64
}

/// What one pass over the reads found at each site.
struct Passed {
    /// Reads found crossing each site.
    crossing: Vec<u64>,
    /// Those placed (name hash, placement), at most [`MAX_READS`] a site.
    kept: Vec<Vec<(u64, u8)>>,
    /// The reads' lengths, (count, bases) in bins of [`BIN`].
    hist: Vec<(u64, u64)>,
    reads: u64,
    bases: u64,
}

/// The sequences a graph's walks' anchors are judged by: its compartment,
/// and its assembled sequences with the low segments masked
/// ([`Graph::masked`]), each circular or not.
type Masked = (usize, mmat::Genome, Vec<bool>);

/// Anchor candidates, (code, anchor), and a walk's middle's k-mers, (code,
/// site).
/// The anchors at `offs` (one side's, in any order) a read keeps whatever
/// one base of it differs from the assembly: all but the most that share a
/// base (those starting within k of each other).
fn spared(offs: &mut [u32], k: usize) -> usize {
    offs.sort_unstable();
    let (mut most, mut j) = (0, 0);
    for i in 0..offs.len() {
        while offs[i] - offs[j] >= k as u32 {
            j += 1;
        }
        most = most.max(i + 1 - j);
    }
    offs.len() - most
}

type Candidates = (Vec<(u128, Anchor)>, Vec<(u128, u32)>);

/// The anchors' kind of k-mer in each site's flanks (of the sites marked in
/// `only`, if given), at least [`GAP`] bases from the breakpoints, and in a
/// walk's middle (which rules them out).
fn candidates(pool: &rayon::ThreadPool, sites: &[Site], k: usize, only: Option<&[bool]>) -> Candidates {
    type PerSite = (Vec<Vec<(u128, Anchor)>>, Vec<Vec<(u128, u32)>>);
    let (cand, middle): PerSite = pool.install(|| {
        sites
            .par_iter()
            .enumerate()
            .map(|(i, s)| {
                let (mut v, mut m) = (Vec::new(), Vec::new());
                if !s.bases.is_empty() && only.is_none_or(|o| o[i]) {
                    let (a, gap) = (s.flank, GAP as usize);
                    let left = 0..=a - gap - k;
                    let right = a + s.len + gap..=2 * a + s.len - k;
                    for (side, range) in [(false, left), (true, right)] {
                        for off in range {
                            if let Some((x, forward)) = kmer_at(&s.bases, off, k).filter(|x| sampled(x.0)) {
                                v.push((x, Anchor { site: i as u32, right: side, forward, off: off as u32 }));
                            }
                        }
                    }
                    if s.own {
                        for off in (a + 1).saturating_sub(k)..a + s.len {
                            if let Some((x, _)) = kmer_at(&s.bases, off, k).filter(|x| sampled(x.0)) {
                                m.push((x, i as u32));
                            }
                        }
                    }
                }
                (v, m)
            })
            .unzip()
    });
    (cand.into_iter().flatten().collect(), middle.into_iter().flatten().collect())
}

/// The distinct codes of the stretches' anchor candidates (`cand` sorted by
/// code; walks' left out) and their copies in each compartment of `genomes`
/// (code `i`'s in compartment `c` at `i * genomes.len() + c`).
fn stretch_copies(cand: &[(u128, Anchor)], sites: &[Site], genomes: &[(&mmat::Genome, &[bool])], k: usize, threads: usize) -> Result<(Vec<u128>, Vec<u32>)> {
    let mut keys: Vec<u128> = cand.iter().filter(|x| !sites[x.1.site as usize].own).map(|x| x.0).collect();
    keys.dedup();
    let copies = if keys.is_empty() { Vec::new() } else { reads::genome_counts(genomes, &keys, k, threads)? };
    Ok((keys, copies))
}

/// Picks each site's anchors (its `span.anchors` and `span.elsewhere`) and
/// reads `paths` once, finding the reads that cross each site. A stretch's
/// anchors are judged by their copies in `genomes` (the compartments, in
/// order, each read at `depth`); a walk's must be once in its own flanks,
/// not in its middle, and at most [`WALK_COPIES`] times in its compartment's
/// `masked` sequences ([`Site::own`]).
#[allow(clippy::too_many_arguments)]
fn pass(
    pool: &rayon::ThreadPool,
    sites: &mut [Site],
    genomes: &[(&mmat::Genome, &[bool])],
    depth: &[f64],
    masked: &[Masked],
    k: usize,
    paths: &[PathBuf],
    threads: usize,
) -> Result<Passed> {
    // the anchors' kind of k-mer in each site's flanks, and in a walk's middle (which rules them out)
    let (mut cand, mut middle) = candidates(pool, sites, k, None);
    middle.sort_unstable();
    pool.install(|| cand.par_sort_unstable_by_key(|x| (x.0, x.1.site)));
    // the stretches' anchor k-mers' copies in the assembly
    let (keys, copies) = stretch_copies(&cand, sites, genomes, k, threads)?;
    let nc = genomes.len();
    // a stretch's anchor, if it may be one with at most `most` copies in its
    // compartment: those copies, and the depth of the reads its copies
    // elsewhere bring, per copy here
    let anchor = |keys: &[u128], copies: &[u32], x: u128, c: usize, most: u32| -> Option<(u32, f64)> {
        let i = keys.binary_search(&x).ok()?;
        let n = &copies[i * nc..(i + 1) * nc];
        let elsewhere: f64 = n.iter().enumerate().filter(|&(d, _)| d != c).map(|(d, &m)| m as f64 * depth[d]).sum();
        ((1..=most).contains(&n[c]) && elsewhere <= ELSEWHERE * n[c] as f64 * depth[c]).then_some((n[c], elsewhere / n[c] as f64))
    };
    // the walks' anchor k-mers' copies in their compartments' masked sequences
    let mut own: Vec<(usize, Vec<u128>, Vec<u32>)> = Vec::new();
    for (c, genome, circular) in masked {
        let mut keys: Vec<u128> = cand.iter().filter(|x| sites[x.1.site as usize].own && sites[x.1.site as usize].span.comp == *c).map(|x| x.0).collect();
        keys.dedup();
        let n = if keys.is_empty() { Vec::new() } else { reads::genome_counts(&[(genome, &circular[..])], &keys, k, threads)? };
        own.push((*c, keys, n));
    }
    let few = |x: u128, c: usize| -> bool {
        own.iter().find(|o| o.0 == c).is_some_and(|(_, keys, n)| keys.binary_search(&x).is_ok_and(|i| n[i] <= WALK_COPIES))
    };
    let mut from = vec![0.0f64; sites.len()];
    let mut keep = vec![false; cand.len()];
    for (i, (x, an)) in cand.iter().enumerate() {
        let site = an.site as usize;
        keep[i] = if sites[site].own {
            let twice = |j: usize| cand.get(j).is_some_and(|y| y.0 == *x && y.1.site == an.site);
            !twice(i + 1) && (i == 0 || !twice(i - 1)) && middle.binary_search(&(*x, an.site)).is_err() && few(*x, sites[site].span.comp)
        } else {
            anchor(&keys, &copies, *x, sites[site].span.comp, 1).map(|(_, e)| from[site] += e).is_some()
        };
    }
    let mut cand: Vec<(u128, Anchor)> = cand.into_iter().zip(keep).filter(|x| x.1).map(|x| x.0).collect();
    let mut offs: Vec<[Vec<u32>; 2]> = vec![[Vec::new(), Vec::new()]; sites.len()];
    for (_, an) in &cand {
        sites[an.site as usize].span.anchors[an.right as usize] += 1;
        offs[an.site as usize][an.right as usize].push(an.off);
    }
    for (s, o) in sites.iter_mut().zip(offs.iter_mut()) {
        s.spared = [spared(&mut o[0], k), spared(&mut o[1], k)];
    }
    drop(offs);
    // stretches short of single-copy anchors on a side (as a read would keep
    // them whatever one base differs), looked at again within FAR:
    // single-copy anchors on a side where there are enough, else ones
    // repeated up to MAX_COPIES times
    let again: Vec<bool> = sites
        .iter()
        .map(|s| {
            // a walk's compartment is a graph's, not in genomes
            !s.own && !s.bases.is_empty() && s.spared.iter().any(|&n| n < MIN_ANCHORS) && {
                let (genome, circular) = genomes[s.span.comp];
                far_fits(circular[s.span.seq], genome.seq_len(s.span.seq), s.len)
            }
        })
        .collect();
    if again.contains(&true) {
        cand.retain(|x| !again[x.1.site as usize]);
        let far = FAR as i64;
        let fetched: Vec<(usize, Vec<u8>)> = pool.install(|| {
            sites
                .par_iter()
                .enumerate()
                .filter(|&(i, _)| again[i])
                .map(|(i, s)| {
                    let (genome, circular) = genomes[s.span.comp];
                    let (lp, rp) = (s.span.start as i64, s.span.start as i64 + s.len as i64);
                    let mut bases = reads::fetch_seq(genome, circular[s.span.seq], s.span.seq, lp - far, rp + far);
                    if circular[s.span.seq] {
                        let a = ANCHOR as i64;
                        stop_at_origin(&mut bases, lp - far, genome.seq_len(s.span.seq) as i64, lp - a..rp + a);
                    }
                    (i, bases)
                })
                .collect()
        });
        for (i, bases) in fetched {
            let s = &mut sites[i];
            (s.bases, s.flank, s.span.anchors, s.spared) = (bases, FAR as usize, [0, 0], [0, 0]);
            from[i] = 0.0;
        }
        let (mut more, _) = candidates(pool, sites, k, Some(&again));
        pool.install(|| more.par_sort_unstable_by_key(|x| (x.0, x.1.site)));
        let (keys, copies) = stretch_copies(&more, sites, genomes, k, threads)?;
        let found: Vec<Option<(u32, f64)>> = more.iter().map(|(x, an)| anchor(&keys, &copies, *x, sites[an.site as usize].span.comp, MAX_COPIES)).collect();
        let mut single: HashMap<usize, [Vec<u32>; 2]> = HashMap::new();
        for ((_, an), f) in more.iter().zip(&found) {
            if matches!(f, Some((1, _))) {
                single.entry(an.site as usize).or_default()[an.right as usize].push(an.off);
            }
        }
        let single: HashMap<usize, [usize; 2]> = single.into_iter().map(|(i, [mut l, mut r])| (i, [spared(&mut l, k), spared(&mut r, k)])).collect();
        let single_spared = |i: usize| single.get(&i).copied().unwrap_or([0, 0]);
        let mut offs: HashMap<usize, [Vec<u32>; 2]> = HashMap::new();
        for ((x, an), f) in more.iter().zip(&found) {
            let (site, side) = (an.site as usize, an.right as usize);
            let Some((n, e)) = *f else { continue };
            if n > 1 && single_spared(site)[side] >= MIN_ANCHORS {
                continue;
            }
            sites[site].span.anchors[side] += 1;
            from[site] += e;
            offs.entry(site).or_default()[side].push(an.off);
            cand.push((*x, *an));
        }
        for (i, s) in sites.iter_mut().enumerate().filter(|(i, _)| again[*i]) {
            let rep = single_spared(i).map(|n| n < MIN_ANCHORS);
            s.repeated = rep[0] || rep[1];
            s.span.anchoring = match rep {
                [false, false] => Anchoring::Far,
                [true, true] => Anchoring::Copies,
                _ => Anchoring::Repeated,
            };
        }
        // how far past each breakpoint a read must reach to hold MIN_ANCHORS
        // anchors: to the far end of the MIN_ANCHORS-th nearest
        for (i, [mut left, mut right]) in offs {
            let s = &mut sites[i];
            s.spared = [spared(&mut left, k), spared(&mut right, k)];
            left.sort_unstable_by(|a, b| b.cmp(a));
            right.sort_unstable();
            if let (Some(&l), Some(&r)) = (left.get(MIN_ANCHORS - 1), right.get(MIN_ANCHORS - 1)) {
                s.reach = Some([(s.flank - l as usize) as u64, (r as usize + k - s.flank - s.len) as u64]);
            }
        }
        pool.install(|| cand.par_sort_unstable_by_key(|x| (x.0, x.1.site)));
    }
    for (s, e) in sites.iter_mut().zip(from) {
        let n = s.span.anchors[0] + s.span.anchors[1];
        s.span.elsewhere = if n > 0 { e / n as f64 } else { 0.0 };
    }
    // the copies of a site read together: those of the k-mers across the
    // stretch's breakpoints (holding it), and of the k-mer across the site
    // without it
    let together: Vec<usize> = (0..sites.len()).filter(|&i| sites[i].span.anchoring == Anchoring::Copies && sites[i].spared.iter().all(|&n| n >= MIN_ANCHORS)).collect();
    if !together.is_empty() {
        let h = k / 2;
        let joins: Vec<[Option<u128>; 3]> = together
            .iter()
            .map(|&i| {
                let s = &sites[i];
                let (a, len) = (s.flank, s.len);
                let mut cut = s.bases[a - h..a].to_vec();
                cut.extend_from_slice(&s.bases[a + len..a + len + k - h]);
                [kmer_at(&s.bases, a - h, k), kmer_at(&s.bases, a + len - h, k), kmer_at(&cut, 0, k)].map(|x| x.map(|x| x.0))
            })
            .collect();
        let mut keys: Vec<u128> = joins.iter().flatten().flatten().copied().collect();
        keys.sort_unstable();
        keys.dedup();
        let n = reads::genome_counts(genomes, &keys, k, threads)?;
        for (&i, j) in together.iter().zip(&joins) {
            let c = sites[i].span.comp;
            let count = |x: Option<u128>| x.and_then(|x| keys.binary_search(&x).ok()).map(|x| n[x * nc + c]);
            let with = count(j[0]).into_iter().chain(count(j[1])).min().unwrap_or(1).clamp(1, MAX_COPIES);
            let without = count(j[2]).unwrap_or(0);
            sites[i].span.copies = (with, (with + without).min(MAX_COPIES));
        }
    }
    // only sites with anchors enough on both sides are looked for
    let looked = |s: &Site| !s.bases.is_empty() && if s.own { s.span.anchors.iter().all(|&n| n >= MIN_ANCHORS) } else { s.spared.iter().all(|&n| n >= MIN_ANCHORS) };
    cand.retain(|x| looked(&sites[x.1.site as usize]));
    let mut table = HashMap::with_capacity_and_hasher(cand.len(), BuildHasherDefault::<KmerHasher>::default());
    let mut i = 0;
    while i < cand.len() {
        let j = i + cand[i..].iter().take_while(|x| x.0 == cand[i].0).count();
        table.insert(cand[i].0, (i as u32, (j - i) as u32));
        i = j;
    }
    let pass = Pass {
        sites,
        k,
        table,
        anchors: cand.into_iter().map(|x| x.1).collect(),
        crossing: (0..sites.len()).map(|_| AtomicU64::new(0)).collect(),
        kept: (0..sites.len()).map(|_| Mutex::new(Vec::new())).collect(),
        bar: (0..sites.len()).map(|_| AtomicU64::new(u64::MAX)).collect(),
    };

    // one pass over the reads: a thread reads batches, the pool places them
    let mut hist: Vec<(u64, u64)> = Vec::new();
    let (mut n_reads, mut n_bases) = (0u64, 0u64);
    // progress on the run log: bases read (mmft's reader does not say how far
    // into a compressed file it is, so there is no total)
    let progress = mmio::log::progress("reading reads across sites", None, mmio::log::Unit::Count("bases"));
    std::thread::scope(|scope| -> Result<()> {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<(Vec<u8>, Vec<u8>)>>>(2);
        scope.spawn(move || {
            for path in paths {
                mmio::log::detail!("reads across sites from {}", path.display());
                let input = |e: anyhow::Error| Error::Input { path: path.clone(), source: e.context("reads across whole sites read FASTA or FASTQ") };
                let mut r = match mmft::open_with_threads(path, threads) {
                    Ok(r) => r,
                    Err(e) => {
                        let _ = tx.send(Err(input(e)));
                        return;
                    }
                };
                let (mut batch, mut bases) = (Vec::new(), 0usize);
                loop {
                    match r.next() {
                        Ok(Some(rec)) => {
                            bases += rec.seq_len();
                            batch.push((rec.id().to_vec(), rec.bases().into_owned()));
                            if bases >= BATCH {
                                if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                                    return;
                                }
                                bases = 0;
                            }
                        }
                        Ok(None) => break,
                        Err(e) => {
                            let _ = tx.send(Err(input(e)));
                            return;
                        }
                    }
                }
                if !batch.is_empty() && tx.send(Ok(batch)).is_err() {
                    return;
                }
            }
        });
        for batch in rx {
            let batch = batch?;
            for (_, s) in &batch {
                let b = s.len() / BIN;
                if hist.len() <= b {
                    hist.resize(b + 1, (0, 0));
                }
                hist[b].0 += 1;
                hist[b].1 += s.len() as u64;
                n_reads += 1;
                n_bases += s.len() as u64;
            }
            pool.install(|| batch.par_iter().for_each_init(Vec::new, |hits, (name, s)| pass.read(name, s, hits)));
            progress.add(batch.iter().map(|(_, s)| s.len() as u64).sum());
        }
        Ok(())
    })?;
    progress.finish();
    let crossing: Vec<u64> = pass.crossing.iter().map(|x| x.load(Ordering::Relaxed)).collect();
    let kept: Vec<Vec<(u64, u8)>> = pass.kept.into_iter().map(|m| m.into_inner().expect("a site's reads")).collect();
    Ok(Passed { crossing, kept, hist, reads: n_reads, bases: n_bases })
}

/// The pool of `threads` threads (0: mmft's default), and the read files.
fn setup(r: &reads::Reads, threads: usize) -> Result<(rayon::ThreadPool, Vec<PathBuf>, usize)> {
    let paths: Vec<PathBuf> = r.span.clone();
    if paths.is_empty() {
        return Err(Error::Invalid("reads across whole sites need read files (FASTA or FASTQ)".into()));
    }
    let threads = if threads == 0 { mmft::default_threads() } else { threads };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| Error::Invalid(format!("threads: {e}")))?;
    Ok((pool, paths, threads))
}

/// The sites of a graph's walks ([`crate::graph::Graph::walks`]), numbered
/// from `first`, and the walks: those of the pieces with no k-mer of their
/// own (`assessed` [`Assessment`]'s `shared`), which k-mers cannot test. A
/// piece with k-mers of its own is often a near copy of a graph's-depth
/// segment between the same two (an allele, a nuclear copy): reads of that
/// segment would cross its walk too, within the allowance a read is placed
/// by, so its own k-mers' count tests it instead ([`Graph::assess`]).
fn walk_sites(g: &Graph, assessed: &Assessment, first: usize) -> (Vec<Site>, Vec<Walk>) {
    let a = ANCHOR as usize;
    let walks: Vec<Walk> = g.walks(a).into_iter().filter(|w| assessed.pieces.get(w.piece).is_some_and(|p| p.kmers == 0)).collect();
    let sites = walks
        .iter()
        .enumerate()
        .map(|(i, w)| {
            let (m0, m1) = w.middle;
            let len = m1 - m0;
            // laid out as a stretch's: ANCHOR bases of flank either side, N where the walk has none
            let mut bases = vec![4u8; a - m0];
            bases.extend(w.bases.iter().map(|&b| reads::code(b)));
            bases.resize(2 * a + len, 4);
            let span = Span {
                event: usize::MAX,
                on: On::Host,
                comp: g.comp,
                seq: 0,
                start: 0,
                end: 0,
                length: len as u64,
                anchors: [0, 0],
                anchoring: Anchoring::Near,
                expected: 0.0,
                crossing: 0,
                with: 0,
                without: 0,
                other: 0,
                depth: 0.0,
                elsewhere: 0.0,
                copies: (1, 1),
                call: SpanCall::NoAnchors,
                haplotypes: None,
            };
            let look = len as u64 <= MAX_INSERT;
            Site { span, nuclear: false, bases: if look { bases } else { Vec::new() }, flank: a, len, first: first + i, own: true, repeated: false, reach: None, spared: [0, 0] }
        })
        .collect();
    (sites, walks)
}

/// The walks' results from their sites after the pass: `graph` the index of
/// their graph, `a` its assessment (the organelle's depth), `depth` the
/// nucleus's;
/// `range` their sites' indices in the pass.
#[allow(clippy::too_many_arguments)]
fn walk_results(graph: usize, walks: Vec<Walk>, sites: Vec<Site>, passed: &Passed, range: std::ops::Range<usize>, k: usize, a: &Assessment, depth: &reads::Depth) -> Vec<WalkSpan> {
    let hist = &passed.hist;
    walks
        .into_iter()
        .zip(sites)
        .zip(passed.crossing[range.clone()].iter().zip(&passed.kept[range]))
        .map(|((w, s), (&crossing, kept))| {
            let count = |x: u8| kept.iter().filter(|r| r.1 == x).count() as u32;
            let (with, without, other) = (count(WITH), count(WITHOUT), count(OTHER));
            let reach = crossing_share(hist, s.span.length + 2 * (GAP + EVERY + k as u64));
            let (call, d) = walk_call(s.span.length, s.span.anchors, crossing, with, without, other, reach, a.organelle, depth.all, depth.ploidy);
            WalkSpan {
                graph,
                piece: w.piece,
                walk: w.label,
                middle: s.span.length,
                anchors: s.span.anchors,
                expected: a.organelle * reach,
                crossing,
                with,
                without,
                other,
                depth: d,
                organelle: a.organelle,
                nuclear: depth.all,
                call,
            }
        })
        .collect()
}

/// Tests every tested stretch of `events` with the reads that cross it
/// whole (see the module notes), and each walk through the side paths of
/// `graphs` (with their `sidepaths`' organelle depths). `ev` is the k-mer
/// evidence of the same run, for the depths and the ploidy.
pub fn gather(
    comps: &Compartments,
    matches: &[Match],
    events: &[Event],
    ev: &reads::Evidence,
    graphs: &[Graph],
    sidepaths: &[Option<Assessment>],
    threads: usize,
) -> Result<Spans> {
    let t0 = Instant::now();
    let (pool, paths, threads) = setup(&ev.reads, threads)?;
    let k = ev.k;
    let mut sites = pool.install(|| sites(comps, matches, events));
    let n_stretches = sites.len();
    let mut walks = Vec::new();
    let mut masked: Vec<Masked> = Vec::new();
    for (gi, g) in graphs.iter().enumerate() {
        if let Some(Some(assessed)) = sidepaths.get(gi) {
            let (s, w) = walk_sites(g, assessed, sites.len());
            walks.push((gi, w, sites.len()..sites.len() + s.len()));
            sites.extend(s);
            if !masked.iter().any(|m| m.0 == g.comp) {
                masked.push((g.comp, g.masked(&comps.list[g.comp].genome), comps.list[g.comp].circular.clone()));
            }
        }
    }
    let genomes: Vec<(&mmat::Genome, &[bool])> = comps.list.iter().map(|c| (&c.genome, &c.circular[..])).collect();
    // each compartment's depth: the nucleus's over all its copies, an organelle's
    let depth: Vec<f64> = comps.list.iter().enumerate().map(|(c, x)| if x.is_nuclear() { ev.depth.all } else { ev.organelle_depth[c].unwrap_or(0.0) }).collect();
    let passed = pass(&pool, &mut sites, &genomes, &depth, &masked, k, &paths, threads)?;

    // the calls
    let ploidy = ev.depth.ploidy;
    let mut walk_spans = Vec::new();
    let walk_part = sites.split_off(n_stretches);
    let mut walk_part = walk_part.into_iter();
    for (gi, w, range) in walks {
        let s: Vec<Site> = walk_part.by_ref().take(range.len()).collect();
        let a = sidepaths[gi].as_ref().expect("an assessed graph");
        walk_spans.extend(walk_results(gi, w, s, &passed, range, k, a, &ev.depth));
    }
    let first: Vec<usize> = sites.iter().map(|s| s.first).collect();
    let mut spans: Vec<Span> = sites
        .into_iter()
        .zip(passed.crossing.into_iter().zip(passed.kept))
        .map(|(s, (crossing, kept))| {
            let mut sp = s.span;
            let count = |x: u8| kept.iter().filter(|r| r.1 == x).count() as u32;
            (sp.with, sp.without, sp.other) = (count(WITH), count(WITHOUT), count(OTHER));
            sp.crossing = crossing;
            sp.depth = if s.nuclear { ev.depth.all } else { ev.organelle_depth[sp.comp].unwrap_or(0.0) };
            let reach = match s.reach {
                Some([l, r]) => sp.length + l + r,
                None => sp.length + 2 * (GAP + EVERY + k as u64),
            };
            let one = sp.depth * crossing_share(&passed.hist, reach);
            if s.repeated && one >= MIN_READS as f64 && crossing as usize >= MIN_READS {
                // the copies the reads cross, as many as they bring reads
                // for: paralogues too diverged to share a k-mer across the
                // site are crossed and placed all the same
                let read = ((crossing as f64 / one).round() as u32).clamp(1, MAX_COPIES);
                sp.copies.1 = sp.copies.1.max(read);
                sp.copies.0 = sp.copies.0.min(sp.copies.1);
            }
            sp.expected = one * sp.copies.1 as f64;
            let full = if sp.depth > 0.0 { sp.depth / (sp.depth + sp.elsewhere) } else { 1.0 };
            (sp.call, sp.haplotypes) = call(s.nuclear, sp.length, s.spared, s.repeated, sp.crossing, sp.with, sp.without, sp.other, sp.expected, full, ploidy, sp.copies);
            sp
        })
        .collect();
    // a stretch shared by several events: the first's verdict
    for (i, &f) in first.iter().enumerate() {
        if f != i {
            let (event, on) = (spans[i].event, spans[i].on);
            spans[i] = Span { event, on, ..spans[f].clone() };
        }
    }
    Ok(Spans { spans, walks: walk_spans, ploidy, reads: passed.reads, bases: passed.bases, seconds: t0.elapsed().as_secs_f64() })
}

/// Tests each walk through the side paths of one graph `g` (`mmom graph`)
/// with the reads `r.span` that cross its middle whole: `assembled` is the
/// compartment's assembled sequences (each circular or not), `a` the graph's
/// assessment, for the organelle's depth, and `depth` the nucleus's, both
/// from k-mers of length `k`.
#[allow(clippy::too_many_arguments)]
pub fn gather_walks(g: &Graph, assembled: (&mmat::Genome, &[bool]), a: &Assessment, depth: &reads::Depth, r: &reads::Reads, k: usize, threads: usize) -> Result<Spans> {
    let t0 = Instant::now();
    let (pool, paths, threads) = setup(r, threads)?;
    let (mut sites, walks) = walk_sites(g, a, 0);
    let masked = [(g.comp, g.masked(assembled.0), assembled.1.to_vec())];
    let passed = pass(&pool, &mut sites, &[], &[], &masked, k, &paths, threads)?;
    let n = sites.len();
    let walks = walk_results(0, walks, sites, &passed, 0..n, k, a, depth);
    Ok(Spans { spans: Vec::new(), walks, ploidy: depth.ploidy, reads: passed.reads, bases: passed.bases, seconds: t0.elapsed().as_secs_f64() })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Levenshtein distance by the full table.
    fn naive(a: &[u8], b: &[u8]) -> u32 {
        let mut prev: Vec<u32> = (0..=b.len() as u32).collect();
        for (i, &x) in a.iter().enumerate() {
            let mut cur = vec![i as u32 + 1; b.len() + 1];
            for (j, &y) in b.iter().enumerate() {
                let sub = prev[j] + u32::from(x != y || x > 3);
                cur[j + 1] = sub.min(prev[j + 1] + 1).min(cur[j] + 1);
            }
            prev = cur;
        }
        prev[b.len()]
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    #[test]
    fn walk_calls_follow_the_depth_of_the_reads_holding_them() {
        use WalkCall::*;
        // organelle 2000, nucleus 40 over 2 copies; half the read bases reach across
        let c = |crossing: u64, with: u32, without: u32, other: u32| walk_call(300, [10, 10], crossing, with, without, other, 0.5, 2000.0, 40.0, 2);
        // 100 reads holding it of 100 crossing: depth 200, a minor form
        assert_eq!(c(100, 100, 0, 0), (MinorOrganelle, 200.0));
        // 900 crossing, 200 placed, all holding it: depth 1800
        assert_eq!(c(900, 200, 0, 0), (Organelle, 1800.0));
        assert_eq!(c(20, 20, 0, 0), (NuclearDepth, 40.0));
        assert_eq!(c(4, 4, 0, 0), (Low, 8.0));
        // none holding it, where one haplotype's depth would bring 10 crossing
        assert_eq!(c(30, 0, 0, 30).0, Absent);
        assert_eq!(c(0, 0, 0, 0).0, Absent);
        // most hold neither
        assert_eq!(c(30, 5, 0, 25).0, Unclear);
        // a haplotype's depth would bring under 5 across: absent can't be told from low
        assert_eq!(walk_call(300, [10, 10], 0, 0, 0, 0, 0.1, 2000.0, 40.0, 2).0, TooFew);
        // the organelle's depth would bring under 5 across
        assert_eq!(walk_call(300, [10, 10], 0, 0, 0, 0, 0.001, 2000.0, 40.0, 2).0, TooLong);
        assert_eq!(walk_call(MAX_INSERT + 1, [10, 10], 9, 9, 0, 0, 0.5, 2000.0, 40.0, 2).0, TooLong);
        assert_eq!(walk_call(300, [10, 1], 90, 90, 0, 0, 0.5, 2000.0, 40.0, 2).0, NoAnchors);
    }

    #[test]
    fn edit_distance_is_the_full_tables() {
        let mut rng = Rng(5);
        for m in [0usize, 1, 2, 31, 63, 64, 65, 127, 128, 129, 200, 300] {
            for _ in 0..12 {
                let a: Vec<u8> = (0..m).map(|_| if rng.below(50) == 0 { 4 } else { rng.below(4) as u8 }).collect();
                // b: a with substitutions and indels, or another sequence altogether
                let mut b = Vec::new();
                if rng.below(4) == 0 {
                    b = (0..rng.below(320) as usize).map(|_| rng.below(4) as u8).collect();
                } else {
                    for &c in &a {
                        match rng.below(20) {
                            0 => {}
                            1 => b.extend([c, rng.below(4) as u8]),
                            2 => b.push(rng.below(5) as u8),
                            _ => b.push(c),
                        }
                    }
                }
                assert_eq!(edit_distance(&a, &b), naive(&a, &b), "{m} {}", b.len());
                assert_eq!(edit_distance(&b, &a), naive(&b, &a), "{m} {}", b.len());
            }
        }
        assert_eq!(edit_distance(&[0, 1, 2, 3], &[0, 1, 2, 3]), 0);
        // N matches nothing, itself included
        assert_eq!(edit_distance(&[4], &[4]), 1);
    }

    #[test]
    fn reads_holding_neither_across_a_repeated_side_are_no_absence() {
        // the pilot's NUMT clusters: a side's anchors repeated, every read placed
        // holding neither (another copy's, or paired across one): unclear
        assert_eq!(call(true, 4636, [5, 5], true, 44, 0, 0, 44, 35.1, 1.0, 2, (1, 1)), (SpanCall::Unclear, None));
        assert_eq!(call(false, 500, [10, 10], true, 80, 0, 10, 70, 290.0, 1.0, 2, (1, 1)), (SpanCall::Unclear, None));
        // single-copy anchors on both sides: the site's own reads, none holding it
        assert_eq!(call(true, 4636, [5, 5], false, 44, 0, 0, 44, 35.1, 1.0, 2, (1, 1)), (SpanCall::Absent, None));
        // repeated, but most hold the site without it
        assert_eq!(call(true, 4636, [5, 5], true, 44, 0, 30, 14, 35.1, 1.0, 2, (1, 1)), (SpanCall::Absent, None));
        // the copies read together: the reads holding neither lack it
        assert_eq!(call(true, 4636, [5, 5], true, 88, 0, 0, 88, 70.2, 1.0, 2, (1, 2)), (SpanCall::Absent, None));
        // some hold it: unclear either way
        assert_eq!(call(true, 4636, [5, 5], false, 44, 5, 0, 39, 35.1, 1.0, 2, (1, 1)), (SpanCall::Unclear, None));
    }

    #[test]
    fn the_far_look_stops_at_a_circles_origin() {
        // a 5.5 kb circle: 10 kb of far look would reach round onto itself
        assert!(!far_fits(true, 5_541, 100));
        assert!(far_fits(false, 5_541, 100));
        assert!(far_fits(true, 464_267, 100));
        assert!(!far_fits(true, 10_100, 100));
        assert!(far_fits(true, 10_101, 100));
        // a site at 600 (100 bases) on a 20 kb circle: the far look from -4400 to
        // 5700; the near look reaches -400, so -4400..-400 stops, -400.. is kept
        let n = 20_000;
        let (from, lp, rp) = (600 - FAR as i64, 600, 700);
        let a = ANCHOR as i64;
        let mut bases = vec![1u8; (rp + FAR as i64 - from) as usize];
        stop_at_origin(&mut bases, from, n, lp - a..rp + a);
        let stopped = bases.iter().filter(|&&b| b == 4).count();
        assert_eq!(stopped, (FAR - ANCHOR) as usize);
        assert!(bases[..stopped].iter().all(|&b| b == 4) && bases[stopped..].iter().all(|&b| b == 1));
        // the same site at the circle's end, 19300: across the origin on the right
        let (from, lp, rp) = (19_300 - FAR as i64, 19_300, 19_400);
        let mut bases = vec![1u8; (rp + FAR as i64 - from) as usize];
        stop_at_origin(&mut bases, from, n, lp - a..rp + a);
        let kept = bases.iter().take_while(|&&b| b == 1).count();
        assert_eq!(from + kept as i64, rp + a);
        assert!(bases[kept..].iter().all(|&b| b == 4));
        // inside the circle: nothing stops
        let (from, lp, rp) = (10_000 - FAR as i64, 10_000, 10_100);
        let mut bases = vec![1u8; (rp + FAR as i64 - from) as usize];
        stop_at_origin(&mut bases, from, n, lp - a..rp + a);
        assert!(bases.iter().all(|&b| b == 1));
    }

    #[test]
    fn calls_by_the_share_of_reads_holding_the_insert() {
        let c = |with: u32, without: u32, other: u32| call(true, 500, [10, 10], false, (with + without + other) as u64, with, without, other, 30.0, 1.0, 2, (1, 1));
        assert_eq!(c(30, 0, 0), (SpanCall::AllHaplotypes, Some(2)));
        assert_eq!(c(23, 7, 0), (SpanCall::AllHaplotypes, Some(2)));
        assert_eq!(c(15, 15, 0), (SpanCall::SomeHaplotypes, Some(1)));
        // 0.65-0.75 between one haplotype and two
        assert_eq!(c(21, 9, 0), (SpanCall::Unclear, None));
        assert_eq!(c(6, 24, 0), (SpanCall::Low, None));
        assert_eq!(c(0, 30, 0), (SpanCall::Absent, None));
        // another allele on the second haplotype: the insert on one
        assert_eq!(c(15, 0, 15), (SpanCall::SomeHaplotypes, Some(1)));
        assert_eq!(c(5, 5, 20), (SpanCall::Unclear, None));
        // none holds it as assembled, whatever they hold (single-copy anchors:
        // the reads are the site's own)
        assert_eq!(c(0, 5, 25), (SpanCall::Absent, None));
        // too few: where more were expected, or not
        assert_eq!(c(2, 2, 0), (SpanCall::TooFew, None));
        // none holding it, far fewer crossing than expected: the reads don't hold the assembly
        // here, and those crossing came from elsewhere
        assert_eq!(call(true, 500, [10, 10], false, 0, 0, 0, 0, 20.0, 1.0, 2, (1, 1)), (SpanCall::Unsupported, None));
        assert_eq!(call(true, 500, [10, 10], false, 3, 3, 0, 0, 19.9, 1.0, 2, (1, 1)), (SpanCall::TooFew, None));
        assert_eq!(call(false, 500, [10, 10], false, 40, 0, 10, 30, 290.0, 1.0, 2, (1, 1)), (SpanCall::Unsupported, None));
        assert_eq!(call(false, 500, [10, 10], false, 80, 0, 50, 30, 290.0, 1.0, 2, (1, 1)), (SpanCall::Absent, None));
        assert_eq!(call(false, 500, [10, 10], false, 40, 5, 30, 5, 290.0, 1.0, 2, (1, 1)), (SpanCall::SomeCopies, None));
        // an insert on no haplotype: crossed as often as expected, by reads without it
        assert_eq!(call(true, 500, [10, 10], false, 28, 0, 28, 0, 30.0, 1.0, 2, (1, 1)), (SpanCall::Absent, None));
        assert_eq!(call(true, 30_000, [10, 10], false, 2, 2, 0, 0, 1.5, 1.0, 2, (1, 1)), (SpanCall::TooLong, None));
        assert_eq!(call(true, 200_000, [10, 10], false, 0, 0, 0, 0, 0.0, 1.0, 2, (1, 1)), (SpanCall::TooLong, None));
        assert_eq!(call(true, 500, [1, 10], false, 30, 30, 0, 0, 30.0, 1.0, 2, (1, 1)), (SpanCall::NoAnchors, None));
        assert_eq!(call(true, 500, [10, 2], false, 30, 30, 0, 0, 30.0, 1.0, 2, (1, 1)), (SpanCall::AllHaplotypes, Some(2)));
        // reads of copies too diverged to place lack it, where copies are read together
        assert_eq!(call(true, 361, [10, 10], false, 186, 11, 69, 106, 189.0, 1.0, 2, (1, 1)), (SpanCall::Unclear, None));
        assert_eq!(call(true, 361, [10, 10], false, 186, 11, 69, 106, 189.0, 1.0, 2, (1, 7)), (SpanCall::SomeHaplotypes, Some(1)));
        // all the haplotypes of the copies holding it, whatever the share's noise
        assert_eq!(call(true, 6162, [10, 10], false, 116, 23, 41, 52, 115.0, 1.0, 2, (1, 7)), (SpanCall::AllHaplotypes, Some(2)));
        // a tetraploid: 3 of 4
        assert_eq!(call(true, 500, [10, 10], false, 40, 30, 10, 0, 40.0, 1.0, 4, (1, 1)), (SpanCall::SomeHaplotypes, Some(3)));
        // an organelle: the reads crossing all found, 200 of them placed
        assert_eq!(call(false, 500, [10, 10], false, 900, 160, 40, 0, 900.0, 1.0, 2, (1, 1)), (SpanCall::AllCopies, None));
        assert_eq!(call(false, 500, [10, 10], false, 900, 100, 100, 0, 900.0, 1.0, 2, (1, 1)), (SpanCall::SomeCopies, None));
        assert_eq!(call(false, 500, [10, 10], false, 900, 0, 200, 0, 900.0, 1.0, 2, (1, 1)), (SpanCall::Absent, None));
        // a nuclear copy of its flanks brings a fifth of the reads, which lack the insert
        assert_eq!(call(false, 500, [10, 10], false, 900, 140, 60, 0, 900.0, 0.8, 2, (1, 1)), (SpanCall::AllCopies, None));
        assert_eq!(call(false, 500, [10, 10], false, 900, 140, 60, 0, 900.0, 1.0, 2, (1, 1)), (SpanCall::SomeCopies, None));
        // a site's copies read together: two copies, both holding it as assembled
        let two = |with: u32, without: u32, copies: (u32, u32)| call(true, 500, [10, 10], false, 60, with, without, 0, 60.0, 1.0, 2, copies);
        assert_eq!(two(60, 0, (2, 2)), (SpanCall::AllHaplotypes, Some(4)));
        // one haplotype of one copy without it: 3 of the 4 copies' haplotypes
        assert_eq!(two(45, 15, (2, 2)), (SpanCall::SomeHaplotypes, Some(3)));
        // one copy of the two holds it in the assembly, and the reads agree: all its haplotypes
        assert_eq!(two(30, 30, (1, 2)), (SpanCall::AllHaplotypes, Some(2)));
        assert_eq!(two(15, 45, (1, 2)), (SpanCall::SomeHaplotypes, Some(1)));
        // the plastid's inverted repeat: both copies hold it, or one copy's molecules lack it
        assert_eq!(call(false, 500, [10, 10], false, 900, 200, 0, 0, 900.0, 1.0, 2, (2, 2)), (SpanCall::AllCopies, None));
        assert_eq!(call(false, 500, [10, 10], false, 900, 100, 100, 0, 900.0, 1.0, 2, (2, 2)), (SpanCall::SomeCopies, None));
        assert_eq!(call(false, 500, [10, 10], false, 900, 100, 100, 0, 900.0, 1.0, 2, (1, 2)), (SpanCall::AllCopies, None));
    }

    #[test]
    fn anchors_a_read_keeps_whatever_one_base_differs() {
        // a flank's anchors packed beside a repeat: one variant takes them all
        assert_eq!(spared(&mut [4763, 4744, 4758, 4747, 4756], 31), 0);
        assert_eq!(spared(&mut [4763, 4744, 4758, 4747, 4756, 4800], 31), 1);
        // two groups of two: either kept whole
        assert_eq!(spared(&mut [0, 5, 100, 120], 31), 2);
        assert_eq!(spared(&mut [0, 31, 62], 31), 2);
        assert_eq!(spared(&mut [0, 30], 31), 0);
        assert_eq!(spared(&mut [], 31), 0);
    }

    #[test]
    fn crossing_share_counts_the_bases_of_reads_long_enough() {
        // 10 reads of 1,000 bp (bin 10), 10 of 2,050 (bin 20)
        let mut hist = vec![(0u64, 0u64); 21];
        hist[10] = (10, 10_000);
        hist[20] = (10, 20_500);
        let total = 30_500.0;
        assert!((crossing_share(&hist, 1) - 1.0).abs() < 1e-12);
        assert!((crossing_share(&hist, 1500) - 10.0 * 551.0 / total).abs() < 1e-9);
        assert_eq!(crossing_share(&hist, 5000), 0.0);
        assert_eq!(crossing_share(&[], 10), 0.0);
    }

    #[test]
    fn sampling_and_hashes_are_fixed() {
        // the anchors' kind is about one k-mer in EVERY, and the same each run
        let n = (0..80_000u128).filter(|&x| sampled(x * 0x9E37_79B9)).count();
        assert!((9_000..11_000).contains(&n), "{n}");
        assert_eq!(name_hash(b"m64011_190830_220126/1/ccs"), name_hash(b"m64011_190830_220126/1/ccs"));
        assert_ne!(name_hash(b"read1"), name_hash(b"read2"));
        assert_eq!(kmer_at(&[0, 0, 0], 0, 3), Some((0, true)));
        assert_eq!(kmer_at(&[3, 3, 3], 0, 3), Some((0, false)));
        assert_eq!(kmer_at(&[0, 4, 0], 0, 3), None);
    }
}
