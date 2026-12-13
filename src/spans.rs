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

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::path::PathBuf;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use rayon::prelude::*;

use crate::reads::{self, On};
use crate::{Compartments, Error, Event, Match, Result};

/// Bases of flank on each side searched for anchors.
pub const ANCHOR: u64 = 1000;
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
    /// In the nucleus, between two numbers of haplotypes; or some reads hold
    /// the insert and most hold neither the assembly's arrangement nor the
    /// one without the insert.
    Unclear,
    /// In the nucleus, held by under half of one haplotype's share of the reads.
    Low,
    /// No placed read holds the insert: no molecule has it as assembled
    /// (those placed hold the site without it, or another arrangement: a
    /// stretch reaching past the insert into sequence the reads have).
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
    /// Under [`MIN_ANCHORS`] single-copy anchors on a side (repeats, a
    /// sequence end, a run of N).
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
    /// Single-copy anchors on each side (left, right).
    pub anchors: [usize; 2],
    /// Reads expected to cross the stretch with it on every copy: the depth
    /// times the share of read bases in reads long enough.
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
    /// What the reads say.
    pub call: SpanCall,
    /// For [`SpanCall::AllHaplotypes`] and [`SpanCall::SomeHaplotypes`], the
    /// haplotypes holding the insert, of the ploidy.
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
    /// The nucleus's copies of each place, the haplotypes counted.
    pub ploidy: u32,
    /// Reads read.
    pub reads: u64,
    /// Their bases.
    pub bases: u64,
    /// Seconds taken.
    pub seconds: f64,
}

/// What the reads across a stretch say (see [`SpanCall`]): `crossing` the
/// reads found crossing it, `with`, `without` and `other` those placed;
/// `expected` the reads expected to cross it with it on every copy; `full`
/// the share of reads holding it then (under 1 where copies elsewhere bring
/// reads of their own, [`Span::elsewhere`]); `ploidy` the nucleus's copies
/// of each place.
#[allow(clippy::too_many_arguments)]
pub fn call(nuclear: bool, length: u64, anchors: [usize; 2], crossing: u64, with: u32, without: u32, other: u32, expected: f64, full: f64, ploidy: u32) -> (SpanCall, Option<u32>) {
    if length > MAX_INSERT {
        return (SpanCall::TooLong, None);
    }
    if anchors.iter().any(|&a| a < MIN_ANCHORS) {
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
    if with == 0 {
        return (SpanCall::Absent, None);
    }
    if 2 * other > placed {
        return (SpanCall::Unclear, None);
    }
    let share = (with as f64 / placed as f64 / full.clamp(0.5, 1.0)).min(1.0);
    if !nuclear {
        return (if share >= 0.75 { SpanCall::AllCopies } else { SpanCall::SomeCopies }, None);
    }
    let p = ploidy.max(1);
    if share < 0.5 / p as f64 {
        return (SpanCall::Low, None);
    }
    match reads::haplotypes_of(share, p) {
        Some(m) if m >= p => (SpanCall::AllHaplotypes, Some(p)),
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

/// One stretch to test.
struct Site {
    span: Span,
    nuclear: bool,
    /// Two-bit codes from [`ANCHOR`] before the left breakpoint to as far
    /// past the right one; empty for a stretch not looked at.
    bases: Vec<u8>,
    /// The insert's length.
    len: usize,
    /// The first site of the same stretch (itself for the first): several
    /// events can share one (a repeat's copies, each matched to an insert),
    /// which is tested once and its verdict copied.
    first: usize,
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
                    expected: 0.0,
                    crossing: 0,
                    with: 0,
                    without: 0,
                    other: 0,
                    depth: 0.0,
                    elsewhere: 0.0,
                    call: SpanCall::NoAnchors,
                    haplotypes: None,
                };
                let site = Site { span, nuclear: comps.list[s.comp].is_nuclear(), bases: Vec::new(), len: len as usize, first: 0 };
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
        let (Some(l), Some(r)) = (left, right) else { return };
        if nl < MIN_ANCHORS || nr < MIN_ANCHORS {
            return;
        }
        let (n, k) = (seq.len(), self.k);
        // the anchors' places in the read as it runs along the assembly
        let (pl, pr) = if way { (l.pos as usize, r.pos as usize) } else { (n - k - l.pos as usize, n - k - r.pos as usize) };
        if pr <= pl {
            return;
        }
        // a read shorter here than the assembly must reach as far past its
        // anchors as one with the insert would have to
        let short = (r.off as usize + k - l.off as usize).saturating_sub(pr + k - pl);
        if pl < short / 2 || n - (pr + k) < short - short / 2 {
            return;
        }
        let site = l.site as usize;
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
        let a = ANCHOR as usize;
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

/// Tests every tested stretch of `events` with the reads that cross it
/// whole (see the module notes). `ev` is the k-mer evidence of the same
/// run, for the depths and the ploidy.
pub fn gather(comps: &Compartments, matches: &[Match], events: &[Event], ev: &reads::Evidence, threads: usize) -> Result<Spans> {
    let t0 = Instant::now();
    let paths: Vec<PathBuf> = ev.reads.span.clone();
    if paths.is_empty() {
        return Err(Error::Invalid("reads across whole sites need read files (FASTA or FASTQ)".into()));
    }
    let threads = if threads == 0 { mmft::default_threads() } else { threads };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| Error::Invalid(format!("threads: {e}")))?;
    let k = ev.k;
    let mut sites = pool.install(|| sites(comps, matches, events));

    // the anchors' kind of k-mer in each site's flanks, kept where single-copy in the assembly
    let a = ANCHOR as usize;
    let mut cand: Vec<(u128, Anchor)> = pool.install(|| {
        sites
            .par_iter()
            .enumerate()
            .flat_map_iter(|(i, s)| {
                let mut v = Vec::new();
                if !s.bases.is_empty() {
                    let gap = GAP as usize;
                    let left = 0..=a - gap - k;
                    let right = a + s.len + gap..=2 * a + s.len - k;
                    for (side, range) in [(false, left), (true, right)] {
                        for off in range {
                            if let Some((x, forward)) = kmer_at(&s.bases, off, k).filter(|x| sampled(x.0)) {
                                v.push((x, Anchor { site: i as u32, right: side, forward, off: off as u32 }));
                            }
                        }
                    }
                }
                v.into_iter()
            })
            .collect()
    });
    pool.install(|| cand.par_sort_unstable_by_key(|x| x.0));
    let mut keys: Vec<u128> = cand.iter().map(|x| x.0).collect();
    keys.dedup();
    let genomes: Vec<(&mmat::Genome, &[bool])> = comps.list.iter().map(|c| (&c.genome, &c.circular[..])).collect();
    let nc = genomes.len();
    let copies = reads::genome_counts(&genomes, &keys, k, threads)?;
    // each compartment's depth: the nucleus's over all its copies, an organelle's
    let depth: Vec<f64> = comps.list.iter().enumerate().map(|(c, x)| if x.is_nuclear() { ev.depth.all } else { ev.organelle_depth[c].unwrap_or(0.0) }).collect();
    // an anchor's reads from elsewhere, if it is one
    let anchor = |x: u128, c: usize| -> Option<f64> {
        let i = keys.binary_search(&x).ok()?;
        let n = &copies[i * nc..(i + 1) * nc];
        let elsewhere: f64 = n.iter().enumerate().filter(|&(d, _)| d != c).map(|(d, &m)| m as f64 * depth[d]).sum();
        (n[c] == 1 && elsewhere <= ELSEWHERE * depth[c]).then_some(elsewhere)
    };
    let mut from = vec![0.0f64; sites.len()];
    cand.retain(|x| {
        let site = x.1.site as usize;
        anchor(x.0, sites[site].span.comp).map(|e| from[site] += e).is_some()
    });
    for (_, an) in &cand {
        sites[an.site as usize].span.anchors[an.right as usize] += 1;
    }
    for (s, e) in sites.iter_mut().zip(from) {
        let n = s.span.anchors[0] + s.span.anchors[1];
        s.span.elsewhere = if n > 0 { e / n as f64 } else { 0.0 };
    }
    // only sites with anchors enough on both sides are looked for
    let looked = |s: &Site| !s.bases.is_empty() && s.span.anchors.iter().all(|&n| n >= MIN_ANCHORS);
    cand.retain(|x| looked(&sites[x.1.site as usize]));
    let mut table = HashMap::with_capacity_and_hasher(cand.len(), BuildHasherDefault::<KmerHasher>::default());
    let mut i = 0;
    while i < cand.len() {
        let j = i + cand[i..].iter().take_while(|x| x.0 == cand[i].0).count();
        table.insert(cand[i].0, (i as u32, (j - i) as u32));
        i = j;
    }
    let pass = Pass {
        sites: &sites,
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
    std::thread::scope(|scope| -> Result<()> {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<(Vec<u8>, Vec<u8>)>>>(2);
        scope.spawn(move || {
            for path in &paths {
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
        }
        Ok(())
    })?;

    // the calls
    let ploidy = ev.depth.ploidy;
    let crossing: Vec<u64> = pass.crossing.iter().map(|x| x.load(Ordering::Relaxed)).collect();
    let kept: Vec<Vec<(u64, u8)>> = pass.kept.into_iter().map(|m| m.into_inner().expect("a site's reads")).collect();
    let first: Vec<usize> = sites.iter().map(|s| s.first).collect();
    let mut spans: Vec<Span> = sites
        .into_iter()
        .zip(crossing.into_iter().zip(kept))
        .map(|(s, (crossing, kept))| {
            let mut sp = s.span;
            let count = |x: u8| kept.iter().filter(|r| r.1 == x).count() as u32;
            (sp.with, sp.without, sp.other) = (count(WITH), count(WITHOUT), count(OTHER));
            sp.crossing = crossing;
            sp.depth = if s.nuclear { ev.depth.all } else { ev.organelle_depth[sp.comp].unwrap_or(0.0) };
            sp.expected = sp.depth * crossing_share(&hist, sp.length + 2 * (GAP + EVERY + k as u64));
            let full = if sp.depth > 0.0 { sp.depth / (sp.depth + sp.elsewhere) } else { 1.0 };
            (sp.call, sp.haplotypes) = call(s.nuclear, sp.length, sp.anchors, sp.crossing, sp.with, sp.without, sp.other, sp.expected, full, ploidy);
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
    Ok(Spans { spans, ploidy, reads: n_reads, bases: n_bases, seconds: t0.elapsed().as_secs_f64() })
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
    fn calls_by_the_share_of_reads_holding_the_insert() {
        let c = |with: u32, without: u32, other: u32| call(true, 500, [10, 10], (with + without + other) as u64, with, without, other, 30.0, 1.0, 2);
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
        // none holds it as assembled, whatever they hold
        assert_eq!(c(0, 5, 25), (SpanCall::Absent, None));
        // too few: where more were expected, or not
        assert_eq!(c(2, 2, 0), (SpanCall::TooFew, None));
        // none holding it, far fewer crossing than expected: the reads don't hold the assembly
        // here, and those crossing came from elsewhere
        assert_eq!(call(true, 500, [10, 10], 0, 0, 0, 0, 20.0, 1.0, 2), (SpanCall::Unsupported, None));
        assert_eq!(call(true, 500, [10, 10], 3, 3, 0, 0, 19.9, 1.0, 2), (SpanCall::TooFew, None));
        assert_eq!(call(false, 500, [10, 10], 40, 0, 10, 30, 290.0, 1.0, 2), (SpanCall::Unsupported, None));
        assert_eq!(call(false, 500, [10, 10], 80, 0, 50, 30, 290.0, 1.0, 2), (SpanCall::Absent, None));
        assert_eq!(call(false, 500, [10, 10], 40, 5, 30, 5, 290.0, 1.0, 2), (SpanCall::SomeCopies, None));
        // an insert on no haplotype: crossed as often as expected, by reads without it
        assert_eq!(call(true, 500, [10, 10], 28, 0, 28, 0, 30.0, 1.0, 2), (SpanCall::Absent, None));
        assert_eq!(call(true, 30_000, [10, 10], 2, 2, 0, 0, 1.5, 1.0, 2), (SpanCall::TooLong, None));
        assert_eq!(call(true, 200_000, [10, 10], 0, 0, 0, 0, 0.0, 1.0, 2), (SpanCall::TooLong, None));
        assert_eq!(call(true, 500, [1, 10], 30, 30, 0, 0, 30.0, 1.0, 2), (SpanCall::NoAnchors, None));
        // a tetraploid: 3 of 4
        assert_eq!(call(true, 500, [10, 10], 40, 30, 10, 0, 40.0, 1.0, 4), (SpanCall::SomeHaplotypes, Some(3)));
        // an organelle: the reads crossing all found, 200 of them placed
        assert_eq!(call(false, 500, [10, 10], 900, 160, 40, 0, 900.0, 1.0, 2), (SpanCall::AllCopies, None));
        assert_eq!(call(false, 500, [10, 10], 900, 100, 100, 0, 900.0, 1.0, 2), (SpanCall::SomeCopies, None));
        assert_eq!(call(false, 500, [10, 10], 900, 0, 200, 0, 900.0, 1.0, 2), (SpanCall::Absent, None));
        // a nuclear copy of its flanks brings a fifth of the reads, which lack the insert
        assert_eq!(call(false, 500, [10, 10], 900, 140, 60, 0, 900.0, 0.8, 2), (SpanCall::AllCopies, None));
        assert_eq!(call(false, 500, [10, 10], 900, 140, 60, 0, 900.0, 1.0, 2), (SpanCall::SomeCopies, None));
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
