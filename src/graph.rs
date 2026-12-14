//! Organelle assembly graphs: the isoforms an assembly leaves out, and side
//! paths that may be nuclear DNA taken into it.
//!
//! An organelle assembler (oatk, MitoHiFi's graph, hifiasm) builds a graph
//! whose segments are the organelle's sequence between branch points, joined
//! by links; the assembled sequence is one walk through it. A plant
//! mitochondrion recombines across its repeats, so the graph's other walks
//! are real molecules too (isoforms), and a join the assembled sequence
//! lacks may be one the nucleus received. mmom reads the graph
//! ([`Graph::read`], GFA 1 through [gfatk](https://docs.rs/gfatk)) and places
//! each segment on the compartment's assembled sequences, wherever it occurs
//! exactly, on either strand and over a circular sequence's origin. A link is
//! then
//!
//! - **assembled** when some placement of its first segment is followed on
//!   the assembled sequence by one of its second (after their overlap);
//! - an **isoform** join when both segments are placed but never so: the
//!   walk through this link leaves the assembled sequence at one place
//!   ([`Join::out`]) and goes on at another ([`Join::into`]). The junction
//!   line of [`crate::direction`] reads these as it reads the assembled
//!   sequence: a nuclear insert that carries plastid DNA across such a join
//!   came through the mitochondrion, in that isoform;
//! - **open** when it is a join the assembled sequences leave open rather
//!   than one they make otherwise: the walk leaves a linear sequence at its
//!   end and enters one (the same or another) at its start, as between the
//!   contigs of an assembly that is not one circle. The junction line reads
//!   these joins as it reads an isoform's;
//! - **unplaced** when a segment is not on the assembled sequence at all.
//!
//! ## Side paths
//!
//! A segment's depth comes from its tags (`dp`/`DP` or `SC`, a depth;
//! `KC` or `RC`, k-mers or reads over the length). The graph's depth is the
//! length-weighted median over the segments placed on the assembled sequence
//! (all, if none is); segments below [`LOW_DEPTH`] of it are low, and low
//! segments linked to one another make a [`Piece`]: a side path when it is
//! linked to the rest of the graph and at most [`EMBEDDED_MAX`] bases,
//! otherwise self-contained (as `plant_organellar_database`'s
//! `qc_basic_stats` defines them). A side path is either a minor form of the
//! organelle (an isoform at low frequency, heteroplasmy) or a nuclear copy
//! of organelle DNA (a NUMT) that the assembler took in where it shares long
//! stretches with the organelle. The reads tell them apart
//! ([`Graph::assess`]): a piece's own k-mers (those of no segment at the
//! graph's depth) are counted in the reads, and so are the k-mers crossing
//! each of its joins to the rest of the graph, at the first base where it
//! departs from it. At the nucleus's depth (and, with an assembly, held by
//! the nucleus) it is a nuclear copy; well above it, an organelle form; with
//! its joins absent from the reads, the graph made them.

use std::collections::HashSet;
use std::path::{Path, PathBuf};

use crate::reads::{Profile, canonical_at, code, median};
use crate::{Compartments, Error, Result};

/// A segment is low when its depth is below this share of the graph's.
pub const LOW_DEPTH: f64 = 0.2;
/// A piece of low segments linked to the rest of the graph is a side path
/// when it is at most this many bases; larger, or unlinked, it is
/// self-contained (a low-copy chromosome, say).
pub const EMBEDDED_MAX: u64 = 30_000;
/// Placements kept per segment (a repeat's).
pub const MAX_PLACEMENTS: usize = 64;
/// The k-mer that places segments.
const PLACE_K: usize = 31;
/// K-mers counted each side of a side path's join, past the crossing ones.
const JOIN_SIDE: usize = 60;
/// Walks kept through one piece, at most (a tangle of low segments has many).
pub const MAX_WALKS: usize = 16;

/// Where a segment lies on the compartment's assembled sequences.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Placement {
    /// The sequence (within the compartment).
    pub seq: usize,
    /// First base.
    pub start: u64,
    /// One past the last base: past the sequence's length when the segment
    /// runs over a circular sequence's origin.
    pub end: u64,
    /// The segment is the reverse complement of these bases.
    pub reverse: bool,
}

/// A segment of the graph.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Segment {
    /// Its name in the GFA.
    pub name: String,
    /// Its bases, upper case.
    pub seq: Vec<u8>,
    /// Its depth from its tags, if they give one.
    pub depth: Option<f64>,
    /// Where it lies on the assembled sequences (none: off them).
    pub placements: Vec<Placement>,
    /// Below [`LOW_DEPTH`] of the graph's depth.
    pub low: bool,
    /// The low piece it belongs to (an index into [`Graph::pieces`]).
    pub piece: Option<usize>,
}

/// What a link is to the assembled sequence (see the module notes).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LinkKind {
    /// Its two segments follow each other on the assembled sequence.
    Assembled,
    /// Both segments are placed, but never one after the other.
    Isoform,
    /// It leaves a linear sequence at its end and enters one at its start:
    /// a join the assembled sequences leave open.
    Open,
    /// A segment is not on the assembled sequence.
    Unplaced,
}

impl LinkKind {
    /// The name in the tables.
    pub fn name(self) -> &'static str {
        match self {
            LinkKind::Assembled => "assembled",
            LinkKind::Isoform => "isoform",
            LinkKind::Open => "open",
            LinkKind::Unplaced => "unplaced",
        }
    }
}

/// A link: the walk leaves `from` (read reverse complemented when
/// `from_reverse`) and enters `to`, whose first `overlap` bases (as read)
/// are `from`'s last.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Link {
    /// The segment left (an index into [`Graph::segments`]).
    pub from: usize,
    /// It is read reverse complemented.
    pub from_reverse: bool,
    /// The segment entered.
    pub to: usize,
    /// It is read reverse complemented.
    pub to_reverse: bool,
    /// Bases shared by the two.
    pub overlap: u64,
    /// What it is to the assembled sequence.
    pub kind: LinkKind,
    /// Assembled, but with its overlap held twice by the assembled sequence
    /// (the first segment's last bases repeated at the start of the second),
    /// as sequences that join a graph's segments without trimming their
    /// overlaps do.
    pub doubled: bool,
}

/// A place on a compartment's sequence, with a direction: `forward`, the
/// walk reads base `pos` and on (or, arriving, has read up to `pos - 1`);
/// else base `pos - 1` and down (arriving: has read down to `pos`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Point {
    /// The sequence.
    pub seq: usize,
    /// The boundary: between bases `pos - 1` and `pos`.
    pub pos: u64,
    /// The walk's direction along the sequence.
    pub forward: bool,
}

/// An isoform join: a walk through the graph that leaves the assembled
/// sequence at `out` (arriving there) and goes on at `into`.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Join {
    /// The compartment.
    pub comp: usize,
    /// The link (an index into [`Graph::links`]).
    pub link: usize,
    /// Where the walk leaves the assembled sequence.
    pub out: Point,
    /// Where it goes on.
    pub into: Point,
    /// The link as the tables name it: `u8+>u10-`.
    pub label: String,
}

impl Join {
    /// The same join walked the other way: arriving at `into` on the other
    /// strand and going on at `out`'s.
    pub fn reversed(&self) -> Join {
        Join {
            comp: self.comp,
            link: self.link,
            out: Point { forward: !self.into.forward, ..self.into },
            into: Point { forward: !self.out.forward, ..self.out },
            label: self.label.clone(),
        }
    }
}

/// Low segments linked to one another.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Piece {
    /// Its segments (indices into [`Graph::segments`]), in GFA order.
    pub segments: Vec<usize>,
    /// Their bases.
    pub bp: u64,
    /// Their length-weighted mean depth (from the tags).
    pub depth: Option<f64>,
    /// Linked to the rest of the graph and at most [`EMBEDDED_MAX`] bases.
    pub embedded: bool,
    /// Bases of its segments placed on the assembled sequence (the
    /// assembled walk runs through it).
    pub placed_bp: u64,
    /// Its links to the rest of the graph: (link, the piece's segment is the
    /// one the link enters).
    pub boundary: Vec<(usize, bool)>,
}

/// An organelle's assembly graph, read against its compartment.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Graph {
    /// The compartment it is the graph of.
    pub comp: usize,
    /// The GFA.
    pub path: PathBuf,
    /// The segments, in GFA order.
    pub segments: Vec<Segment>,
    /// The links, in GFA order.
    pub links: Vec<Link>,
    /// The graph's depth (see the module notes), if the tags give depths.
    pub depth: Option<f64>,
    /// The isoform and open joins, by link (every placement pair of each such link).
    pub joins: Vec<Join>,
    /// The low pieces, in order of their first segment.
    pub pieces: Vec<Piece>,
}

/// A segment's depth from its tags: `dp`/`DP` or `SC` as a depth, `KC` or
/// `RC` over the length.
fn depth_of(seg: &gfatk::Segment<'_>, len: usize) -> Option<f64> {
    let num = |name: &[u8; 2]| seg.tag(*name).and_then(|t| t.as_f32().ok()).map(f64::from);
    num(b"dp").or_else(|| num(b"DP")).or_else(|| num(b"SC")).or_else(|| {
        let per = |name: &[u8; 2]| num(name).map(|x| x / len.max(1) as f64);
        per(b"KC").or_else(|| per(b"RC"))
    })
}

/// The reverse complement of upper-case bases (N for any other letter).
fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// The forward 2-bit code of the `PLACE_K`-mer at `s[i..]`, if all a/c/g/t.
fn forward_code(s: &[u8], i: usize) -> Option<u64> {
    let w = s.get(i..i + PLACE_K)?;
    let mut x = 0u64;
    for &b in w {
        let c = code(b);
        if c > 3 {
            return None;
        }
        x = (x << 2) | c as u64;
    }
    Some(x)
}

/// The places a segment occurs exactly on the compartment's sequences
/// (`seqs`, upper case, with their circularity), both strands.
fn place(seg: &[u8], seqs: &[(Vec<u8>, bool)], index: &[(u64, u32, u32)]) -> Vec<Placement> {
    let mut out = Vec::new();
    let l = seg.len();
    if l < PLACE_K {
        return out;
    }
    for reverse in [false, true] {
        let s: Vec<u8> = if reverse { revcomp(seg) } else { seg.to_vec() };
        // the first clean k-mer, and its offset
        let Some((o, x)) = (0..=l - PLACE_K).find_map(|i| forward_code(&s, i).map(|x| (i, x))) else { return out };
        let from = index.partition_point(|e| e.0 < x);
        for &(y, q, p) in &index[from..] {
            if y != x {
                break;
            }
            let (seq, bases, circular) = (q as usize, &seqs[q as usize].0, seqs[q as usize].1);
            let len = bases.len() as u64;
            let p = p as u64;
            let start = if p >= o as u64 {
                p - o as u64
            } else if circular {
                p + len - o as u64
            } else {
                continue;
            };
            if !circular && start + l as u64 > len {
                continue;
            }
            let same = (0..l).all(|i| bases[((start + i as u64) % len) as usize] == s[i]);
            if same {
                out.push(Placement { seq, start, end: start + l as u64, reverse });
            }
            if out.len() >= MAX_PLACEMENTS {
                return out;
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// The place a walk arrives at, leaving placement `p` of a segment it reads
/// reverse complemented or not.
fn out_point(p: &Placement, read_reverse: bool, len: u64, circular: bool) -> Point {
    let forward = p.reverse == read_reverse;
    let norm = |x: u64| if circular && len > 0 { x % len } else { x };
    if forward { Point { seq: p.seq, pos: norm(p.end), forward } } else { Point { seq: p.seq, pos: norm(p.start), forward } }
}

/// A walk's place moved `n` bases on along it.
fn along(p: Point, n: u64, len: u64, circular: bool) -> Point {
    let pos = if p.forward {
        p.pos + n
    } else if circular && len > 0 {
        p.pos + len - n % len
    } else {
        p.pos.saturating_sub(n)
    };
    Point { pos: if circular && len > 0 { pos % len } else { pos }, ..p }
}

/// The place a walk goes on at, entering placement `p` of a segment past its
/// first `overlap` bases (as read).
fn into_point(p: &Placement, read_reverse: bool, overlap: u64, len: u64, circular: bool) -> Point {
    let forward = p.reverse == read_reverse;
    let norm = |x: u64| if circular && len > 0 { x % len } else { x };
    if forward {
        Point { seq: p.seq, pos: norm(p.start + overlap), forward }
    } else if circular && len > 0 {
        Point { seq: p.seq, pos: (p.end + len - overlap % len) % len, forward }
    } else {
        Point { seq: p.seq, pos: p.end.saturating_sub(overlap), forward }
    }
}

impl Graph {
    /// Reads a GFA as the graph of compartment `comp`, places its segments on
    /// the compartment's sequences, and finds its isoform joins and low pieces.
    pub fn read(path: impl AsRef<Path>, comps: &Compartments, comp: usize) -> Result<Graph> {
        let c = &comps.list[comp];
        Graph::read_on(path, &c.genome, &c.circular, comp)
    }

    /// [`Graph::read`] against any sequences (`genome`, each circular or not),
    /// as compartment number `comp`: the organelle's assembled sequence
    /// without a nuclear assembly.
    pub fn read_on(path: impl AsRef<Path>, genome: &mmat::Genome, circular: &[bool], comp: usize) -> Result<Graph> {
        let path = path.as_ref();
        let input = |e: gfatk::Error| Error::Input { path: path.to_path_buf(), source: anyhow::Error::new(e) };
        let gfa = gfatk::Gfa::open(path).map_err(input)?;
        let mut segments: Vec<Segment> = Vec::with_capacity(gfa.segment_count());
        for s in gfa.segments() {
            let seq: Vec<u8> = s.sequence().to_ascii_uppercase();
            if seq.is_empty() || seq == b"*" {
                return Err(Error::Invalid(format!("{}: segment {} has no sequence", path.display(), String::from_utf8_lossy(s.name()))));
            }
            let depth = depth_of(&s, seq.len());
            segments.push(Segment { name: String::from_utf8_lossy(s.name()).into_owned(), seq, depth, placements: Vec::new(), low: false, piece: None });
        }
        let mut links = Vec::with_capacity(gfa.links().len());
        for l in gfa.links() {
            let overlap = gfa.overlap_of(l).map_err(input)? as u64;
            links.push(Link {
                from: l.from().index(),
                from_reverse: l.from_orient().is_reverse(),
                to: l.to().index(),
                to_reverse: l.to_orient().is_reverse(),
                overlap,
                kind: LinkKind::Unplaced,
                doubled: false,
            });
        }
        Ok(Graph::new(path.to_path_buf(), genome, circular, comp, segments, links))
    }

    /// A graph from its segments (with names, bases and depths) and links,
    /// placed on `genome`'s sequences (each circular or not) as compartment
    /// number `comp` (see [`Graph::read`]).
    pub fn new(path: PathBuf, genome: &mmat::Genome, circular: &[bool], comp: usize, mut segments: Vec<Segment>, mut links: Vec<Link>) -> Graph {
        let seqs: Vec<(Vec<u8>, bool)> = (0..genome.len())
            .map(|s| {
                let mut v = Vec::new();
                genome.letters(s, 0, genome.seq_len(s), &mut v);
                v.make_ascii_uppercase();
                (v, circular[s])
            })
            .collect();
        // every forward k-mer of the sequences, with its place (over the origin of a circular one)
        let mut index: Vec<(u64, u32, u32)> = Vec::new();
        for (q, (bases, circular)) in seqs.iter().enumerate() {
            let n = bases.len();
            let ext: Vec<u8> = if *circular && n > 0 { bases.iter().chain(bases.iter().take(PLACE_K - 1)).copied().collect() } else { bases.clone() };
            let starts = if *circular { n } else { n.saturating_sub(PLACE_K - 1) };
            for i in 0..starts {
                if let Some(x) = forward_code(&ext, i) {
                    index.push((x, q as u32, i as u32));
                }
            }
        }
        index.sort_unstable();
        for s in &mut segments {
            s.placements = place(&s.seq, &seqs, &index);
        }
        // the graph's depth: length-weighted median over the placed segments (all, if none is)
        let weighted = |placed: bool| -> Option<f64> {
            let mut v: Vec<(f64, u64)> =
                segments.iter().filter(|s| !placed || !s.placements.is_empty()).filter_map(|s| s.depth.map(|d| (d, s.seq.len() as u64))).collect();
            v.sort_by(|a, b| a.0.total_cmp(&b.0));
            let total: u64 = v.iter().map(|x| x.1).sum();
            let mut acc = 0;
            for (d, w) in v {
                acc += w;
                if 2 * acc >= total {
                    return Some(d);
                }
            }
            None
        };
        let depth = weighted(true).or_else(|| weighted(false));
        // links: assembled, isoform, open or unplaced; the isoform and open joins
        let mut joins = Vec::new();
        for (i, l) in links.iter_mut().enumerate() {
            let (a, b) = (&segments[l.from], &segments[l.to]);
            if a.placements.is_empty() || b.placements.is_empty() {
                l.kind = LinkKind::Unplaced;
                continue;
            }
            let mut pairs = Vec::new();
            let (mut assembled, mut doubled, mut open) = (false, false, false);
            for pa in &a.placements {
                let (len, circular) = (seqs[pa.seq].0.len() as u64, seqs[pa.seq].1);
                let out = out_point(pa, l.from_reverse, len, circular);
                // the walk leaves a linear sequence at its end (as read)
                let at_end = !circular && if pa.reverse == l.from_reverse { pa.end == len } else { pa.start == 0 };
                for pb in &b.placements {
                    let (len_b, circular_b) = (seqs[pb.seq].0.len() as u64, seqs[pb.seq].1);
                    let into = into_point(pb, l.to_reverse, l.overlap, len_b, circular_b);
                    let at_start = !circular_b && if pb.reverse == l.to_reverse { pb.start == 0 } else { pb.end == len_b };
                    open |= at_end && at_start;
                    if out == into {
                        assembled = true;
                    } else if l.overlap > 0 && into == along(out, l.overlap, len, circular) {
                        // the assembled sequence holds the overlap twice
                        doubled = true;
                    }
                    pairs.push((out, into));
                }
            }
            if assembled || doubled {
                l.kind = LinkKind::Assembled;
                l.doubled = doubled && !assembled;
                continue;
            }
            l.kind = if open { LinkKind::Open } else { LinkKind::Isoform };
            let sign = |r: bool| if r { '-' } else { '+' };
            let label = format!("{}{}>{}{}", a.name, sign(l.from_reverse), b.name, sign(l.to_reverse));
            pairs.sort_unstable();
            pairs.dedup();
            for (out, into) in pairs.into_iter().take(MAX_PLACEMENTS) {
                joins.push(Join { comp, link: i, out, into, label: label.clone() });
            }
        }
        let mut g = Graph { comp, path, segments, links, depth, joins, pieces: Vec::new() };
        g.mark_low();
        g
    }

    /// Judges the segments' depths against `depth` in place of the graph's
    /// own (see the module notes): the low segments and pieces again.
    pub fn set_depth(&mut self, depth: f64) {
        self.depth = Some(depth);
        self.mark_low();
    }

    /// The low segments and the pieces they make, from the graph's depth.
    fn mark_low(&mut self) {
        let (segments, links, depth) = (&mut self.segments, &self.links, self.depth);
        for s in segments.iter_mut() {
            s.low = depth.is_some_and(|g| s.depth.is_some_and(|d| d < LOW_DEPTH * g));
            s.piece = None;
        }
        let n = segments.len();
        let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        for (i, l) in links.iter().enumerate() {
            adj[l.from].push((l.to, i));
            adj[l.to].push((l.from, i));
        }
        let mut pieces: Vec<Piece> = Vec::new();
        for first in 0..n {
            if !segments[first].low || segments[first].piece.is_some() {
                continue;
            }
            let id = pieces.len();
            let mut members = vec![first];
            segments[first].piece = Some(id);
            let mut stack = vec![first];
            while let Some(x) = stack.pop() {
                for &(y, _) in &adj[x] {
                    if segments[y].low && segments[y].piece.is_none() {
                        segments[y].piece = Some(id);
                        members.push(y);
                        stack.push(y);
                    }
                }
            }
            members.sort_unstable();
            let set: HashSet<usize> = members.iter().copied().collect();
            let mut boundary: Vec<(usize, bool)> = Vec::new();
            for &m in &members {
                for &(y, li) in &adj[m] {
                    if !set.contains(&y) {
                        boundary.push((li, links[li].to == m));
                    }
                }
            }
            boundary.sort_unstable();
            boundary.dedup();
            let bp: u64 = members.iter().map(|&m| segments[m].seq.len() as u64).sum();
            let dsum: f64 = members.iter().filter_map(|&m| segments[m].depth.map(|d| d * segments[m].seq.len() as f64)).sum();
            let placed_bp = members.iter().filter(|&&m| !segments[m].placements.is_empty()).map(|&m| segments[m].seq.len() as u64).sum();
            pieces.push(Piece {
                embedded: !boundary.is_empty() && bp <= EMBEDDED_MAX,
                depth: depth.map(|_| dsum / bp.max(1) as f64),
                segments: members,
                bp,
                placed_bp,
                boundary,
            });
        }
        self.pieces = pieces;
    }

    /// A link as the tables name it: `u8+>u10-`.
    pub fn label(&self, link: usize) -> String {
        let l = &self.links[link];
        let sign = |r: bool| if r { '-' } else { '+' };
        format!("{}{}>{}{}", self.segments[l.from].name, sign(l.from_reverse), self.segments[l.to].name, sign(l.to_reverse))
    }

    /// Assembled links whose overlap the assembled sequence holds twice.
    pub fn doubled(&self) -> usize {
        self.links.iter().filter(|l| l.doubled).count()
    }

    /// The segments placed on the assembled sequence, and the links of each kind.
    pub fn counts(&self) -> (usize, [usize; 4]) {
        let placed = self.segments.iter().filter(|s| !s.placements.is_empty()).count();
        let mut kinds = [0; 4];
        for l in &self.links {
            kinds[l.kind as usize] += 1;
        }
        (placed, kinds)
    }

    /// The bases a walk reads through a link, around where its second
    /// segment departs from what the first allows (at the first base past
    /// their overlap, `entering`) or its first from what the second allows
    /// (the last base before their overlap): `side` bases each side of that
    /// place, as two-bit codes, and the place's index in them.
    fn join_window(&self, link: usize, entering: bool, side: usize) -> (Vec<u8>, usize) {
        let l = &self.links[link];
        let read = |s: usize, r: bool| -> Vec<u8> {
            let b = &self.segments[s].seq;
            if r { revcomp(b) } else { b.clone() }
        };
        let (a, b) = (read(l.from, l.from_reverse), read(l.to, l.to_reverse));
        let o = (l.overlap as usize).min(b.len());
        let mut walk = a;
        let at_join = walk.len();
        walk.extend_from_slice(&b[o..]);
        // entering: the second segment's first base past the overlap; else the first's last before it
        let at = if entering { at_join } else { at_join.saturating_sub(o) };
        let lo = at.saturating_sub(side);
        let hi = (at + side).min(walk.len());
        (walk[lo..hi].iter().map(|&c| code(c)).collect(), at - lo)
    }

    /// The windows whose k-mers [`Graph::assess`] needs counted, for k-mers
    /// of `k`: each low segment's bases, then each piece's boundary joins,
    /// then the bases of the segments at the graph's depth.
    pub fn windows(&self, k: usize) -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        for p in &self.pieces {
            for &s in &p.segments {
                out.push(self.segments[s].seq.iter().map(|&c| code(c)).collect());
            }
        }
        for p in &self.pieces {
            for &(li, entering) in &p.boundary {
                out.push(self.join_window(li, entering, JOIN_SIDE + k).0);
            }
        }
        for s in self.segments.iter().filter(|s| !s.low) {
            out.push(s.seq.iter().map(|&c| code(c)).collect());
        }
        out
    }

    /// Each piece's verdict from the [`Profile`]s of [`Graph::windows`] (in
    /// that order), at k-mer length `k`: `depth` is the nucleus's over its
    /// `ploidy` copies; `nuclear` and `plastid` the indices of the nucleus and the
    /// plastid in the profiles' copies, when they have them (without a
    /// nuclear assembly nothing is known of nuclear copies); the organelle's
    /// own depth is the median count of the k-mers of the segments at the
    /// graph's depth.
    pub fn assess(&self, profiles: &[Profile], k: usize, depth: f64, ploidy: u32, nuclear: Option<usize>, plastid: Option<usize>) -> Assessment {
        let low_windows: usize = self.pieces.iter().map(|p| p.segments.len()).sum();
        let join_windows: usize = self.pieces.iter().map(|p| p.boundary.len()).sum();
        assert_eq!(profiles.len(), low_windows + join_windows + self.segments.iter().filter(|s| !s.low).count(), "a profile for each window");
        let (lows, rest) = profiles.split_at(low_windows);
        let (joins, normal) = rest.split_at(join_windows);
        // the k-mers of the segments at the graph's depth, and their median count: the organelle's depth
        let mut normal_set: HashSet<u128> = HashSet::new();
        let mut normal_counts: Vec<f64> = Vec::new();
        for (s, p) in self.segments.iter().filter(|s| !s.low).zip(normal) {
            let codes: Vec<u8> = s.seq.iter().map(|&c| code(c)).collect();
            for (i, count) in p.reads.iter().enumerate() {
                if let Some(x) = canonical_at(&codes, i, k) {
                    normal_set.insert(x);
                    if i % 50 == 0 {
                        normal_counts.extend(count.map(|c| c as f64));
                    }
                }
            }
        }
        let organelle = median(&mut normal_counts).unwrap_or(0.0);
        let mut out = Vec::new();
        let (mut li, mut ji) = (0, 0);
        for piece in &self.pieces {
            let mut own: Vec<f64> = Vec::new();
            let (mut in_nucleus, mut elsewhere, mut kmers) = (0usize, vec![0usize; lows.first().map_or(0, |p| p.compartments)], 0usize);
            let mut nuclear_copies: Vec<f64> = Vec::new();
            for &s in &piece.segments {
                let p = &lows[li];
                li += 1;
                let codes: Vec<u8> = self.segments[s].seq.iter().map(|&c| code(c)).collect();
                for i in 0..codes.len().saturating_sub(k - 1) {
                    let Some(x) = canonical_at(&codes, i, k) else { continue };
                    if normal_set.contains(&x) {
                        continue;
                    }
                    kmers += 1;
                    own.push(p.reads[i].unwrap_or(0) as f64);
                    let cp = p.copies_at(i);
                    for (c, &n) in cp.iter().enumerate() {
                        if n > 0 {
                            elsewhere[c] += 1;
                        }
                    }
                    if let Some(nc) = nuclear {
                        if cp[nc] > 0 {
                            in_nucleus += 1;
                        }
                        nuclear_copies.push(cp[nc] as f64);
                    }
                }
            }
            let mut join_rows = Vec::new();
            for &(link, entering) in &piece.boundary {
                let p = &joins[ji];
                ji += 1;
                // the k-mers crossing into the departing base: holding it and the one before
                let (_, at) = self.join_window(link, entering, JOIN_SIDE + k);
                let crossing: Vec<u32> = ((at + 1).saturating_sub(k)..at).filter_map(|i| p.reads.get(i).copied().flatten()).collect();
                let missing = crossing.iter().filter(|&&c| c == 0).count();
                let mut v: Vec<f64> = crossing.iter().map(|&c| c as f64).collect();
                join_rows.push((crossing.len(), missing, median(&mut v)));
            }
            let read_depth = median(&mut own);
            let share = |n: usize| if kmers == 0 { None } else { Some(n as f64 / kmers as f64) };
            let nuclear_share = nuclear.and_then(|_| share(in_nucleus));
            let shares: Vec<Option<f64>> = elsewhere.iter().map(|&n| share(n)).collect();
            let nuclear_copies = median(&mut nuclear_copies);
            let tested: Vec<&(usize, usize, Option<f64>)> = join_rows.iter().filter(|j| j.0 * 2 >= k - 1).collect();
            let unsupported = tested.iter().filter(|j| j.1 * 4 >= j.0).count();
            let plastid_share = plastid.and_then(|p| shares.get(p).copied().flatten());
            let verdict = if plastid_share.is_some_and(|s| s >= 0.5) && read_depth.is_some_and(|d| d >= 1.0) && unsupported < tested.len().max(1) {
                Verdict::PlastidCopy
            } else {
                verdict(read_depth, kmers, tested.len(), unsupported, nuclear_share, nuclear_copies, depth, ploidy, organelle)
            };
            out.push(PieceEvidence { kmers, read_depth, nuclear_share, shares, plastid_share, joins: tested.len(), unsupported, verdict });
        }
        Assessment { depth, organelle, pieces: out }
    }
}

/// A walk through a side path: from a segment at the graph's depth through
/// the piece's segments into another at the graph's depth, as a molecule
/// holding the piece reads ([`Graph::walks`]). Reads that cross its middle
/// from one of those segments to the other hold the piece's arrangement
/// ([`crate::spans`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Walk {
    /// The piece (an index into [`Graph::pieces`]).
    pub piece: usize,
    /// Its segments, oriented, as the tables name them: `u174-,u10+,u61-`.
    pub label: String,
    /// Its bases (upper case), from up to the flank asked for before the
    /// middle to as far past it: past the segments either side, on along the
    /// graph's-depth segments while each has one such neighbour that way.
    pub bases: Vec<u8>,
    /// The middle, `bases[middle.0..middle.1]`. Where the segments entering
    /// and leaving the piece overlap on the walk, it is that overlap: bases
    /// both hold, a repeat the piece switches across (shorter than the k of
    /// an assembler's graph, which leaves it so; a piece with no k-mer of its
    /// own is one). Otherwise it is what lies between them: the piece's own
    /// bases, or the bases the segments next to them leave out.
    pub middle: (usize, usize),
}

impl Graph {
    /// `genome` (the compartment's assembled sequences) with every low
    /// segment's placements masked (N): the forms the graph's depth reads.
    /// A walk's anchors are counted there ([`crate::spans`]); an
    /// assembler may write the recombinant forms out as small circles of
    /// low segments, which hold the flanks again.
    pub fn masked(&self, genome: &mmat::Genome) -> mmat::Genome {
        let mut seqs: Vec<(Vec<u8>, Vec<u8>)> = (0..genome.len())
            .map(|s| {
                let mut v = Vec::new();
                genome.letters(s, 0, genome.seq_len(s), &mut v);
                (genome.name(s).as_bytes().to_vec(), v)
            })
            .collect();
        for seg in self.segments.iter().filter(|s| s.low) {
            for p in &seg.placements {
                let v = &mut seqs[p.seq].1;
                let n = v.len().max(1) as u64;
                for x in p.start..p.end {
                    v[(x % n) as usize] = b'N';
                }
            }
        }
        mmat::Genome::from_seqs(seqs.iter().map(|(n, s)| (n.as_slice(), s.as_slice())))
    }

    /// Each embedded piece's walks from a segment at the graph's depth to
    /// another (at most [`MAX_WALKS`] a piece; a walk and its reverse
    /// complement once, as the one whose label sorts first), with up to
    /// `flank` bases either side of the middle. A piece linked to the rest
    /// of the graph on one side only has none.
    pub fn walks(&self, flank: usize) -> Vec<Walk> {
        let n = self.segments.len();
        // oriented segments, 2 * segment + reversed: the steps out of and into each, with their overlaps
        let mut out: Vec<Vec<(usize, usize)>> = vec![Vec::new(); 2 * n];
        let mut into: Vec<Vec<(usize, usize)>> = vec![Vec::new(); 2 * n];
        for l in &self.links {
            let (a, b, o) = (2 * l.from + usize::from(l.from_reverse), 2 * l.to + usize::from(l.to_reverse), l.overlap as usize);
            for (x, y) in [(a, b), (b ^ 1, a ^ 1)] {
                if !out[x].contains(&(y, o)) {
                    out[x].push((y, o));
                    into[y].push((x, o));
                }
            }
        }
        let bases = |o: usize| -> Vec<u8> {
            let s = &self.segments[o / 2].seq;
            if o % 2 == 1 { revcomp(s) } else { s.clone() }
        };
        let name = |o: usize| format!("{}{}", self.segments[o / 2].name, if o % 2 == 1 { '-' } else { '+' });
        let main = |o: usize| !self.segments[o / 2].low;
        let mut walks = Vec::new();
        for (pi, p) in self.pieces.iter().enumerate() {
            if !p.embedded {
                continue;
            }
            let inside = |o: usize| self.segments[o / 2].piece == Some(pi);
            // each path: oriented segments, each with its overlap with the one before
            let mut paths: Vec<Vec<(usize, usize)>> = Vec::new();
            let mut seen: HashSet<String> = HashSet::new();
            let mut steps = 0usize;
            'piece: for &s in &p.segments {
                for o in [2 * s, 2 * s + 1] {
                    for &(prev, ov) in into[o].iter().filter(|x| main(x.0)) {
                        let mut stack = vec![vec![(prev, 0), (o, ov)]];
                        while let Some(path) = stack.pop() {
                            steps += 1;
                            if steps > 100_000 {
                                break 'piece;
                            }
                            let last = path[path.len() - 1].0;
                            for &(next, ov) in &out[last] {
                                let mut q = path.clone();
                                q.push((next, ov));
                                if inside(next) {
                                    if path.iter().all(|x| x.0 / 2 != next / 2) {
                                        stack.push(q);
                                    }
                                    continue;
                                }
                                if !main(next) {
                                    continue;
                                }
                                // the walk read the other way: the reverse complements, in reverse
                                let r: Vec<(usize, usize)> = (0..q.len()).rev().map(|i| (q[i].0 ^ 1, if i + 1 < q.len() { q[i + 1].1 } else { 0 })).collect();
                                let label = |w: &[(usize, usize)]| w.iter().map(|x| name(x.0)).collect::<Vec<_>>().join(",");
                                let (lq, lr) = (label(&q), label(&r));
                                let (w, l) = if lr < lq { (r, lr) } else { (q, lq) };
                                if seen.insert(l) {
                                    paths.push(w);
                                    if paths.len() >= MAX_WALKS {
                                        break 'piece;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            paths.sort_by_cached_key(|w| w.iter().map(|x| name(x.0)).collect::<Vec<_>>().join(","));
            for w in paths {
                let mut seq = bases(w[0].0);
                let entering_end = seq.len();
                let mut leaving_start = 0;
                for (i, &(x, ov)) in w.iter().enumerate().skip(1) {
                    let b = bases(x);
                    let ov = ov.min(b.len()).min(seq.len());
                    if i + 1 == w.len() {
                        leaving_start = seq.len() - ov;
                    }
                    seq.extend_from_slice(&b[ov..]);
                }
                let (mut m0, mut m1) = (entering_end.min(leaving_start), entering_end.max(leaving_start));
                // on along the graph's-depth segments, while there is one that way
                let (mut first, mut last) = (w[0].0, w[w.len() - 1].0);
                let mut before: Vec<Vec<u8>> = Vec::new();
                let (mut ahead, mut got) = (0usize, 0usize);
                for _ in 0..64 {
                    if m0 + ahead >= flank {
                        break;
                    }
                    let prev: Vec<&(usize, usize)> = into[first].iter().filter(|x| main(x.0)).collect();
                    let [&(x, ov)] = prev[..] else { break };
                    let b = bases(x);
                    let add = b[..b.len() - ov.min(b.len())].to_vec();
                    if add.is_empty() {
                        break;
                    }
                    ahead += add.len();
                    before.push(add);
                    first = x;
                }
                let mut whole: Vec<u8> = before.into_iter().rev().flatten().collect();
                whole.extend_from_slice(&seq);
                (m0, m1) = (m0 + ahead, m1 + ahead);
                for _ in 0..64 {
                    if whole.len() - m1 >= flank || got >= flank {
                        break;
                    }
                    let next: Vec<&(usize, usize)> = out[last].iter().filter(|x| main(x.0)).collect();
                    let [&(x, ov)] = next[..] else { break };
                    let b = bases(x);
                    let add = &b[ov.min(b.len())..];
                    if add.is_empty() {
                        break;
                    }
                    got += add.len();
                    whole.extend_from_slice(add);
                    last = x;
                }
                let (lo, hi) = (m0.saturating_sub(flank), (m1 + flank).min(whole.len()));
                let label = w.iter().map(|x| name(x.0)).collect::<Vec<_>>().join(",");
                walks.push(Walk { piece: pi, label, bases: whole[lo..hi].to_vec(), middle: (m0 - lo, m1 - lo) });
            }
        }
        walks
    }
}

/// What the reads say of a graph's low pieces ([`Graph::assess`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Assessment {
    /// The nucleus's depth over all its copies.
    pub depth: f64,
    /// The organelle's: the median read count of its graph-depth segments' k-mers.
    pub organelle: f64,
    /// Per piece, in [`Graph::pieces`] order.
    pub pieces: Vec<PieceEvidence>,
}

/// What the reads say of one low piece.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct PieceEvidence {
    /// Its own k-mers: in none of the graph-depth segments.
    pub kmers: usize,
    /// Their median count in the reads.
    pub read_depth: Option<f64>,
    /// The share of them in the nuclear assembly (with one).
    pub nuclear_share: Option<f64>,
    /// The share of them in each compartment of the assembly (or of the
    /// profiles' genomes), by compartment.
    pub shares: Vec<Option<f64>>,
    /// The share of them in the plastid (with one).
    pub plastid_share: Option<f64>,
    /// Joins to the rest of the graph tested (with enough clean k-mers).
    pub joins: usize,
    /// Of them, a quarter or more of the crossing k-mers absent from the reads.
    pub unsupported: usize,
    /// What it is.
    pub verdict: Verdict,
}

/// What a low piece is, by the reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Verdict {
    /// At the nucleus's depth and in the nuclear assembly: a nuclear copy of
    /// organelle DNA taken into the graph.
    NuclearCopy,
    /// At the nucleus's depth, not in the nuclear assembly (or with none): a
    /// nuclear copy the assembly lacks, or an organelle form as rare as one.
    NuclearDepth,
    /// Above the nucleus's depth, below half the organelle's: a minor form
    /// of the organelle (an isoform, heteroplasmy).
    MinorOrganelle,
    /// At half the organelle's depth or more: as common as the organelle's
    /// main forms (the graph's depths misjudged it).
    Organelle,
    /// Present, under half of one nuclear haplotype's depth (a quarter of
    /// the nucleus's in a diploid).
    Low,
    /// Its own k-mers absent, or no join of it to the rest of the graph in
    /// the reads: the graph made it.
    Absent,
    /// Most of its own k-mers are the plastid's: plastid DNA in the graph
    /// (an MTPT's other copies, or plastid reads taken in).
    PlastidCopy,
    /// No k-mer of its own: every k-mer of it is in the segments at the
    /// graph's depth, so it differs from them only in how it joins what they
    /// hold (a recombination across a repeat longer than k), which k-mers
    /// can't test; reads spanning it could.
    Shared,
    /// No reads.
    Untested,
}

impl Verdict {
    /// The name in `sidepaths.tsv`.
    pub fn name(self) -> &'static str {
        match self {
            Verdict::NuclearCopy => "nuclear_copy",
            Verdict::NuclearDepth => "nuclear_depth",
            Verdict::MinorOrganelle => "minor_organelle",
            Verdict::Organelle => "organelle",
            Verdict::Low => "low",
            Verdict::Absent => "absent",
            Verdict::PlastidCopy => "plastid_copy",
            Verdict::Shared => "shared",
            Verdict::Untested => "untested",
        }
    }
}

/// A piece's verdict: `read_depth` the median count of its `kmers` own
/// k-mers; `joins` tested, `unsupported` of them; `nuclear_share` of its
/// k-mers in the nuclear assembly (with one) and their median copies there;
/// `depth` the nucleus's over its `ploidy` copies, `organelle` the organelle's.
#[allow(clippy::too_many_arguments)]
pub fn verdict(
    read_depth: Option<f64>,
    kmers: usize,
    joins: usize,
    unsupported: usize,
    nuclear_share: Option<f64>,
    nuclear_copies: Option<f64>,
    depth: f64,
    ploidy: u32,
    organelle: f64,
) -> Verdict {
    if kmers == 0 {
        return Verdict::Shared;
    }
    let Some(d) = read_depth else { return Verdict::Untested };
    if d < 1.0 || (joins > 0 && unsupported == joins) {
        return Verdict::Absent;
    }
    let n = depth.max(1e-9);
    if d < 0.5 * n / ploidy.max(1) as f64 {
        return Verdict::Low;
    }
    let in_nucleus = nuclear_share.is_some_and(|s| s >= 0.5);
    let copies = if in_nucleus { nuclear_copies.unwrap_or(1.0).round().max(1.0) } else { 1.0 };
    if d <= 1.5 * copies * n {
        return if in_nucleus { Verdict::NuclearCopy } else { Verdict::NuclearDepth };
    }
    if organelle > 0.0 && d >= 0.5 * organelle { Verdict::Organelle } else { Verdict::MinorOrganelle }
}

/// Reads sequences (FASTA, FASTQ or GenBank/EMBL; any compression mmft
/// reads) into a genome: an organelle's assembled sequences, for a graph
/// read without a nuclear assembly ([`Graph::read_on`]).
pub fn read_sequences(path: &Path, threads: usize) -> Result<mmat::Genome> {
    let input = |e: anyhow::Error| Error::Input { path: path.to_path_buf(), source: e };
    let mut r = mmft::open_with_threads(path, threads).map_err(input)?;
    let mut seqs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    while let Some(rec) = r.next().map_err(input)? {
        seqs.push((rec.id().to_vec(), rec.bases().into_owned()));
    }
    if seqs.is_empty() {
        return Err(Error::Invalid(format!("{}: no sequences", path.display())));
    }
    Ok(mmat::Genome::from_seqs(seqs.iter().map(|(n, s)| (n.as_slice(), s.as_slice()))))
}

/// A walk's place on a sequence of `len` bases, within `tol` of another
/// (round the origin of a circular one).
pub fn near(a: Point, b: Point, tol: u64, len: u64, circular: bool) -> bool {
    if a.seq != b.seq || a.forward != b.forward {
        return false;
    }
    let d = a.pos.abs_diff(b.pos);
    let d = if circular && len > 0 { d.min(len - d.min(len)) } else { d };
    d <= tol
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use mmat::Genome;

    /// Random bases, seeded.
    fn bases(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize]
            })
            .collect()
    }

    fn comps(mt: &[u8]) -> Compartments {
        let nuc = Genome::from_seqs([("chr1", bases(1, 5_000))]);
        let m = Genome::from_seqs([("mt", mt.to_vec())]);
        Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", m, vec![true], vec![Source::Header]),
        ])
        .unwrap()
    }

    fn seg(name: &str, seq: &[u8], depth: f64) -> Segment {
        Segment { name: name.into(), seq: seq.to_vec(), depth: Some(depth), placements: Vec::new(), low: false, piece: None }
    }

    fn link(from: usize, fr: bool, to: usize, tr: bool, overlap: u64) -> Link {
        Link { from, from_reverse: fr, to, to_reverse: tr, overlap, kind: LinkKind::Unplaced, doubled: false }
    }

    #[test]
    fn segments_are_placed_on_both_strands_and_over_the_origin() {
        let mt = bases(2, 10_000);
        let c = comps(&mt);
        // a: 0..4000; b: 4000..10000 reverse complemented; w: 9000..10000 + 0..1000, over the origin
        let a = seg("a", &mt[..4000], 100.0);
        let b = seg("b", &revcomp(&mt[4000..]), 100.0);
        let mut over = mt[9000..].to_vec();
        over.extend_from_slice(&mt[..1000]);
        let w = seg("w", &over, 100.0);
        let x = seg("x", &bases(3, 2000), 10.0);
        let g = Graph::new("t.gfa".into(), &c.list[1].genome, &c.list[1].circular, 1, vec![a, b, w, x], vec![]);
        assert_eq!(g.segments[0].placements, [Placement { seq: 0, start: 0, end: 4000, reverse: false }]);
        assert_eq!(g.segments[1].placements, [Placement { seq: 0, start: 4000, end: 10_000, reverse: true }]);
        assert_eq!(g.segments[2].placements, [Placement { seq: 0, start: 9000, end: 11_000, reverse: false }]);
        assert!(g.segments[3].placements.is_empty());
        // the graph's depth from the placed segments; x is low, a piece of its own, unlinked
        assert_eq!(g.depth, Some(100.0));
        assert!(g.segments[3].low && !g.segments[0].low);
        assert_eq!(g.pieces.len(), 1);
        assert!(!g.pieces[0].embedded);
    }

    #[test]
    fn links_are_assembled_isoform_or_unplaced() {
        let mt = bases(4, 9_000);
        let c = comps(&mt);
        // three segments around the circle, with 0 and 50-base overlaps, an isoform link a -> c
        // skipping b, and a side path s between a and b
        let a = seg("a", &mt[..3000], 100.0);
        let b = seg("b", &mt[2950..6000], 100.0);
        let cc = seg("c", &mt[6000..], 100.0);
        let s = seg("s", &bases(5, 800), 8.0);
        let links = vec![
            link(0, false, 1, false, 50),
            link(1, false, 2, false, 0),
            link(2, false, 0, false, 0),
            link(0, false, 2, false, 0),
            link(0, false, 3, false, 0),
            link(3, false, 1, false, 0),
        ];
        let g = Graph::new("t.gfa".into(), &c.list[1].genome, &c.list[1].circular, 1, vec![a, b, cc, s], links);
        let kinds: Vec<LinkKind> = g.links.iter().map(|l| l.kind).collect();
        use LinkKind::*;
        assert_eq!(kinds, [Assembled, Assembled, Assembled, Isoform, Unplaced, Unplaced]);
        // the isoform join leaves at 3,000 going on at 6,000, forward
        assert_eq!(g.joins.len(), 1);
        let j = &g.joins[0];
        assert_eq!((j.out, j.into), (Point { seq: 0, pos: 3000, forward: true }, Point { seq: 0, pos: 6000, forward: true }));
        assert_eq!(j.label, "a+>c+");
        // walked the other way: arriving at 6,000 going down, on at 3,000 going down
        let r = j.reversed();
        assert_eq!((r.out, r.into), (Point { seq: 0, pos: 6000, forward: false }, Point { seq: 0, pos: 3000, forward: false }));
        // the side path is one embedded piece with two joins to the rest
        assert_eq!(g.pieces.len(), 1);
        assert!(g.pieces[0].embedded);
        assert_eq!(g.pieces[0].boundary, [(4, true), (5, false)]);
        // a link read on the other strand: c- -> a- is the same isoform, walked down
        let g2 = Graph::new("t.gfa".into(), &c.list[1].genome, &c.list[1].circular, 1, g.segments.iter().map(|s| seg(&s.name, &s.seq, s.depth.unwrap())).collect(), vec![link(2, true, 0, true, 0)]);
        assert_eq!(g2.links[0].kind, Isoform);
        assert_eq!((g2.joins[0].out, g2.joins[0].into), (r.out, r.into));
        // two linear contigs: the link from the end of one to the start of the other is open (a
        // join the contigs leave open), read on either strand; a link into the middle of a contig
        // is an isoform's
        let p = bases(7, 4_000);
        let lin = Compartments::new(vec![
            Compartment::new("nuclear", Genome::from_seqs([("chr1", bases(1, 5_000))]), vec![false], vec![Source::Default]),
            Compartment::new("mito", Genome::from_seqs([("c1", p[..2000].to_vec()), ("c2", p[2000..].to_vec())]), vec![false, false], vec![Source::Header, Source::Header]),
        ])
        .unwrap();
        let (x, y, z) = (seg("x", &p[..2000], 100.0), seg("y", &p[2000..3000], 100.0), seg("z", &p[3000..], 100.0));
        let links = vec![link(0, false, 1, false, 0), link(1, true, 0, true, 0), link(1, false, 2, false, 0), link(0, false, 2, false, 0)];
        let g3 = Graph::new("t.gfa".into(), &lin.list[1].genome, &lin.list[1].circular, 1, vec![x, y, z], links);
        let kinds: Vec<LinkKind> = g3.links.iter().map(|l| l.kind).collect();
        assert_eq!(kinds, [Open, Open, Assembled, Isoform]);
        assert_eq!(g3.counts(), (3, [1, 1, 2, 0]));
        assert_eq!(g3.joins.len(), 3);
    }

    #[test]
    fn join_windows_hold_the_departing_base() {
        let mt = bases(6, 6_000);
        let c = comps(&mt);
        let a = seg("a", &mt[..3000], 100.0);
        // s shares a's last 100 bases, then departs
        let mut sv = mt[2900..3000].to_vec();
        sv.extend_from_slice(&bases(7, 500));
        let s = seg("s", &sv, 5.0);
        let g = Graph::new("t.gfa".into(), &c.list[1].genome, &c.list[1].circular, 1, vec![a, s], vec![link(0, false, 1, false, 100)]);
        let (w, at) = g.join_window(0, true, 40);
        assert_eq!(w.len(), 80);
        // the base at `at` is s's first past the overlap; the one before is a's last
        assert_eq!(w[at], code(sv[100]));
        assert_eq!(w[at - 1], code(mt[2999]));
        let (w2, at2) = g.join_window(0, false, 40);
        assert_eq!(w2[at2], code(mt[2900]));
    }

    #[test]
    fn verdicts_follow_the_depths() {
        use Verdict::*;
        let (n, o) = (40.0, 2000.0);
        assert_eq!(verdict(Some(38.0), 500, 2, 0, Some(0.9), Some(1.0), n, 2, o), NuclearCopy);
        assert_eq!(verdict(Some(38.0), 500, 2, 0, Some(0.1), None, n, 2, o), NuclearDepth);
        assert_eq!(verdict(Some(38.0), 500, 2, 0, None, None, n, 2, o), NuclearDepth);
        // two nuclear copies, read twice as deep
        assert_eq!(verdict(Some(80.0), 500, 2, 0, Some(0.9), Some(2.0), n, 2, o), NuclearCopy);
        assert_eq!(verdict(Some(300.0), 500, 2, 0, Some(0.0), None, n, 2, o), MinorOrganelle);
        assert_eq!(verdict(Some(1500.0), 500, 2, 0, None, None, n, 2, o), Organelle);
        assert_eq!(verdict(Some(5.0), 500, 2, 0, None, None, n, 2, o), Low);
        // a tetraploid's copy on one haplotype of four is at a quarter of the depth, not low
        assert_eq!(verdict(Some(0.3 * n), 500, 2, 0, Some(0.9), Some(1.0), n, 4, o), NuclearCopy);
        assert_eq!(verdict(Some(0.2 * n), 500, 2, 0, Some(0.9), Some(1.0), n, 2, o), Low);
        assert_eq!(verdict(Some(0.0), 500, 2, 2, None, None, n, 2, o), Absent);
        assert_eq!(verdict(Some(30.0), 500, 2, 2, None, None, n, 2, o), Absent);
        assert_eq!(verdict(None, 0, 2, 0, None, None, n, 2, o), Shared);
        assert_eq!(verdict(None, 500, 2, 0, None, None, n, 2, o), Untested);
    }

    #[test]
    fn walks_cross_the_repeat_a_piece_switches_across() {
        // oatk's kind: l ends in a repeat r that m starts with, n ends in it and q starts with it;
        // the piece p is l's last 800 bases (500 + r) then q's first 500 past r, overlapping each
        let (u1, r, u2, u3, u4) = (bases(11, 2700), bases(12, 300), bases(13, 1500), bases(14, 1500), bases(15, 2000));
        let l = [&u1[..], &r].concat();
        let m = [&r[..], &u2].concat();
        let n = [&u3[..], &r].concat();
        let q = [&r[..], &u4].concat();
        let piece = [&u1[2200..], &r, &u4[..500]].concat();
        let mt = [&l[..], &u2, &n[..u3.len()], &q].concat();
        let c = comps(&mt);
        let segs = vec![seg("l", &l, 100.0), seg("m", &m, 100.0), seg("n", &n, 100.0), seg("q", &q, 100.0), seg("p", &piece, 10.0)];
        let links = vec![link(0, false, 1, false, 300), link(2, false, 3, false, 300), link(0, false, 4, false, 800), link(4, false, 3, false, 800)];
        let g = Graph::new("t.gfa".into(), &c.list[1].genome, &c.list[1].circular, 1, segs, links);
        assert_eq!(g.pieces.len(), 1);
        let w = g.walks(1000);
        assert_eq!(w.len(), 1);
        assert_eq!(w[0].label, "l+,p+,q+");
        // the middle is the repeat; a kilobase of l before it, of q after it
        assert_eq!(w[0].middle, (1000, 1300));
        assert_eq!(&w[0].bases[1000..1300], &r[..]);
        assert_eq!(&w[0].bases[..1000], &u1[1700..]);
        assert_eq!(&w[0].bases[1300..], &u4[..1000]);
        // the same links read on the other strand give the same walk
        let segs: Vec<Segment> = g.segments.iter().map(|s| seg(&s.name, &s.seq, s.depth.unwrap())).collect();
        let links = vec![link(1, true, 0, true, 300), link(3, true, 2, true, 300), link(4, true, 0, true, 800), link(3, true, 4, true, 800)];
        let g2 = Graph::new("t.gfa".into(), &c.list[1].genome, &c.list[1].circular, 1, segs, links);
        assert_eq!(g2.walks(1000), w);
    }

    #[test]
    fn walks_without_overlaps_hold_the_piece_and_reach_on_for_flank() {
        // the simulator's kind: a -> b -> d at the graph's depth, the piece p from b to c with no
        // overlaps; b is short, so the flank goes on into a, b's one neighbour before it
        let (a, b, d, c, x) = (bases(21, 400), bases(22, 400), bases(23, 3000), bases(24, 2500), bases(25, 1200));
        let mt = [&a[..], &b, &d, &c].concat();
        let cc = comps(&mt);
        let segs = vec![seg("a", &a, 100.0), seg("b", &b, 100.0), seg("d", &d, 100.0), seg("c", &c, 100.0), seg("p", &x, 10.0)];
        let links = vec![link(0, false, 1, false, 0), link(1, false, 2, false, 0), link(2, false, 3, false, 0), link(1, false, 4, false, 0), link(4, false, 3, false, 0)];
        let g = Graph::new("t.gfa".into(), &cc.list[1].genome, &cc.list[1].circular, 1, segs, links);
        let w = g.walks(1000);
        assert_eq!(w.len(), 1);
        assert_eq!(w[0].label, "b+,p+,c+");
        assert_eq!(w[0].middle, (800, 2000));
        assert_eq!(w[0].bases, [&a[..], &b, &x, &c[..1000]].concat());
        // linked on one side only, a piece has no walk
        let segs: Vec<Segment> = g.segments.iter().map(|s| seg(&s.name, &s.seq, s.depth.unwrap())).collect();
        let links = vec![link(0, false, 1, false, 0), link(1, false, 2, false, 0), link(2, false, 3, false, 0), link(1, false, 4, false, 0)];
        let g2 = Graph::new("t.gfa".into(), &cc.list[1].genome, &cc.list[1].circular, 1, segs, links);
        assert!(g2.pieces[0].embedded && g2.walks(1000).is_empty());
    }

    #[test]
    fn near_wraps_round_a_circle() {
        let p = |pos| Point { seq: 0, pos, forward: true };
        assert!(near(p(10), p(9_990), 30, 10_000, true));
        assert!(!near(p(10), p(9_990), 30, 10_000, false));
        assert!(!near(p(10), Point { forward: false, ..p(10) }, 30, 10_000, true));
    }
}
