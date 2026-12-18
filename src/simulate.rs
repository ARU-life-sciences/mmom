//! Planted transfers, to measure mmom against a truth: stretches of one
//! compartment of a real assembly copied, mutated and inserted into another, at
//! known places. `mmom simulate` writes the edited assembly and the truth
//! table; `bench/simulate/` scans the assembly and scores its events.
//!
//! Each kind of transfer has the class mmom should give it ([`Kind::class`]).
//! The organelles receive theirs first (nuclear-in-mito, MTPT,
//! mito-in-plastid), then the nucleus (NUMT+MTPT, NUMT, NUPT, mosaic NUMT), so
//! a NUMT+MTPT can copy a planted MTPT with its mitochondrial flanks.
//! Insertions go in one at a time, never inside a planted stretch (donor or
//! copy) or within [`Plan::spacing`] of one, so earlier places only move along.
//! Donor stretches avoid the copies already planted in their compartment, so
//! each copy holds one transfer (bar the NUMT+MTPT's, which holds two); where
//! the donor hosts the events (the nucleus giving to the mitochondrion, the
//! mitochondrion to the plastid) they keep the spacing from every planted
//! stretch too, so two transfers never join on that side. Tandem arrays
//! (satellites, microsatellites: under 80% distinct 12-mers) are no donors: a
//! satellite planted in the mitochondrion makes the whole nuclear array one
//! event. Dispersed repeats can be, as plant mitochondria hold nuclear
//! transposon fragments.
//!
//! A copy differs from its source by substitutions and indels of 1-3 bases, at
//! a planned identity; the truth table counts both. With
//! [`Plan::site_changes`], an insertion also changes its site ([`Site`]): a
//! deletion of host bases where the copy goes in, or a target-site
//! duplication after it. Every sequence without the copy (a haplotype in
//! whose reads it isn't, the relative) has the site as it was, as reads
//! across a real insertion site would show.
//!
//! ## Recombining repeats
//!
//! With [`Plan::recombining`], pairs of exact repeats go into the
//! mitochondrion last, clear of every planted stretch ([`Repeat`]). The reads
//! hold the recombinant arrangements at a share of the organelle's depth, and
//! [`write_graph`] gives each its side piece at that share of the graph's
//! depth, which no k-mer tells from the assembled arrangement and only reads
//! across the repeat can measure. [`write_repeats`] writes their truth.
//!
//! ## Isoform chains
//!
//! A NUMT+MTPT through an isoform ([`Kind::NumtMtptIsoform`], not planted by
//! default) copies a planted MTPT exactly, without the mitochondrial flanks it
//! sits between, followed by a mitochondrial stretch from elsewhere: the
//! plastid-mitochondrion join it carries is one the assembled mitochondrion
//! lacks, a join of a recombination isoform. [`write_graph`] writes the
//! mitochondrion's assembly graph with that isoform's links (`mito.gfa`), so
//! mmom's junction line can find it there ([`crate::graph`]).
//!
//! ## A relative
//!
//! With a [`Split`], it also makes a relative's genome. Transfers planted
//! before the split (a share of each kind, their copies at or below the
//! split's identity) go into the assembly before it is copied as the relative;
//! the relative then loses a share of them (each copy cut out, nothing else)
//! and takes substitutions at the relative's divergence, every compartment
//! alike; the rest are planted after the split, above the split's identity,
//! into this genome alone. So the relative has the site of each later
//! transfer empty, and of each earlier one filled unless lost, and the
//! split lies at the split's identity on the transfers' clock.
//!
//! ## Reads
//!
//! With a [`ReadPlan`], [`haplotypes`] and [`write_reads`] make HiFi-like reads
//! of the edited assembly, for testing the joins ([`crate::reads`]). The
//! nucleus has [`ReadPlan::ploidy`] haplotypes (two by default), the first
//! the assembly's. Each planted transfer is in the reads on all of them, on
//! some (a share of those into the nucleus: the first and, drawn evenly, as
//! many more as leave at least one without it), or in none (a share of all:
//! the assembly has the copy but no molecule does, as with a misassembly);
//! `truth.tsv` says which in its `reads` column. Each further haplotype also
//! differs from the first by substitutions. The organelles are read at a
//! multiple of the nuclear depth. The draws come from a random
//! stream of their own, so the assembly and its truth are the same with reads
//! or without.

use std::collections::HashSet;
use std::io::{self, Write};

use crate::compartment::NUCLEAR;
use crate::{Compartments, Error, Result};

/// A kind of planted transfer, in planting order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Kind {
    /// Nucleus to mitochondrion.
    NuclearInMito,
    /// Plastid to mitochondrion.
    Mtpt,
    /// Mitochondrion to plastid.
    MitoInPlastid,
    /// A mitochondrial stretch holding a planted MTPT, to the nucleus.
    NumtMtpt,
    /// Mitochondrion to nucleus.
    Numt,
    /// Plastid to nucleus.
    Nupt,
    /// Two separate mitochondrial stretches, joined, to the nucleus.
    MosaicNumt,
    /// A planted MTPT and a mitochondrial stretch from elsewhere, joined as an
    /// isoform of the mitochondrion joins them, to the nucleus (see the module
    /// notes). Not in [`Kind::ALL`]: planted when asked for.
    NumtMtptIsoform,
}

impl Kind {
    /// Every kind, in planting order.
    pub const ALL: [Kind; 7] =
        [Kind::NuclearInMito, Kind::Mtpt, Kind::MitoInPlastid, Kind::NumtMtpt, Kind::Numt, Kind::Nupt, Kind::MosaicNumt];

    /// The name `--kinds` takes and the truth table gives.
    pub fn name(self) -> &'static str {
        match self {
            Kind::NuclearInMito => "nuclear-in-mito",
            Kind::Mtpt => "mtpt",
            Kind::MitoInPlastid => "mito-in-plastid",
            Kind::NumtMtpt => "numt+mtpt",
            Kind::Numt => "numt",
            Kind::Nupt => "nupt",
            Kind::MosaicNumt => "mosaic-numt",
            Kind::NumtMtptIsoform => "numt+mtpt-isoform",
        }
    }

    /// The class mmom should give it (see `Direction::class`).
    pub fn class(self) -> &'static str {
        match self {
            Kind::NuclearInMito => "nuclear-in-mito",
            Kind::Mtpt => "MTPT",
            Kind::MitoInPlastid => "mito-in-plastid",
            Kind::NumtMtpt | Kind::NumtMtptIsoform => "NUMT+MTPT",
            Kind::Numt | Kind::MosaicNumt => "NUMT",
            Kind::Nupt => "NUPT",
        }
    }

    /// The kind of a name, case ignored.
    pub fn parse(s: &str) -> Option<Kind> {
        Kind::ALL.into_iter().chain([Kind::NumtMtptIsoform]).find(|k| k.name().eq_ignore_ascii_case(s.trim()))
    }

    /// Every compartment it needs: its two ends and, for a NUMT+MTPT, the plastid.
    pub fn needs(self) -> Vec<&'static str> {
        let (d, r) = self.ends();
        if matches!(self, Kind::NumtMtpt | Kind::NumtMtptIsoform) { vec![d, r, "plastid"] } else { vec![d, r] }
    }

    /// The donor and recipient compartments.
    pub fn ends(self) -> (&'static str, &'static str) {
        match self {
            Kind::NuclearInMito => (NUCLEAR, "mito"),
            Kind::Mtpt => ("plastid", "mito"),
            Kind::MitoInPlastid => ("mito", "plastid"),
            Kind::NumtMtpt | Kind::Numt | Kind::MosaicNumt | Kind::NumtMtptIsoform => ("mito", NUCLEAR),
            Kind::Nupt => ("plastid", NUCLEAR),
        }
    }
}

/// What to plant.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Plan {
    /// The kinds to plant; those whose compartments the assembly lacks are
    /// skipped ([`Simulated::missing`]).
    pub kinds: Vec<Kind>,
    /// Transfers of each kind.
    pub per_kind: usize,
    /// Copy lengths, drawn evenly on a log scale (a NUMT+MTPT's is its MTPT's
    /// plus flanks of `length.0` to 2,000 bp; a mosaic NUMT's two halves are
    /// half each).
    pub length: (u64, u64),
    /// Percent identity of copy to source, drawn evenly.
    pub identity: (f64, f64),
    /// The share of differences that are indels; the rest are substitutions.
    pub indels: f64,
    /// No insertion within this many bases of a planted stretch, so planted
    /// transfers don't join into one event (mmom joins at 2,000).
    pub spacing: u64,
    /// The random seed: the same seed, assembly and plan give the same output.
    pub seed: u64,
    /// Also make a relative's genome, split from this one's lineage.
    pub split: Option<Split>,
    /// Each insertion also changes its site, drawn evenly: nothing, a
    /// deletion of 1 to this many bases there, or a duplication of the 1 to
    /// this many bases before it after the copy ([`Site`]). 0 (the default):
    /// clean insertions, no draws.
    pub site_changes: u64,
    /// Pairs of recombining repeats to plant in the mitochondrion ([`Repeat`]).
    pub recombining: usize,
    /// Their lengths, drawn evenly on a log scale.
    pub repeat_length: (u64, u64),
    /// Their recombinant molecules' depth, as a share of the organelle's,
    /// drawn evenly per pair.
    pub recombinant: (f64, f64),
}

/// A relative's genome to make (see the module notes).
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Split {
    /// Copies of transfers before the split are at or below this percent
    /// identity, those after it above.
    pub identity: f64,
    /// The share of each kind planted before the split.
    pub before: f64,
    /// The share of transfers before the split whose copies the relative loses.
    pub losses: f64,
    /// Substitutions per site made in the relative.
    pub divergence: f64,
}

impl Default for Split {
    /// 95% identity, half before, no losses, 3% substitutions.
    fn default() -> Split {
        Split { identity: 95.0, before: 0.5, losses: 0.0, divergence: 0.03 }
    }
}

/// When a transfer was planted, with a relative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum When {
    /// No relative was made.
    Alone,
    /// Before the split: in the relative too (unless lost).
    Before,
    /// After the split: in this genome only.
    After,
}

impl Default for Plan {
    fn default() -> Plan {
        Plan {
            kinds: Kind::ALL.to_vec(),
            per_kind: 20,
            length: (100, 20_000),
            identity: (75.0, 100.0),
            indels: 0.1,
            spacing: 3000,
            seed: 1,
            split: None,
            site_changes: 0,
            recombining: 0,
            repeat_length: (100, 1500),
            recombinant: (0.02, 0.15),
        }
    }
}

/// A stretch of one sequence, 0-based and half-open, in the edited assembly.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Stretch {
    /// Compartment.
    pub comp: usize,
    /// Sequence within the compartment.
    pub seq: usize,
    /// Start.
    pub start: u64,
    /// End.
    pub end: u64,
}

impl Stretch {
    fn len(&self) -> u64 {
        self.end - self.start
    }
}

/// What an insertion did to its site besides adding the copy. The haplotypes
/// without the copy (and a relative that never had it, or lost it) have the
/// site as it was.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Site {
    /// The copy went in between two bases.
    Clean,
    /// These bases of the site were deleted where the copy went in.
    Deletion(Vec<u8>),
    /// The bases before the copy, this many, stand again after it (a
    /// target-site duplication).
    Duplication(u64),
}

impl Site {
    /// The name in `truth.tsv`'s `site` column: `-`, `deletion:N` or `duplication:N`.
    pub fn name(&self) -> String {
        match self {
            Site::Clean => "-".into(),
            Site::Deletion(b) => format!("deletion:{}", b.len()),
            Site::Duplication(n) => format!("duplication:{n}"),
        }
    }
}

/// A pair of recombining repeats in the mitochondrion: a stretch (`first`)
/// copied exactly, same strand, elsewhere (`second`). With X before the
/// first and Y after it, Z before the second and W after it, molecules of
/// the assembled arrangement hold X-R-Y and Z-R-W; recombinant ones, read at
/// `share` of the organelle's depth, X-R-W and Z-R-Y. Every k-mer of a
/// recombinant join is in the assembled arrangement, so k-mers can't tell
/// them apart; a read across the repeat can.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Repeat {
    /// The source copy.
    pub first: Stretch,
    /// The copy made of it.
    pub second: Stretch,
    /// The recombinant molecules' depth, as a share of the organelle's.
    pub share: f64,
}

/// One planted transfer.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Planted {
    /// Its kind.
    pub kind: Kind,
    /// The donor stretches, in the order the copy holds them (two for a mosaic NUMT).
    pub from: Vec<Stretch>,
    /// The copy.
    pub at: Stretch,
    /// Is the copy the reverse complement of its source?
    pub reverse: bool,
    /// The planned percent identity.
    pub identity: f64,
    /// Substitutions made.
    pub substitutions: u64,
    /// Indels made.
    pub indels: u64,
    /// For a NUMT+MTPT, the planted MTPT (index into [`Simulated::planted`])
    /// its donor stretch holds; for one through an isoform, the MTPT it copies
    /// (its first donor stretch, its second the stretch the isoform joins it to).
    pub holds: Option<usize>,
    /// Before or after the split, with a relative.
    pub when: When,
    /// The relative lost the copy.
    pub lost: bool,
    /// What the insertion did to its site.
    pub site: Site,
}

/// The edited assembly and what was planted in it.
#[derive(Debug)]
#[non_exhaustive]
pub struct Simulated {
    /// Per compartment, per sequence: the letters.
    pub seqs: Vec<Vec<Vec<u8>>>,
    /// The relative's, with a [`Split`].
    pub relative: Option<Vec<Vec<Vec<u8>>>>,
    /// What was planted, in planting order.
    pub planted: Vec<Planted>,
    /// Kinds asked for whose compartments the assembly lacks.
    pub missing: Vec<Kind>,
    /// Kinds planted fewer times than asked (no room left, or for a NUMT+MTPT
    /// too few MTPTs), with the number planted.
    pub short: Vec<(Kind, usize)>,
    /// The plan's [`Plan::site_changes`] (truth.tsv gains a `site` column when above 0).
    pub site_changes: u64,
    /// The recombining repeats planted in the mitochondrion.
    pub repeats: Vec<Repeat>,
}

/// Plants transfers in the assembly by `plan`.
pub fn simulate(comps: &Compartments, plan: &Plan) -> Result<Simulated> {
    let (lo, hi) = plan.length;
    if lo < 20 || lo > hi {
        return Err(Error::Invalid(format!("copy lengths {lo}-{hi}: need 20 <= min <= max")));
    }
    let (a, b) = plan.identity;
    if !(50.0..=100.0).contains(&a) || !(a..=100.0).contains(&b) {
        return Err(Error::Invalid(format!("identities {a}-{b}: need 50 <= min <= max <= 100")));
    }
    if !(0.0..=1.0).contains(&plan.indels) {
        return Err(Error::Invalid(format!("indel share {}: need 0 to 1", plan.indels)));
    }
    if plan.site_changes > 0 && (plan.site_changes > 1000 || plan.site_changes >= plan.spacing) {
        return Err(Error::Invalid(format!("site changes of up to {}: need at most 1,000 and under the spacing", plan.site_changes)));
    }
    let mt = comps.find("mito");
    if plan.recombining > 0 {
        let (rl, rh) = plan.repeat_length;
        let (sl, sh) = plan.recombinant;
        if mt.is_none() {
            return Err(Error::Invalid("recombining repeats need a mitochondrion".into()));
        }
        if rl < 50 || rl > rh || rh > 20_000 {
            return Err(Error::Invalid(format!("repeat lengths {rl}-{rh}: need 50 <= min <= max <= 20,000")));
        }
        if !(sl > 0.0 && sl <= sh && sh <= 1.0) {
            return Err(Error::Invalid(format!("recombinant shares {sl}-{sh}: need 0 < min <= max <= 1")));
        }
    }
    if let Some(sp) = plan.split {
        if !(a < sp.identity && sp.identity < b) {
            return Err(Error::Invalid(format!("split identity {}: need it between the identities {a} and {b}", sp.identity)));
        }
        if !(0.0..=1.0).contains(&sp.before) || !(0.0..=1.0).contains(&sp.losses) || !(0.0..0.5).contains(&sp.divergence) {
            return Err(Error::Invalid("split: shares before and lost need 0 to 1, divergence 0 to 0.5".into()));
        }
    }
    let seqs = comps
        .list
        .iter()
        .map(|c| {
            (0..c.genome.len())
                .map(|s| {
                    let mut v = Vec::with_capacity(c.genome.seq_len(s) as usize);
                    c.genome.letters(s, 0, c.genome.seq_len(s), &mut v);
                    v
                })
                .collect()
        })
        .collect();
    let mut sim = Sim { rng: Rng::new(plan.seed), seqs, planted: Vec::new(), plan, identity: plan.identity, when: When::Alone };
    let mut kinds = plan.kinds.clone();
    kinds.sort();
    kinds.dedup();
    let missing: Vec<Kind> = kinds.iter().copied().filter(|k| k.needs().iter().any(|c| comps.find(c).is_none())).collect();
    kinds.retain(|k| !missing.contains(k));
    let mut planted = vec![0usize; kinds.len()];
    let mut phase = |sim: &mut Sim, share: f64| {
        for (i, &kind) in kinds.iter().enumerate() {
            let (d, r) = kind.ends();
            let (Some(d), Some(r)) = (comps.find(d), comps.find(r)) else { unreachable!() };
            let n = (plan.per_kind as f64 * share).round() as usize;
            planted[i] += (0..n).filter(|_| sim.plant(kind, d, r)).count();
        }
    };
    let mut relative = None;
    match plan.split {
        None => phase(&mut sim, 1.0),
        Some(sp) => {
            (sim.identity, sim.when) = ((plan.identity.0, sp.identity), When::Before);
            phase(&mut sim, sp.before);
            let mut rel = sim.seqs.clone();
            sim.lose(&mut rel, sp.losses);
            substitute(&mut sim.rng, &mut rel, sp.divergence);
            relative = Some(rel);
            (sim.identity, sim.when) = ((sp.identity, plan.identity.1), When::After);
            // what is left of each kind's number
            let before: Vec<usize> = kinds.iter().map(|_| (plan.per_kind as f64 * sp.before).round() as usize).collect();
            for (i, &kind) in kinds.iter().enumerate() {
                let (d, r) = kind.ends();
                let (Some(d), Some(r)) = (comps.find(d), comps.find(r)) else { unreachable!() };
                planted[i] += (0..plan.per_kind.saturating_sub(before[i])).filter(|_| sim.plant(kind, d, r)).count();
            }
        }
    }
    let short = kinds.iter().zip(&planted).filter(|(_, n)| **n < plan.per_kind).map(|(k, n)| (*k, *n)).collect();
    // the recombining repeats last, clear of every planted stretch
    let mut repeats = Vec::new();
    if let Some(mt) = mt.filter(|_| plan.recombining > 0) {
        for _ in 0..plan.recombining {
            if let Some(r) = sim.repeat(mt, &mut repeats) {
                repeats.push(r);
            }
        }
    }
    Ok(Simulated { seqs: sim.seqs, relative, planted: sim.planted, missing, short, site_changes: plan.site_changes, repeats })
}

/// Bases `from..to` of a sequence: round the origin of a circular one, cut at
/// the ends of a linear one.
fn stretch_of(seq: &[u8], circular: bool, from: i64, to: i64) -> Vec<u8> {
    let len = seq.len() as i64;
    if len == 0 {
        return Vec::new();
    }
    if circular {
        (from..to.min(from + len)).map(|i| seq[i.rem_euclid(len) as usize]).collect()
    } else {
        seq[from.clamp(0, len) as usize..to.clamp(0, len) as usize].to_vec()
    }
}

/// Bases of each side of a recombinant join on its side piece in the graph.
pub const SIDE_PIECE: u64 = 500;

/// Puts a planted copy's site back as it was: the copy (and a duplication of
/// the site's bases) out, the bases it deleted in.
fn undo(seq: &mut Vec<u8>, p: &Planted) {
    let (end, back): (u64, &[u8]) = match &p.site {
        Site::Clean => (p.at.end, &[]),
        Site::Deletion(b) => (p.at.end, b),
        Site::Duplication(n) => (p.at.end + n, &[]),
    };
    seq.splice(p.at.start as usize..end as usize, back.iter().copied());
}

/// Substitutions at `rate` per base in every sequence, case kept (N left).
fn substitute(rng: &mut Rng, seqs: &mut [Vec<Vec<u8>>], rate: f64) {
    if rate <= 0.0 {
        return;
    }
    for s in seqs.iter_mut().flatten() {
        substitute_one(rng, s, rate);
    }
}

/// Substitutions at `rate` (below 1) per base in one sequence, case kept (N left).
fn substitute_one(rng: &mut Rng, s: &mut [u8], rate: f64) {
    if rate <= 0.0 {
        return;
    }
    let ln = (1.0 - rate).ln();
    // the next base to change: geometric gaps
    let mut i = 0usize;
    loop {
        let u = rng.unit().max(f64::MIN_POSITIVE);
        i += (u.ln() / ln).floor() as usize;
        if i >= s.len() {
            break;
        }
        let c = s[i];
        if b"ACGTacgt".contains(&c) {
            let up = c.to_ascii_uppercase();
            let others: Vec<u8> = b"ACGT".iter().copied().filter(|&o| o != up).collect();
            let o = others[rng.below(3) as usize];
            s[i] = if c.is_ascii_lowercase() { o.to_ascii_lowercase() } else { o };
        }
        i += 1;
    }
}

/// Reads to make of the edited assembly (see the module notes).
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct ReadPlan {
    /// The nuclear depth over all the haplotypes; each is read at its share.
    pub depth: f64,
    /// The nucleus's haplotypes (its copies of each chromosome).
    pub ploidy: u32,
    /// An organelle's depth, in nuclear depths.
    pub organelle: f64,
    /// Read lengths, drawn evenly.
    pub length: (u64, u64),
    /// Substitutions per base made in the reads.
    pub errors: f64,
    /// Substitutions per base between the nucleus's first haplotype and each other.
    pub het: f64,
    /// The share of transfers into the nucleus on some haplotypes only.
    pub some: f64,
    /// The share of transfers in no read; and of recombining repeats whose
    /// recombinant forms are in no read (the graph still has their side
    /// pieces: pieces an assembler made).
    pub unread: f64,
    /// Each isoform's depth (of a [`Kind::NumtMtptIsoform`]), as a share of
    /// its organelle's.
    pub isoform: f64,
}

impl Default for ReadPlan {
    /// A depth of 30 over two haplotypes 0.2% apart, organelles at 10 times
    /// it, reads of 10-20 kb with 0.1% substitutions, a quarter of nuclear
    /// transfers on one haplotype and a tenth of all in no read; isoforms at
    /// a quarter of their organelle's depth.
    fn default() -> ReadPlan {
        ReadPlan { depth: 30.0, ploidy: 2, organelle: 10.0, length: (10_000, 20_000), errors: 0.001, het: 0.002, some: 0.25, unread: 0.1, isoform: 0.25 }
    }
}

/// What the reads hold of a planted transfer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Zygosity {
    /// In the nucleus, on this many of its haplotypes.
    Haplotypes(u32),
    /// In an organelle: every copy.
    All,
    /// No read: the assembly alone has it.
    None,
}

impl Zygosity {
    /// The name in `truth.tsv`'s `reads` column: `M/P` on M of the nucleus's
    /// P haplotypes, `all` in an organelle, `none`.
    pub fn name(self, ploidy: u32) -> String {
        match self {
            Zygosity::Haplotypes(m) => format!("{m}/{ploidy}"),
            Zygosity::All => "all".into(),
            Zygosity::None => "none".into(),
        }
    }
}

/// The haplotypes the reads come from, and what they hold of each planted transfer.
#[derive(Debug)]
#[non_exhaustive]
pub struct Haplotypes {
    /// Per planted transfer.
    pub zygosity: Vec<Zygosity>,
    /// The nucleus's haplotypes.
    pub ploidy: u32,
    /// Per compartment, per sequence: the edited assembly without the
    /// transfers in no read.
    first: Vec<Vec<Vec<u8>>>,
    /// The nucleus's other haplotypes, each the edited nucleus without the
    /// transfers it lacks, with substitutions.
    others: Vec<Vec<Vec<u8>>>,
    /// Molecules read beside the assembly's, each with its organelle's index
    /// and its depth as a share of the organelle's: each isoform chain's
    /// isoform join, then each recombining repeat's two recombinant joins
    /// (those in the reads).
    molecules: Vec<(usize, Vec<u8>, f64)>,
    /// Per recombining repeat, whether its recombinant forms are in the
    /// reads ([`ReadPlan::unread`]).
    pub repeats: Vec<bool>,
}

/// Bases of an isoform's molecule each side of its join, in reads.
const ISOFORM_SIDE: u64 = 6_000;

/// The seed of the reads' own random stream, from the plan's.
fn read_seed(seed: u64) -> u64 {
    seed ^ 0x7EAD_5EED_0F5E_ED00
}

/// Draws each planted transfer's zygosity and makes the haplotypes to read.
pub fn haplotypes(comps: &Compartments, sim: &Simulated, plan: &ReadPlan, seed: u64) -> Result<Haplotypes> {
    let share = |x: f64| (0.0..=1.0).contains(&x);
    if !(share(plan.some) && share(plan.unread) && plan.some + plan.unread <= 1.0) {
        return Err(Error::Invalid(format!("read shares {} on some haplotypes and {} in none: need 0 to 1, together at most 1", plan.some, plan.unread)));
    }
    if !(1..=MAX_PLOIDY).contains(&plan.ploidy) || (plan.ploidy == 1 && plan.some > 0.0) {
        return Err(Error::Invalid(format!("ploidy {}: need 1 to {MAX_PLOIDY}, and with 1 no share on some haplotypes", plan.ploidy)));
    }
    if !(plan.depth > 0.0 && plan.organelle > 0.0) || !(0.0..0.5).contains(&plan.errors) || !(0.0..0.5).contains(&plan.het) {
        return Err(Error::Invalid("reads: need a depth above 0, errors and haplotype differences of 0 to 0.5 per base".into()));
    }
    if plan.length.0 < 100 || plan.length.0 > plan.length.1 {
        return Err(Error::Invalid(format!("read lengths {}-{}: need 100 <= min <= max", plan.length.0, plan.length.1)));
    }
    let mut rng = Rng::new(read_seed(seed));
    let nuclear = comps.find(NUCLEAR).expect("a nucleus");
    let p_all = plan.ploidy;
    // per planted transfer, which of the other haplotypes (1..P) hold it
    let mut held: Vec<Vec<bool>> = Vec::with_capacity(sim.planted.len());
    let zygosity: Vec<Zygosity> = sim
        .planted
        .iter()
        .map(|p| {
            let u = rng.unit();
            let mut on = vec![false; p_all as usize];
            let z = if u < plan.unread {
                Zygosity::None
            } else if p.at.comp != nuclear {
                Zygosity::All
            } else if u < plan.unread + plan.some {
                // the first haplotype (the assembly's) and m - 1 of the others
                let m = if p_all <= 2 { 1 } else { 1 + rng.below(p_all as u64 - 1) as u32 };
                let mut rest: Vec<usize> = (1..p_all as usize).collect();
                for _ in 1..m {
                    let i = rng.below(rest.len() as u64) as usize;
                    on[rest.swap_remove(i)] = true;
                }
                Zygosity::Haplotypes(m)
            } else {
                on.iter_mut().for_each(|x| *x = true);
                Zygosity::Haplotypes(p_all)
            };
            held.push(on);
            z
        })
        .collect();
    let cut = |seqs: &mut Vec<Vec<Vec<u8>>>, out: &dyn Fn(usize) -> bool, only: Option<usize>| {
        let mut gone: Vec<&Planted> = sim.planted.iter().enumerate().filter(|&(i, p)| out(i) && only.is_none_or(|c| p.at.comp == c)).map(|(_, p)| p).collect();
        // last first, so earlier places hold
        gone.sort_by_key(|p| std::cmp::Reverse((p.at.comp, p.at.seq, p.at.start)));
        for p in gone {
            undo(&mut seqs[p.at.comp][p.at.seq], p);
        }
    };
    let mut first = sim.seqs.clone();
    cut(&mut first, &|i| zygosity[i] == Zygosity::None, None);
    // per other haplotype, which transfers it holds
    let by_hap: Vec<Vec<bool>> = (1..p_all as usize).map(|h| held.iter().map(|on| on[h]).collect()).collect();
    let mut others = Vec::new();
    for on in &by_hap {
        let mut nucleus: Vec<Vec<Vec<u8>>> = vec![Vec::new(); comps.list.len()];
        nucleus[nuclear] = sim.seqs[nuclear].clone();
        cut(&mut nucleus, &|i| !on[i], Some(nuclear));
        let mut hap = vec![std::mem::take(&mut nucleus[nuclear])];
        substitute(&mut rng, &mut hap, plan.het);
        others.push(hap.pop().expect("one compartment"));
    }
    // each isoform chain's isoform: the mitochondrion up to its MTPT's end, then on from the other stretch
    let mut molecules: Vec<(usize, Vec<u8>, f64)> = sim
        .planted
        .iter()
        .filter(|p| p.kind == Kind::NumtMtptIsoform)
        .map(|p| {
            let (a, b) = (p.from[0], p.from[1]);
            let (sa, sb) = (&sim.seqs[a.comp][a.seq], &sim.seqs[b.comp][b.seq]);
            let (la, lb) = (sa.len() as u64, sb.len() as u64);
            let mut m: Vec<u8> = (0..ISOFORM_SIDE.min(la)).rev().map(|i| sa[((a.end + la - 1 - i) % la) as usize]).collect();
            m.extend((0..ISOFORM_SIDE.min(lb)).map(|i| sb[((b.start + i) % lb) as usize]));
            (a.comp, m, plan.isoform)
        })
        .collect();
    // each recombining repeat's recombinant joins, X-R-W and Z-R-Y, unless in no read
    let mut repeats = Vec::with_capacity(sim.repeats.len());
    for r in &sim.repeats {
        let read = rng.unit() >= plan.unread;
        repeats.push(read);
        if !read {
            continue;
        }
        let c = r.first.comp;
        let side = |st: &Stretch, before: bool| -> Vec<u8> {
            let seq = &sim.seqs[c][st.seq];
            let at = if before { st.start as i64 - ISOFORM_SIDE as i64 } else { st.end as i64 };
            stretch_of(seq, comps.list[c].circular[st.seq], at, at + ISOFORM_SIDE as i64)
        };
        let rep = &sim.seqs[c][r.first.seq][r.first.start as usize..r.first.end as usize];
        for (x, w) in [(&r.first, &r.second), (&r.second, &r.first)] {
            let mut m = side(x, true);
            m.extend_from_slice(rep);
            m.extend(side(w, false));
            molecules.push((c, m, r.share));
        }
    }
    Ok(Haplotypes { zygosity, ploidy: p_all, first, others, molecules, repeats })
}

/// Writes HiFi-like reads of the haplotypes as FASTA (`>r1`, ...; one line
/// a read): from each sequence until its bases are read `depth` times over,
/// lengths drawn evenly, starts drawn evenly (on a linear sequence from a
/// read's length before it, the read cut at the ends, so the ends are read
/// as deep as the middle; on a circular one anywhere, over the origin), with
/// substitutions at the error rate, half reverse complemented. Then, for each
/// isoform chain ([`Kind::NumtMtptIsoform`]), reads of its isoform's join:
/// 6 kb of the mitochondrion up to the MTPT's end and 6 kb from where the
/// other stretch starts, read at [`ReadPlan::isoform`] of the organelle's
/// depth; and for each recombining repeat ([`Repeat`]) reads of its two
/// recombinant joins, 6 kb each side of the repeat, at its share of the
/// organelle's depth. Returns the reads and bases written.
pub fn write_reads(w: &mut impl Write, comps: &Compartments, haps: &Haplotypes, plan: &ReadPlan, seed: u64) -> io::Result<(u64, u64)> {
    let mut rng = Rng::new(read_seed(seed).rotate_left(17));
    let (mut n, mut total) = (0u64, 0u64);
    let mut buf: Vec<u8> = Vec::new();
    for (c, comp) in comps.list.iter().enumerate() {
        let sets: Vec<(&[Vec<u8>], f64)> = if comp.is_nuclear() {
            let share = plan.depth / haps.ploidy as f64;
            std::iter::once(&haps.first[c][..]).chain(haps.others.iter().map(|h| &h[..])).map(|h| (h, share)).collect()
        } else {
            vec![(&haps.first[c][..], plan.depth * plan.organelle)]
        };
        for (hap, depth) in sets {
            for (s, seq) in hap.iter().enumerate() {
                let len = seq.len() as u64;
                if len == 0 {
                    continue;
                }
                let target = (depth * len as f64).round() as u64;
                let mut made = 0u64;
                while made < target {
                    let l = plan.length.0 + rng.below(plan.length.1 - plan.length.0 + 1);
                    buf.clear();
                    if comp.circular[s] {
                        let l = l.min(len);
                        let start = rng.below(len);
                        buf.extend((0..l).map(|i| seq[((start + i) % len) as usize]));
                    } else {
                        let start = rng.below(len + l - 1) as i64 - (l as i64 - 1);
                        let (a, b) = (start.max(0) as usize, ((start + l as i64) as u64).min(len) as usize);
                        buf.extend_from_slice(&seq[a..b]);
                    }
                    made += buf.len() as u64;
                    substitute_one(&mut rng, &mut buf, plan.errors);
                    if rng.below(2) == 1 {
                        buf = revcomp(&buf);
                    }
                    n += 1;
                    total += buf.len() as u64;
                    writeln!(w, ">r{n}")?;
                    w.write_all(&buf)?;
                    w.write_all(b"\n")?;
                }
            }
        }
    }
    for (_, m, share) in &haps.molecules {
        let len = m.len() as u64;
        let target = (plan.depth * plan.organelle * share * len as f64).round() as u64;
        let mut made = 0u64;
        while made < target && len > 0 {
            let l = plan.length.0 + rng.below(plan.length.1 - plan.length.0 + 1);
            let start = rng.below(len + l - 1) as i64 - (l as i64 - 1);
            let (a, b) = (start.max(0) as usize, ((start + l as i64) as u64).min(len) as usize);
            buf.clear();
            buf.extend_from_slice(&m[a..b]);
            made += buf.len() as u64;
            substitute_one(&mut rng, &mut buf, plan.errors);
            if rng.below(2) == 1 {
                buf = revcomp(&buf);
            }
            n += 1;
            total += buf.len() as u64;
            writeln!(w, ">r{n}")?;
            w.write_all(&buf)?;
            w.write_all(b"\n")?;
        }
    }
    Ok((n, total))
}

/// The most haplotypes reads are made from: an octoploid's.
pub const MAX_PLOIDY: u32 = 8;

/// Attempts at a donor stretch and a place for one transfer before giving up.
const TRIES: usize = 500;

struct Sim<'a> {
    rng: Rng,
    seqs: Vec<Vec<Vec<u8>>>,
    planted: Vec<Planted>,
    plan: &'a Plan,
    /// the identities to draw from now
    identity: (f64, f64),
    /// before or after the split
    when: When,
}

impl Sim<'_> {
    /// Cuts the copies of a `share` of the transfers planted so far out of
    /// `rel` (the relative, as yet the same as this genome), marking them lost.
    fn lose(&mut self, rel: &mut [Vec<Vec<u8>>], share: f64) {
        let n = (self.planted.len() as f64 * share).round() as usize;
        let mut order: Vec<usize> = (0..self.planted.len()).collect();
        for i in (1..order.len()).rev() {
            let j = self.rng.below(i as u64 + 1) as usize;
            order.swap(i, j);
        }
        for &i in &order[..n] {
            self.planted[i].lost = true;
        }
        let mut cut: Vec<&Planted> = order[..n].iter().map(|&i| &self.planted[i]).collect();
        // last first, so earlier places hold
        cut.sort_by_key(|p| std::cmp::Reverse((p.at.comp, p.at.seq, p.at.start)));
        for p in cut {
            undo(&mut rel[p.at.comp][p.at.seq], p);
        }
    }

    fn plant(&mut self, kind: Kind, d: usize, r: usize) -> bool {
        for _ in 0..TRIES {
            let mut holds = None;
            let from = match kind {
                Kind::NumtMtpt => {
                    let held: HashSet<usize> = self.planted.iter().filter_map(|p| p.holds).collect();
                    let free: Vec<usize> =
                        (0..self.planted.len()).filter(|&i| self.planted[i].kind == Kind::Mtpt && !held.contains(&i)).collect();
                    if free.is_empty() {
                        return false;
                    }
                    let m = free[self.rng.below(free.len() as u64) as usize];
                    let at = self.planted[m].at;
                    let len = self.seqs[d][at.seq].len() as u64;
                    let lo = self.plan.length.0;
                    let flank = |rng: &mut Rng| lo + rng.below(2000u64.saturating_sub(lo) + 1);
                    let s = Stretch {
                        comp: d,
                        seq: at.seq,
                        start: at.start.saturating_sub(flank(&mut self.rng)),
                        end: (at.end + flank(&mut self.rng)).min(len),
                    };
                    if self.holds_copy(s, Some(m)) {
                        continue;
                    }
                    holds = Some(m);
                    vec![s]
                }
                Kind::NumtMtptIsoform => {
                    let held: HashSet<usize> = self.planted.iter().filter_map(|p| p.holds).collect();
                    let free: Vec<usize> =
                        (0..self.planted.len()).filter(|&i| self.planted[i].kind == Kind::Mtpt && !held.contains(&i)).collect();
                    if free.is_empty() {
                        return false;
                    }
                    let m = free[self.rng.below(free.len() as u64) as usize];
                    let at = self.planted[m].at;
                    // the stretch the isoform joins the MTPT's end to: clear of every planted stretch
                    let lo = self.plan.length.0;
                    let f = lo + self.rng.below(2000u64.saturating_sub(lo) + 1);
                    let Some(b) = self.donor(d, f, true) else { continue };
                    holds = Some(m);
                    vec![at, b]
                }
                Kind::MosaicNumt => {
                    let len = self.length().max(2 * self.plan.length.0);
                    let Some(a) = self.donor(d, len / 2, false) else { continue };
                    let Some(b) = self.donor(d, len - len / 2, false) else { continue };
                    let apart = a.seq != b.seq || b.start >= a.end + self.plan.spacing || a.start >= b.end + self.plan.spacing;
                    if !apart {
                        continue;
                    }
                    vec![a, b]
                }
                _ => {
                    let len = self.length();
                    let hosts = matches!(kind, Kind::NuclearInMito | Kind::MitoInPlastid);
                    match self.donor(d, len, hosts) {
                        Some(s) => vec![s],
                        None => continue,
                    }
                }
            };
            let mut source = Vec::new();
            for s in &from {
                source.extend_from_slice(&self.seqs[d][s.seq][s.start as usize..s.end as usize]);
            }
            let n = source.iter().filter(|&&c| !matches!(c, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')).count();
            if n * 100 > source.len() || tandem(&source) {
                continue;
            }
            let reverse = self.rng.below(2) == 1;
            if reverse {
                source = revcomp(&source);
            }
            let identity = self.identity.0 + self.rng.unit() * (self.identity.1 - self.identity.0);
            let (copy, substitutions, indels) = mutate(&mut self.rng, &source, identity, self.plan.indels);
            let Some((seq, p)) = self.place(r) else { continue };
            let l = copy.len() as u64;
            let site = self.site(r, seq, p);
            let s = &mut self.seqs[r][seq];
            // a deletion's bases go, a duplication's come again after the copy
            let (gone, again) = match &site {
                Site::Clean => (0, Vec::new()),
                Site::Deletion(b) => (b.len() as u64, Vec::new()),
                Site::Duplication(n) => (0, s[(p - n) as usize..p as usize].to_vec()),
            };
            let added = l + again.len() as u64;
            s.splice(p as usize..(p + gone) as usize, copy.into_iter().chain(again));
            // nothing planted lies within the spacing, so past the deletion too
            for st in self.planted.iter_mut().flat_map(|q| q.from.iter_mut().chain(std::iter::once(&mut q.at))) {
                if st.comp == r && st.seq == seq && st.start >= p {
                    st.start = st.start + added - gone;
                    st.end = st.end + added - gone;
                }
            }
            let at = Stretch { comp: r, seq, start: p, end: p + l };
            self.planted.push(Planted { kind, from, at, reverse, identity, substitutions, indels, holds, when: self.when, lost: false, site });
            return true;
        }
        false
    }

    /// What an insertion at `p` of sequence `seq` of compartment `r` does to
    /// its site ([`Plan::site_changes`]; no draw when 0).
    fn site(&mut self, r: usize, seq: usize, p: u64) -> Site {
        let most = self.plan.site_changes;
        if most == 0 {
            return Site::Clean;
        }
        let n = 1 + self.rng.below(most);
        let len = self.seqs[r][seq].len() as u64;
        match self.rng.below(3) {
            1 if p + n <= len => Site::Deletion(self.seqs[r][seq][p as usize..(p + n) as usize].to_vec()),
            2 if n <= p => Site::Duplication(n),
            _ => Site::Clean,
        }
    }

    /// A pair of recombining repeats in mitochondrion `mt` ([`Repeat`]):
    /// a stretch clear of every planted stretch and repeat by the spacing,
    /// copied exactly to a place as clear, every planted stretch and repeat
    /// past it moved along.
    fn repeat(&mut self, mt: usize, done: &mut [Repeat]) -> Option<Repeat> {
        let sp = self.plan.spacing;
        let apart = |a: &Stretch, b: &Stretch| a.comp != b.comp || a.seq != b.seq || a.end + sp <= b.start || b.end + sp <= a.start;
        for _ in 0..TRIES {
            let (lo, hi) = (self.plan.repeat_length.0 as f64, self.plan.repeat_length.1 as f64);
            let len = (lo.ln() + self.rng.unit() * (hi.ln() - lo.ln())).exp().round() as u64;
            let Some(first) = self.donor(mt, len, true) else { continue };
            if done.iter().any(|r| !apart(&first, &r.first) || !apart(&first, &r.second)) {
                continue;
            }
            let src = self.seqs[mt][first.seq][first.start as usize..first.end as usize].to_vec();
            let n = src.iter().filter(|&&c| !matches!(c, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')).count();
            if n > 0 || tandem(&src) {
                continue;
            }
            let Some((seq, p)) = self.place(mt) else { continue };
            let at = Stretch { comp: mt, seq, start: p, end: p };
            if !apart(&at, &first) || done.iter().any(|r| !apart(&at, &r.first) || !apart(&at, &r.second)) {
                continue;
            }
            let (sl, sh) = self.plan.recombinant;
            let share = sl + self.rng.unit() * (sh - sl);
            self.seqs[mt][seq].splice(p as usize..p as usize, src);
            let mut first = first;
            let moved = self.planted.iter_mut().flat_map(|q| q.from.iter_mut().chain(std::iter::once(&mut q.at)));
            for st in moved.chain(done.iter_mut().flat_map(|r| [&mut r.first, &mut r.second])).chain(std::iter::once(&mut first)) {
                if st.comp == mt && st.seq == seq && st.start >= p {
                    st.start += len;
                    st.end += len;
                }
            }
            return Some(Repeat { first, second: Stretch { comp: mt, seq, start: p, end: p + len }, share });
        }
        None
    }

    /// A copy length, drawn evenly on a log scale.
    fn length(&mut self) -> u64 {
        let (lo, hi) = (self.plan.length.0 as f64, self.plan.length.1 as f64);
        (lo.ln() + self.rng.unit() * (hi.ln() - lo.ln())).exp().round() as u64
    }

    /// A donor stretch of `len` bases in compartment `d`, clear of the copies
    /// planted there, or where `d` hosts the events (`hosts`) clear of every
    /// planted stretch by the spacing; sequences drawn by length.
    fn donor(&mut self, d: usize, len: u64, hosts: bool) -> Option<Stretch> {
        let seq = self.pick(d, len + 1)?;
        let n = self.seqs[d][seq].len() as u64;
        let start = self.rng.below(n - len + 1);
        let s = Stretch { comp: d, seq, start, end: start + len };
        let sp = self.plan.spacing;
        let clear = if hosts {
            self.planted
                .iter()
                .flat_map(|q| q.from.iter().chain(std::iter::once(&q.at)))
                .filter(|st| st.comp == d && st.seq == seq)
                .all(|st| s.end + sp <= st.start || s.start >= st.end + sp)
        } else {
            !self.holds_copy(s, None)
        };
        clear.then_some(s)
    }

    /// Does `s` overlap a planted copy (other than planted transfer `except`)?
    fn holds_copy(&self, s: Stretch, except: Option<usize>) -> bool {
        self.planted.iter().enumerate().any(|(i, p)| {
            Some(i) != except && p.at.comp == s.comp && p.at.seq == s.seq && p.at.start < s.end && s.start < p.at.end
        })
    }

    /// A place to insert into compartment `r`: not inside a planted stretch
    /// nor within the spacing of one.
    fn place(&mut self, r: usize) -> Option<(usize, u64)> {
        let seq = self.pick(r, 1)?;
        let p = self.rng.below(self.seqs[r][seq].len() as u64 + 1);
        let sp = self.plan.spacing;
        let clear = self
            .planted
            .iter()
            .flat_map(|q| q.from.iter().chain(std::iter::once(&q.at)))
            .filter(|st| st.comp == r && st.seq == seq)
            .all(|st| p + sp <= st.start || p >= st.end + sp);
        clear.then_some((seq, p))
    }

    /// A sequence of compartment `c` at least `min` long, drawn by length.
    fn pick(&mut self, c: usize, min: u64) -> Option<usize> {
        let lens: Vec<u64> = self.seqs[c].iter().map(|s| s.len() as u64).map(|l| if l >= min { l } else { 0 }).collect();
        let total: u64 = lens.iter().sum();
        if total == 0 {
            return None;
        }
        let mut x = self.rng.below(total);
        for (i, &l) in lens.iter().enumerate() {
            if x < l {
                return Some(i);
            }
            x -= l;
        }
        None
    }
}

/// Is `s` a tandem array: under 80% of its 12-mers distinct?
fn tandem(s: &[u8]) -> bool {
    const K: usize = 12;
    if s.len() < 4 * K {
        return false;
    }
    let mut seen = HashSet::with_capacity(s.len());
    for w in s.windows(K) {
        seen.insert(w.to_ascii_uppercase());
    }
    seen.len() * 10 < (s.len() - K + 1) * 8
}

/// `source` with substitutions and indels of 1-3 bases at about `100 -
/// identity` per 100 bases, `indels` of them indels; with the counts of each.
fn mutate(rng: &mut Rng, source: &[u8], identity: f64, indels: f64) -> (Vec<u8>, u64, u64) {
    let d = (100.0 - identity) / 100.0;
    let (sub, del) = (d * (1.0 - indels), d * (1.0 - indels) + d * indels / 2.0);
    let mut out = Vec::with_capacity(source.len() + source.len() / 10);
    let (mut subs, mut ids) = (0, 0);
    let mut i = 0;
    while i < source.len() {
        let c = source[i];
        let x = rng.unit();
        if x < sub && b"ACGTacgt".contains(&c) {
            let others: Vec<u8> = b"ACGT".iter().copied().filter(|&o| o != c.to_ascii_uppercase()).collect();
            let o = others[rng.below(3) as usize];
            out.push(if c.is_ascii_lowercase() { o.to_ascii_lowercase() } else { o });
            subs += 1;
        } else if x >= sub && x < del {
            i += 1 + rng.below(3) as usize;
            ids += 1;
            continue;
        } else if x >= del && x < d {
            for _ in 0..1 + rng.below(3) {
                out.push(b"ACGT"[rng.below(4) as usize]);
            }
            out.push(c);
            ids += 1;
        } else {
            out.push(c);
        }
        i += 1;
    }
    (out, subs, ids)
}

/// The reverse complement, case kept; letters other than ACGT become N.
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            c if c.is_ascii_lowercase() => b'n',
            _ => b'N',
        })
        .collect()
}

/// Writes the edited mitochondrion's assembly graph as GFA 1, if any isoform
/// chain ([`Kind::NumtMtptIsoform`]) or recombining repeat ([`Repeat`]) was
/// planted: each mitochondrial sequence cut into segments, linked in order
/// (round the circle for a circular one), every one at depth 100
/// (`DP:f:100`). Per chain, one link more, from the segment ending at its
/// MTPT's end to the segment starting where the other stretch starts: the
/// isoform join. Per repeat, two side pieces, `rNa` and `rNb`, each 500 bp
/// ([`SIDE_PIECE`]) before one copy, the repeat, and 500 bp after the other
/// copy (X-R-W and Z-R-Y), at the recombinant's depth (its share of 100),
/// linked from the segment ending where it starts to the segment starting
/// where it ends: low pieces with no k-mer of their own, as an assembler
/// leaves a recombination across a repeat. Returns whether it wrote a graph.
pub fn write_graph(w: &mut impl Write, comps: &Compartments, sim: &Simulated) -> io::Result<bool> {
    let Some(mt) = comps.find("mito") else { return Ok(false) };
    let chains: Vec<&Planted> = sim.planted.iter().filter(|p| p.kind == Kind::NumtMtptIsoform).collect();
    if chains.is_empty() && sim.repeats.is_empty() {
        return Ok(false);
    }
    writeln!(w, "H\tVN:Z:1.0")?;
    let name = |q: usize, i: usize| format!("s{}_{}", q + 1, i + 1);
    let circular = |q: usize| comps.list[mt].circular[q];
    // a point of sequence q, round a circle or within a linear sequence's ends
    let point = |q: usize, x: i64| -> u64 {
        let len = sim.seqs[mt][q].len() as i64;
        if circular(q) { x.rem_euclid(len.max(1)) as u64 } else { x.clamp(0, len) as u64 }
    };
    let side = SIDE_PIECE as i64;
    // per repeat, its side pieces: (start sequence, start, end sequence, end)
    let pieces: Vec<[(usize, u64, usize, u64); 2]> = sim
        .repeats
        .iter()
        .map(|r| {
            let (f, sc) = (r.first, r.second);
            [
                (f.seq, point(f.seq, f.start as i64 - side), sc.seq, point(sc.seq, sc.end as i64 + side)),
                (sc.seq, point(sc.seq, sc.start as i64 - side), f.seq, point(f.seq, f.end as i64 + side)),
            ]
        })
        .collect();
    // per sequence: the cuts (segment i starts at cut i)
    let mut cuts: Vec<Vec<u64>> = Vec::new();
    for (q, seq) in sim.seqs[mt].iter().enumerate() {
        let len = (seq.len() as u64).max(1);
        let mut c: Vec<u64> = vec![0];
        for p in &chains {
            let (a, b) = (p.from[0], p.from[1]);
            if a.seq == q {
                c.push(a.end % len);
            }
            if b.seq == q {
                c.push(b.start % len);
            }
        }
        for &(sa, a, sb, b) in pieces.iter().flatten() {
            if sa == q && a < seq.len() as u64 {
                c.push(a);
            }
            if sb == q && b < seq.len() as u64 {
                c.push(b);
            }
        }
        c.sort_unstable();
        c.dedup();
        for (i, &x) in c.iter().enumerate() {
            let y = c.get(i + 1).copied().unwrap_or(seq.len() as u64);
            w.write_all(format!("S\t{}\t", name(q, i)).as_bytes())?;
            w.write_all(&seq[x as usize..y as usize].to_ascii_uppercase())?;
            writeln!(w, "\tDP:f:100")?;
        }
        for i in 0..c.len() {
            if i + 1 < c.len() {
                writeln!(w, "L\t{}\t+\t{}\t+\t0M", name(q, i), name(q, i + 1))?;
            } else if circular(q) && c.len() > 1 {
                writeln!(w, "L\t{}\t+\t{}\t+\t0M", name(q, i), name(q, 0))?;
            }
        }
        cuts.push(c);
    }
    // the segment ending at cut x of sequence q (none at a linear sequence's start), and the one
    // starting there (none at its end)
    let ending = |q: usize, x: u64| -> Option<usize> {
        let c = &cuts[q];
        let i = c.iter().position(|&y| y == x % (sim.seqs[mt][q].len() as u64).max(1))?;
        if i > 0 {
            Some(i - 1)
        } else if circular(q) {
            Some(c.len() - 1)
        } else {
            None
        }
    };
    let starting = |q: usize, x: u64| -> Option<usize> { cuts[q].iter().position(|&y| y == x) };
    for p in &chains {
        let (a, b) = (p.from[0], p.from[1]);
        let lb = (sim.seqs[mt][b.seq].len() as u64).max(1);
        let ia = ending(a.seq, a.end).expect("a cut at the MTPT's end");
        let ib = starting(b.seq, b.start % lb).expect("a cut at the stretch's start");
        writeln!(w, "L\t{}\t+\t{}\t+\t0M", name(a.seq, ia), name(b.seq, ib))?;
    }
    for (n, (r, ends)) in sim.repeats.iter().zip(&pieces).enumerate() {
        let rep = &sim.seqs[mt][r.first.seq][r.first.start as usize..r.first.end as usize];
        for (k, &(sa, a, sb, b)) in ends.iter().enumerate() {
            let (x, y) = if k == 0 { (r.first, r.second) } else { (r.second, r.first) };
            // from the cut it starts at (the same point, round a circle or within a line's ends)
            let mut seq = stretch_of(&sim.seqs[mt][sa], circular(sa), x.start as i64 - side, x.start as i64);
            seq.extend_from_slice(rep);
            seq.extend(stretch_of(&sim.seqs[mt][sb], circular(sb), y.end as i64, y.end as i64 + side));
            let piece = format!("r{}{}", n + 1, if k == 0 { 'a' } else { 'b' });
            w.write_all(format!("S\t{piece}\t").as_bytes())?;
            w.write_all(&seq.to_ascii_uppercase())?;
            writeln!(w, "\tDP:f:{:.1}", 100.0 * r.share)?;
            if let Some(i) = ending(sa, a) {
                writeln!(w, "L\t{}\t+\t{piece}\t+\t0M", name(sa, i))?;
            }
            if let Some(j) = starting(sb, b) {
                writeln!(w, "L\t{piece}\t+\t{}\t+\t0M", name(sb, j))?;
            }
        }
    }
    Ok(true)
}

/// Writes the recombining repeats ([`Repeat`]) as `repeats.tsv`: each pair's
/// length, its two copies, the recombinant molecules' depth as a share of
/// the organelle's (`share`), the share of the reads crossing from a copy's
/// flank into the repeat that hold a recombinant join (`read_share`,
/// share / (1 + share): the assembled arrangement is read at the organelle's
/// full depth beside them), and the side pieces in `mito.gfa`; with reads
/// ([`haplotypes`]) a last column, `reads`: `all` where the recombinant forms
/// are in the reads, `none` where they are in no read (the side pieces are
/// the graph's alone).
pub fn write_repeats(w: &mut impl Write, comps: &Compartments, sim: &Simulated, haps: Option<&Haplotypes>) -> io::Result<()> {
    writeln!(w, "repeat\tlength\tfirst\tsecond\tshare\tread_share\tpieces{}", if haps.is_some() { "\treads" } else { "" })?;
    let name = |s: &Stretch| comps.list[s.comp].genome.name(s.seq).to_string();
    for (i, r) in sim.repeats.iter().enumerate() {
        writeln!(
            w,
            "R{n}\t{}\t{}:{}-{}\t{}:{}-{}\t{:.4}\t{:.4}\tr{n}a,r{n}b{}",
            r.first.len(),
            name(&r.first),
            r.first.start,
            r.first.end,
            name(&r.second),
            r.second.start,
            r.second.end,
            r.share,
            r.share / (1.0 + r.share),
            haps.map_or(String::new(), |h| format!("\t{}", if h.repeats[i] { "all" } else { "none" })),
            n = i + 1
        )?;
    }
    Ok(())
}

/// Writes the edited assembly as FASTA, 80 bases a line: the nucleus first,
/// each organelle sequence with an INSDC-style `organelle:` description so
/// `mmom scan` finds it again.
pub fn write_fasta(w: &mut impl Write, comps: &Compartments, sim: &Simulated) -> io::Result<()> {
    write_seqs(w, comps, &sim.seqs)
}

/// Writes the relative's genome (with a [`Split`]) as [`write_fasta`] writes
/// the assembly; nothing without one.
pub fn write_relative(w: &mut impl Write, comps: &Compartments, sim: &Simulated) -> io::Result<()> {
    match &sim.relative {
        Some(r) => write_seqs(w, comps, r),
        None => Ok(()),
    }
}

/// Writes the nucleus's other haplotype `h` (1 for the second, up to
/// [`Haplotypes::ploidy`] - 1) as FASTA, as [`write_fasta`] writes the
/// assembly's nucleus: the haplotype an assembler would give beside the
/// first, with the transfers it lacks left out, for `scan --haplotype`. It
/// has no organelles (the first holds them, as in ToL's releases).
pub fn write_haplotype(w: &mut impl Write, comps: &Compartments, haps: &Haplotypes, h: usize) -> io::Result<()> {
    let nuclear = comps.find(NUCLEAR).expect("a nucleus");
    let mut seqs: Vec<Vec<Vec<u8>>> = vec![Vec::new(); comps.list.len()];
    seqs[nuclear] = haps.others[h - 1].clone();
    write_seqs(w, comps, &seqs)
}

fn write_seqs(w: &mut impl Write, comps: &Compartments, seqs: &[Vec<Vec<u8>>]) -> io::Result<()> {
    for (c, comp) in comps.list.iter().enumerate() {
        let desc = match comp.name.as_str() {
            NUCLEAR => String::new(),
            "mito" => " organelle: mitochondrion".into(),
            "plastid" => " organelle: plastid:chloroplast".into(),
            other => format!(" organelle: {other}"),
        };
        for (s, letters) in seqs[c].iter().enumerate() {
            writeln!(w, ">{}{desc}", comp.genome.name(s))?;
            for line in letters.chunks(80) {
                w.write_all(line)?;
                w.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// Writes the truth table: one row per planted transfer, places 0-based and
/// half-open in the edited assembly, as mmom's tables give them. With a
/// relative, `when` says before or after the split, and `relative` what the
/// relative has at the recipient's site (`filled`; `empty`; `lost`, empty
/// though before the split); else both are `-`.
pub fn write_truth(w: &mut impl Write, comps: &Compartments, sim: &Simulated) -> io::Result<()> {
    write_truth_reads(w, comps, sim, None)
}

/// [`write_truth`], with reads ([`haplotypes`]) a last column, `reads`: what
/// they hold of each transfer ([`Zygosity::name`]: `M/P`, `all` or `none`).
pub fn write_truth_reads(w: &mut impl Write, comps: &Compartments, sim: &Simulated, haps: Option<&Haplotypes>) -> io::Result<()> {
    let zygosity = haps.map(|h| (&h.zygosity[..], h.ploidy));
    writeln!(
        w,
        "id\tkind\tclass\tdonor\tfrom\trecipient\tseq\tstart\tend\tlength\tstrand\tidentity\tsubstitutions\tindels\tholds\twhen\trelative{}{}",
        if sim.site_changes > 0 { "\tsite" } else { "" },
        if zygosity.is_some() { "\treads" } else { "" }
    )?;
    let name = |s: &Stretch| comps.list[s.comp].genome.name(s.seq).to_string();
    for (i, p) in sim.planted.iter().enumerate() {
        let from: Vec<String> = p.from.iter().map(|s| format!("{}:{}-{}", name(s), s.start, s.end)).collect();
        writeln!(
            w,
            "P{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}{}{}",
            i + 1,
            p.kind.name(),
            p.kind.class(),
            comps.list[p.from[0].comp].name,
            from.join(","),
            comps.list[p.at.comp].name,
            name(&p.at),
            p.at.start,
            p.at.end,
            p.at.len(),
            if p.reverse { '-' } else { '+' },
            p.identity,
            p.substitutions,
            p.indels,
            p.holds.map_or("-".to_string(), |h| format!("P{}", h + 1)),
            match p.when {
                When::Alone => "-",
                When::Before => "before",
                When::After => "after",
            },
            match (p.when, p.lost) {
                (When::Alone, _) => "-",
                (When::Before, false) => "filled",
                (When::Before, true) => "lost",
                (When::After, _) => "empty",
            },
            if sim.site_changes > 0 { format!("\t{}", p.site.name()) } else { String::new() },
            zygosity.map_or(String::new(), |(z, p)| format!("\t{}", z[i].name(p))),
        )?;
    }
    Ok(())
}

/// xorshift64*, seeded through splitmix64.
pub(crate) struct Rng(u64);

impl Rng {
    pub(crate) fn new(seed: u64) -> Rng {
        let mut z = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        Rng((z ^ (z >> 31)) | 1)
    }
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    /// In 0..n (n > 0).
    pub(crate) fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    /// In [0, 1).
    pub(crate) fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use mmat::Genome;

    fn random(rng: &mut Rng, n: usize) -> String {
        (0..n).map(|_| b"ACGT"[rng.below(4) as usize] as char).collect()
    }

    fn comps(plastid: bool) -> Compartments {
        let mut rng = Rng::new(7);
        let nuc = Genome::from_seqs([("chr1", random(&mut rng, 300_000)), ("chr2", random(&mut rng, 200_000))]);
        let mt = Genome::from_seqs([("mt", random(&mut rng, 80_000))]);
        let mut list = vec![
            Compartment::new(NUCLEAR, nuc, vec![false, false], vec![Source::Default; 2]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
        ];
        if plastid {
            let pt = Genome::from_seqs([("pt", random(&mut rng, 60_000))]);
            list.push(Compartment::new("plastid", pt, vec![true], vec![Source::Header]));
        }
        Compartments::new(list).unwrap()
    }

    fn plan() -> Plan {
        Plan { per_kind: 6, length: (100, 3000), spacing: 1000, ..Plan::default() }
    }

    fn copy_of(sim: &Simulated, p: &Planted) -> (Vec<u8>, Vec<u8>) {
        let mut source = Vec::new();
        for s in &p.from {
            source.extend_from_slice(&sim.seqs[s.comp][s.seq][s.start as usize..s.end as usize]);
        }
        if p.reverse {
            source = revcomp(&source);
        }
        (sim.seqs[p.at.comp][p.at.seq][p.at.start as usize..p.at.end as usize].to_vec(), source)
    }

    #[test]
    fn every_copy_is_where_the_table_says() {
        let c = comps(true);
        let exact = Plan { identity: (100.0, 100.0), ..plan() };
        let sim = simulate(&c, &exact).unwrap();
        assert!(sim.missing.is_empty() && sim.short.is_empty(), "{:?} {:?}", sim.missing, sim.short);
        assert_eq!(sim.planted.len(), 7 * 6);
        for p in &sim.planted {
            let (copy, source) = copy_of(&sim, p);
            assert_eq!(copy, source, "{:?}", p);
            assert_eq!((p.substitutions, p.indels), (0, 0));
        }
        // a NUMT+MTPT's donor holds its MTPT, with flanks
        for p in sim.planted.iter().filter(|p| p.kind == Kind::NumtMtpt) {
            let m = &sim.planted[p.holds.unwrap()];
            assert_eq!(m.kind, Kind::Mtpt);
            assert!(p.from[0].start <= m.at.start && m.at.end <= p.from[0].end && p.from[0].seq == m.at.seq);
        }
        // a mosaic's halves are apart
        for p in sim.planted.iter().filter(|p| p.kind == Kind::MosaicNumt) {
            let (a, b) = (p.from[0], p.from[1]);
            assert!(b.start >= a.end + 1000 || a.start >= b.end + 1000);
        }
        let total: u64 = sim.seqs.iter().flatten().map(|s| s.len() as u64).sum();
        let before: u64 = c.list.iter().map(|x| x.genome.total_len()).sum();
        assert_eq!(total - before, sim.planted.iter().map(|p| p.at.len()).sum::<u64>());
    }

    #[test]
    fn substitutions_are_counted_and_identity_is_near_the_plan() {
        let c = comps(true);
        let subs_only = Plan { identity: (80.0, 80.0), indels: 0.0, ..plan() };
        let sim = simulate(&c, &subs_only).unwrap();
        let (mut diff, mut len) = (0u64, 0u64);
        for p in &sim.planted {
            let (copy, source) = copy_of(&sim, p);
            let d = copy.iter().zip(&source).filter(|(a, b)| a != b).count() as u64;
            assert_eq!(d, p.substitutions);
            diff += d;
            len += copy.len() as u64;
        }
        let identity = 100.0 * (1.0 - diff as f64 / len as f64);
        assert!((identity - 80.0).abs() < 1.0, "{identity}");
    }

    #[test]
    fn same_seed_same_genome_and_missing_compartments_said() {
        let c = comps(true);
        let a = simulate(&c, &plan()).unwrap();
        let b = simulate(&c, &plan()).unwrap();
        let other = simulate(&c, &Plan { seed: 2, ..plan() }).unwrap();
        assert_eq!(a.seqs, b.seqs);
        assert_ne!(a.seqs, other.seqs);
        let animal = simulate(&comps(false), &plan()).unwrap();
        assert_eq!(animal.missing, [Kind::Mtpt, Kind::MitoInPlastid, Kind::NumtMtpt, Kind::Nupt]);
        assert!(animal.planted.iter().all(|p| matches!(p.kind, Kind::NuclearInMito | Kind::Numt | Kind::MosaicNumt)));
    }

    #[test]
    fn no_room_is_reported() {
        let c = comps(true);
        let crowded = Plan { kinds: vec![Kind::MitoInPlastid], per_kind: 50, spacing: 5000, ..plan() };
        let sim = simulate(&c, &crowded).unwrap();
        assert_eq!(sim.short.len(), 1);
        assert!(sim.short[0].1 < 50 && sim.short[0].1 == sim.planted.len());
    }

    #[test]
    fn tandem_arrays_are_no_donors_and_hosting_donors_keep_apart() {
        let mut rng = Rng::new(11);
        // chr1 a satellite of 178-bp monomers, each with ~2% changes; chr2 unique
        let monomer = random(&mut rng, 178).into_bytes();
        let mut sat = Vec::new();
        while sat.len() < 400_000 {
            sat.extend(mutate(&mut rng, &monomer, 98.0, 0.0).0);
        }
        assert!(tandem(&sat[..1000]) && !tandem(random(&mut rng, 1000).as_bytes()));
        let nuc = Genome::from_seqs([("sat", sat), ("chr2", random(&mut rng, 100_000).into_bytes())]);
        let mt = Genome::from_seqs([("mt", random(&mut rng, 200_000))]);
        let c = Compartments::new(vec![
            Compartment::new(NUCLEAR, nuc, vec![false, false], vec![Source::Default; 2]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
        ])
        .unwrap();
        let p = Plan { kinds: vec![Kind::NuclearInMito], per_kind: 10, length: (300, 3000), ..Plan::default() };
        let sim = simulate(&c, &p).unwrap();
        assert_eq!(sim.planted.len(), 10);
        let from: Vec<Stretch> = sim.planted.iter().map(|q| q.from[0]).collect();
        assert!(from.iter().all(|s| s.seq == 1), "{from:?}");
        for (i, a) in from.iter().enumerate() {
            for b in &from[i + 1..] {
                assert!(a.end + 3000 <= b.start || b.end + 3000 <= a.start, "{a:?} {b:?}");
            }
        }
    }

    #[test]
    fn reads_hold_each_transfer_as_drawn() {
        let c = comps(true);
        let sim = simulate(&c, &Plan { identity: (100.0, 100.0), ..plan() }).unwrap();
        let rp = ReadPlan { depth: 6.0, organelle: 2.0, length: (1000, 3000), het: 0.0, some: 0.3, unread: 0.2, ..ReadPlan::default() };
        let haps = haplotypes(&c, &sim, &rp, 1).unwrap();
        let count = |z: Zygosity| haps.zygosity.iter().filter(|&&x| x == z).count();
        assert!(count(Zygosity::None) > 0 && count(Zygosity::Haplotypes(1)) > 0 && count(Zygosity::Haplotypes(2)) > 0, "{:?}", haps.zygosity);
        // haplotypes for transfers into the nucleus, every copy for those into an organelle
        assert!(sim.planted.iter().zip(&haps.zygosity).all(|(p, z)| *z == Zygosity::None || matches!(z, Zygosity::Haplotypes(_)) == (p.at.comp == 0)));
        // the first haplotype lacks the copies in no read, the second those on one too
        let total = |v: &[Vec<u8>]| v.iter().map(|s| s.len()).sum::<usize>();
        let gone = |f: &dyn Fn(Zygosity) -> bool, comp: usize| -> usize {
            sim.planted.iter().zip(&haps.zygosity).filter(|(p, z)| f(**z) && p.at.comp == comp).map(|(p, _)| p.at.len() as usize).sum()
        };
        for comp in 0..3 {
            assert_eq!(total(&sim.seqs[comp]) - total(&haps.first[comp]), gone(&|z| z == Zygosity::None, comp));
        }
        assert_eq!(haps.others.len(), 1);
        assert_eq!(total(&sim.seqs[0]) - total(&haps.others[0]), gone(&|z| z != Zygosity::Haplotypes(2), 0));
        // the reads cover each haplotype at the depth asked
        let mut out = Vec::new();
        let (n, bases) = write_reads(&mut out, &c, &haps, &rp, 1).unwrap();
        let organelles = (total(&haps.first[1]) + total(&haps.first[2])) as f64;
        let want = rp.depth / 2.0 * (total(&haps.first[0]) + total(&haps.others[0])) as f64 + rp.depth * rp.organelle * organelles;
        assert!((bases as f64 / want - 1.0).abs() < 0.02, "{bases} bases, {want} wanted");
        assert_eq!(out.iter().filter(|&&b| b == b'>').count() as u64, n);
        // the same seed, the same reads
        let mut again = Vec::new();
        write_reads(&mut again, &c, &haplotypes(&c, &sim, &rp, 1).unwrap(), &rp, 1).unwrap();
        assert_eq!(out, again);
        // shares that can't be are refused, and so are ploidies
        assert!(haplotypes(&c, &sim, &ReadPlan { some: 0.7, unread: 0.5, ..rp }, 1).is_err());
        assert!(haplotypes(&c, &sim, &ReadPlan { ploidy: 0, ..rp }, 1).is_err());
        assert!(haplotypes(&c, &sim, &ReadPlan { ploidy: 9, ..rp }, 1).is_err());
        assert!(haplotypes(&c, &sim, &ReadPlan { ploidy: 1, ..rp }, 1).is_err());
        assert!(haplotypes(&c, &sim, &ReadPlan { ploidy: 1, some: 0.0, ..rp }, 1).is_ok());
    }

    #[test]
    fn a_polyploids_haplotypes_hold_each_transfer_as_drawn() {
        let c = comps(true);
        let sim = simulate(&c, &Plan { identity: (100.0, 100.0), ..plan() }).unwrap();
        let rp = ReadPlan { depth: 8.0, ploidy: 4, organelle: 2.0, length: (1000, 3000), het: 0.0, some: 0.6, unread: 0.1, ..ReadPlan::default() };
        let haps = haplotypes(&c, &sim, &rp, 3).unwrap();
        assert_eq!(haps.others.len(), 3);
        // on 1 to 3 of the 4 (each seen), or all 4
        let count = |z: Zygosity| haps.zygosity.iter().filter(|&&x| x == z).count();
        assert!((1..=4).all(|m| count(Zygosity::Haplotypes(m)) > 0), "{:?}", haps.zygosity);
        // each haplotype lacks the copies it doesn't hold: the other haplotypes together lack
        // 4 - m copies of a transfer on m (the first holds every one in the reads)
        let total = |v: &[Vec<u8>]| v.iter().map(|s| s.len()).sum::<usize>();
        let lacked: usize = haps.others.iter().map(|h| total(&sim.seqs[0]) - total(h)).sum();
        let want: usize = sim
            .planted
            .iter()
            .zip(&haps.zygosity)
            .filter(|(p, _)| p.at.comp == 0)
            .map(|(p, z)| p.at.len() as usize * match z { Zygosity::Haplotypes(m) => 4 - *m as usize, _ => 3 })
            .sum();
        assert_eq!(lacked, want);
        let mut out = Vec::new();
        let (_, bases) = write_reads(&mut out, &c, &haps, &rp, 3).unwrap();
        let nuclear = total(&haps.first[0]) + haps.others.iter().map(|h| total(h)).sum::<usize>();
        let want = rp.depth / 4.0 * nuclear as f64 + rp.depth * rp.organelle * (total(&haps.first[1]) + total(&haps.first[2])) as f64;
        assert!((bases as f64 / want - 1.0).abs() < 0.02, "{bases} bases, {want} wanted");
        assert_eq!(Zygosity::Haplotypes(3).name(4), "3/4");
    }

    #[test]
    fn site_changes_are_undone_wherever_the_copy_is_not() {
        let c = comps(true);
        let plan = Plan { identity: (100.0, 100.0), site_changes: 20, ..plan() };
        let sim = simulate(&c, &plan).unwrap();
        let kinds = |f: &dyn Fn(&Site) -> bool| sim.planted.iter().filter(|p| f(&p.site)).count();
        assert!(kinds(&|s| *s == Site::Clean) > 0 && kinds(&|s| matches!(s, Site::Deletion(_))) > 0 && kinds(&|s| matches!(s, Site::Duplication(_))) > 0);
        for p in &sim.planted {
            let (copy, source) = copy_of(&sim, p);
            assert_eq!(copy, source, "{p:?}");
            let seq = &sim.seqs[p.at.comp][p.at.seq];
            let (a, b) = (p.at.start as usize, p.at.end as usize);
            match &p.site {
                // the bases before the copy stand again after it
                Site::Duplication(n) => assert!((1..=20).contains(n) && seq[a - *n as usize..a] == seq[b..b + *n as usize]),
                Site::Deletion(d) => assert!((1..=20).contains(&d.len())),
                Site::Clean => {}
            }
        }
        let original = |i: usize, s: usize| {
            let mut v = Vec::new();
            c.list[i].genome.letters(s, 0, c.list[i].genome.seq_len(s), &mut v);
            v
        };
        // every transfer in no read: the first haplotype is the assembly as it was
        let none = ReadPlan { depth: 2.0, organelle: 1.0, length: (1000, 2000), some: 0.0, unread: 1.0, ..ReadPlan::default() };
        let haps = haplotypes(&c, &sim, &none, 1).unwrap();
        for (i, comp) in c.list.iter().enumerate() {
            assert_eq!(haps.first[i].len(), comp.genome.len());
            for (s, seq) in haps.first[i].iter().enumerate() {
                assert_eq!(*seq, original(i, s), "compartment {i}, sequence {s}");
            }
        }
        // every nuclear transfer on the first of two haplotypes: the second is the nucleus as it was
        let one = ReadPlan { het: 0.0, some: 1.0, unread: 0.0, ..none };
        let haps = haplotypes(&c, &sim, &one, 1).unwrap();
        assert!((0..2).all(|s| haps.others[0][s] == original(0, s)));
        // a relative that lost every transfer, with no substitutions, is the assembly as it was
        let split = Split { identity: 95.0, before: 1.0, losses: 1.0, divergence: 0.0 };
        let rel = simulate(&c, &Plan { identity: (85.0, 100.0), split: Some(split), ..plan.clone() }).unwrap();
        assert!(rel.planted.iter().any(|p| p.site != Site::Clean));
        let rel = rel.relative.unwrap();
        assert!(c.list.iter().enumerate().all(|(i, comp)| (0..comp.genome.len()).all(|s| rel[i][s] == original(i, s))));
        // truth.tsv says what each did
        let mut out = Vec::new();
        write_truth(&mut out, &c, &sim).unwrap();
        let t = String::from_utf8(out).unwrap();
        assert!(t.lines().next().unwrap().ends_with("\tsite") && t.contains("\tdeletion:") && t.contains("\tduplication:"));
        // a change as long as the spacing is refused
        assert!(simulate(&c, &Plan { site_changes: 1000, ..plan }).is_err());
    }

    #[test]
    fn recombining_repeats_are_read_at_their_share_and_their_side_pieces_hold_no_kmer_of_their_own() {
        let c = comps(true);
        let plan = Plan { identity: (100.0, 100.0), recombining: 3, repeat_length: (100, 400), recombinant: (0.1, 0.1), ..plan() };
        let sim = simulate(&c, &plan).unwrap();
        assert_eq!(sim.repeats.len(), 3);
        let mt = &sim.seqs[1][0];
        for r in &sim.repeats {
            assert_eq!(mt[r.first.start as usize..r.first.end as usize], mt[r.second.start as usize..r.second.end as usize]);
            assert!((100..=400).contains(&r.first.len()) && (r.share - 0.1).abs() < 1e-12);
        }
        // the transfers' copies are still where the table says, and the same as without repeats
        for p in &sim.planted {
            let (copy, source) = copy_of(&sim, p);
            assert_eq!(copy, source, "{p:?}");
        }
        let without = simulate(&c, &Plan { recombining: 0, ..plan.clone() }).unwrap();
        assert_eq!(without.planted.len(), sim.planted.len());
        assert!(without.repeats.is_empty() && !write_graph(&mut Vec::new(), &c, &without).unwrap());
        // the graph's side pieces: every 31-mer in the mitochondrion (round its origin), at the
        // recombinant's depth, with a link in and a link out
        let mut g = Vec::new();
        assert!(write_graph(&mut g, &c, &sim).unwrap());
        let g = String::from_utf8(g).unwrap();
        let round: Vec<u8> = mt.iter().chain(&mt[..1000]).copied().collect();
        let kmers: HashSet<&[u8]> = round.windows(31).collect();
        let pieces: Vec<Vec<&str>> = g.lines().filter(|l| l.starts_with("S\tr")).map(|l| l.split('\t').collect()).collect();
        assert_eq!(pieces.len(), 6);
        for f in &pieces {
            assert_eq!(f[3], "DP:f:10.0");
            assert!(f[2].len() > 1000 && f[2].as_bytes().windows(31).all(|w| kmers.contains(w)), "{}", f[1]);
            let tag = format!("\t{}\t", f[1]);
            assert_eq!(g.lines().filter(|l| l.starts_with("L\t") && l.contains(&tag)).count(), 2);
        }
        // the reads: across both copies of each repeat, a tenth as many recombinant molecules as
        // assembled (about 22 reads a join here, so pooled over the six joins)
        let rp = ReadPlan { depth: 5.0, organelle: 50.0, length: (3000, 6000), errors: 0.0, het: 0.0, some: 0.0, unread: 0.0, ..ReadPlan::default() };
        let haps = haplotypes(&c, &sim, &rp, 1).unwrap();
        assert_eq!(haps.molecules.len(), 6);
        let mut out = Vec::new();
        write_reads(&mut out, &c, &haps, &rp, 1).unwrap();
        let reads: Vec<&[u8]> = out.split(|&b| b == b'\n').filter(|l| !l.is_empty() && l[0] != b'>').collect();
        let has = |pat: &[u8]| {
            let rc = revcomp(pat);
            reads.iter().filter(|r| r.windows(pat.len()).any(|w| w == pat || w == &rc[..])).count()
        };
        let (mut assembled, mut recombinant) = (0, 0);
        for r in &sim.repeats {
            let rep = &mt[r.first.start as usize..r.first.end as usize];
            let before = |x: &Stretch| stretch_of(mt, true, x.start as i64 - 50, x.start as i64);
            let after = |x: &Stretch| stretch_of(mt, true, x.end as i64, x.end as i64 + 50);
            for (x, y) in [(&r.first, &r.second), (&r.second, &r.first)] {
                assembled += has(&[&before(x)[..], rep, &after(x)].concat());
                recombinant += has(&[&before(x)[..], rep, &after(y)].concat());
            }
        }
        let got = recombinant as f64 / (assembled + recombinant) as f64;
        assert!(recombinant > 60 && (got - 0.1 / 1.1).abs() < 0.02, "{assembled} assembled, {recombinant} recombinant");
        let mut t = Vec::new();
        write_repeats(&mut t, &c, &sim, None).unwrap();
        let t = String::from_utf8(t).unwrap();
        assert_eq!(t.lines().count(), 4);
        assert!(t.lines().nth(1).unwrap().ends_with("\t0.1000\t0.0909\tr1a,r1b"));
        // with reads, whether the recombinant forms are in them: all are here; with every repeat
        // in no read, none is, and no recombinant molecule is read
        let mut t = Vec::new();
        write_repeats(&mut t, &c, &sim, Some(&haps)).unwrap();
        assert!(String::from_utf8(t).unwrap().lines().skip(1).all(|l| l.ends_with("\tr1a,r1b\tall") || l.ends_with("\tall")));
        let none = haplotypes(&c, &sim, &ReadPlan { unread: 1.0, ..rp }, 1).unwrap();
        assert!(none.molecules.is_empty() && none.repeats.iter().all(|&x| !x));
        let mut t = Vec::new();
        write_repeats(&mut t, &c, &sim, Some(&none)).unwrap();
        assert!(String::from_utf8(t).unwrap().lines().skip(1).all(|l| l.ends_with("\tnone")));
        // shares and lengths that can't be are refused, and so is a genome without a mitochondrion
        assert!(simulate(&c, &Plan { recombinant: (0.0, 0.1), ..plan.clone() }).is_err());
        assert!(simulate(&c, &Plan { repeat_length: (20, 400), ..plan.clone() }).is_err());
    }

    #[test]
    fn a_relative_has_the_earlier_transfers_and_not_the_later() {
        let c = comps(true);
        let split = Split { identity: 95.0, before: 0.5, losses: 0.25, divergence: 0.03 };
        let plan = Plan { identity: (85.0, 100.0), split: Some(split), ..plan() };
        let sim = simulate(&c, &plan).unwrap();
        let rel = sim.relative.as_ref().unwrap();
        let total = |x: &Vec<Vec<Vec<u8>>>| x.iter().flatten().map(|s| s.len()).sum::<usize>();
        // the relative lacks the later copies and the lost ones, and nothing else
        let gone: usize = sim.planted.iter().filter(|p| p.when == When::After || p.lost).map(|p| p.at.len() as usize).sum();
        assert_eq!(total(&sim.seqs) - total(rel), gone);
        let before = sim.planted.iter().filter(|p| p.when == When::Before).count();
        let lost = sim.planted.iter().filter(|p| p.lost).count();
        assert!(before >= 20 && sim.planted.iter().filter(|p| p.when == When::After).count() >= 20, "{before}");
        assert_eq!(lost, (before as f64 * 0.25).round() as usize);
        assert!(sim.planted.iter().all(|p| (p.when == When::Before) == (p.identity <= 95.0)));
        assert!(sim.planted.iter().all(|p| !p.lost || p.when == When::Before));
        // substitutions at 3% per base, case kept, N left
        let mut rng = Rng::new(4);
        let orig = format!("{}nnnnNNNN", random(&mut rng, 100_000).to_lowercase()).into_bytes();
        let mut v = vec![vec![orig.clone()]];
        substitute(&mut rng, &mut v, 0.03);
        let diff = orig.iter().zip(&v[0][0]).filter(|(x, y)| x != y).count();
        assert!((2700..3300).contains(&diff), "{diff}");
        assert!(v[0][0].iter().all(|c| c.is_ascii_lowercase() || *c == b'N') && v[0][0].ends_with(b"nnnnNNNN"));
        // the same seed, the same relative
        assert_eq!(simulate(&c, &plan).unwrap().relative, sim.relative);
        // a split identity outside the identities is refused
        let bad = Plan { split: Some(Split { identity: 80.0, ..split }), ..plan.clone() };
        assert!(simulate(&c, &bad).is_err());
    }
}
