//! # mmom: my minimal organelle mapper
//!
//! mmom finds DNA shared between the compartments of one genome assembly: the
//! nucleus, the mitochondrion, the plastid, or any other organelle. It is one
//! library and one command, `mmom`, built on the mm* crates: [mmat] searches,
//! [mmft] reads the sequences, and [mm-io](https://docs.rs/mm-io) puts a
//! provenance line in every output.
//!
//! ## What this version does (stage 1)
//!
//! - **Compartments.** [`Compartments::read`] sorts the assembly's sequences by
//!   their headers (`organelle: mitochondrion`, `organelle: plastid:chloroplast`,
//!   as INSDC releases write them), with overrides ([`Inputs`]). Organelle
//!   sequences are taken as circular unless named linear.
//! - **Search.** [`search::find`] runs mmat's dc-megablast search with the
//!   organelles as queries against the nucleus, and with one organelle against
//!   another (the plastid against the mitochondrion). A circular query is
//!   searched with its first bases appended, so a copy that crosses its origin
//!   comes back as one alignment.
//! - **Organelle repeats.** [`fold::find`] aligns each organelle with itself,
//!   as FastGA aligns a genome with itself. Repeats of at least
//!   [`Options::fold_identity`] percent identity (the plastid's inverted
//!   repeat, the mitochondrion's repeats) fold their later copy onto the
//!   first.
//! - **Events.** [`event::events`] merges the alignments into events on the
//!   host side (the nucleus; of two organelles, the mitochondrion), joining
//!   alignments at most [`Options::gap`] bases apart: a mosaic made of several
//!   pieces is one event. An alignment that only repeats a piece at another
//!   repeat copy is that piece's alternative place, and organelle bases are
//!   counted with each repeat once.
//! - **Outputs.** [`output::write_all`] writes `compartments.tsv`,
//!   `repeats.tsv`, `hits.tsv`, `events.tsv`, `events.HOST.bed` and
//!   `summary.tsv`.
//!
//! Later stages give which way each piece moved ([`direction`]: genes,
//! extent, copy number, a relative's genome) and whether the reads hold each
//! event's joins ([`reads`]: a k-mer table of the reads, or the reads; no read
//! mapped). With an organelle's assembly graph ([`graph`]), the junction line
//! reads the isoforms the assembled sequence leaves out, and the graph's
//! low-depth side paths are tested against the reads; [`chain`] reads the
//! joins inside events of plastid DNA carried in mitochondrial DNA. See the
//! repository's `docs/scope.pdf`.
//!
//! ```no_run
//! let mut inputs = mmom::Inputs::new("genome.fa.gz");
//! inputs.organelles.push(("plastid".into(), "plastid.fa".into()));
//! let run = mmom::scan(&inputs, &mmom::Options::default())?;
//! for e in &run.events {
//!     println!("{}\t{}\t{}", e.id, e.span(), e.identity());
//! }
//! # Ok::<(), mmom::Error>(())
//! ```
//!
//! ## Conventions
//!
//! As in mmat: coordinates are 0-based and half-open on the forward strand;
//! threads default to `$LSB_DJOB_NUMPROC`, else every core; results are the
//! same at any thread count; the library prints nothing.
#![warn(missing_docs)]

pub mod chain;
pub mod compartment;
pub mod direction;
pub mod error;
pub mod event;
pub mod fold;
pub mod genes;
pub mod graph;
pub mod output;
pub mod reads;
pub mod relative;
pub mod search;
pub mod simulate;
pub mod spans;
pub mod state;

pub use compartment::{Compartment, Compartments, Inputs, NUCLEAR};
pub use error::{Error, Result};
pub use direction::{Direction, Grade};
pub use event::Event;
pub use fold::{Folds, Place, Repeat};
pub use genes::Gene;
pub use search::{Match, Side};

/// Settings for [`scan`]. Start from [`Options::default`] and set fields.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Options {
    /// Keep alignments with e-values up to this.
    pub evalue: f64,
    /// Keep alignments of at least this many columns.
    pub min_len: u64,
    /// Join alignments into one event when their host sides are at most this
    /// many bases apart.
    pub gap: u64,
    /// Bases of a circular organelle sequence appended to its end for the
    /// search, so that alignments up to this long past the origin come back
    /// whole (all of it for a shorter sequence).
    pub wrap: u64,
    /// Fold organelle repeats of at least this percent identity (and
    /// [`min_len`](Options::min_len) columns) onto one copy.
    pub fold_identity: f64,
    /// Keep gene calls with E-values up to this.
    pub gene_evalue: f64,
    /// The extent line of [`direction`] votes when an event covers at least
    /// this share of a compartment's folded length.
    pub extent_min: f64,
    /// The copies line of [`direction`] votes for the nucleus when at least
    /// this many nuclear events share an organelle stretch.
    pub copies_min: usize,
    /// And at least this many times the organelle's background: the median,
    /// over its folded bases, of the nuclear events covering a base. A large
    /// plant nucleus can hold tens of copies of most of its mitochondrion
    /// (NUMTs copied with its repeats), so every stretch is shared by
    /// `copies_min` events there; only a stretch shared far beyond that is a
    /// nuclear repeat family. 0 leaves `copies_min` alone.
    pub copies_background: f64,
    /// The organelles the copies line of [`direction`] may find nuclear DNA
    /// in. `None` (the default): the mitochondrion when the assembly has a
    /// plastid (plant mitochondria take up nuclear DNA, plastids almost
    /// never), else none (animal mitochondria don't).
    pub copies_in: Option<Vec<String>>,
    /// The compartments the mosaic line of [`direction`] may read as donors.
    /// `None` (the default): every organelle but the mitochondrion of an
    /// assembly with a plastid. Plant mitochondria rearrange, so nuclear DNA
    /// they took up and later split looks like a mosaic of theirs; plastids
    /// and animal mitochondria keep their order.
    pub mosaic_in: Option<Vec<String>>,
    /// Substitutions per site per year separating the two copies of a
    /// transfer (both lineages together), to turn divergence into years
    /// (`age` in `events.tsv`, `ages.tsv`).
    pub rate: Option<f64>,
    /// Below this percent identity, a stretch that is a gene in both
    /// compartments is ancient homology, not a transfer ([`direction`]).
    pub homology_identity: f64,
    /// Threads; 0 means `$LSB_DJOB_NUMPROC`, else every core.
    pub threads: usize,
}

impl Default for Options {
    /// e-value 1e-10, 100 columns, a gap of 2,000 bases, 20,000 bases
    /// wrapped, repeats of 99% identity folded, gene calls of e-value 1e-5,
    /// an extent of 0.2, 10 copies and five times the background, and
    /// homology below 90% identity for the direction rules.
    fn default() -> Self {
        Options {
            evalue: 1e-10,
            min_len: 100,
            gap: 2_000,
            wrap: 20_000,
            fold_identity: 99.0,
            gene_evalue: 1e-5,
            extent_min: 0.2,
            copies_min: 10,
            copies_background: 5.0,
            copies_in: None,
            mosaic_in: None,
            rate: None,
            homology_identity: 90.0,
            threads: 0,
        }
    }
}

/// Everything one scan found.
#[derive(Debug)]
#[non_exhaustive]
pub struct Run {
    /// The compartments and their sequences.
    pub compartments: Compartments,
    /// The organelles' repeats.
    pub folds: Folds,
    /// Every alignment kept, in search order.
    pub matches: Vec<Match>,
    /// The organelles' gene calls (none without gene sets).
    pub genes: Vec<Gene>,
    /// The events, by host compartment, sequence and position.
    pub events: Vec<Event>,
    /// Substitutions per site per year for the ages in the tables:
    /// [`Options::rate`], else the first dated relative's implied rate.
    pub rate: Option<f64>,
    /// The relatives compared ([`relative::compare`]).
    pub relatives: Vec<relative::Compared>,
    /// What the reads say of the events' joins ([`reads::gather`]), with reads.
    pub reads: Option<reads::Evidence>,
    /// The organelles' assembly graphs ([`Inputs::graphs`]).
    pub graphs: Vec<graph::Graph>,
    /// The joins inside events of mitochondrial and plastid DNA
    /// ([`chain::find`]), with graphs or [`Inputs::chains`].
    pub chains: Option<Vec<chain::Chain>>,
    /// Per graph, what the reads say of its low pieces ([`graph::Graph::assess`]), with reads.
    pub sidepaths: Vec<Option<graph::Assessment>>,
}

impl Run {
    /// A run from its parts (for callers that time the stages themselves).
    pub fn new(compartments: Compartments, folds: Folds, matches: Vec<Match>, genes: Vec<Gene>, events: Vec<Event>) -> Run {
        Run {
            compartments,
            folds,
            matches,
            genes,
            events,
            rate: None,
            relatives: Vec::new(),
            reads: None,
            graphs: Vec::new(),
            chains: None,
            sidepaths: Vec::new(),
        }
    }
}

/// Reads the inputs, finds the organelles' repeats and genes, searches, and
/// forms events.
pub fn scan(inputs: &Inputs, opts: &Options) -> Result<Run> {
    let compartments = Compartments::read(inputs, opts.threads)?;
    let graphs = read_graphs(&compartments, inputs)?;
    let folds = fold::find(&compartments, opts)?;
    let (genes, _) = genes::call(&compartments, &inputs.genes, opts)?;
    let mut matches = search::find(&compartments, opts)?;
    let mut events = event::events(&compartments, &folds, &matches, opts.gap);
    let (nuclear, _) = genes::call_nuclear(&compartments, &inputs.genes, &events, &matches, &genes, opts)?;
    let mut genes = genes;
    genes.splice(0..0, nuclear);
    direction::split_two_way(&compartments, &folds, &mut matches, &genes, &mut events, opts);
    let mut relatives = inputs.relatives.iter().map(|r| relative::compare(&compartments, &matches, &events, r, opts)).collect::<Result<Vec<_>>>()?;
    let votes = relative::votes(&compartments, &events, &relatives);
    let joins = joins(&graphs);
    direction::assign_full(&compartments, &folds, &matches, &genes, &mut events, &votes, &joins, opts);
    for c in &mut relatives {
        c.fit(&compartments, &events);
    }
    let rate = opts.rate.or_else(|| relatives.iter().find_map(|c| c.implied_rate()));
    let mut chains = (inputs.chains || !graphs.is_empty()).then(|| chain::find(&compartments, &matches, &events, &joins, opts));
    let (reads, sidepaths) = match &inputs.reads {
        Some(r) => {
            let (ev, s) = evidence(&compartments, &matches, &events, r, &graphs, chains.as_deref_mut(), opts.threads)?;
            (Some(ev), s)
        }
        None => (None, vec![None; graphs.len()]),
    };
    Ok(Run { compartments, folds, matches, genes, events, rate, relatives, reads, graphs, chains, sidepaths })
}

/// Reads the organelles' assembly graphs ([`Inputs::graphs`]) against their
/// compartments.
pub fn read_graphs(comps: &Compartments, inputs: &Inputs) -> Result<Vec<graph::Graph>> {
    inputs
        .graphs
        .iter()
        .map(|(name, path)| {
            let n = compartment::canonical(name);
            match comps.find(&n) {
                Some(c) if !comps.list[c].is_nuclear() => graph::Graph::read(path, comps, c),
                _ => Err(Error::Invalid(format!("--graph {name}={}: the assembly has no organelle {n}", path.display()))),
            }
        })
        .collect()
}

/// Every graph's isoform joins, for the junction line ([`direction::assign_full`]).
pub fn joins(graphs: &[graph::Graph]) -> Vec<graph::Join> {
    graphs.iter().flat_map(|g| g.joins.iter().cloned()).collect()
}

/// The read evidence: [`reads::gather`], and in the same pass over the reads
/// the `chains`' joins ([`chain::assess`], which sets theirs) and each
/// graph's low pieces ([`graph::Graph::assess`]). Without graphs or chains,
/// [`reads::gather`] alone.
pub fn evidence(
    comps: &Compartments,
    matches: &[Match],
    events: &[Event],
    r: &reads::Reads,
    graphs: &[graph::Graph],
    chains: Option<&mut [chain::Chain]>,
    threads: usize,
) -> Result<(reads::Evidence, Vec<Option<graph::Assessment>>)> {
    let (mut ev, sidepaths) = evidence_kmers(comps, matches, events, r, graphs, chains, threads)?;
    if !r.span.is_empty() {
        ev.spans = Some(spans::gather(comps, matches, events, &ev, graphs, &sidepaths, threads)?);
    }
    Ok((ev, sidepaths))
}

/// The k-mer evidence of [`evidence`].
fn evidence_kmers(
    comps: &Compartments,
    matches: &[Match],
    events: &[Event],
    r: &reads::Reads,
    graphs: &[graph::Graph],
    chains: Option<&mut [chain::Chain]>,
    threads: usize,
) -> Result<(reads::Evidence, Vec<Option<graph::Assessment>>)> {
    if graphs.is_empty() && chains.is_none() {
        return Ok((reads::gather(comps, matches, events, r, threads)?, Vec::new()));
    }
    let k = reads::k_of(r)?;
    let mut windows = match &chains {
        Some(c) => chain::windows(comps, events, c, k),
        None => Vec::new(),
    };
    let n_chain = windows.len();
    let mut sizes = Vec::new();
    for g in graphs {
        let w = g.windows(k);
        sizes.push(w.len());
        windows.extend(w);
    }
    let (ev, profiles) = reads::gather_with(comps, matches, events, r, threads, &windows)?;
    let (cp, mut rest) = profiles.split_at(n_chain);
    if let Some(c) = chains {
        chain::assess(comps, c, cp, k, ev.depth.all, ev.depth.ploidy);
    }
    let nuclear = comps.list.iter().position(|c| c.is_nuclear());
    let plastid = comps.find("plastid");
    let mut sidepaths = Vec::new();
    for (g, n) in graphs.iter().zip(sizes) {
        let (p, more) = rest.split_at(n);
        rest = more;
        sidepaths.push(Some(g.assess(p, k, ev.depth.all, ev.depth.ploidy, nuclear, plastid)));
    }
    Ok((ev, sidepaths))
}
