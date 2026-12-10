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
//! - **Events.** [`event::events`] merges the alignments into events on the
//!   host side (the nucleus; of two organelles, the mitochondrion), joining
//!   alignments at most [`Options::gap`] bases apart: a mosaic made of several
//!   pieces is one event.
//! - **Outputs.** [`output::write_all`] writes `compartments.tsv`,
//!   `hits.tsv`, `events.tsv`, `events.HOST.bed` and `summary.tsv`.
//!
//! Which way each piece moved (genes, extent, copy number), the folding of
//! organelle repeats, and read evidence come in later stages: see the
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

pub mod compartment;
pub mod error;
pub mod event;
pub mod output;
pub mod search;

pub use compartment::{Compartment, Compartments, Inputs, NUCLEAR};
pub use error::{Error, Result};
pub use event::Event;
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
    /// Threads; 0 means `$LSB_DJOB_NUMPROC`, else every core.
    pub threads: usize,
}

impl Default for Options {
    /// e-value 1e-10, 100 columns, a gap of 2,000 bases, 20,000 bases wrapped.
    fn default() -> Self {
        Options { evalue: 1e-10, min_len: 100, gap: 2_000, wrap: 20_000, threads: 0 }
    }
}

/// Everything one scan found.
#[derive(Debug)]
#[non_exhaustive]
pub struct Run {
    /// The compartments and their sequences.
    pub compartments: Compartments,
    /// Every alignment kept, in search order.
    pub matches: Vec<Match>,
    /// The events, by host compartment, sequence and position.
    pub events: Vec<Event>,
}

impl Run {
    /// A run from its parts (for callers that time the stages themselves).
    pub fn new(compartments: Compartments, matches: Vec<Match>, events: Vec<Event>) -> Run {
        Run { compartments, matches, events }
    }
}

/// Reads the inputs, searches, and forms events.
pub fn scan(inputs: &Inputs, opts: &Options) -> Result<Run> {
    let compartments = Compartments::read(inputs, opts.threads)?;
    let matches = search::find(&compartments, opts)?;
    let events = event::events(&compartments, &matches, opts.gap);
    Ok(Run { compartments, matches, events })
}
