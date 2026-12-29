//! The `mmom` command.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use clap::{ArgMatches, Args, CommandFactory, FromArgMatches, Parser, Subcommand};
use mmom::compartment::name_value;
use mmio::log::{step, warn};
use mmom::{Compartments, Folds, Inputs, Options, Run};

#[derive(Parser)]
#[command(
    name = "mmom",
    version,
    about = "My minimal organelle mapper: DNA shared between the nucleus and the organelles of one genome assembly",
    // without this, `--help` shows the doc comment of mm-io's LogArgs, flattened below
    long_about = None
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten)]
    log: mmio::log::LogArgs,
}

#[derive(Subcommand)]
enum Cmd {
    /// Find the DNA shared between compartments: search, events, tables
    Scan(ScanArgs),
    /// Add relatives' genomes, or other haplotypes, to a finished scan without searching again: its
    /// tables rewritten as `scan --relative` (or --haplotype) would have written them (from the
    /// run's state.tsv)
    Relative(RelativeArgs),
    /// Test a finished scan's joins against the reads without searching again: its tables
    /// rewritten as `scan --kmers` or `scan --reads` would have written them (from the run's
    /// state.tsv)
    Reads(ReadsArgs),
    /// Show the compartments mmom finds in an assembly, without searching
    Check(CheckArgs),
    /// Read an organelle's assembly graph against its assembled sequence and the reads, without a
    /// nuclear assembly: graph.tsv, links.tsv and sidepaths.tsv (each low-depth side path's
    /// verdict)
    Graph(GraphArgs),
    /// Plant transfers in an assembly at known places, for measuring mmom: writes the edited
    /// assembly (genome.fa) and the truth (truth.tsv)
    Simulate(SimulateArgs),
}

#[derive(Args)]
struct InputArgs {
    /// The assembly (FASTA, FASTQ or GenBank/EMBL; plain, gzip, BGZF or zstd). Organelles are found
    /// by their headers ("organelle: mitochondrion", "organelle: plastid:chloroplast")
    genome: PathBuf,
    /// Organelle sequences from a file of their own, as NAME=FILE (mito=mt.fa); assembly sequences
    /// whose headers name the same organelle are then left out. Repeatable
    #[arg(long = "organelle", value_name = "NAME=FILE")]
    organelles: Vec<String>,
    /// Put assembly sequences in a compartment whatever their headers say, as NAME=SEQ[,SEQ...]
    /// (mito=ctg12,ctg40; nuclear=ctg7). Repeatable
    #[arg(long, value_name = "NAME=SEQ[,SEQ]")]
    assign: Vec<String>,
    /// Organelle sequences that are linear (the rest are taken as circular)
    #[arg(long, value_name = "SEQ[,SEQ]", value_delimiter = ',')]
    linear: Vec<String>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
    /// Leave the provenance line out of the outputs
    #[arg(long)]
    no_provenance: bool,
}

#[derive(Args)]
struct GeneArgs {
    /// Gene-family models for a compartment, as NAME=FILE (DNA profile HMMs in HMMER's format, as
    /// OatkDB builds them: mito=viridiplantae_mito.fam). Each organelle is scanned with its own
    /// set; a nuclear set (rRNA models, as db/nuclear_rrna.sh builds) only where events carry
    /// organelle genes, to tell ancient homology from transfer. Sets for compartments the
    /// assembly lacks are skipped. Repeatable
    #[arg(long = "genes", value_name = "NAME=FILE")]
    genes: Vec<String>,
    /// A gene-set directory: one HMM file per compartment, named for it (mito.hmm, plastid.hmm,
    /// nuclear.hmm), as mmom's db/ scripts build them. --genes replaces one compartment's set
    #[arg(long, value_name = "DIR")]
    db: Option<PathBuf>,
}

#[derive(Args)]
struct ScanArgs {
    #[command(flatten)]
    input: InputArgs,
    #[command(flatten)]
    sets: GeneArgs,
    /// Output directory
    #[arg(short, long, value_name = "DIR")]
    out: PathBuf,
    /// Keep alignments with e-values up to this
    #[arg(short, long, default_value = "1e-10")]
    evalue: f64,
    /// Keep alignments of at least this many columns
    #[arg(long, default_value_t = 100)]
    min_len: u64,
    /// Join alignments into one event when their host sides are at most this many bases apart
    #[arg(long, default_value_t = 2000)]
    gap: u64,
    /// Bases of each circular organelle sequence appended for the search, so alignments over the
    /// origin come back whole
    #[arg(long, default_value_t = 20000)]
    wrap: u64,
    /// Fold organelle repeats (the plastid's inverted repeat, the mitochondrion's repeats) of at
    /// least this percent identity onto one copy
    #[arg(long, default_value_t = 99.0)]
    fold_identity: f64,
    /// Keep gene calls with e-values up to this
    #[arg(long, default_value = "1e-5")]
    gene_evalue: f64,
    /// Direction: an event covering at least this share of a compartment says it is the donor
    #[arg(long, default_value_t = 0.2)]
    extent_min: f64,
    /// Direction: an organelle stretch shared by at least this many nuclear events (and carrying
    /// none of the organelle's genes) says the nucleus is the donor
    #[arg(long, default_value_t = 10)]
    copies_min: usize,
    /// Direction: the copies line also needs at least this many times the organelle's background
    /// (the median nuclear events over its bases; large plant nuclei hold many NUMT copies); 0 is off
    #[arg(long, default_value_t = 5.0)]
    copies_background: f64,
    /// Direction: the organelles the copies line may find nuclear DNA in, comma-separated, or
    /// `none`; `auto` is the mitochondrion when the assembly has a plastid (plants), else none
    #[arg(long, default_value = "auto")]
    copies_in: String,
    /// Direction: the compartments the mosaic line may read as donors, comma-separated, or `none`;
    /// `auto` is every organelle but the mitochondrion of an assembly with a plastid (plant
    /// mitochondria rearrange)
    #[arg(long, default_value = "auto")]
    mosaic_in: String,
    /// Substitutions per site per year separating the two copies of a transfer, to give ages in
    /// years (events.tsv `age`, ages.tsv); without it, a dated relative's implied rate is used
    #[arg(long)]
    rate: Option<f64>,
    /// A relative's genome to compare each event with, as PATH or PATH=MYA (when the two lineages
    /// split, in millions of years); repeatable. Its organelles are found by their headers
    /// (organelle: mitochondrion ...). Gives the relative direction line, relative.tsv and
    /// relatives.tsv
    #[arg(long = "relative", value_name = "PATH[=MYA]")]
    relatives: Vec<String>,
    /// Another haplotype of the same individual (a diploid's hap2 beside hap1); repeatable. Its
    /// organelles are this genome's, so it needs none. A nuclear site empty there gives the
    /// haplotype direction line (the nucleus received the DNA); rows in relative.tsv and
    /// relatives.tsv
    #[arg(long = "haplotype", value_name = "PATH")]
    haplotypes: Vec<PathBuf>,
    /// Direction: below this percent identity, a stretch that is a gene in both compartments is
    /// ancient homology, not a transfer
    #[arg(long, default_value_t = 90.0)]
    homology_identity: f64,
    /// An organelle's assembly graph (GFA 1: oatk, MitoHiFi, hifiasm), as NAME=FILE
    /// (mito=asm.mito.gfa): the junction line reads the isoforms its links make, and with reads its
    /// low-depth side paths get a verdict. Gives chains.tsv, graph.tsv, links.tsv and
    /// sidepaths.tsv. Repeatable
    #[arg(long = "graph", value_name = "NAME=FILE")]
    graphs: Vec<String>,
    /// Write chains.tsv (the joins inside events of mitochondrial and plastid DNA, read against
    /// the reads) even without --graph
    #[arg(long)]
    chains: bool,
    #[command(flatten)]
    reads: ReadArgs,
}

#[derive(Args)]
struct ReadArgs {
    /// A k-mer table of the reads (FastK's or mmkt's NAME.ktab, its NAME.hist beside it if there is
    /// one; ToL's HiFi k31 tables: tol -k ID): each event's joins are tested against it, giving
    /// junctions.tsv and reads.tsv
    #[arg(long, value_name = "TABLE")]
    kmers: Option<PathBuf>,
    /// Read files (FASTA, FASTQ, SAM, BAM or CRAM; plain or compressed) to test each event's joins
    /// against, counting only the k-mers needed; repeatable
    #[arg(long, value_name = "FILE")]
    reads: Vec<PathBuf>,
    /// With --reads: the k-mer length [default: 31]
    #[arg(long, value_name = "K")]
    reads_k: Option<usize>,
    /// The nuclear depth over all the genome's copies (read k-mer count of sequence single-copy in
    /// the assembly; both haplotypes of a diploid) [default: from the table's histogram, else from
    /// sampled single-copy k-mers]
    #[arg(long, value_name = "COUNT")]
    depth: Option<f64>,
    /// The genome's copies of each place in the assembly, 1 to 8: 2 in a diploid, 4 in an
    /// autotetraploid, 2 in an allotetraploid assembled by subgenome [default: measured from the
    /// reads' k-mers where they show it, else 2]
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..=8))]
    ploidy: Option<u32>,
    /// With --reads (FASTA or FASTQ): also test each stretch with the reads that cross it whole,
    /// from one flank to the other, as holding the insert or the site without it, giving spans.tsv;
    /// and with a graph, each walk through its shared side paths (no k-mer of their own) by the
    /// reads holding it, giving sidespans.tsv. With --kmers too, the k-mers come from the table and only this pass reads
    /// the files
    #[arg(long, requires = "reads")]
    span: bool,
}

impl ReadArgs {
    fn reads(&self) -> mmom::Result<Option<mmom::reads::Reads>> {
        if self.kmers.is_some() && !self.reads.is_empty() && !self.span {
            return Err(mmom::Error::Invalid("give --kmers or --reads (both only with --span: k-mers from the table, reads across whole stretches from the files)".into()));
        }
        let mut r = match (&self.kmers, self.reads.is_empty()) {
            (Some(t), _) => mmom::reads::Reads::table(t),
            (None, false) => mmom::reads::Reads::files(self.reads.iter().cloned()),
            (None, true) => return Ok(None),
        };
        r.k = self.reads_k.unwrap_or(31);
        r.depth = self.depth;
        r.ploidy = self.ploidy;
        if self.span {
            r.span = self.reads.clone();
        }
        Ok(Some(r))
    }
}

#[derive(Args)]
struct ReadsArgs {
    /// A scan's output directory (with its state.tsv). The assembly and organelle files the scan
    /// read must still be where they were
    run: PathBuf,
    #[command(flatten)]
    reads: ReadArgs,
    /// Write the tables here [default: over the run's own]
    #[arg(short, long, value_name = "DIR")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
    /// Leave the provenance line out of the outputs
    #[arg(long)]
    no_provenance: bool,
}

#[derive(Args)]
struct RelativeArgs {
    /// A scan's output directory (with its state.tsv). The assembly and organelle files the scan
    /// read must still be where they were
    run: PathBuf,
    /// Relatives' genomes, as PATH or PATH=MYA (when the two lineages split, in millions of years).
    /// They join those the run already has; one already there is replaced, so a date can be added
    #[arg(required_unless_present = "haplotypes", value_name = "PATH[=MYA]")]
    relatives: Vec<String>,
    /// Another haplotype of the same individual, as scan --haplotype; repeatable. Joins those the
    /// run already has
    #[arg(long = "haplotype", value_name = "PATH")]
    haplotypes: Vec<PathBuf>,
    /// Write the tables here [default: over the run's own]
    #[arg(short, long, value_name = "DIR")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
    /// Leave the provenance line out of the outputs
    #[arg(long)]
    no_provenance: bool,
}

#[derive(Args)]
struct GraphArgs {
    /// The organelle's assembly graph (GFA 1)
    gfa: PathBuf,
    /// The organelle's assembled sequence(s) the graph is read against (circular unless named by
    /// --linear)
    #[arg(long, value_name = "FILE")]
    assembled: PathBuf,
    /// The organelle's compartment
    #[arg(long, default_value = "mito")]
    name: String,
    /// The plastid's sequence(s): side paths of plastid DNA are then called plastid_copy
    #[arg(long, value_name = "FILE")]
    plastid: Option<PathBuf>,
    /// The nuclear assembly: side paths it holds are then called nuclear_copy (organelle sequences
    /// in it, by their headers, are left out)
    #[arg(long, value_name = "FILE")]
    nuclear: Option<PathBuf>,
    /// Assembled sequences that are linear (the rest are taken as circular)
    #[arg(long, value_name = "SEQ[,SEQ]", value_delimiter = ',')]
    linear: Vec<String>,
    /// The organelle's depth in the graph's tags, to judge low segments by (below 0.2 of it)
    /// [default: the length-weighted median depth of the segments on the assembled sequence]
    #[arg(long, value_name = "DEPTH")]
    graph_depth: Option<f64>,
    #[command(flatten)]
    reads: ReadArgs,
    /// Output directory
    #[arg(short, long, value_name = "DIR")]
    out: PathBuf,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
    /// Leave the provenance line out of the outputs
    #[arg(long)]
    no_provenance: bool,
}

#[derive(Args)]
struct CheckArgs {
    #[command(flatten)]
    input: InputArgs,
}

#[derive(Args)]
struct SimulateArgs {
    #[command(flatten)]
    input: InputArgs,
    /// Output directory
    #[arg(short, long, value_name = "DIR")]
    out: PathBuf,
    /// Kinds to plant, comma-separated: nuclear-in-mito, mtpt, mito-in-plastid, numt+mtpt (a
    /// mitochondrial stretch holding a planted MTPT), numt, nupt, mosaic-numt (two separate
    /// mitochondrial stretches joined); kinds needing a compartment the assembly lacks are skipped.
    /// Not by default: numt+mtpt-isoform (a planted MTPT joined to a mitochondrial stretch from
    /// elsewhere, as a recombination isoform joins them; writes the mitochondrion's graph with that
    /// isoform, mito.gfa)
    #[arg(long, value_delimiter = ',', default_value = "nuclear-in-mito,mtpt,mito-in-plastid,numt+mtpt,numt,nupt,mosaic-numt")]
    kinds: Vec<String>,
    /// Transfers of each kind
    #[arg(short = 'n', long, default_value_t = 20)]
    number: usize,
    /// Copy lengths, MIN-MAX, drawn evenly on a log scale (k for thousands)
    #[arg(long, default_value = "100-20k")]
    length: String,
    /// Percent identity of copy to source, MIN-MAX, drawn evenly
    #[arg(long, default_value = "75-100")]
    identity: String,
    /// The share of differences that are indels (1-3 bases); the rest are substitutions
    #[arg(long, default_value_t = 0.1)]
    indels: f64,
    /// No insertion within this many bases of a planted stretch
    #[arg(long, default_value_t = 3000)]
    spacing: u64,
    /// Random seed
    #[arg(long, default_value_t = 1)]
    seed: u64,
    /// Also make a relative's genome (relative.fa): transfers at or below this percent identity are
    /// planted before the split (in both genomes), those above after it (in genome.fa only)
    #[arg(long, value_name = "PERCENT")]
    split_identity: Option<f64>,
    /// With --split-identity: the share of each kind planted before the split
    #[arg(long, default_value_t = 0.5)]
    before: f64,
    /// With --split-identity: the share of transfers before the split that the relative loses
    #[arg(long, default_value_t = 0.0)]
    losses: f64,
    /// With --split-identity: substitutions per site made in the relative
    #[arg(long, default_value_t = 0.03)]
    relative_divergence: f64,
    /// Each insertion also changes its site, drawn evenly: nothing, a deletion of 1 to N bases
    /// there, or a duplication of the 1 to N bases before it after the copy; the haplotypes
    /// without the copy have the site as it was (truth.tsv's site column says which). 0: clean
    /// insertions
    #[arg(long, value_name = "N", default_value_t = 0)]
    site_changes: u64,
    /// Pairs of recombining repeats to plant in the mitochondrion: a stretch copied exactly
    /// elsewhere in it, with reads of recombinant molecules (--reads) and their joins as low side
    /// pieces in the mitochondrion's graph (mito.gfa); repeats.tsv has the truth
    #[arg(long, value_name = "N", default_value_t = 0)]
    recombining: usize,
    /// With --recombining: repeat lengths, MIN-MAX, drawn evenly on a log scale (k for thousands)
    #[arg(long, default_value = "100-1500")]
    repeat_length: String,
    /// With --recombining: the recombinant molecules' depth, as a share of the organelle's,
    /// MIN-MAX, drawn evenly per pair (under 0.2 for low side pieces)
    #[arg(long, default_value = "0.02-0.15")]
    recombinant: String,
    /// Also make reads (reads.fa) at this nuclear depth over all the haplotypes: HiFi-like, from
    /// the nucleus's haplotypes and the organelles, some transfers on some haplotypes only and
    /// some in no read (truth.tsv's reads column says which)
    #[arg(long, value_name = "DEPTH")]
    reads: Option<f64>,
    /// With --reads: the nucleus's haplotypes (copies of each chromosome), 1 to 8
    #[arg(long, default_value_t = 2)]
    ploidy: u32,
    /// With --reads: an organelle's depth, in nuclear depths
    #[arg(long, default_value_t = 10.0)]
    organelle_depth: f64,
    /// With --reads: read lengths, MIN-MAX (k for thousands)
    #[arg(long, default_value = "10k-20k")]
    read_length: String,
    /// With --reads: substitutions per base made in the reads
    #[arg(long, default_value_t = 0.001)]
    read_errors: f64,
    /// With --reads: substitutions per base between the nucleus's first haplotype (the
    /// assembly's) and each other
    #[arg(long, default_value_t = 0.002)]
    het: f64,
    /// With --reads: the share of transfers into the nucleus on some haplotypes only (the first
    /// and, drawn evenly, as many more as leave at least one without it; one of two in a diploid)
    #[arg(long, default_value_t = 0.25, alias = "one-haplotype")]
    some_haplotypes: f64,
    /// With --reads: the share of transfers in no read (the assembly has them, no molecule does),
    /// and of recombining repeats whose recombinant forms are in no read (the graph has their side
    /// pieces, no molecule does)
    #[arg(long, default_value_t = 0.1)]
    unread: f64,
    /// With --reads: also write the nucleus's other haplotypes as assemblies (haplotype2.fa, ...),
    /// each without the transfers it lacks, for scan --haplotype
    #[arg(long)]
    haplotypes: bool,
    /// With --reads and numt+mtpt-isoform: each isoform's depth, as a share of the organelle's
    #[arg(long, default_value_t = 0.25)]
    isoform_depth: f64,
}

fn inputs(a: &InputArgs) -> mmom::Result<Inputs> {
    let mut i = Inputs::new(&a.genome);
    for s in &a.organelles {
        let (n, f) = name_value(s)?;
        i.organelles.push((n, f.into()));
    }
    for s in &a.assign {
        let (n, seqs) = name_value(s)?;
        i.assign.push((n, seqs.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()));
    }
    i.linear = a.linear.clone();
    Ok(i)
}

fn add_sets(i: &mut Inputs, a: &GeneArgs) -> mmom::Result<()> {
    for s in &a.genes {
        let (n, f) = name_value(s)?;
        i.genes.push((n, f.into()));
    }
    if let Some(dir) = &a.db {
        for (n, f) in mmom::genes::db_sets(dir)? {
            if !i.genes.iter().any(|(m, _)| mmom::compartment::canonical(m) == n) {
                i.genes.push((n, f));
            }
        }
    }
    Ok(())
}

fn provenance(a: &InputArgs, i: &Inputs) -> mmio::Provenance {
    mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(a.no_provenance)
        .input(&i.genome)
        .inputs(i.organelles.iter().map(|(_, f)| f))
        .inputs(i.genes.iter().map(|(_, f)| f))
        .inputs(i.relatives.iter().map(|r| &r.path))
        .inputs(i.reads.iter().flat_map(|r| r.paths()))
        .inputs(i.graphs.iter().map(|(_, f)| f))
}

fn describe(c: &Compartments) -> String {
    c.list
        .iter()
        .map(|comp| {
            let n = comp.genome.len();
            format!("{} {} seq{}, {} bp", comp.name, n, if n == 1 { "" } else { "s" }, comp.genome.total_len())
        })
        .collect::<Vec<_>>()
        .join("; ")
}

fn describe_folds(c: &Compartments, f: &Folds) -> String {
    let parts: Vec<String> = c
        .list
        .iter()
        .enumerate()
        .filter(|(_, comp)| !comp.is_nuclear())
        .map(|(i, comp)| {
            let n = f.of(i).count();
            format!("{} {} repeat{}, {} bp folded", comp.name, n, if n == 1 { "" } else { "s" }, comp.genome.total_len() - f.folded_len(i))
        })
        .collect();
    if parts.is_empty() { "no organelles to fold".into() } else { format!("organelle repeats: {}", parts.join("; ")) }
}

/// A scan. With `saved` (`mmom relative`) the alignments and gene calls are the state's, not
/// searched for. `m` holds its arguments, which go into the state.
fn scan(a: &ScanArgs, m: &ArgMatches, saved: Option<&mmom::state::Saved>) -> mmom::Result<()> {
    let mut i = inputs(&a.input)?;
    if saved.is_none() {
        add_sets(&mut i, &a.sets)?;
    }
    for r in &a.relatives {
        i.relatives.push(mmom::relative::Relative::parse(r)?);
    }
    for h in &a.haplotypes {
        i.relatives.push(mmom::relative::Relative::haplotype(h));
    }
    i.reads = a.reads.reads()?;
    for g in &a.graphs {
        let (n, f) = name_value(g)?;
        i.graphs.push((n, f.into()));
    }
    i.chains = a.chains;
    let prov = provenance(&a.input, &i).inputs(saved.map(|s| &s.path));
    let mut opts = Options::default();
    opts.evalue = a.evalue;
    opts.min_len = a.min_len;
    opts.gap = a.gap;
    opts.wrap = a.wrap;
    opts.fold_identity = a.fold_identity;
    opts.gene_evalue = a.gene_evalue;
    opts.extent_min = a.extent_min;
    opts.copies_min = a.copies_min;
    opts.copies_background = a.copies_background;
    let scope = |s: &str| match s {
        "auto" => None,
        "none" => Some(Vec::new()),
        list => Some(list.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()),
    };
    opts.copies_in = scope(&a.copies_in);
    opts.mosaic_in = scope(&a.mosaic_in);
    opts.rate = a.rate;
    opts.homology_identity = a.homology_identity;
    opts.threads = a.input.threads;

    let t = Instant::now();
    let comps = Compartments::read(&i, opts.threads)?;
    step!("{} ({:.1} s)", describe(&comps), t.elapsed().as_secs_f64());
    if !comps.dropped.is_empty() {
        step!("left out {} assembly sequence(s) replaced by --organelle files", comps.dropped.len());
    }
    let t = Instant::now();
    let graphs = mmom::read_graphs(&comps, &i)?;
    for g in &graphs {
        step!("{} ({:.1} s)", describe_graph(&comps.list[g.comp].name, g), t.elapsed().as_secs_f64());
    }
    let t = Instant::now();
    let folds = mmom::fold::find(&comps, &opts)?;
    step!("{} ({:.1} s)", describe_folds(&comps, &folds), t.elapsed().as_secs_f64());
    let (mut matches, genes, mut events) = match saved {
        Some(s) => {
            let (matches, genes) = s.load(&comps)?;
            let events = mmom::event::events(&comps, &folds, &matches, opts.gap);
            step!(
                "{} alignments and {} gene calls from {}, as the scan found them; {} events",
                matches.len(),
                genes.len(),
                s.path.display(),
                events.len()
            );
            (matches, genes, events)
        }
        None => search(&comps, &folds, &i, &opts)?,
    };
    // the state keeps the alignments as the search found them
    let searched = matches.clone();
    let split = mmom::direction::split_two_way(&comps, &folds, &mut matches, &genes, &mut events, &opts);
    if split > 0 {
        step!("{split} event(s) hold transfers both ways, split where they meet; {} events", events.len());
    }
    let mut relatives = Vec::new();
    for r in &i.relatives {
        relatives.push(mmom::relative::compare(&comps, &matches, &events, r, &opts)?);
    }
    let votes = mmom::relative::votes(&comps, &events, &relatives);
    let joins = mmom::joins(&graphs);
    mmom::direction::assign_full(&comps, &folds, &matches, &genes, &mut events, &votes, &joins, &opts);
    for c in &mut relatives {
        c.fit(&comps, &events);
        let n = (0..events.len()).filter(|&k| comps.list[events[k].host].is_nuclear()).count();
        let settled = (0..events.len())
            .filter(|&k| comps.list[events[k].host].is_nuclear() && matches!(c.sites[k].host, mmom::relative::State::Empty | mmom::relative::State::Filled))
            .count();
        let calls = c.sites.iter().filter(|s| matches!(s.call, mmom::relative::Call::ToHost | mmom::relative::Call::ToOther)).count();
        if c.relative.haplotype {
            let empty = (0..events.len()).filter(|&k| comps.list[events[k].host].is_nuclear() && c.sites[k].host == mmom::relative::State::Empty).count();
            step!(
                "haplotype {}: {settled} of {n} nuclear sites empty or filled, {empty} empty (on this haplotype only); {calls} events called ({:.1} s)",
                c.relative.name, c.seconds
            );
            continue;
        }
        if c.organelles.is_empty() {
            warn!("relative {}: no organelle named in its headers: its nuclear sites date the events, but it directs none", c.relative.name);
        }
        let step = c.step.map_or("no split found".to_string(), |s| {
            let range = match (s.low, s.high) {
                (Some(l), Some(h)) => format!("{l:.4}-{h:.4}"),
                (Some(l), None) => format!("{l:.4} or more"),
                (None, Some(h)) => format!("{h:.4} or less"),
                (None, None) => "open".to_string(),
            };
            format!("split at divergence {:.4} (95%: {range})", s.at)
        });
        step!(
            "relative {}: {settled} of {n} nuclear sites empty or filled, {calls} events called either way; {step} ({:.1} s)",
            c.relative.name, c.seconds
        );
    }
    let mut grades = std::collections::BTreeMap::new();
    for e in &events {
        *grades.entry(e.direction.grade).or_insert(0usize) += 1;
    }
    let grades: Vec<String> = grades.iter().map(|(g, n)| format!("{n} {}", g.name())).collect();
    step!("directions: {}", grades.join(", "));
    let mut classes: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    for e in &events {
        *classes.entry(e.direction.class(&comps)).or_insert(0) += 1;
    }
    let mut classes: Vec<(String, usize)> = classes.into_iter().collect();
    classes.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let classes: Vec<String> = classes.iter().map(|(k, n)| format!("{n} {k}")).collect();
    step!("classes: {}", classes.join(", "));
    let mut run_reads = None;
    let state = {
        let mut w = Vec::new();
        let cwd = std::env::current_dir().map_err(|e| mmom::Error::Invalid(format!("the current directory: {e}")))?;
        mmom::state::write(&mut w, &comps, &state_args(m), &cwd, &searched, &genes).expect("writing to memory");
        w
    };
    let mut chains = (i.chains || !graphs.is_empty()).then(|| mmom::chain::find(&comps, &matches, &events, &joins, &opts));
    let mut sidepaths = vec![None; graphs.len()];
    if let Some(r) = &i.reads {
        let (ev, s) = mmom::evidence(&comps, &matches, &events, r, &graphs, chains.as_deref_mut(), opts.threads)?;
        step!("{}", describe_reads(&ev));
        if let Some(sp) = &ev.spans {
            step!("{}", describe_spans(sp));
            if !graphs.is_empty() {
                step!("{}", describe_walks(sp));
            }
        }
        run_reads = Some(ev);
        sidepaths = s;
    }
    if let Some(ch) = &chains {
        step!("{}", describe_chains(ch));
    }
    for (g, s) in graphs.iter().zip(&sidepaths) {
        if let Some(s) = s {
            step!("{} side paths: {}", comps.list[g.comp].name, describe_sidepaths(s));
        }
    }
    let mut run = Run::new(comps, folds, matches, genes, events);
    run.rate = opts.rate.or_else(|| relatives.iter().find_map(|c| c.implied_rate()));
    run.relatives = relatives;
    run.reads = run_reads;
    run.graphs = graphs;
    run.chains = chains;
    run.sidepaths = sidepaths;
    let written = mmom::output::write_all(&run, &a.out, &prov)?;
    let path = a.out.join(mmom::state::FILE);
    std::fs::write(&path, state).map_err(|e| mmom::Error::Output { path, source: e })?;
    step!("wrote {} files to {}", written.len() + 1, a.out.display());
    Ok(())
}

/// One line on a graph read against its compartment.
fn describe_graph(name: &str, g: &mmom::graph::Graph) -> String {
    let (placed, kinds) = g.counts();
    let embedded = g.pieces.iter().filter(|p| p.embedded).count();
    format!(
        "{name} graph {}: {} segments ({placed} on the assembled sequence), {} links ({} assembled, {} of them with the overlap twice in the assembled sequence; {} isoform; {} open between sequence ends; {} to segments off it); depth {}; {} low pieces ({embedded} side paths, {} bp)",
        g.path.display(),
        g.segments.len(),
        g.links.len(),
        kinds[0],
        g.doubled(),
        kinds[1],
        kinds[2],
        kinds[3],
        g.depth.map_or("-".to_string(), |d| format!("{d:.1}")),
        g.pieces.len(),
        g.pieces.iter().filter(|p| p.embedded).map(|p| p.bp).sum::<u64>(),
    )
}

/// One line on the chains' joins.
fn describe_chains(ch: &[mmom::chain::Chain]) -> String {
    use mmom::chain::ChainCall;
    let mut kinds: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for c in ch {
        *kinds.entry(c.join.name()).or_default() += 1;
    }
    let kinds: Vec<String> = kinds.iter().map(|(k, n)| format!("{n} {k}")).collect();
    let calls: Vec<String> = ChainCall::ALL
        .iter()
        .map(|&k| (k, ch.iter().filter(|c| c.reads.as_ref().is_some_and(|r| r.call == k)).count()))
        .filter(|x| x.1 > 0)
        .map(|(k, n)| format!("{n} {}", k.name()))
        .collect();
    let mut events: Vec<usize> = ch.iter().map(|c| c.event).collect();
    events.dedup();
    format!(
        "chains: {} joins inside {} events{}{}",
        ch.len(),
        events.len(),
        if kinds.is_empty() { String::new() } else { format!(" ({})", kinds.join(", ")) },
        if calls.is_empty() { String::new() } else { format!("; reads: {}", calls.join(", ")) }
    )
}

/// The side paths' verdicts, counted.
fn describe_sidepaths(a: &mmom::graph::Assessment) -> String {
    let mut by: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for p in &a.pieces {
        *by.entry(p.verdict.name()).or_default() += 1;
    }
    let v: Vec<String> = by.iter().map(|(k, n)| format!("{n} {k}")).collect();
    format!("{} (organelle depth {:.0}, nuclear {:.0})", if v.is_empty() { "none".to_string() } else { v.join(", ") }, a.organelle, a.depth)
}

/// `mmom graph`: an organelle's graph read against its assembled sequence and the reads.
fn graph(a: &GraphArgs) -> mmom::Result<()> {
    let r = a.reads.reads()?.ok_or_else(|| mmom::Error::Invalid("give the reads: --kmers TABLE, or --reads FILE".into()))?;
    let prov = mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(a.no_provenance)
        .input(&a.gfa)
        .input(&a.assembled)
        .inputs(a.plastid.iter())
        .inputs(a.nuclear.iter())
        .inputs(r.paths());
    let t = Instant::now();
    let name = mmom::compartment::canonical(&a.name);
    // the sequences: with a nuclear assembly, as a scan reads them
    let comps;
    let (org, plastid);
    // the graph, the genomes its k-mers' copies are counted in, and which of them are the nucleus and the plastid
    type Genomes<'a> = Vec<(&'a mmat::Genome, &'a [bool])>;
    let (mut g, genomes, nuclear, pt): (mmom::graph::Graph, Genomes, Option<usize>, Option<usize>);
    if let Some(nuc) = &a.nuclear {
        let mut i = Inputs::new(nuc);
        i.organelles.push((name.clone(), a.assembled.clone()));
        if let Some(p) = &a.plastid {
            i.organelles.push(("plastid".into(), p.clone()));
        }
        i.linear = a.linear.clone();
        comps = Compartments::read(&i, a.threads)?;
        step!("{} ({:.1} s)", describe(&comps), t.elapsed().as_secs_f64());
        let c = comps.find(&name).expect("the organelle file's compartment");
        g = mmom::graph::Graph::read(&a.gfa, &comps, c)?;
        if let Some(d) = a.graph_depth {
            g.set_depth(d);
        }
        genomes = comps.list.iter().map(|c| (&c.genome, &c.circular[..])).collect();
        nuclear = Some(0);
        pt = comps.find("plastid");
    } else {
        let circ = |gn: &mmat::Genome| -> Vec<bool> { (0..gn.len()).map(|s| !a.linear.iter().any(|l| l == gn.name(s))).collect() };
        let o = mmom::graph::read_sequences(&a.assembled, a.threads)?;
        let oc = circ(&o);
        org = (o, oc);
        plastid = match &a.plastid {
            Some(p) => {
                let x = mmom::graph::read_sequences(p, a.threads)?;
                let c = circ(&x);
                Some((x, c))
            }
            None => None,
        };
        g = mmom::graph::Graph::read_on(&a.gfa, &org.0, &org.1, 0)?;
        if let Some(d) = a.graph_depth {
            g.set_depth(d);
        }
        let mut v: Vec<(&mmat::Genome, &[bool])> = vec![(&org.0, &org.1[..])];
        if let Some(p) = &plastid {
            v.push((&p.0, &p.1[..]));
        }
        genomes = v;
        nuclear = None;
        pt = plastid.as_ref().map(|_| 1);
    }
    step!("{} ({:.1} s)", describe_graph(&name, &g), t.elapsed().as_secs_f64());
    let t = Instant::now();
    let (k, depth, profiles) = mmom::reads::profiles(&r, &genomes, &|k| g.windows(k), a.threads)?;
    let assessed = g.assess(&profiles, k, depth.all, depth.ploidy, nuclear, pt);
    step!(
        "reads (k {k}, nuclear depth {:.0} over {} copies, from the {}): side paths: {} ({:.1} s)",
        depth.all,
        depth.ploidy,
        depth.from,
        describe_sidepaths(&assessed),
        t.elapsed().as_secs_f64()
    );
    let spans = if r.span.is_empty() {
        None
    } else {
        let sp = mmom::spans::gather_walks(&g, genomes[g.comp], &assessed, &depth, &r, k, a.threads)?;
        step!("{}", describe_walks(&sp));
        Some(sp)
    };
    let seq_names: Vec<String> = (0..genomes[g.comp].0.len()).map(|s| genomes[g.comp].0.name(s).to_string()).collect();
    std::fs::create_dir_all(&a.out).map_err(|e| mmom::Error::Output { path: a.out.clone(), source: e })?;
    let graphs = [g];
    let evidence = [Some(assessed)];
    let nm = |_: &mmom::graph::Graph| name.clone();
    let sq = |_: &mmom::graph::Graph, s: usize| seq_names[s].clone();
    type Writer<'a> = &'a dyn Fn(&mut dyn std::io::Write) -> std::io::Result<()>;
    let side = |w: &mut dyn std::io::Write| match &spans {
        Some(sp) => mmom::output::sidespans(w, &graphs, sp, &nm),
        None => Ok(()),
    };
    let segs = |w: &mut dyn std::io::Write| mmom::output::graph_segments(w, &graphs, &nm, &sq);
    let links = |w: &mut dyn std::io::Write| mmom::output::links(w, &graphs, &nm, &sq);
    let paths = |w: &mut dyn std::io::Write| mmom::output::sidepaths(w, &graphs, &evidence, &nm);
    let mut tables: Vec<(&str, Writer)> = vec![("graph.tsv", &segs), ("links.tsv", &links), ("sidepaths.tsv", &paths)];
    if spans.is_some() {
        tables.push(("sidespans.tsv", &side));
    }
    let n_tables = tables.len();
    for (file, f) in tables {
        let path = a.out.join(file);
        let err = |e| mmom::Error::Output { path: path.clone(), source: e };
        let mut w = std::io::BufWriter::new(std::fs::File::create(&path).map_err(err)?);
        if prov.wanted(Some(&path)) {
            prov.write_table(&mut w).map_err(err)?;
        }
        f(&mut w).and_then(|_| std::io::Write::flush(&mut w)).map_err(err)?;
    }
    step!("wrote {n_tables} files to {}", a.out.display());
    Ok(())
}

/// One line on the reads across the walks through side paths.
fn describe_walks(sp: &mmom::spans::Spans) -> String {
    let calls: Vec<String> = mmom::spans::WalkCall::ALL
        .iter()
        .map(|&c| (c, sp.walks.iter().filter(|s| s.call == c).count()))
        .filter(|x| x.1 > 0)
        .map(|(c, n)| format!("{n} {}", c.name()))
        .collect();
    format!(
        "reads across shared side paths ({} reads, {:.1} Gb): {} walks: {} ({:.1} s)",
        sp.reads,
        sp.bases as f64 / 1e9,
        sp.walks.len(),
        if calls.is_empty() { "none".to_string() } else { calls.join(", ") },
        sp.seconds
    )
}

/// One line on the reads across whole stretches.
fn describe_spans(sp: &mmom::spans::Spans) -> String {
    let calls: Vec<String> = mmom::spans::SpanCall::ALL
        .iter()
        .map(|&c| (c, sp.spans.iter().filter(|s| s.call == c).count()))
        .filter(|x| x.1 > 0)
        .map(|(c, n)| format!("{n} {}", c.name()))
        .collect();
    format!(
        "reads across whole stretches ({} reads, {:.1} Gb): {} stretches: {} ({:.1} s)",
        sp.reads,
        sp.bases as f64 / 1e9,
        sp.spans.len(),
        if calls.is_empty() { "none".to_string() } else { calls.join(", ") },
        sp.seconds
    )
}

/// One line on what the reads said.
fn describe_reads(ev: &mmom::reads::Evidence) -> String {
    use mmom::reads::{Call, Support};
    let source = match &ev.reads.source {
        mmom::reads::Source::Table(p) => format!("table {}", p.display()),
        mmom::reads::Source::Reads(v) => format!("{} read file{}", v.len(), if v.len() == 1 { "" } else { "s" }),
    };
    let calls: Vec<String> = Call::ALL
        .iter()
        .map(|&k| (k, ev.junctions.iter().filter(|j| j.call == k).count()))
        .filter(|x| x.1 > 0)
        .map(|(k, n)| format!("{n} {}", k.name()))
        .collect();
    let support: Vec<String> = Support::ALL
        .iter()
        .map(|&k| (k, ev.support.iter().filter(|&&s| s == k).count()))
        .filter(|x| x.1 > 0)
        .map(|(k, n)| format!("{n} {}", k.name()))
        .collect();
    format!(
        "reads ({source}, k {}): depth {:.0} over {} haplotypes ({}; ploidy {}); {} junctions: {}; events: {} ({:.1} s)",
        ev.k,
        ev.depth.all,
        ev.depth.ploidy,
        ev.depth.from,
        ev.depth.ploidy_from,
        ev.junctions.len(),
        calls.join(", "),
        support.join(", "),
        ev.seconds
    )
}

/// A scan's slow steps: the gene calls on the organelles, the search, and the gene calls on the
/// nuclear sides of events. Returns the alignments (as found), the gene calls and the events.
fn search(comps: &Compartments, folds: &Folds, i: &Inputs, opts: &Options) -> mmom::Result<(Vec<mmom::Match>, Vec<mmom::Gene>, Vec<mmom::Event>)> {
    let t = Instant::now();
    let (genes, used) = mmom::genes::call(comps, &i.genes, opts)?;
    if !i.genes.is_empty() {
        let mut parts: Vec<String> = used
            .iter()
            .map(|u| {
                let here: Vec<&mmom::Gene> = genes.iter().filter(|g| g.place.comp == u.comp).collect();
                let copies = here.iter().filter(|g| g.set != u.comp).count();
                format!("{} {} genes ({} models; {} best fit by another set)", comps.list[u.comp].name, here.len(), u.models, copies)
            })
            .collect();
        if parts.is_empty() {
            parts.push("no gene set names an organelle of this assembly".into());
        }
        step!("{} ({:.1} s)", parts.join("; "), t.elapsed().as_secs_f64());
    }
    let t = Instant::now();
    let matches = mmom::search::find(comps, opts)?;
    step!("{} alignments kept ({:.1} s)", matches.len(), t.elapsed().as_secs_f64());
    let events = mmom::event::events(comps, folds, &matches, opts.gap);
    let alts: usize = events.iter().map(|e| e.alts.len()).sum();
    step!("{} events; {} alignments are other repeat copies of a piece", events.len(), alts);
    let t = Instant::now();
    let (nuclear, used) = mmom::genes::call_nuclear(comps, &i.genes, &events, &matches, &genes, opts)?;
    if used.is_some() {
        let own = nuclear.iter().filter(|g| comps.list[g.set].is_nuclear()).count();
        step!(
            "nuclear {} genes where events carry organelle genes, {} of them nuclear ({:.1} s)",
            nuclear.len(),
            own,
            t.elapsed().as_secs_f64()
        );
    }
    let mut genes = genes;
    genes.splice(0..0, nuclear);
    Ok((matches, genes, events))
}

/// The scan's arguments as its state keeps them: every option with its value, defaults too (so a
/// later mmom with other defaults rebuilds the same run), then `--` and the assembly; the output
/// directory, threads and the provenance switch left out.
fn state_args(m: &ArgMatches) -> Vec<String> {
    let cmd = Cli::command();
    let scan = cmd.find_subcommand("scan").expect("a scan command");
    let (mut opts, mut positional) = (Vec::new(), Vec::new());
    for arg in scan.get_arguments() {
        let id = arg.get_id().as_str();
        if matches!(id, "out" | "threads" | "no_provenance" | "help" | "version") {
            continue;
        }
        if !arg.get_action().takes_values() {
            if m.get_flag(id) {
                opts.push(format!("--{}", arg.get_long().expect("options have long names")));
            }
            continue;
        }
        let Some(values) = m.get_raw(id) else { continue };
        let values = values.map(|v| v.to_string_lossy().into_owned());
        if arg.is_positional() {
            positional.extend(values);
        } else {
            let long = arg.get_long().expect("options have long names");
            opts.extend(values.map(|v| format!("--{long}={v}")));
        }
    }
    opts.push("--".into());
    opts.extend(positional);
    opts
}

/// A path made absolute against the current directory.
fn absolute(p: &std::path::Path) -> mmom::Result<PathBuf> {
    std::path::absolute(p).map_err(|e| mmom::Error::Invalid(format!("{}: {e}", p.display())))
}

/// The scan a run's state records, run again from the state's alignments and gene calls, with its
/// options edited: those `keep` refuses (given the option and the scan's directory) left out, and
/// `add` put in. Writes to `out`, else over the run.
fn rerun(
    run: &std::path::Path,
    out: Option<&PathBuf>,
    threads: usize,
    no_provenance: bool,
    keep: &dyn Fn(&str, &std::path::Path) -> mmom::Result<bool>,
    add: &[String],
) -> mmom::Result<()> {
    let state = absolute(&run.join(mmom::state::FILE))?;
    if !state.exists() {
        return Err(mmom::Error::Invalid(format!(
            "{}: no {}: not an mmom run, or one made before mmom kept its state; scan again",
            run.display(),
            mmom::state::FILE
        )));
    }
    let saved = mmom::state::Saved::read(&state)?;
    let out = absolute(out.unwrap_or(&run.to_path_buf()))?;
    let split = saved.args.iter().position(|x| x == "--").ok_or_else(|| mmom::Error::Invalid(format!("{}: no assembly in its arguments", state.display())))?;
    let (opts, positional) = (&saved.args[..split], &saved.args[split + 1..]);
    let mut argv: Vec<String> = vec!["mmom".into(), "scan".into()];
    for o in opts {
        if keep(o, &saved.cwd)? {
            argv.push(o.clone());
        }
    }
    argv.extend(add.iter().cloned());
    argv.push(format!("--out={}", out.display()));
    argv.push(format!("--threads={threads}"));
    if no_provenance {
        argv.push("--no-provenance".into());
    }
    argv.push("--".into());
    argv.extend(positional.iter().cloned());
    std::env::set_current_dir(&saved.cwd)
        .map_err(|e| mmom::Error::Invalid(format!("{}: the scan ran in {}, and its inputs are named from there: {e}", state.display(), saved.cwd.display())))?;
    let m = Cli::command().try_get_matches_from(&argv).map_err(|e| mmom::Error::Invalid(format!("{}: its arguments: {e}", state.display())))?;
    let Cmd::Scan(sa) = Cli::from_arg_matches(&m).map_err(|e| mmom::Error::Invalid(e.to_string()))?.cmd else { unreachable!("a scan") };
    scan(&sa, m.subcommand_matches("scan").expect("a scan"), Some(&saved))
}

/// `mmom relative`: the scan its state records, with these relatives too, from the state's
/// alignments and gene calls.
fn relative(a: &RelativeArgs) -> mmom::Result<()> {
    // the new relatives, by absolute path (the state's paths are from the scan's directory)
    let mut new: Vec<mmom::relative::Relative> = Vec::new();
    for r in &a.relatives {
        let mut r = mmom::relative::Relative::parse(r)?;
        r.path = absolute(&r.path)?;
        new.retain(|x| x.path != r.path);
        new.push(r);
    }
    let mut haps: Vec<PathBuf> = Vec::new();
    for h in &a.haplotypes {
        let h = absolute(h)?;
        if !haps.contains(&h) {
            haps.push(h);
        }
    }
    let keep = |o: &str, cwd: &std::path::Path| -> mmom::Result<bool> {
        if let Some(h) = o.strip_prefix("--haplotype=") {
            return Ok(!haps.contains(&cwd.join(h)));
        }
        Ok(match o.strip_prefix("--relative=") {
            Some(r) => {
                let path = cwd.join(mmom::relative::Relative::parse(r)?.path);
                !new.iter().any(|n| n.path == path)
            }
            None => true,
        })
    };
    let mut add: Vec<String> = new
        .iter()
        .map(|r| match r.split_mya {
            Some(t) => format!("--relative={}={t}", r.path.display()),
            None => format!("--relative={}", r.path.display()),
        })
        .collect();
    add.extend(haps.iter().map(|h| format!("--haplotype={}", h.display())));
    rerun(&a.run, a.out.as_ref(), a.threads, a.no_provenance, &keep, &add)
}

/// `mmom reads`: the scan its state records, its joins tested against these reads (in place of
/// any it had), from the state's alignments and gene calls.
fn reads(a: &ReadsArgs) -> mmom::Result<()> {
    let r = &a.reads;
    if r.reads()?.is_none() {
        return Err(mmom::Error::Invalid("give the reads: --kmers TABLE, or --reads FILE".into()));
    }
    let mut add = Vec::new();
    if let Some(t) = &r.kmers {
        add.push(format!("--kmers={}", absolute(t)?.display()));
    }
    for f in &r.reads {
        add.push(format!("--reads={}", absolute(f)?.display()));
    }
    if let Some(k) = r.reads_k {
        add.push(format!("--reads-k={k}"));
    }
    if let Some(d) = r.depth {
        add.push(format!("--depth={d}"));
    }
    if let Some(p) = r.ploidy {
        add.push(format!("--ploidy={p}"));
    }
    if r.span {
        add.push("--span".to_string());
    }
    let keep = |o: &str, _: &std::path::Path| -> mmom::Result<bool> {
        Ok(o != "--span" && !["--kmers=", "--reads=", "--reads-k=", "--depth=", "--ploidy="].iter().any(|p| o.starts_with(p)))
    };
    rerun(&a.run, a.out.as_ref(), a.threads, a.no_provenance, &keep, &add)
}

fn check(a: &CheckArgs) -> mmom::Result<()> {
    let i = inputs(&a.input)?;
    let prov = provenance(&a.input, &i);
    let comps = Compartments::read(&i, a.input.threads)?;
    let mut out = std::io::stdout().lock();
    let err = |e| mmom::Error::Output { path: "<stdout>".into(), source: e };
    if prov.wanted(None) {
        prov.write_table(&mut out).map_err(err)?;
    }
    mmom::output::compartments(&mut out, &comps).map_err(err)?;
    Ok(())
}

/// `MIN-MAX`, each a number with an optional k (thousands).
fn range(s: &str, what: &str) -> mmom::Result<(f64, f64)> {
    let num = |x: &str| -> Option<f64> {
        let x = x.trim();
        match x.strip_suffix(['k', 'K']) {
            Some(n) => n.parse::<f64>().ok().map(|n| n * 1000.0),
            None => x.parse().ok(),
        }
    };
    let bad = || mmom::Error::Invalid(format!("{what} {s:?}: give MIN-MAX, such as 100-20k"));
    let (a, b) = s.split_once('-').ok_or_else(bad)?;
    Ok((num(a).ok_or_else(bad)?, num(b).ok_or_else(bad)?))
}

fn simulate(a: &SimulateArgs) -> mmom::Result<()> {
    if a.haplotypes && a.reads.is_none() {
        return Err(mmom::Error::Invalid("--haplotypes needs --reads: the haplotypes are drawn with the reads".into()));
    }
    use mmom::simulate::{Kind, Plan};
    let i = inputs(&a.input)?;
    let prov = provenance(&a.input, &i);
    let mut plan = Plan::default();
    plan.kinds = a
        .kinds
        .iter()
        .map(|k| Kind::parse(k).ok_or_else(|| mmom::Error::Invalid(format!("no kind of transfer {k:?}"))))
        .collect::<mmom::Result<_>>()?;
    plan.per_kind = a.number;
    let (lo, hi) = range(&a.length, "--length")?;
    plan.length = (lo.round() as u64, hi.round() as u64);
    plan.identity = range(&a.identity, "--identity")?;
    plan.indels = a.indels;
    plan.spacing = a.spacing;
    plan.seed = a.seed;
    if let Some(identity) = a.split_identity {
        let mut sp = mmom::simulate::Split::default();
        sp.identity = identity;
        sp.before = a.before;
        sp.losses = a.losses;
        sp.divergence = a.relative_divergence;
        plan.split = Some(sp);
    }
    plan.site_changes = a.site_changes;
    plan.recombining = a.recombining;
    let (lo, hi) = range(&a.repeat_length, "--repeat-length")?;
    plan.repeat_length = (lo.round() as u64, hi.round() as u64);
    plan.recombinant = range(&a.recombinant, "--recombinant")?;
    let t = Instant::now();
    let comps = Compartments::read(&i, a.input.threads)?;
    step!("{} ({:.1} s)", describe(&comps), t.elapsed().as_secs_f64());
    let sim = mmom::simulate::simulate(&comps, &plan)?;
    for k in &sim.missing {
        let lacks: Vec<&str> = k.needs().into_iter().filter(|c| comps.find(c).is_none()).collect();
        warn!("no {} planted: the assembly has no {}", k.name(), lacks.join(" or "));
    }
    for (k, n) in &sim.short {
        warn!("{} {} planted of {} asked for (no room left, or too few MTPTs to hold)", n, k.name(), plan.per_kind);
    }
    std::fs::create_dir_all(&a.out).map_err(|e| mmom::Error::Output { path: a.out.clone(), source: e })?;
    let write = |name: &str, f: &dyn Fn(&mut std::io::BufWriter<std::fs::File>) -> std::io::Result<()>| {
        let path = a.out.join(name);
        let err = |e| mmom::Error::Output { path: path.clone(), source: e };
        let mut w = std::io::BufWriter::new(std::fs::File::create(&path).map_err(err)?);
        f(&mut w).and_then(|_| std::io::Write::flush(&mut w)).map_err(err)
    };
    write("genome.fa", &|w| mmom::simulate::write_fasta(w, &comps, &sim))?;
    if sim.relative.is_some() {
        write("relative.fa", &|w| mmom::simulate::write_relative(w, &comps, &sim))?;
    }
    if sim.planted.iter().any(|p| p.kind == mmom::simulate::Kind::NumtMtptIsoform) || !sim.repeats.is_empty() {
        write("mito.gfa", &|w| mmom::simulate::write_graph(w, &comps, &sim).map(|_| ()))?;
    }
    if plan.recombining > 0 && sim.repeats.len() < plan.recombining {
        warn!("{} pairs of recombining repeats planted of {} asked for (no room left)", sim.repeats.len(), plan.recombining);
    }
    let haps = match a.reads {
        Some(depth) => {
            let mut rp = mmom::simulate::ReadPlan::default();
            rp.depth = depth;
            rp.ploidy = a.ploidy;
            rp.organelle = a.organelle_depth;
            let (lo, hi) = range(&a.read_length, "--read-length")?;
            rp.length = (lo.round() as u64, hi.round() as u64);
            rp.errors = a.read_errors;
            rp.het = a.het;
            rp.some = a.some_haplotypes;
            rp.unread = a.unread;
            rp.isoform = a.isoform_depth;
            let t = Instant::now();
            let haps = mmom::simulate::haplotypes(&comps, &sim, &rp, a.seed)?;
            let made = std::cell::Cell::new((0, 0));
            write("reads.fa", &|w| {
                made.set(mmom::simulate::write_reads(w, &comps, &haps, &rp, a.seed)?);
                Ok(())
            })?;
            if a.haplotypes {
                for h in 1..haps.ploidy as usize {
                    write(&format!("haplotype{}.fa", h + 1), &|w| mmom::simulate::write_haplotype(w, &comps, &haps, h))?;
                }
            }
            let (n, bases) = made.get();
            let mut by: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
            for z in &haps.zygosity {
                *by.entry(z.name(haps.ploidy)).or_default() += 1;
            }
            let by: Vec<String> = by.iter().map(|(z, n)| format!("{z} {n}")).collect();
            step!(
                "wrote {n} reads ({:.1} Mb) to reads.fa from {} nuclear haplotypes; transfers in the reads: {} ({:.1} s)",
                bases as f64 / 1e6,
                haps.ploidy,
                by.join(", "),
                t.elapsed().as_secs_f64()
            );
            Some(haps)
        }
        None => None,
    };
    if plan.recombining > 0 {
        write("repeats.tsv", &|w| mmom::simulate::write_repeats(w, &comps, &sim, haps.as_ref()))?;
    }
    write("truth.tsv", &|w| {
        if prov.wanted(None) {
            prov.write_table(w)?;
        }
        mmom::simulate::write_truth_reads(w, &comps, &sim, haps.as_ref())
    })?;
    let mut counts = std::collections::BTreeMap::new();
    for p in &sim.planted {
        *counts.entry(p.kind).or_insert(0usize) += 1;
    }
    let counts: Vec<String> = counts.iter().map(|(k, n)| format!("{n} {}", k.name())).collect();
    let mut files = vec!["genome.fa".to_string()];
    if sim.relative.is_some() {
        files.push("relative.fa".into());
    }
    if let Some(h) = haps.as_ref().filter(|_| a.haplotypes) {
        files.extend((2..=h.ploidy).map(|n| format!("haplotype{n}.fa")));
    }
    let files = files.join(", ");
    step!("planted {}; wrote {files} and truth.tsv to {}", counts.join(", "), a.out.display());
    Ok(())
}

/// What the run log's start line names: the subcommand, its threads, its main
/// inputs, and whether the provenance record is left out.
fn log_info(cmd: &Cmd) -> (&'static str, usize, Vec<PathBuf>, bool) {
    let reads = |r: &ReadArgs| r.kmers.iter().chain(&r.reads).cloned().collect::<Vec<_>>();
    let genome = |i: &InputArgs| {
        let mut v = vec![i.genome.clone()];
        v.extend(i.organelles.iter().filter_map(|o| o.split_once('=').map(|(_, f)| PathBuf::from(f))));
        v
    };
    let (name, threads, inputs, off) = match cmd {
        Cmd::Scan(a) => ("scan", a.input.threads, [genome(&a.input), reads(&a.reads)].concat(), a.input.no_provenance),
        Cmd::Relative(a) => ("relative", a.threads, vec![a.run.clone()], a.no_provenance),
        Cmd::Reads(a) => ("reads", a.threads, [vec![a.run.clone()], reads(&a.reads)].concat(), a.no_provenance),
        Cmd::Check(a) => ("check", a.input.threads, genome(&a.input), a.input.no_provenance),
        Cmd::Graph(a) => ("graph", a.threads, [vec![a.gfa.clone(), a.assembled.clone()], reads(&a.reads)].concat(), a.no_provenance),
        Cmd::Simulate(a) => ("simulate", a.input.threads, genome(&a.input), a.input.no_provenance),
    };
    (name, if threads == 0 { mmat::default_threads() } else { threads }, inputs, off)
}

fn main() -> ExitCode {
    let m = Cli::command().get_matches();
    let cli = Cli::from_arg_matches(&m).unwrap_or_else(|e| e.exit());
    // the run log on stderr (mm-io's convention): a start line, steps with the
    // time since the start, and a summary with the time and memory taken
    let (command, threads, inputs, no_provenance) = log_info(&cli.cmd);
    let config = mmio::log::config!()
        .command(command)
        .level(cli.log.level())
        .log_file(cli.log.file())
        .threads(threads)
        .inputs(&inputs)
        .data_to_stdout(matches!(cli.cmd, Cmd::Check(_)))
        .no_provenance(no_provenance);
    let run = match mmio::log::init(config) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("mmom: error: the run log: {e}");
            return ExitCode::FAILURE;
        }
    };
    let r = match &cli.cmd {
        Cmd::Scan(a) => scan(a, m.subcommand_matches("scan").expect("a scan"), None),
        Cmd::Relative(a) => relative(a),
        Cmd::Reads(a) => reads(a),
        Cmd::Check(a) => check(a),
        Cmd::Graph(a) => graph(a),
        Cmd::Simulate(a) => simulate(a),
    };
    match r {
        Ok(()) => {
            drop(run);
            ExitCode::SUCCESS
        }
        Err(mmom::Error::Output { source, .. }) if source.kind() == std::io::ErrorKind::BrokenPipe => run.exit(0),
        Err(e) => run.fail(e.to_string()),
    }
}
