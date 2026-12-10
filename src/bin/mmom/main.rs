//! The `mmom` command.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand};
use mmom::compartment::name_value;
use mmom::{Compartments, Folds, Inputs, Options, Run};

#[derive(Parser)]
#[command(
    name = "mmom",
    version,
    about = "My minimal organelle mapper: DNA shared between the nucleus and the organelles of one genome assembly"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Find the DNA shared between compartments: search, events, tables
    Scan(ScanArgs),
    /// Show the compartments mmom finds in an assembly, without searching
    Check(CheckArgs),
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
    /// Gene-family models for a compartment, as NAME=FILE (DNA profile HMMs in HMMER's format, as
    /// OatkDB builds them: mito=viridiplantae_mito.fam). Each organelle is scanned with its own
    /// set; a nuclear set (rRNA models such as barrnap's euk.hmm) only where events carry
    /// organelle genes, to tell ancient homology from transfer. Sets for compartments the
    /// assembly lacks are skipped. Repeatable
    #[arg(long = "genes", value_name = "NAME=FILE")]
    genes: Vec<String>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
    /// Leave the provenance line out of the outputs
    #[arg(long)]
    no_provenance: bool,
}

#[derive(Args)]
struct ScanArgs {
    #[command(flatten)]
    input: InputArgs,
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
    /// Direction: below this percent identity, a stretch that is a gene in both compartments is
    /// ancient homology, not a transfer
    #[arg(long, default_value_t = 90.0)]
    homology_identity: f64,
}

#[derive(Args)]
struct CheckArgs {
    #[command(flatten)]
    input: InputArgs,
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
    for s in &a.genes {
        let (n, f) = name_value(s)?;
        i.genes.push((n, f.into()));
    }
    Ok(i)
}

fn provenance(a: &InputArgs, i: &Inputs) -> mmio::Provenance {
    mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(a.no_provenance)
        .input(&i.genome)
        .inputs(i.organelles.iter().map(|(_, f)| f))
        .inputs(i.genes.iter().map(|(_, f)| f))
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

fn scan(a: &ScanArgs) -> mmom::Result<()> {
    let i = inputs(&a.input)?;
    let prov = provenance(&a.input, &i);
    let mut opts = Options::default();
    opts.evalue = a.evalue;
    opts.min_len = a.min_len;
    opts.gap = a.gap;
    opts.wrap = a.wrap;
    opts.fold_identity = a.fold_identity;
    opts.gene_evalue = a.gene_evalue;
    opts.extent_min = a.extent_min;
    opts.copies_min = a.copies_min;
    opts.homology_identity = a.homology_identity;
    opts.threads = a.input.threads;

    let t = Instant::now();
    let comps = Compartments::read(&i, opts.threads)?;
    eprintln!("mmom: {} ({:.1} s)", describe(&comps), t.elapsed().as_secs_f64());
    if !comps.dropped.is_empty() {
        eprintln!("mmom: left out {} assembly sequence(s) replaced by --organelle files", comps.dropped.len());
    }
    let t = Instant::now();
    let folds = mmom::fold::find(&comps, &opts)?;
    eprintln!("mmom: {} ({:.1} s)", describe_folds(&comps, &folds), t.elapsed().as_secs_f64());
    let t = Instant::now();
    let (genes, used) = mmom::genes::call(&comps, &i.genes, &opts)?;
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
        eprintln!("mmom: {} ({:.1} s)", parts.join("; "), t.elapsed().as_secs_f64());
    }
    let t = Instant::now();
    let matches = mmom::search::find(&comps, &opts)?;
    eprintln!("mmom: {} alignments kept ({:.1} s)", matches.len(), t.elapsed().as_secs_f64());
    let mut events = mmom::event::events(&comps, &folds, &matches, opts.gap);
    let alts: usize = events.iter().map(|e| e.alts.len()).sum();
    eprintln!("mmom: {} events; {} alignments are other repeat copies of a piece", events.len(), alts);
    let t = Instant::now();
    let (nuclear, used) = mmom::genes::call_nuclear(&comps, &i.genes, &events, &matches, &genes, &opts)?;
    if used.is_some() {
        let own = nuclear.iter().filter(|g| comps.list[g.set].is_nuclear()).count();
        eprintln!(
            "mmom: nuclear {} genes where events carry organelle genes, {} of them nuclear ({:.1} s)",
            nuclear.len(),
            own,
            t.elapsed().as_secs_f64()
        );
    }
    let mut genes = genes;
    genes.splice(0..0, nuclear);
    mmom::direction::assign(&comps, &folds, &matches, &genes, &mut events, &opts);
    let mut grades = std::collections::BTreeMap::new();
    for e in &events {
        *grades.entry(e.direction.grade).or_insert(0usize) += 1;
    }
    let grades: Vec<String> = grades.iter().map(|(g, n)| format!("{n} {}", g.name())).collect();
    eprintln!("mmom: directions: {}", grades.join(", "));
    let mut classes: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    for e in &events {
        *classes.entry(e.direction.class(&comps)).or_insert(0) += 1;
    }
    let mut classes: Vec<(String, usize)> = classes.into_iter().collect();
    classes.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let classes: Vec<String> = classes.iter().map(|(k, n)| format!("{n} {k}")).collect();
    eprintln!("mmom: classes: {}", classes.join(", "));
    let run = Run::new(comps, folds, matches, genes, events);
    let written = mmom::output::write_all(&run, &a.out, &prov)?;
    eprintln!("mmom: wrote {} files to {}", written.len(), a.out.display());
    Ok(())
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

fn main() -> ExitCode {
    let cli = Cli::parse();
    let r = match &cli.cmd {
        Cmd::Scan(a) => scan(a),
        Cmd::Check(a) => check(a),
    };
    match r {
        Ok(()) => ExitCode::SUCCESS,
        Err(mmom::Error::Output { source, .. }) if source.kind() == std::io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("mmom: {e}");
            ExitCode::FAILURE
        }
    }
}
