//! The `mmom` command.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand};
use mmom::compartment::name_value;
use mmom::{Compartments, Inputs, Options, Run};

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
    Ok(i)
}

fn provenance(a: &InputArgs, i: &Inputs) -> mmio::Provenance {
    mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(a.no_provenance)
        .input(&i.genome)
        .inputs(i.organelles.iter().map(|(_, f)| f))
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

fn scan(a: &ScanArgs) -> mmom::Result<()> {
    let i = inputs(&a.input)?;
    let prov = provenance(&a.input, &i);
    let mut opts = Options::default();
    opts.evalue = a.evalue;
    opts.min_len = a.min_len;
    opts.gap = a.gap;
    opts.wrap = a.wrap;
    opts.threads = a.input.threads;

    let t = Instant::now();
    let comps = Compartments::read(&i, opts.threads)?;
    eprintln!("mmom: {} ({:.1} s)", describe(&comps), t.elapsed().as_secs_f64());
    if !comps.dropped.is_empty() {
        eprintln!("mmom: left out {} assembly sequence(s) replaced by --organelle files", comps.dropped.len());
    }
    let t = Instant::now();
    let matches = mmom::search::find(&comps, &opts)?;
    eprintln!("mmom: {} alignments kept ({:.1} s)", matches.len(), t.elapsed().as_secs_f64());
    let events = mmom::event::events(&comps, &matches, opts.gap);
    eprintln!("mmom: {} events", events.len());
    let run = Run::new(comps, matches, events);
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
