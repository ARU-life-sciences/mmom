//! The output tables. Each starts with the mm-io provenance line when
//! provenance is on (skip lines starting `#`), then a header line.
//!
//! Coordinates are 0-based and half-open, as in BED. A stretch of a circular
//! sequence that crosses the origin has its end given modulo the length, and
//! `crosses_origin` set.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use mmio::Provenance;

use crate::event::{event_of, union_len};
use crate::{Compartments, Error, Event, Match, Result, Run};

/// Writes every table of `run` into `dir` (created if missing):
/// `compartments.tsv`, `hits.tsv`, `events.tsv`, `events.HOST.bed` for each
/// host compartment with events, and `summary.tsv`. Returns the paths written.
pub fn write_all(run: &Run, dir: &Path, prov: &Provenance) -> Result<Vec<PathBuf>> {
    std::fs::create_dir_all(dir).map_err(|e| Error::Output { path: dir.into(), source: e })?;
    let mut written = Vec::new();
    let mut file = |name: &str, f: &dyn Fn(&mut dyn Write) -> std::io::Result<()>| -> Result<()> {
        let path = dir.join(name);
        let err = |e| Error::Output { path: path.clone(), source: e };
        let mut w = BufWriter::new(File::create(&path).map_err(err)?);
        if prov.wanted(Some(&path)) {
            prov.write_table(&mut w).map_err(err)?;
        }
        f(&mut w).map_err(err)?;
        w.flush().map_err(err)?;
        written.push(path);
        Ok(())
    };
    let c = &run.compartments;
    file("compartments.tsv", &|w| compartments(w, c))?;
    file("hits.tsv", &|w| hits(w, c, &run.matches, &run.events))?;
    file("events.tsv", &|w| events(w, c, &run.matches, &run.events))?;
    for host in 0..c.list.len() {
        if run.events.iter().any(|e| e.host == host) {
            file(&format!("events.{}.bed", c.list[host].name), &|w| bed(w, c, &run.events, host))?;
        }
    }
    file("summary.tsv", &|w| summary(w, c, &run.matches, &run.events))?;
    Ok(written)
}

/// `compartments.tsv`: one row per sequence: compartment, sequence, length,
/// circular, and how it was assigned (`header`, `assigned`, `file`,
/// `default`, or `dropped` for an assembly sequence replaced by a file).
pub fn compartments(w: &mut dyn Write, c: &Compartments) -> std::io::Result<()> {
    writeln!(w, "compartment\tseq\tlength\tcircular\tsource")?;
    for comp in &c.list {
        for s in 0..comp.genome.len() {
            writeln!(w, "{}\t{}\t{}\t{}\t{}", comp.name, comp.genome.name(s), comp.genome.seq_len(s), comp.circular[s], comp.source[s].name())?;
        }
    }
    for (seq, comp, len) in &c.dropped {
        writeln!(w, "{comp}\t{seq}\t{len}\t-\tdropped")?;
    }
    Ok(())
}

/// The end of a side, modulo its sequence's length, and whether it crossed the origin.
fn wrapped_end(c: &Compartments, s: &crate::Side) -> (u64, bool) {
    let len = c.seq_len(s.comp, s.seq);
    if s.end > len { (s.end - len, true) } else { (s.end, false) }
}

/// `hits.tsv`: one row per alignment kept, with the event it is in.
pub fn hits(w: &mut dyn Write, c: &Compartments, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    let ev = event_of(evs, matches.len());
    writeln!(
        w,
        "query_comp\tquery_seq\tquery_start\tquery_end\tcrosses_origin\tstrand\thost_comp\thost_seq\thost_start\thost_end\t\
         identity\tcolumns\tmismatches\tgap_opens\tevalue\tbits\tevent"
    )?;
    for (i, m) in matches.iter().enumerate() {
        let (qend, crosses) = wrapped_end(c, &m.a);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.list[m.a.comp].name,
            c.seq_name(m.a.comp, m.a.seq),
            m.a.start,
            qend,
            crosses,
            if m.reverse { '-' } else { '+' },
            c.list[m.b.comp].name,
            c.seq_name(m.b.comp, m.b.seq),
            m.b.start,
            m.b.end,
            m.identity(),
            m.columns,
            m.mismatches,
            m.gap_opens,
            mmat::blast::evalue(m.evalue),
            mmat::blast::bits(m.bits),
            evs.get(ev[i]).map_or("-", |e| e.id.as_str()),
        )?;
    }
    Ok(())
}

/// `events.tsv`: one row per event. `pieces` lists each piece's other side as
/// `compartment:sequence:start-end:strand`, in host order.
pub fn events(w: &mut dyn Write, c: &Compartments, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    writeln!(
        w,
        "event\thost_comp\thost_seq\thost_start\thost_end\tspan\thost_bp\tother_comps\tother_bp\textent\tn_pieces\t\
         identity\tevalue\tpieces"
    )?;
    for e in evs {
        let others: Vec<&str> = e.others.iter().map(|&o| c.list[o].name.as_str()).collect();
        let pieces: Vec<String> = e
            .pieces
            .iter()
            .map(|&i| {
                let m = &matches[i];
                let (end, _) = wrapped_end(c, &m.a);
                format!(
                    "{}:{}:{}-{}:{}",
                    c.list[m.a.comp].name,
                    c.seq_name(m.a.comp, m.a.seq),
                    m.a.start,
                    end,
                    if m.reverse { '-' } else { '+' }
                )
            })
            .collect();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.2}\t{}\t{}",
            e.id,
            c.list[e.host].name,
            c.seq_name(e.host, e.seq),
            e.start,
            e.end,
            e.span(),
            e.host_bp,
            others.join(","),
            e.other_bp,
            e.extent,
            e.pieces.len(),
            e.identity(),
            mmat::blast::evalue(e.evalue),
            pieces.join(";"),
        )?;
    }
    Ok(())
}

/// `events.HOST.bed`: the events on one host compartment as BED6, score
/// = identity × 10.
pub fn bed(w: &mut dyn Write, c: &Compartments, evs: &[Event], host: usize) -> std::io::Result<()> {
    for e in evs.iter().filter(|e| e.host == host) {
        let score = (e.identity() * 10.0).round().clamp(0.0, 1000.0) as u32;
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t.", c.seq_name(e.host, e.seq), e.start, e.end, e.id, score)?;
    }
    Ok(())
}

/// Identity bins for the summary, by an alignment's percent identity.
const BINS: [(&str, f64); 4] = [("id99", 99.0), ("id95_99", 95.0), ("id80_95", 80.0), ("id_below80", f64::NEG_INFINITY)];

/// `summary.tsv`: per host and other compartment: events with pieces from the
/// other, alignments, host and other bases covered, and host bases by the
/// identity of the alignment covering them (a base under several counts in
/// the highest bin).
pub fn summary(w: &mut dyn Write, c: &Compartments, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    write!(w, "host_comp\tother_comp\tevents\talignments\thost_bp\tother_bp")?;
    for (name, _) in BINS {
        write!(w, "\thost_bp_{name}")?;
    }
    writeln!(w)?;
    let mut pairs: BTreeMap<(usize, usize), Vec<&Match>> = BTreeMap::new();
    for m in matches {
        pairs.entry((m.b.comp, m.a.comp)).or_default().push(m);
    }
    for ((h, o), ms) in pairs {
        let n_events = evs.iter().filter(|e| e.host == h && e.others.contains(&o)).count();
        let host = |f: &dyn Fn(&Match) -> bool| -> u64 {
            let mut by_seq: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
            for m in ms.iter().filter(|m| f(m)) {
                by_seq.entry(m.b.seq).or_default().push((m.b.start, m.b.end));
            }
            by_seq.into_values().map(union_len).sum()
        };
        let mut other: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
        for m in &ms {
            other.entry(m.a.seq).or_default().extend(m.a.pieces(c.seq_len(m.a.comp, m.a.seq)));
        }
        let other_bp: u64 = other.into_values().map(union_len).sum();
        write!(w, "{}\t{}\t{}\t{}\t{}\t{}", c.list[h].name, c.list[o].name, n_events, ms.len(), host(&|_| true), other_bp)?;
        // bases at or above each bin's floor, then differences give each bin
        let at_least: Vec<u64> = BINS.iter().map(|&(_, lo)| host(&|m| m.identity() >= lo)).collect();
        for k in 0..BINS.len() {
            let above = if k == 0 { 0 } else { at_least[k - 1] };
            write!(w, "\t{}", at_least[k] - above)?;
        }
        writeln!(w)?;
    }
    Ok(())
}
