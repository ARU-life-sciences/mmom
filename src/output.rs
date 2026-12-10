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

use crate::event::{event_of, repeat_of, union_len};
use crate::fold::{Folds, places_len};
use crate::{Compartments, Error, Event, Match, Result, Run};

/// Writes every table of `run` into `dir` (created if missing):
/// `compartments.tsv`, `repeats.tsv`, `hits.tsv`, `events.tsv`,
/// `events.HOST.bed` for each host compartment with events, and
/// `summary.tsv`. Returns the paths written.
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
    file("repeats.tsv", &|w| repeats(w, c, &run.folds))?;
    file("hits.tsv", &|w| hits(w, c, &run.matches, &run.events))?;
    file("events.tsv", &|w| events(w, c, &run.matches, &run.events))?;
    for host in 0..c.list.len() {
        if run.events.iter().any(|e| e.host == host) {
            file(&format!("events.{}.bed", c.list[host].name), &|w| bed(w, c, &run.events, host))?;
        }
    }
    file("summary.tsv", &|w| summary(w, c, &run.folds, &run.matches, &run.events))?;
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

/// `repeats.tsv`: one row per organelle repeat folded: the copy kept
/// (`seq`, `start`, `end`, the first by place), the copy folded onto it
/// (`copy_*`), strand (`-` for an inverted repeat), identity and columns.
pub fn repeats(w: &mut dyn Write, c: &Compartments, folds: &Folds) -> std::io::Result<()> {
    writeln!(w, "compartment\tseq\tstart\tend\tcopy_seq\tcopy_start\tcopy_end\tstrand\tidentity\tcolumns")?;
    for r in &folds.repeats {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}",
            c.list[r.comp].name,
            c.seq_name(r.comp, r.first.seq),
            r.first.start,
            r.first.end,
            c.seq_name(r.comp, r.second.seq),
            r.second.start,
            r.second.end,
            if r.reverse { '-' } else { '+' },
            r.identity,
            r.columns,
        )?;
    }
    Ok(())
}

/// The end of a side, modulo its sequence's length, and whether it crossed the origin.
fn wrapped_end(c: &Compartments, s: &crate::Side) -> (u64, bool) {
    let len = c.seq_len(s.comp, s.seq);
    if s.end > len { (s.end - len, true) } else { (s.end, false) }
}

/// `hits.tsv`: one row per alignment kept (`H1`, `H2`, ...), with the event
/// it is in and, for an alternative place at another organelle repeat copy,
/// the hit it repeats.
pub fn hits(w: &mut dyn Write, c: &Compartments, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    let ev = event_of(evs, matches.len());
    let rep = repeat_of(evs, matches.len());
    writeln!(
        w,
        "hit\tquery_comp\tquery_seq\tquery_start\tquery_end\tcrosses_origin\tstrand\thost_comp\thost_seq\thost_start\thost_end\t\
         identity\tcolumns\tmismatches\tgap_opens\tevalue\tbits\tevent\trepeat_of"
    )?;
    for (i, m) in matches.iter().enumerate() {
        let (qend, crosses) = wrapped_end(c, &m.a);
        writeln!(
            w,
            "H{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            i + 1,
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
            rep[i].map_or("-".to_string(), |p| format!("H{}", p + 1)),
        )?;
    }
    Ok(())
}

/// A side as `compartment:sequence:start-end:strand`.
fn place(c: &Compartments, m: &Match) -> String {
    let (end, _) = wrapped_end(c, &m.a);
    format!("{}:{}:{}-{}:{}", c.list[m.a.comp].name, c.seq_name(m.a.comp, m.a.seq), m.a.start, end, if m.reverse { '-' } else { '+' })
}

/// `events.tsv`: one row per event. `pieces` lists each piece's other side as
/// `compartment:sequence:start-end:strand`, in host order; `repeat_places`
/// the same pieces' places at other copies of organelle repeats (`hits.tsv`
/// pairs them); `copy_of`, on an organelle host, the event at the first copy
/// of the repeat this one lies in. `other_bp` and `extent` count each
/// organelle repeat once.
pub fn events(w: &mut dyn Write, c: &Compartments, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    writeln!(
        w,
        "event\thost_comp\thost_seq\thost_start\thost_end\tspan\thost_bp\tother_comps\tother_bp\textent\tn_pieces\t\
         identity\tevalue\tpieces\trepeat_places\tcopy_of"
    )?;
    for e in evs {
        let others: Vec<&str> = e.others.iter().map(|&o| c.list[o].name.as_str()).collect();
        let pieces: Vec<String> = e.pieces.iter().map(|&i| place(c, &matches[i])).collect();
        let alts: Vec<String> = e.alts.iter().map(|&(j, _)| place(c, &matches[j])).collect();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.2}\t{}\t{}\t{}\t{}",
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
            if alts.is_empty() { "-".to_string() } else { alts.join(";") },
            e.copy_of.map_or("-", |o| evs[o].id.as_str()),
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
/// other; alignments that are pieces, and other bases they cover with the
/// other's length (each organelle repeat once; alternative places at repeat
/// copies left out); host bases covered, and host bases by the identity of
/// the alignment covering them, alternative places included (a base under
/// several counts in the highest bin).
pub fn summary(w: &mut dyn Write, c: &Compartments, folds: &Folds, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    write!(w, "host_comp\tother_comp\tevents\talignments\thost_bp\tother_bp\tother_len")?;
    for (name, _) in BINS {
        write!(w, "\thost_bp_{name}")?;
    }
    writeln!(w)?;
    let alt = repeat_of(evs, matches.len());
    // every alignment of the pair, and whether it is a piece
    let mut pairs: BTreeMap<(usize, usize), Vec<(&Match, bool)>> = BTreeMap::new();
    for (m, a) in matches.iter().zip(&alt) {
        pairs.entry((m.b.comp, m.a.comp)).or_default().push((m, a.is_none()));
    }
    for ((h, o), all) in pairs {
        let ms: Vec<&Match> = all.iter().filter(|(_, piece)| *piece).map(|(m, _)| *m).collect();
        let n_events = evs.iter().filter(|e| e.host == h && e.others.contains(&o)).count();
        let host = |f: &dyn Fn(&Match) -> bool| -> u64 {
            let mut by_seq: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
            for (m, _) in all.iter().filter(|(m, _)| f(m)) {
                by_seq.entry(m.b.seq).or_default().push((m.b.start, m.b.end));
            }
            by_seq.into_values().map(union_len).sum()
        };
        let other: Vec<_> = ms.iter().flat_map(|m| folds.fold_side(c, &m.a)).collect();
        write!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.list[h].name,
            c.list[o].name,
            n_events,
            ms.len(),
            host(&|_| true),
            places_len(&other),
            folds.folded_len(o)
        )?;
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
