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

use crate::direction::Grade;
use crate::event::{event_of, repeat_of, union_len};
use crate::fold::{Folds, places_len};
use crate::{Compartments, Error, Event, Gene, Match, Result, Run};

/// Writes every table of `run` into `dir` (created if missing):
/// `compartments.tsv`, `repeats.tsv`, `genes.tsv` (when genes were called),
/// `hits.tsv`, `events.tsv`, `events.HOST.bed` for each host compartment with
/// events, `summary.tsv`, `classes.tsv`, `ages.tsv`, with relatives
/// `relative.tsv` and `relatives.tsv`, with reads `junctions.tsv` and
/// `reads.tsv`, and with reads across whole sites `spans.tsv`; with graphs
/// `graph.tsv`, `links.tsv` and `sidepaths.tsv`, and with reads across whole
/// sites `sidespans.tsv`. Returns the paths written.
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
    if !run.genes.is_empty() {
        file("genes.tsv", &|w| genes(w, c, &run.genes))?;
    }
    file("hits.tsv", &|w| hits(w, c, &run.matches, &run.events))?;
    file("events.tsv", &|w| events(w, c, &run.matches, &run.genes, &run.events, run.rate))?;
    for host in 0..c.list.len() {
        if run.events.iter().any(|e| e.host == host) {
            file(&format!("events.{}.bed", c.list[host].name), &|w| bed(w, c, &run.events, host))?;
        }
    }
    file("summary.tsv", &|w| summary(w, c, &run.folds, &run.matches, &run.events))?;
    file("classes.tsv", &|w| classes(w, c, &run.events))?;
    file("ages.tsv", &|w| ages(w, c, &run.events, run.rate, &run.relatives))?;
    if !run.relatives.is_empty() {
        file("relative.tsv", &|w| relative(w, c, &run.events, &run.relatives))?;
        file("relatives.tsv", &|w| relatives(w, c, &run.events, &run.relatives))?;
    }
    if let Some(ev) = &run.reads {
        file("junctions.tsv", &|w| junctions(w, c, &run.events, ev))?;
        file("reads.tsv", &|w| reads(w, c, &run.events, ev))?;
        if let Some(sp) = &ev.spans {
            file("spans.tsv", &|w| spans(w, c, &run.events, sp))?;
        }
    }
    if let Some(ch) = &run.chains {
        file("chains.tsv", &|w| chains(w, c, &run.events, ch))?;
    }
    if !run.graphs.is_empty() {
        let name = |g: &crate::graph::Graph| c.list[g.comp].name.clone();
        let seq = |g: &crate::graph::Graph, s: usize| c.seq_name(g.comp, s).to_string();
        file("graph.tsv", &|w| graph_segments(w, &run.graphs, &name, &seq))?;
        file("links.tsv", &|w| links(w, &run.graphs, &name, &seq))?;
        file("sidepaths.tsv", &|w| sidepaths(w, &run.graphs, &run.sidepaths, &name))?;
        if let Some(sp) = run.reads.as_ref().and_then(|ev| ev.spans.as_ref()) {
            file("sidespans.tsv", &|w| sidespans(w, &run.graphs, sp, &name))?;
        }
    }
    Ok(written)
}

/// A walk's place on a sequence, as `seq:pos:+` (or `-` walking down it).
fn point(seq: &str, p: crate::graph::Point) -> String {
    format!("{seq}:{}:{}", p.pos, if p.forward { '+' } else { '-' })
}

/// `chains.tsv`: one row per join inside a nuclear event of mitochondrial
/// and plastid DNA ([`crate::chain`]): the event, its class and grade, the
/// join on the host (`seq`, `pos`), the side the plastid stretch is on
/// (`plastid`: `before` or `after` the join on the host), what the
/// mitochondrion holds of it (`mito_join`: `assembled`, `isoform`,
/// `unassembled` or `no_mtpt`; the isoform's link; where the would-be
/// mitochondrial join leaves the mitochondrion and goes on, `seq:pos:strand`
/// walking the host forward), then with reads: across the nucleus's join
/// the k-mers crossing it, those absent from the reads, their median count
/// and median copies in the nucleus and in the mitochondrion; the same
/// across the mitochondrion's would-be join (`mito_*`); the nuclear depth;
/// and the call.
pub fn chains(w: &mut dyn Write, c: &Compartments, evs: &[Event], chains: &[crate::chain::Chain]) -> std::io::Result<()> {
    use crate::chain::OrganelleJoin;
    writeln!(
        w,
        "event\tclass\tgrade\tseq\tpos\tplastid\tmito_join\tisoform\tmito_out\tmito_into\tcrossing\tmissing\tcross\tnuclear_copies\tmito_copies\tmito_crossing\tmito_missing\tmito_cross\tmito_nuclear_copies\tdepth\tcall"
    )?;
    let mt = c.find("mito");
    for ch in chains {
        let e = &evs[ch.event];
        let (out, into) = match (ch.mito, mt) {
            (Some((a, b)), Some(mt)) => (point(c.seq_name(mt, a.seq), a), point(c.seq_name(mt, b.seq), b)),
            _ => ("-".into(), "-".into()),
        };
        let isoform = match &ch.join {
            OrganelleJoin::Isoform(l) => l.as_str(),
            _ => "-",
        };
        let reads = match &ch.reads {
            None => ["-"; 10].map(String::from).join("\t"),
            Some(r) => {
                let n = &r.nuclear;
                let o = |f: &dyn Fn(&crate::chain::Counts) -> String| r.organelle.as_ref().map_or("-".to_string(), f);
                [
                    n.crossing.to_string(),
                    n.missing.to_string(),
                    opt1(n.cross),
                    opt1(n.copies.0),
                    opt1(n.copies.1),
                    o(&|x| x.crossing.to_string()),
                    o(&|x| x.missing.to_string()),
                    o(&|x| opt1(x.cross)),
                    o(&|x| opt1(x.copies.0)),
                    format!("{:.1}", r.depth),
                ]
                .join("\t")
            }
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            e.id,
            e.direction.class(c),
            e.direction.grade.name(),
            c.seq_name(e.host, e.seq),
            ch.pos,
            if ch.plastid_before { "before" } else { "after" },
            ch.join.name(),
            isoform,
            out,
            into,
            reads,
            ch.reads.as_ref().map_or("-", |r| r.call.name()),
        )?;
    }
    Ok(())
}

/// `graph.tsv`: one row per segment of each organelle graph
/// ([`crate::graph`]): the compartment, the segment, its length and depth
/// (from its tags), its depth over the graph's, whether it is low, its low
/// piece (`P1`, ... in the graph's order), and where it lies on the
/// assembled sequence (`seq:start-end:strand`, `;`-separated; `-` off it).
pub fn graph_segments(
    w: &mut dyn Write,
    graphs: &[crate::graph::Graph],
    name: &dyn Fn(&crate::graph::Graph) -> String,
    seq: &dyn Fn(&crate::graph::Graph, usize) -> String,
) -> std::io::Result<()> {
    writeln!(w, "compartment\tsegment\tlength\tdepth\tratio\tlow\tpiece\tplaced")?;
    for g in graphs {
        for s in &g.segments {
            let placed: Vec<String> =
                s.placements.iter().map(|p| format!("{}:{}-{}:{}", seq(g, p.seq), p.start, p.end, if p.reverse { '-' } else { '+' })).collect();
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                name(g),
                s.name,
                s.seq.len(),
                opt1(s.depth),
                s.depth.zip(g.depth).filter(|x| x.1 > 0.0).map_or("-".to_string(), |(d, m)| format!("{:.3}", d / m)),
                s.low,
                s.piece.map_or("-".to_string(), |p| format!("P{}", p + 1)),
                if placed.is_empty() { "-".to_string() } else { placed.join(";") },
            )?;
        }
    }
    Ok(())
}

/// `links.tsv`: one row per link of each organelle graph ([`crate::graph`]):
/// the compartment, the link (`u8+>u10-`), its overlap, what it is to the
/// assembled sequence (`assembled`, `isoform`, `open` or `unplaced`),
/// whether the assembled sequence holds its overlap twice (`doubled`), and
/// for an isoform or open join where the walk leaves the assembled sequence
/// and where it goes on
/// (`seq:pos:strand`, `;`-separated for each pair of its segments' places).
pub fn links(
    w: &mut dyn Write,
    graphs: &[crate::graph::Graph],
    name: &dyn Fn(&crate::graph::Graph) -> String,
    seq: &dyn Fn(&crate::graph::Graph, usize) -> String,
) -> std::io::Result<()> {
    writeln!(w, "compartment\tlink\toverlap\tkind\tdoubled\tout\tinto")?;
    for g in graphs {
        for (i, l) in g.links.iter().enumerate() {
            let joins: Vec<&crate::graph::Join> = g.joins.iter().filter(|j| j.link == i).collect();
            let places = |f: &dyn Fn(&crate::graph::Join) -> String| {
                if joins.is_empty() { "-".to_string() } else { joins.iter().map(|j| f(j)).collect::<Vec<_>>().join(";") }
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                name(g),
                g.label(i),
                l.overlap,
                l.kind.name(),
                l.doubled,
                places(&|j| point(&seq(g, j.out.seq), j.out)),
                places(&|j| point(&seq(g, j.into.seq), j.into)),
            )?;
        }
    }
    Ok(())
}

/// `sidepaths.tsv`: one row per low piece of each organelle graph
/// ([`crate::graph`]): the compartment, the piece, its segments, bases,
/// depth (from the tags) and its share of the graph's, whether it is a side
/// path (`embedded`), its bases on the assembled sequence and its links to
/// the rest of the graph; then with reads: its own k-mers (in no segment at
/// the graph's depth), their median count, the organelle's and the nucleus's
/// depths in the reads, the shares of its k-mers in the nuclear assembly and
/// in the plastid (`-` without them), its joins tested and those with a
/// quarter or more of their crossing k-mers absent from the reads, and the
/// verdict ([`crate::graph::Verdict`]; `untested` without reads).
pub fn sidepaths(
    w: &mut dyn Write,
    graphs: &[crate::graph::Graph],
    evidence: &[Option<crate::graph::Assessment>],
    name: &dyn Fn(&crate::graph::Graph) -> String,
) -> std::io::Result<()> {
    writeln!(
        w,
        "compartment\tpiece\tsegments\tbp\tdepth\tratio\tembedded\tplaced_bp\tlinks\tkmers\tread_depth\torganelle_depth\tnuclear_depth\tnuclear_share\tplastid_share\tjoins\tunsupported\tverdict"
    )?;
    for (gi, g) in graphs.iter().enumerate() {
        let a = evidence.get(gi).and_then(|x| x.as_ref());
        for (i, p) in g.pieces.iter().enumerate() {
            let segs: Vec<&str> = p.segments.iter().map(|&s| g.segments[s].name.as_str()).collect();
            let reads = match a {
                None => format!("{}\tuntested", ["-"; 8].join("\t")),
                Some(a) => {
                    let e = &a.pieces[i];
                    let share = |x: Option<f64>| x.map_or("-".to_string(), |v| format!("{v:.3}"));
                    format!(
                        "{}\t{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}",
                        e.kmers,
                        opt1(e.read_depth),
                        a.organelle,
                        a.depth,
                        share(e.nuclear_share),
                        share(e.plastid_share),
                        e.joins,
                        e.unsupported,
                        e.verdict.name()
                    )
                }
            };
            writeln!(
                w,
                "{}\tP{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                name(g),
                i + 1,
                segs.join(","),
                p.bp,
                opt1(p.depth),
                p.depth.zip(g.depth).filter(|x| x.1 > 0.0).map_or("-".to_string(), |(d, m)| format!("{:.3}", d / m)),
                p.embedded,
                p.placed_bp,
                p.boundary.len(),
                reads,
            )?;
        }
    }
    Ok(())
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

/// `genes.tsv`: one row per gene call: where (`end` modulo the length,
/// `crosses_origin`), strand, the set whose model explains it best (`set`:
/// the compartment's own, or another's for a copy of its gene), family, the
/// model's length and the stretch of it covered (1-based), share of the
/// model, bits and e-value.
pub fn genes(w: &mut dyn Write, c: &Compartments, genes: &[Gene]) -> std::io::Result<()> {
    writeln!(w, "compartment\tseq\tstart\tend\tcrosses_origin\tstrand\tset\tfamily\tmodel_len\thmm_from\thmm_to\tmodel_cover\tbits\tevalue")?;
    for g in genes {
        let (end, crosses) = wrapped_end(c, &g.place);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.1}\t{:.2e}",
            c.list[g.place.comp].name,
            c.seq_name(g.place.comp, g.place.seq),
            g.place.start,
            end,
            crosses,
            if g.reverse { '-' } else { '+' },
            c.list[g.set].name,
            g.family,
            g.model_len,
            g.hmm_from,
            g.hmm_to,
            g.model_cover(),
            g.bits,
            g.evalue,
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
/// organelle repeat once. `other_genes` and `host_genes` are the gene
/// families the pieces carry (`set:family`, the set that explains each best;
/// `(beside)` for one of another set just beside them); `class` (NUMT, NUPT,
/// MTPT, ...: [`crate::Direction::class`]), `donor`, `recipient`, `path`
/// (`donor>...>recipient`, one per donor) and `grade` give the direction, and
/// `evidence` each line's vote with the side it points to in brackets.
/// `divergence` is substitutions per site between the copies (Jukes-Cantor,
/// [`Event::divergence`]) and `age` that in years at [`crate::Options::rate`];
/// `probable` names the likely transfer of an unresolved event
/// ([`crate::Direction::probable`]).
pub fn events(w: &mut dyn Write, c: &Compartments, matches: &[Match], genes: &[Gene], evs: &[Event], rate: Option<f64>) -> std::io::Result<()> {
    writeln!(
        w,
        "event\thost_comp\thost_seq\thost_start\thost_end\tspan\thost_bp\tother_comps\tother_bp\textent\tn_pieces\t\
         identity\tdivergence\tage\tevalue\tpieces\trepeat_places\tcopy_of\tother_genes\thost_genes\tclass\tprobable\tdonor\trecipient\tpath\t\
         grade\tevidence"
    )?;
    let names = |v: &[usize]| if v.is_empty() { "-".to_string() } else { v.iter().map(|&x| c.list[x].name.as_str()).collect::<Vec<_>>().join(",") };
    for e in evs {
        let others: Vec<&str> = e.others.iter().map(|&o| c.list[o].name.as_str()).collect();
        let pieces: Vec<String> = e.pieces.iter().map(|&i| place(c, &matches[i])).collect();
        let alts: Vec<String> = e.alts.iter().map(|&(j, _)| place(c, &matches[j])).collect();
        let carried = |host_side: bool| {
            let mut v: Vec<String> = e
                .genes
                .iter()
                .filter(|g| g.host_side == host_side)
                .map(|g| format!("{}:{}{}", c.list[genes[g.gene].set].name, genes[g.gene].family, if g.beside { "(beside)" } else { "" }))
                .collect();
            v.dedup();
            if v.is_empty() { "-".to_string() } else { v.join(",") }
        };
        let d = &e.direction;
        let paths: Vec<String> = d.paths.iter().map(|p| p.iter().map(|&x| c.list[x].name.as_str()).collect::<Vec<_>>().join(">")).collect();
        let votes: Vec<String> = d
            .votes
            .iter()
            .map(|v| format!("{} [{}]", v.detail, if v.host_donor { c.list[e.host].name.clone() } else { names(&e.others) }))
            .collect();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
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
            e.divergence().map_or("-".to_string(), |d| format!("{d:.4}")),
            age(e.divergence(), rate),
            mmat::blast::evalue(e.evalue),
            pieces.join(";"),
            if alts.is_empty() { "-".to_string() } else { alts.join(";") },
            e.copy_of.map_or("-", |o| evs[o].id.as_str()),
            carried(false),
            carried(true),
            d.class(c),
            d.probable.map_or("-".to_string(), |(x, y)| crate::direction::transfer(c, x, y)),
            names(&d.donors),
            d.recipient.map_or("-", |r| c.list[r].name.as_str()),
            if paths.is_empty() { "-".to_string() } else { paths.join(",") },
            d.grade.name(),
            if votes.is_empty() { "-".to_string() } else { votes.join("; ") },
        )?;
    }
    Ok(())
}

/// `classes.tsv`: per class of event ([`crate::Direction::class`]): events,
/// of them weak, moderate and strong, host bases covered, and the median of
/// the events' identities. Transfers come first, most events first; then
/// `homology`, `conflicting` and `unresolved`.
pub fn classes(w: &mut dyn Write, c: &Compartments, evs: &[Event]) -> std::io::Result<()> {
    writeln!(w, "class\tevents\tweak\tmoderate\tstrong\thost_bp\tidentity_median\tdivergence_median")?;
    let mut by: BTreeMap<String, Vec<&Event>> = BTreeMap::new();
    for e in evs {
        by.entry(class_label(c, e)).or_default().push(e);
    }
    let last = |k: &str| match k {
        "homology" => 1,
        "conflicting" => 2,
        k if k.starts_with("unresolved") => 3,
        _ => 0,
    };
    let mut rows: Vec<(String, Vec<&Event>)> = by.into_iter().collect();
    rows.sort_by(|(a, x), (b, y)| (last(a), std::cmp::Reverse(x.len()), a).cmp(&(last(b), std::cmp::Reverse(y.len()), b)));
    for (class, es) in rows {
        let grade = |g: Grade| es.iter().filter(|e| e.direction.grade == g).count();
        let mut ids: Vec<f64> = es.iter().map(|e| e.identity()).collect();
        ids.sort_by(f64::total_cmp);
        let n = ids.len();
        let median = if n % 2 == 1 { ids[n / 2] } else { (ids[n / 2 - 1] + ids[n / 2]) / 2.0 };
        let mut divs: Vec<f64> = es.iter().filter_map(|e| e.divergence()).collect();
        divs.sort_by(f64::total_cmp);
        let k = divs.len();
        let div = match k {
            0 => "-".to_string(),
            _ if k % 2 == 1 => format!("{:.4}", divs[k / 2]),
            _ => format!("{:.4}", (divs[k / 2 - 1] + divs[k / 2]) / 2.0),
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}",
            class,
            n,
            grade(Grade::Weak),
            grade(Grade::Moderate),
            grade(Grade::Strong),
            es.iter().map(|e| e.host_bp).sum::<u64>(),
            median,
            div
        )?;
    }
    Ok(())
}

/// An event's row label in `classes.tsv` and `ages.tsv`: its class, with
/// the probable transfer of an unresolved one (`unresolved (probable NUPT)`).
fn class_label(c: &Compartments, e: &Event) -> String {
    match e.direction.probable {
        Some((x, y)) => format!("unresolved (probable {})", crate::direction::transfer(c, x, y)),
        None => e.direction.class(c),
    }
}

/// Years for a divergence at `rate`, or `-`.
fn age(divergence: Option<f64>, rate: Option<f64>) -> String {
    match (divergence, rate) {
        (Some(d), Some(r)) if r > 0.0 => format!("{:.0}", d / r),
        _ => "-".to_string(),
    }
}

/// Divergence bins for `ages.tsv`: substitutions per site.
const AGE_BINS: [f64; 10] = [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3];

/// `ages.tsv`: how old the transfers are, by the divergence of their two
/// copies ([`Event::divergence`]): per class (as `classes.tsv` labels them)
/// and divergence bin, the events and host bases, and the bin's bounds in
/// years at the run's rate when it has one. With relatives, each one's split
/// ([`crate::relative::Step`]; written to 4 decimals, as `relatives.tsv` gives
/// it) is a bin edge too, so no bin straddles a split: `split` says for each
/// relative whether the bin's transfers came `after` its split or `before`
/// it, and `splits_from` and `splits_to` give the bounds in units of the first
/// relative's split. Saturated events are left out.
pub fn ages(w: &mut dyn Write, c: &Compartments, evs: &[Event], rate: Option<f64>, rel: &[crate::relative::Compared]) -> std::io::Result<()> {
    writeln!(w, "class\tdivergence_from\tdivergence_to\tyears_from\tyears_to\tsplits_from\tsplits_to\tsplit\tevents\thost_bp")?;
    let splits: Vec<(&str, f64)> = rel.iter().filter_map(|r| r.step.map(|s| (r.relative.name.as_str(), s.at))).collect();
    // the bin edges, and how each is written
    let mut edges: Vec<(f64, String)> = AGE_BINS.iter().map(|&b| (b, b.to_string())).chain(splits.iter().map(|s| (s.1, format!("{:.4}", s.1)))).collect();
    edges.sort_by(|a, b| a.0.total_cmp(&b.0));
    edges.dedup_by(|a, b| a.0 == b.0);
    let mut by: BTreeMap<String, Vec<(usize, u64)>> = BTreeMap::new();
    for e in evs {
        let Some(d) = e.divergence() else { continue };
        let bin = edges.partition_point(|b| b.0 <= d) - 1;
        by.entry(class_label(c, e)).or_default().push((bin, e.host_bp));
    }
    let years = |x: Option<f64>| match (x, rate) {
        (Some(x), Some(r)) if r > 0.0 => format!("{:.0}", x / r),
        _ => "-".to_string(),
    };
    let in_splits = |x: Option<f64>| match (x, splits.first()) {
        (Some(x), Some((_, k))) if *k > 0.0 => format!("{:.2}", x / k),
        _ => "-".to_string(),
    };
    for (class, v) in by {
        for (bin, (from, from_text)) in edges.iter().enumerate() {
            let from = *from;
            let here: Vec<&(usize, u64)> = v.iter().filter(|(b, _)| *b == bin).collect();
            if here.is_empty() {
                continue;
            }
            let to = edges.get(bin + 1);
            let side: Vec<String> = splits.iter().map(|(name, k)| format!("{name}:{}", if from < *k { "after" } else { "before" })).collect();
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                class,
                from_text,
                to.map_or("-", |t| t.1.as_str()),
                years(Some(from)),
                years(to.map(|t| t.0)),
                in_splits(Some(from)),
                in_splits(to.map(|t| t.0)),
                if side.is_empty() { "-".to_string() } else { side.join(",") },
                here.len(),
                here.iter().map(|(_, bp)| bp).sum::<u64>()
            )?;
        }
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
/// other, and of those how many have the other as a donor
/// (`donor_other`), the host (`donor_host`), no direction (`unresolved`,
/// `conflicting`), or are ancient homology between genes (`homology`);
/// alignments that are pieces, and other bases they cover with the
/// other's length (each organelle repeat once; alternative places at repeat
/// copies left out); host bases covered, and host bases by the identity of
/// the alignment covering them, alternative places included (a base under
/// several counts in the highest bin).
pub fn summary(w: &mut dyn Write, c: &Compartments, folds: &Folds, matches: &[Match], evs: &[Event]) -> std::io::Result<()> {
    write!(w, "host_comp\tother_comp\tevents\tdonor_other\tdonor_host\tunresolved\tconflicting\thomology\talignments\thost_bp\tother_bp\tother_len")?;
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
        let pair: Vec<&Event> = evs.iter().filter(|e| e.host == h && e.others.contains(&o)).collect();
        let count = |f: &dyn Fn(&Event) -> bool| pair.iter().filter(|e| f(e)).count();
        let donor_other = count(&|e| e.direction.donors.contains(&o));
        let donor_host = count(&|e| e.direction.donors.contains(&h));
        let unresolved = count(&|e| e.direction.grade == Grade::Unresolved);
        let conflicting = count(&|e| e.direction.grade == Grade::Conflicting);
        let homology = count(&|e| e.direction.grade == Grade::Homology);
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
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.list[h].name,
            c.list[o].name,
            pair.len(),
            donor_other,
            donor_host,
            unresolved,
            conflicting,
            homology,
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

/// What a relative's call says, in the tables: `DONOR>RECIPIENT`, `older`, or `-`.
fn call_name(c: &Compartments, e: &Event, s: &crate::relative::Sites) -> String {
    use crate::relative::Call;
    let (h, o) = (c.list[e.host].name.as_str(), c.list[s.other_comp].name.as_str());
    match s.call {
        Call::ToHost => format!("{o}>{h}"),
        Call::ToOther => format!("{h}>{o}"),
        Call::Older => "older".into(),
        Call::None => "-".into(),
    }
}

/// `relative.tsv`: one row per event and relative ([`crate::relative`]): the
/// host site's state in the relative, the other side's compartment (its
/// largest piece) and state, the call (`DONOR>RECIPIENT` after the split,
/// `older`, or `-`), the event's divergence, its age in splits (`K / K*`),
/// and in years when the split is dated.
pub fn relative(w: &mut dyn Write, c: &Compartments, evs: &[Event], rel: &[crate::relative::Compared]) -> std::io::Result<()> {
    writeln!(w, "event\trelative\thost_comp\thost_state\tother_comp\tother_state\tcall\tdivergence\tage_splits\tage_years")?;
    for (n, e) in evs.iter().enumerate() {
        for r in rel {
            let s = &r.sites[n];
            let splits = r.age_in_splits(e);
            let years = splits.zip(r.relative.split_mya).map(|(a, t)| a * t * 1e6);
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                e.id,
                r.relative.name,
                c.list[e.host].name,
                s.host.name(),
                c.list[s.other_comp].name,
                s.other.name(),
                call_name(c, e, s),
                e.divergence().map_or("-".to_string(), |d| format!("{d:.4}")),
                splits.map_or("-".to_string(), |a| format!("{a:.3}")),
                years.map_or("-".to_string(), |y| format!("{y:.0}")),
            )?;
        }
    }
    Ok(())
}

/// `relatives.tsv`: one row per relative: its kind (`relative`, or
/// `haplotype` for another haplotype of this individual, which shares this
/// genome's organelles and has no split), its file, the split's date if
/// given, the organelles compared, nuclear bases aligned (the windows around
/// events), how many nuclear events' sites are in each state, the calls
/// (`to_host`: the host received the DNA after the split; `to_other`: the
/// other side did; `older`), the anchors' median differences per aligned
/// column (substitutions and gap bases, as FastGA counts them), the split on the
/// events' clock (`split_divergence`, `K*`, with its 95% bootstrap interval
/// and the events fitted), and the rate that implies when dated. (The
/// seconds taken are in the scan's messages, so the table repeats exactly.)
pub fn relatives(w: &mut dyn Write, c: &Compartments, evs: &[Event], rel: &[crate::relative::Compared]) -> std::io::Result<()> {
    use crate::relative::{Call, State};
    writeln!(
        w,
        "relative\tkind\tpath\tsplit_mya\torganelles\twindow_bp\tnuclear_events\tfilled\tempty\tdiverged\tunclear\tone\tnone\t\
         to_host\tto_other\tolder\tflank_divergence\tsplit_divergence\tsplit_low\tsplit_high\tsplit_events\timplied_rate"
    )?;
    let opt = |x: Option<f64>, f: &dyn Fn(f64) -> String| x.map_or("-".to_string(), f);
    for r in rel {
        let nuclear: Vec<usize> = (0..evs.len()).filter(|&n| c.list[evs[n].host].is_nuclear()).collect();
        let state = |s: State| nuclear.iter().filter(|&&n| r.sites[n].host == s).count();
        let call = |k: Call| r.sites.iter().filter(|s| s.call == k).count();
        let orgs: Vec<&str> = r.organelles.iter().map(|&o| c.list[o].name.as_str()).collect();
        let st = r.step;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.relative.name,
            r.relative.kind(),
            r.relative.path.display(),
            opt(r.relative.split_mya, &|t| format!("{t}")),
            if orgs.is_empty() { "-".to_string() } else { orgs.join(",") },
            r.window_bp,
            nuclear.len(),
            state(State::Filled),
            state(State::Empty),
            state(State::Diverged),
            state(State::Unclear),
            state(State::One),
            state(State::None),
            call(Call::ToHost),
            call(Call::ToOther),
            call(Call::Older),
            opt(r.flank_divergence, &|d| format!("{d:.4}")),
            opt(st.map(|s| s.at), &|d| format!("{d:.4}")),
            opt(st.and_then(|s| s.low), &|d| format!("{d:.4}")),
            opt(st.and_then(|s| s.high), &|d| format!("{d:.4}")),
            st.map_or("-".to_string(), |s| s.events.to_string()),
            opt(r.implied_rate(), &|x| format!("{x:.3e}")),
        )?;
    }
    Ok(())
}

/// A count or median, to one decimal, or `-`.
fn opt1(x: Option<f64>) -> String {
    x.map_or("-".to_string(), |v| format!("{v:.1}"))
}

/// `junctions.tsv`: one row per junction tested ([`crate::reads`]): the
/// event, the side (`host`, or `other` for a piece's ends in the other
/// compartment), its compartment, sequence and end (`left`, `right`), the
/// breakpoint (the join lies before this base, 0-based) and the bases it moved
/// past the alignment's end; the crossing k-mers counted and how many the
/// reads lack, their median read count (`cross`), the flank's and the
/// insert's median counts, the crossing k-mers' median copies in this
/// compartment and the count their copies in other compartments should give
/// (`elsewhere`), the depth the call is made against (the nucleus's over all
/// its copies, or the organelle's) and `cross` over it, where the counts
/// step (bases from the breakpoint), the call, the haplotypes holding the
/// join (`M/P`, M of the nucleus's P), and the event's support.
pub fn junctions(w: &mut dyn Write, c: &Compartments, evs: &[Event], ev: &crate::reads::Evidence) -> std::io::Result<()> {
    writeln!(
        w,
        "event\tside\tcomp\tseq\tend\tbreakpoint\tmoved\tcrossing\tmissing\tcross\tflank\tinsert\tcopies\telsewhere\tdepth\tcross_depth\tstep\tcall\thaplotypes\tsupport"
    )?;
    for j in &ev.junctions {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}",
            evs[j.event].id,
            j.on.name(),
            c.list[j.comp].name,
            c.seq_name(j.comp, j.seq),
            j.end.name(),
            j.at,
            j.moved,
            j.crossing,
            j.missing,
            opt1(j.cross),
            opt1(j.flank),
            opt1(j.insert),
            opt1(j.copies),
            opt1(j.elsewhere),
            j.depth,
            j.cross.filter(|_| j.depth > 0.0).map_or("-".to_string(), |x| format!("{:.2}", x / j.depth)),
            j.step.map_or("-".to_string(), |s| s.to_string()),
            j.call.name(),
            j.haplotypes.map_or("-".to_string(), |m| format!("{m}/{}", ev.depth.ploidy)),
            ev.support[j.event].name(),
        )?;
    }
    Ok(())
}

/// `spans.tsv`: one row per tested stretch ([`crate::spans`]): the event, the
/// side (`host`, or `other` for a piece in the other compartment), its
/// compartment and sequence, the left and right breakpoints (as in
/// `junctions.tsv`) and the bases between, the anchors found on each side and
/// how (`near`: single-copy within 1 kb; `far`: single-copy within 5 kb;
/// `repeated`: repeated on one side; `copies`: on both, the site's copies
/// read together), the site's copies holding the stretch and all read
/// together (`1/1` unless a side is repeated), the reads expected to cross
/// the stretch with it on every copy and those found crossing, those placed
/// (at most 200) and of them those holding the insert, the site without it,
/// or neither, the share holding it, the depth the expectation is made
/// against and the depth its anchors' copies in other compartments bring
/// (their reads cross it too), the call and the haplotypes holding the insert
/// (`M/P`, P the ploidy times the copies).
pub fn spans(w: &mut dyn Write, c: &Compartments, evs: &[Event], sp: &crate::spans::Spans) -> std::io::Result<()> {
    writeln!(
        w,
        "event\tside\tcomp\tseq\tstart\tend\tlength\tanchors_left\tanchors_right\tanchoring\tcopies\texpected\tcrossing\tplaced\twith\twithout\tother\tshare\tdepth\telsewhere\tcall\thaplotypes"
    )?;
    for s in &sp.spans {
        let placed = s.placed();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}/{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}\t{}",
            evs[s.event].id,
            s.on.name(),
            c.list[s.comp].name,
            c.seq_name(s.comp, s.seq),
            s.start,
            s.end,
            s.length,
            s.anchors[0],
            s.anchors[1],
            s.anchoring.name(),
            s.copies.0,
            s.copies.1,
            s.expected,
            s.crossing,
            placed,
            s.with,
            s.without,
            s.other,
            if placed > 0 { format!("{:.2}", s.with as f64 / placed as f64) } else { "-".to_string() },
            s.depth,
            s.elsewhere,
            s.call.name(),
            s.haplotypes.map_or("-".to_string(), |m| format!("{m}/{}", sp.ploidy * s.copies.1)),
        )?;
    }
    Ok(())
}

/// `sidespans.tsv`: one row per walk through a graph's shared side path,
/// one with no k-mer of its own ([`crate::spans::WalkSpan`]): the
/// compartment, the piece (as
/// `sidepaths.tsv` numbers them), the walk's oriented segments, the bases of
/// its middle, the anchors on each side, the reads expected to cross it were
/// it at the organelle's depth, those found crossing, those placed and of
/// them those holding the walk, its middle cut out or neither, the depth of
/// the molecules holding it, the organelle's and the nucleus's depths, that
/// depth's share of the organelle's, and the call.
pub fn sidespans(w: &mut dyn Write, graphs: &[crate::graph::Graph], sp: &crate::spans::Spans, name: &dyn Fn(&crate::graph::Graph) -> String) -> std::io::Result<()> {
    writeln!(
        w,
        "compartment\tpiece\twalk\tmiddle\tanchors_left\tanchors_right\texpected\tcrossing\tplaced\twith\twithout\tother\tdepth\torganelle_depth\tnuclear_depth\tshare\tcall"
    )?;
    for s in &sp.walks {
        let placed = s.placed();
        let called = s.with > 0 && !matches!(s.call, crate::spans::WalkCall::NoAnchors | crate::spans::WalkCall::TooLong);
        writeln!(
            w,
            "{}\tP{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}\t{}",
            name(&graphs[s.graph]),
            s.piece + 1,
            s.walk,
            s.middle,
            s.anchors[0],
            s.anchors[1],
            s.expected,
            s.crossing,
            placed,
            s.with,
            s.without,
            s.other,
            if called { format!("{:.1}", s.depth) } else { "-".to_string() },
            s.organelle,
            s.nuclear,
            if called && s.organelle > 0.0 { format!("{:.4}", s.depth / s.organelle) } else { "-".to_string() },
            s.call.name(),
        )?;
    }
    Ok(())
}

/// `reads.tsv`: one row for the reads ([`crate::reads`]): the source
/// (`table` or `reads`) and its files, k, where the nuclear depth came from
/// (`histogram`, `sample` or `given`) with the peaks found
/// (`count:relative height`), the depth over all the nucleus's copies and
/// on one, the ploidy (copies of each place) and where it came from, the
/// read counts of the assembly's single-copy k-mers by copies (the share at
/// each multiple of one copy's depth), each organelle's depth, the events
/// and junctions tested, the junctions by call, the events by support, and
/// the events on all or some haplotypes by how many (`M/P`).
pub fn reads(w: &mut dyn Write, c: &Compartments, evs: &[Event], ev: &crate::reads::Evidence) -> std::io::Result<()> {
    use crate::reads::{Call, Source, Support};
    writeln!(
        w,
        "source\tpath\tk\tdepth_from\tpeaks\tdepth_all\tdepth_one\tploidy\tploidy_from\tcopies\torganelle_depth\tevents\tevents_tested\tjunctions\tcalls\tsupport\thaplotypes"
    )?;
    let (source, path) = match &ev.reads.source {
        Source::Table(p) => ("table", p.display().to_string()),
        Source::Reads(v) => ("reads", v.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(",")),
    };
    let peaks: Vec<String> = ev.depth.peaks.iter().map(|(x, h)| format!("{x}:{h:.2}")).collect();
    let orgs: Vec<String> = ev
        .organelle_depth
        .iter()
        .enumerate()
        .filter_map(|(i, d)| d.map(|d| format!("{}:{d:.1}", c.list[i].name)))
        .collect();
    let calls: Vec<String> = Call::ALL
        .iter()
        .map(|&k| (k, ev.junctions.iter().filter(|j| j.call == k).count()))
        .filter(|x| x.1 > 0)
        .map(|(k, n)| format!("{}:{n}", k.name()))
        .collect();
    let support: Vec<String> = Support::ALL
        .iter()
        .map(|&k| (k, ev.support.iter().filter(|&&s| s == k).count()))
        .filter(|x| x.1 > 0)
        .map(|(k, n)| format!("{}:{n}", k.name()))
        .collect();
    let copies: Vec<String> = ev.depth.copies.iter().map(|(m, x)| format!("{m}:{x:.3}")).collect();
    let mut by: std::collections::BTreeMap<u32, usize> = std::collections::BTreeMap::new();
    for m in ev.haplotypes.iter().flatten() {
        *by.entry(*m).or_default() += 1;
    }
    let haps: Vec<String> = by.iter().map(|(m, n)| format!("{m}/{}:{n}", ev.depth.ploidy)).collect();
    let list = |v: Vec<String>| if v.is_empty() { "-".to_string() } else { v.join(",") };
    writeln!(
        w,
        "{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        source,
        path,
        ev.k,
        ev.depth.from,
        list(peaks),
        ev.depth.all,
        ev.depth.one(),
        ev.depth.ploidy,
        ev.depth.ploidy_from,
        list(copies),
        list(orgs),
        evs.len(),
        ev.support.iter().filter(|&&s| s != Support::Untested).count(),
        ev.junctions.len(),
        list(calls),
        list(support),
        list(haps),
    )
}
