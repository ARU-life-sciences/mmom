//! Genes: where the compartments' gene families lie, and whose family
//! explains each best, through mmhm's nhmmscan.
//!
//! The models are DNA profile HMMs, one per gene family, in HMMER's text
//! format: OatkDB's sets (76 mitochondrial and 114 plastid families for
//! Viridiplantae) or any built the same way; for the nucleus, rRNA models
//! such as barrnap's `euk.hmm`. The sets compete: a stretch is scanned with
//! more than one set, and of calls on one strand that overlap by half the
//! shorter, the best-scoring one is kept, with the set it came from. A gene
//! of a compartment that one of the other sets explains best (a plastid
//! `rps19` in the mitochondrion) is a copy of the other's; one its own set
//! explains best is its own. The same rule settles a family known under two
//! names (`atp1` and `atpA`).
//!
//! Each organelle is scanned whole with every organelle set ([`call`]); a
//! circular sequence with its first [`Options::wrap`] bases appended, so a
//! gene across its origin comes back whole. The nucleus is scanned only
//! where it matters ([`call_nuclear`]): on the host side of a nuclear event
//! below [`Options::homology_identity`] whose pieces carry organelle genes,
//! with the organelle families carried and the nuclear models that match
//! those genes in their organelle, which tells a nuclear gene homologous to
//! an organelle's (18S rRNA and `rrn18`) from an old copy of the
//! organelle's. Calls of at most [`Options::gene_evalue`] are kept.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use mmhm::Alphabet;
use mmhm::pipeline::longtarget::LongOptions;
use mmhm::pipeline::nhmmscan;
use mmhm::seqfile::Seq;

use crate::{Compartments, Error, Options, Result, Side};

/// One gene call.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Gene {
    /// Where it is (`end` past the sequence's length when it crosses the
    /// origin).
    pub place: Side,
    /// On the reverse strand.
    pub reverse: bool,
    /// The family (the model's name).
    pub family: String,
    /// The compartment whose set the model is from: the gene's own (`place.comp`),
    /// or another's when that set explains the stretch best.
    pub set: usize,
    /// The model's length, and the stretch of it the call covers (1-based,
    /// inclusive, as HMMER's tables give it).
    pub model_len: usize,
    /// First model position covered.
    pub hmm_from: usize,
    /// Last model position covered.
    pub hmm_to: usize,
    /// Bit score.
    pub bits: f64,
    /// E-value.
    pub evalue: f64,
}

impl Gene {
    /// A tRNA (by OatkDB's names, `trn...`): too short to say where a stretch
    /// came from, so left out of the direction rules.
    pub fn is_trna(&self) -> bool {
        self.family.starts_with("trn")
    }

    /// Share of the model the call covers.
    pub fn model_cover(&self) -> f64 {
        (self.hmm_to + 1 - self.hmm_from) as f64 / self.model_len.max(1) as f64
    }
}

/// A gene set used.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct SetUsed {
    /// The compartment it is for.
    pub comp: usize,
    /// The file.
    pub path: PathBuf,
    /// Models in it.
    pub models: usize,
}

/// Reads the gene sets (compartment name, file) that name an organelle of
/// the genome, and scans each such organelle with all of them and the
/// nucleus's set, so that nuclear DNA in an organelle (an rRNA gene) is
/// called as nuclear. Sets for compartments the genome lacks are skipped;
/// the nucleus itself is left to [`call_nuclear`]. Returns the calls by compartment, sequence, start and
/// strand, and the sets used.
pub fn call(comps: &Compartments, sets: &[(String, PathBuf)], opts: &Options) -> Result<(Vec<Gene>, Vec<SetUsed>)> {
    let mut loaded: Vec<(usize, &Path, Vec<mmhm::Hmm>)> = Vec::new();
    // the nuclear set competes on the organelles too (nuclear rRNA in a plant mitochondrion), but
    // the nucleus itself is scanned only where events need it (`call_nuclear`)
    let mut nuclear: Option<(usize, &Path, Vec<mmhm::Hmm>)> = None;
    for (name, path) in sets {
        let Some(c) = comps.find(&crate::compartment::canonical(name)) else { continue };
        if comps.list[c].is_nuclear() {
            if nuclear.is_some() {
                return Err(Error::Invalid("two gene sets for the nuclear".into()));
            }
            nuclear = Some((c, path, models(path)?));
            continue;
        }
        if loaded.iter().any(|(x, _, _)| *x == c) {
            return Err(Error::Invalid(format!("two gene sets for the {}", comps.list[c].name)));
        }
        loaded.push((c, path, models(path)?));
    }
    let pool = pool(opts)?;
    let mut genes = Vec::new();
    for &(c, _, _) in &loaded {
        let comp = &comps.list[c];
        let regions: Vec<(usize, u64, u64)> = (0..comp.genome.len())
            .map(|s| {
                let len = comp.genome.seq_len(s);
                (s, 0, if comp.circular[s] { len + opts.wrap.min(len) } else { len })
            })
            .collect();
        let mut calls = Vec::new();
        for (set, path, hmms) in loaded.iter().chain(&nuclear) {
            calls.extend(scan_regions(&pool, comps, c, hmms, *set, path, &regions, opts)?);
        }
        genes.extend(best(comps, calls));
    }
    genes.sort_by(|x, y| (x.place, x.reverse, &x.family).cmp(&(y.place, y.reverse, &y.family)));
    let used = loaded.into_iter().map(|(comp, path, hmms)| SetUsed { comp, path: path.to_path_buf(), models: hmms.len() }).collect();
    Ok((genes, used))
}

/// Scans the nucleus with its set (if one is given) where it matters: the
/// host side of each nuclear event below [`Options::homology_identity`]
/// whose pieces carry organelle genes (tRNAs left out), with the families
/// carried and the nuclear models that match those genes (see [`plan`]), so
/// that the two compete. `genes` are the organelles' calls.
pub fn call_nuclear(
    comps: &Compartments,
    sets: &[(String, PathBuf)],
    events: &[crate::Event],
    matches: &[crate::Match],
    genes: &[Gene],
    opts: &Options,
) -> Result<(Vec<Gene>, Option<SetUsed>)> {
    let Some(nc) = comps.find(crate::NUCLEAR) else { return Ok((Vec::new(), None)) };
    let Some((_, path)) = sets.iter().find(|(n, _)| crate::compartment::canonical(n) == crate::NUCLEAR) else { return Ok((Vec::new(), None)) };
    let nuclear = models(path)?;
    let pool = pool(opts)?;
    // the nuclear models that match the carried organelle genes, scanned over those genes' places
    let carried: BTreeSet<usize> = events
        .iter()
        .filter(|e| e.host == nc && e.identity() < opts.homology_identity)
        .flat_map(|e| e.pieces.iter().flat_map(|&i| carried_genes(comps, &matches[i].a, genes, nc)))
        .filter(|&g| genes[g].set != nc)
        .collect();
    let mut places: BTreeMap<usize, Vec<Stretch>> = BTreeMap::new();
    for &g in &carried {
        let p = &genes[g].place;
        places.entry(p.comp).or_default().push((p.seq, p.start, p.end));
    }
    let mut echoes = Vec::new();
    for (c, regions) in places {
        echoes.extend(scan_raw(&pool, comps, c, &nuclear, nc, path, &merge(regions))?);
    }
    let mut read: BTreeMap<usize, (&Path, Vec<mmhm::Hmm>)> = BTreeMap::new();
    let mut calls = Vec::new();
    for ((families, names), regions) in plan(comps, events, matches, genes, &echoes, nc, opts) {
        let regions = merge(regions);
        if !names.is_empty() {
            let chosen: Vec<mmhm::Hmm> = nuclear.iter().filter(|h| names.binary_search(&h.name).is_ok()).cloned().collect();
            // nhmmscan's E-values count the models scanned together: give these the whole set's,
            // and the nucleus's own families carried into the organelle also theirs alone, as
            // the organelles' families get
            let whole = nuclear.len() as f64 / chosen.len() as f64;
            let own: BTreeSet<&str> = families.iter().filter(|f| f.0 == nc).map(|f| f.1.as_str()).collect();
            let alone = own.len() as f64 / chosen.len() as f64;
            calls.extend(
                scan_raw(&pool, comps, nc, &chosen, nc, path, &regions)?
                    .into_iter()
                    .map(|g| {
                        let evalue = if own.contains(g.family.as_str()) { g.evalue * alone } else { g.evalue * whole };
                        Gene { evalue, ..g }
                    })
                    .filter(|g| g.evalue <= opts.gene_evalue),
            );
        }
        for set in families.iter().map(|f| f.0).filter(|&c| c != nc).collect::<BTreeSet<_>>() {
            if let std::collections::btree_map::Entry::Vacant(v) = read.entry(set) {
                let Some((_, p)) = sets.iter().find(|(n, _)| comps.find(&crate::compartment::canonical(n)) == Some(set)) else { continue };
                v.insert((p, models(p)?));
            }
            let (p, hmms) = &read[&set];
            let chosen: Vec<mmhm::Hmm> = hmms.iter().filter(|h| families.binary_search(&(set, h.name.clone())).is_ok()).cloned().collect();
            calls.extend(scan_regions(&pool, comps, nc, &chosen, set, p, &regions, opts)?);
        }
    }
    let mut calls = best(comps, calls);
    calls.sort_by(|x, y| (x.place, x.reverse, &x.family).cmp(&(y.place, y.reverse, &y.family)));
    Ok((calls, Some(SetUsed { comp: nc, path: path.clone(), models: nuclear.len() })))
}

/// A stretch of a compartment to scan: sequence, start, end.
type Stretch = (usize, u64, u64);

/// The nucleus's stretches to scan, by the organelle families (set, name)
/// and the nuclear models to scan them with.
type Plan = BTreeMap<(Vec<(usize, String)>, Vec<String>), Vec<Stretch>>;

/// Stretches sorted, with those that overlap joined.
fn merge(mut regions: Vec<Stretch>) -> Vec<Stretch> {
    regions.sort_unstable();
    let mut merged: Vec<Stretch> = Vec::new();
    for (s, a, b) in regions {
        match merged.last_mut() {
            Some(m) if m.0 == s && a <= m.2 => m.2 = m.2.max(b),
            _ => merged.push((s, a, b)),
        }
    }
    merged
}

/// The organelle genes (indices into `genes`; tRNAs left out) under an
/// alignment's organelle side, with those of the nucleus's set `nc`.
fn carried_genes<'a>(comps: &'a Compartments, a: &'a Side, genes: &'a [Gene], nc: usize) -> impl Iterator<Item = usize> + 'a {
    let len = comps.seq_len(a.comp, a.seq);
    genes.iter().enumerate().filter(move |(_, g)| a.comp != nc && g.place.comp == a.comp && g.place.seq == a.seq && !g.is_trna() && overlap(&g.place, a, len) > 0).map(|(i, _)| i)
}

/// What to scan the nucleus with, and where: the host stretches of nuclear
/// events below [`Options::homology_identity`] whose pieces carry organelle
/// genes, by the organelle families they carry (set, name) and the nuclear
/// models that match those genes in their organelle (`echoes`: the nuclear
/// set's calls over the genes' places, at any E-value nhmmscan reports), so
/// a nuclear gene is only asked to explain what it could be homologous to.
/// Where the pieces carry a gene of the nucleus's own set in the organelle
/// (a nuclear rDNA unit in a mitochondrion) that gene's model is scanned
/// too, and only the host stretch of the piece that covers most of each
/// carried gene: such a stretch matches every unit of a tandem array, and
/// one unit says what all of them would (the host's own copy of the gene,
/// the genes line's evidence that the nucleus gave it).
fn plan(
    comps: &Compartments,
    events: &[crate::Event],
    matches: &[crate::Match],
    genes: &[Gene],
    echoes: &[Gene],
    nc: usize,
    opts: &Options,
) -> Plan {
    let mut out = Plan::new();
    for e in events.iter().filter(|e| e.host == nc && e.identity() < opts.homology_identity) {
        let mut families = BTreeSet::new();
        let mut names = BTreeSet::new();
        // per carried gene, the piece that covers most of it: (bases, piece)
        let mut cover: BTreeMap<usize, (u64, usize)> = BTreeMap::new();
        let mut nuclear_inside = false;
        for &i in &e.pieces {
            let a = &matches[i].a;
            for gi in carried_genes(comps, a, genes, nc) {
                let g = &genes[gi];
                let len = comps.seq_len(g.place.comp, g.place.seq);
                let bp = overlap(&g.place, a, len);
                if cover.get(&gi).is_none_or(|&(b, _)| bp > b) {
                    cover.insert(gi, (bp, i));
                }
                families.insert((g.set, g.family.clone()));
                if g.set == nc {
                    nuclear_inside = true;
                    names.insert(g.family.clone());
                    continue;
                }
                for x in echoes.iter().filter(|x| x.place.comp == g.place.comp && x.place.seq == g.place.seq) {
                    if overlap(&x.place, &g.place, len) > 0 {
                        names.insert(x.family.clone());
                    }
                }
            }
        }
        if families.is_empty() {
            continue;
        }
        let stretches = out.entry((families.into_iter().collect(), names.into_iter().collect())).or_default();
        if nuclear_inside {
            let pieces: BTreeSet<usize> = cover.values().map(|&(_, i)| i).collect();
            stretches.extend(pieces.into_iter().map(|i| (matches[i].b.seq, matches[i].b.start, matches[i].b.end)));
        } else {
            stretches.push((e.seq, e.start, e.end));
        }
    }
    out
}

fn pool(opts: &Options) -> Result<rayon::ThreadPool> {
    let threads = if opts.threads == 0 { mmat::default_threads() } else { opts.threads };
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| Error::Invalid(format!("can't start {threads} threads: {e}")))
}

/// Scans stretches (sequence, start, end) of compartment `c` with `hmms`, the
/// set of compartment `set`; an end past a circular sequence's length runs
/// on over its origin. Calls that start past the length repeat one at the
/// start and are dropped, as are those above [`Options::gene_evalue`].
/// Overlapping calls are all kept (see [`best`]).
#[allow(clippy::too_many_arguments)]
fn scan_regions(
    pool: &rayon::ThreadPool,
    comps: &Compartments,
    c: usize,
    hmms: &[mmhm::Hmm],
    set: usize,
    path: &Path,
    regions: &[(usize, u64, u64)],
    opts: &Options,
) -> Result<Vec<Gene>> {
    let mut calls = scan_raw(pool, comps, c, hmms, set, path, regions)?;
    calls.retain(|g| g.evalue <= opts.gene_evalue);
    Ok(calls)
}

/// [`scan_regions`] with every call nhmmscan reports, whatever its E-value.
fn scan_raw(pool: &rayon::ThreadPool, comps: &Compartments, c: usize, hmms: &[mmhm::Hmm], set: usize, path: &Path, regions: &[(usize, u64, u64)]) -> Result<Vec<Gene>> {
    if hmms.is_empty() || regions.is_empty() {
        return Ok(Vec::new());
    }
    let comp = &comps.list[c];
    let mut seqs = Vec::with_capacity(regions.len());
    let mut v = Vec::new();
    for &(s, a, b) in regions {
        let len = comp.genome.seq_len(s);
        v.clear();
        comp.genome.letters(s, a, b.min(len), &mut v);
        if b > len {
            comp.genome.letters(s, 0, b - len, &mut v);
        }
        let mut dsq = Vec::new();
        Alphabet::Dna
            .digitize_fasta(&v, &mut dsq)
            .map_err(|(i, x)| Error::Invalid(format!("{}: base {} is {:?}", comp.genome.name(s), a + i as u64 + 1, x as char)))?;
        seqs.push(Seq { name: format!("{}:{}-{}", comp.genome.name(s), a, b), desc: String::new(), dsq });
    }
    let o = LongOptions::default();
    let results = pool.install(|| nhmmscan::nhmmscan(hmms, &seqs, &o)).map_err(|e| input(path, e))?;
    let mut calls = Vec::new();
    for (&(s, a, _), r) in regions.iter().zip(&results) {
        let len = comps.seq_len(c, s);
        for h in r.hits.iter().filter(|h| h.reported) {
            let d = &h.dcl[h.best_domain];
            let reverse = d.iali > d.jali;
            // 1-based, inclusive, within the stretch; reversed on the reverse strand
            let (x, y) = if reverse { (d.jali, d.iali) } else { (d.iali, d.jali) };
            let (start, end) = (a + x as u64 - 1, a + y as u64);
            let evalue = h.lnp.exp();
            if start >= len {
                continue;
            }
            calls.push(Gene {
                place: Side { comp: c, seq: s, start, end },
                reverse,
                family: h.name.clone(),
                set,
                model_len: h.m,
                hmm_from: d.hmmfrom,
                hmm_to: d.hmmto,
                bits: h.score as f64,
                evalue,
            });
        }
    }
    Ok(calls)
}

/// The gene sets of a set directory (`--db`): each `NAME.hmm` in it is the
/// set of compartment NAME (`mito.hmm`, `plastid.hmm`, `nuclear.hmm`), as
/// (canonical compartment name, file), by name. Other files are ignored; a
/// directory with no `.hmm` file is an error.
pub fn db_sets(dir: &Path) -> Result<Vec<(String, PathBuf)>> {
    let err = |e: std::io::Error| Error::Input { path: dir.to_path_buf(), source: e.into() };
    let mut sets = Vec::new();
    for entry in std::fs::read_dir(dir).map_err(err)? {
        let path = entry.map_err(err)?.path();
        if path.extension().is_some_and(|x| x == "hmm")
            && let Some(stem) = path.file_stem().and_then(|x| x.to_str())
        {
            sets.push((crate::compartment::canonical(stem), path));
        }
    }
    sets.sort();
    if sets.is_empty() {
        return Err(Error::Input { path: dir.to_path_buf(), source: anyhow::anyhow!("no gene sets (NAME.hmm files) in the directory") });
    }
    for w in sets.windows(2) {
        if w[0].0 == w[1].0 {
            return Err(Error::Invalid(format!("{} and {} are both sets for the {}", w[0].1.display(), w[1].1.display(), w[0].0)));
        }
    }
    Ok(sets)
}

fn input(path: &Path, e: impl std::fmt::Display) -> Error {
    Error::Input { path: path.to_path_buf(), source: anyhow::anyhow!("{e}") }
}

/// The models of a set, which must be DNA.
fn models(path: &Path) -> Result<Vec<mmhm::Hmm>> {
    let p = path.to_str().ok_or_else(|| Error::Invalid(format!("{}: not a UTF-8 path", path.display())))?;
    let (hmms, _) = mmhm::press::load_models(p, true).map_err(|e| input(path, e))?;
    if hmms.is_empty() {
        return Err(input(path, "no models"));
    }
    if let Some(h) = hmms.iter().find(|h| h.alphabet == Alphabet::Amino) {
        return Err(input(path, format!("model {} is a protein model; gene sets are DNA", h.name)));
    }
    Ok(hmms)
}

/// Of calls on one sequence and strand that overlap by at least half the
/// shorter (over the origin too), the best: higher score, then longer, then
/// first (by place, family and set).
fn best(comps: &Compartments, mut calls: Vec<Gene>) -> Vec<Gene> {
    calls.sort_by(|x, y| {
        y.bits.total_cmp(&x.bits).then(y.place.len().cmp(&x.place.len())).then((x.place, &x.family, x.set).cmp(&(y.place, &y.family, y.set)))
    });
    let mut kept: Vec<Gene> = Vec::new();
    for g in calls {
        let len = comps.seq_len(g.place.comp, g.place.seq);
        let clash = kept.iter().any(|k| {
            k.place.seq == g.place.seq && k.reverse == g.reverse && 2 * overlap(&k.place, &g.place, len) >= k.place.len().min(g.place.len())
        });
        if !clash {
            kept.push(g);
        }
    }
    kept
}

/// Bases two stretches of one sequence of `len` bases share, over the origin
/// too.
pub fn overlap(a: &Side, b: &Side, len: u64) -> u64 {
    let mut n = 0;
    for (s1, e1) in a.pieces(len) {
        for (s2, e2) in b.pieces(len) {
            n += e1.min(e2).saturating_sub(s1.max(s2));
        }
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compartment::{Compartment, Source};
    use crate::event::events;
    use crate::{Folds, Match};
    use mmat::Genome;

    const NUC: usize = 0;
    const MT: usize = 1;
    const PT: usize = 2;

    fn comps() -> Compartments {
        let nuc = Genome::from_seqs([("chr1", "A".repeat(100_000))]);
        let mt = Genome::from_seqs([("mt", "A".repeat(10_000))]);
        let pt = Genome::from_seqs([("pt", "A".repeat(8_000))]);
        Compartments::new(vec![
            Compartment::new("nuclear", nuc, vec![false], vec![Source::Default]),
            Compartment::new("mito", mt, vec![true], vec![Source::Header]),
            Compartment::new("plastid", pt, vec![true], vec![Source::Header]),
        ])
        .unwrap()
    }

    /// Organelle stretch `a` of `ac` on nuclear stretch `b`, at `identity` percent.
    fn m(ac: usize, a: (u64, u64), b: (u64, u64), identity: u64) -> Match {
        let columns = b.1 - b.0;
        Match {
            a: Side { comp: ac, seq: 0, start: a.0, end: a.1 },
            b: Side { comp: NUC, seq: 0, start: b.0, end: b.1 },
            reverse: false,
            matches: columns * identity / 100,
            mismatches: 0,
            gap_opens: 0,
            columns,
            bits: columns as f64,
            evalue: 1e-50,
        }
    }

    /// A call on `comp` from the set of `set`.
    fn g(comp: usize, place: (u64, u64), set: usize, family: &str) -> Gene {
        Gene {
            place: Side { comp, seq: 0, start: place.0, end: place.1 },
            reverse: false,
            family: family.into(),
            set,
            model_len: (place.1 - place.0) as usize,
            hmm_from: 1,
            hmm_to: (place.1 - place.0) as usize,
            bits: 100.0,
            evalue: 1e-20,
        }
    }

    #[test]
    fn the_nucleus_is_scanned_only_with_models_that_match_the_genes_carried() {
        let c = comps();
        let ms = [
            // rrn18 at 75%, atpB at 74%, psbA at 80%, and rrn18 again at 95% (no homology to ask about)
            m(MT, (1000, 2000), (5000, 6000), 75),
            m(PT, (3000, 4000), (20_000, 21_000), 74),
            m(PT, (6000, 7000), (40_000, 41_000), 80),
            m(MT, (1000, 2000), (60_000, 61_000), 95),
            // a nuclear rDNA unit in the mitochondrion, beside its nad5, on three units of a nuclear
            // array: scanned only where the first, which covers most of both genes, lies
            m(MT, (7000, 9500), (80_000, 82_500), 80),
            m(MT, (7200, 9000), (83_000, 84_800), 80),
            m(MT, (7000, 8000), (85_500, 86_500), 80),
        ];
        let genes = [
            g(MT, (1000, 2000), MT, "rrn18"),
            g(MT, (7000, 8800), NUC, "18S_rRNA"),
            g(MT, (9000, 9800), MT, "nad5"),
            g(PT, (3000, 4000), PT, "atpB"),
            g(PT, (6000, 7000), PT, "psbA"),
        ];
        // the nuclear set's calls over those genes: 18S on rrn18 and the beta subunit on atpB
        let echoes = [g(MT, (1100, 1900), NUC, "18S_rRNA"), g(PT, (3050, 3900), NUC, "ATP5F1B"), g(PT, (5000, 5900), NUC, "ATP5F1B")];
        let ev = events(&c, &Folds::none(&c), &ms, 2000);
        let p = plan(&c, &ev, &ms, &genes, &echoes, NUC, &Options::default());
        let got: Vec<_> = p.into_iter().map(|((f, n), r)| (f, n, r)).collect();
        let fam = |c: usize, f: &str| vec![(c, f.to_string())];
        assert_eq!(
            got,
            vec![
                (vec![(NUC, "18S_rRNA".to_string()), (MT, "nad5".to_string())], vec!["18S_rRNA".to_string()], vec![(0, 80_000, 82_500)]),
                (fam(MT, "rrn18"), vec!["18S_rRNA".to_string()], vec![(0, 5000, 6000)]),
                // psbA has no nuclear homologue: its own models only (the 5,000..5,900 echo is beside it)
                (fam(PT, "atpB"), vec!["ATP5F1B".to_string()], vec![(0, 20_000, 21_000)]),
                (fam(PT, "psbA"), vec![], vec![(0, 40_000, 41_000)]),
            ]
        );
    }

    #[test]
    fn db_sets_by_compartment() {
        let dir = std::env::temp_dir().join(format!("mmom-db-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for f in ["mitochondrion.hmm", "plastid.hmm", "nuclear.hmm", "README.md", "plastid.hmm.h3f"] {
            std::fs::write(dir.join(f), "").unwrap();
        }
        let got: Vec<String> = db_sets(&dir).unwrap().into_iter().map(|(n, _)| n).collect();
        // a chloroplast set would clash with plastid.hmm
        std::fs::write(dir.join("chloroplast.hmm"), "").unwrap();
        let clash = db_sets(&dir).unwrap_err().to_string();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(got, ["mito", "nuclear", "plastid"]);
        assert!(clash.contains("both sets for the plastid"), "{clash}");
        assert!(db_sets(Path::new("/nonexistent/db")).is_err());
    }
}
