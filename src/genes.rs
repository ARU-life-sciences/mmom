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
//! with the nuclear set and the organelle families carried, which tells a
//! nuclear gene homologous to an organelle's (18S rRNA and `rrn18`) from an
//! old copy of the organelle's. Calls of at most [`Options::gene_evalue`]
//! are kept.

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
/// whose pieces carry organelle genes (tRNAs left out), with the nuclear set
/// and the families carried, so that the two compete. `genes` are the
/// organelles' calls.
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
    // the host stretches, by the organelle families (set, name) they carry
    let mut groups: BTreeMap<Vec<(usize, String)>, Vec<Stretch>> = BTreeMap::new();
    for e in events.iter().filter(|e| e.host == nc && e.identity() < opts.homology_identity) {
        let mut families = BTreeSet::new();
        for &i in &e.pieces {
            let a = &matches[i].a;
            let len = comps.seq_len(a.comp, a.seq);
            for g in genes.iter().filter(|g| g.place.comp == a.comp && g.place.seq == a.seq && !g.is_trna()) {
                if overlap(&g.place, a, len) > 0 {
                    families.insert((g.set, g.family.clone()));
                }
            }
        }
        if !families.is_empty() {
            groups.entry(families.into_iter().collect()).or_default().push((e.seq, e.start, e.end));
        }
    }
    let pool = pool(opts)?;
    let mut read: BTreeMap<usize, (&Path, Vec<mmhm::Hmm>)> = BTreeMap::new();
    let mut calls = Vec::new();
    for (families, mut regions) in groups {
        regions.sort_unstable();
        let mut merged: Vec<(usize, u64, u64)> = Vec::new();
        for (s, a, b) in regions {
            match merged.last_mut() {
                Some(m) if m.0 == s && a <= m.2 => m.2 = m.2.max(b),
                _ => merged.push((s, a, b)),
            }
        }
        let all = scan_raw(&pool, comps, nc, &nuclear, nc, path, &merged)?;
        calls.extend(all.iter().filter(|g| g.evalue <= opts.gene_evalue).cloned());
        for set in families.iter().map(|f| f.0).collect::<BTreeSet<_>>() {
            if set == nc {
                // the nucleus's own families (its rRNA in an organelle): the scan with the whole
                // set has their hits, and nhmmscan's E-values count the models scanned together,
                // so with these alone they are smaller by that ratio. Scanning again took minutes
                // where an organelle held a nuclear rDNA unit and the nucleus long rDNA arrays
                let names: BTreeSet<&str> = families.iter().filter(|f| f.0 == nc).map(|f| f.1.as_str()).collect();
                let chosen = nuclear.iter().filter(|h| names.contains(h.name.as_str())).count();
                if chosen == 0 {
                    continue;
                }
                let ratio = chosen as f64 / nuclear.len() as f64;
                calls.extend(
                    all.iter()
                        .filter(|g| names.contains(g.family.as_str()))
                        .map(|g| Gene { evalue: g.evalue * ratio, ..g.clone() })
                        .filter(|g| g.evalue <= opts.gene_evalue),
                );
                continue;
            }
            if let std::collections::btree_map::Entry::Vacant(v) = read.entry(set) {
                let Some((_, p)) = sets.iter().find(|(n, _)| comps.find(&crate::compartment::canonical(n)) == Some(set)) else { continue };
                v.insert((p, models(p)?));
            }
            let (p, hmms) = &read[&set];
            let chosen: Vec<mmhm::Hmm> = hmms.iter().filter(|h| families.binary_search(&(set, h.name.clone())).is_ok()).cloned().collect();
            calls.extend(scan_regions(&pool, comps, nc, &chosen, set, p, &merged, opts)?);
        }
    }
    let mut calls = best(comps, calls);
    calls.sort_by(|x, y| (x.place, x.reverse, &x.family).cmp(&(y.place, y.reverse, &y.family)));
    Ok((calls, Some(SetUsed { comp: nc, path: path.clone(), models: nuclear.len() })))
}

/// A stretch of a compartment to scan: sequence, start, end.
type Stretch = (usize, u64, u64);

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
