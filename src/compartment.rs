//! Sorting an assembly's sequences into compartments: the nucleus and the
//! organelles.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::PathBuf;
use std::sync::mpsc;

use mmat::Genome;

use crate::{Error, Result};

/// The name of the nuclear compartment.
pub const NUCLEAR: &str = "nuclear";

/// What to read, and how to sort the assembly's sequences.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct Inputs {
    /// The assembly: FASTA, FASTQ or GenBank/EMBL; plain, gzip, BGZF or zstd.
    pub genome: PathBuf,
    /// Organelle sequences in files of their own, as (compartment, file).
    /// Sequences of the assembly whose headers name the same compartment are
    /// then left out (see [`Compartments::dropped`]), so each is searched once.
    pub organelles: Vec<(String, PathBuf)>,
    /// Sequences of the assembly put in a compartment by name, as
    /// (compartment, sequence names), whatever their headers say. The
    /// compartment can be `nuclear`.
    pub assign: Vec<(String, Vec<String>)>,
    /// Organelle sequences to treat as linear; the others are circular.
    pub linear: Vec<String>,
    /// Gene-family models (DNA profile HMMs, as OatkDB builds them) for an
    /// organelle, as (compartment, file): each organelle is scanned with its
    /// own set.
    pub genes: Vec<(String, PathBuf)>,
    /// Relatives' genomes to compare each event with ([`crate::relative`]).
    pub relatives: Vec<crate::relative::Relative>,
    /// Reads to test each event's joins with ([`crate::reads`]).
    pub reads: Option<crate::reads::Reads>,
    /// Organelles' assembly graphs (GFA), as (compartment, file)
    /// ([`crate::graph`]): the junction line reads their isoforms, and their
    /// low-depth side paths are tested against the reads.
    pub graphs: Vec<(String, PathBuf)>,
    /// Find the joins inside events of mitochondrial and plastid DNA
    /// ([`crate::chain`]) even without graphs.
    pub chains: bool,
}

impl Inputs {
    /// The assembly alone: compartments from its headers.
    pub fn new(genome: impl Into<PathBuf>) -> Inputs {
        Inputs { genome: genome.into(), ..Inputs::default() }
    }
}

/// How a sequence came to be in its compartment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Source {
    /// Its header names an organelle.
    Header,
    /// [`Inputs::assign`] put it there.
    Assigned,
    /// It came from an organelle file ([`Inputs::organelles`]).
    File,
    /// Nuclear, as nothing said otherwise.
    Default,
}

impl Source {
    /// A word for the tables: `header`, `assigned`, `file` or `default`.
    pub fn name(self) -> &'static str {
        match self {
            Source::Header => "header",
            Source::Assigned => "assigned",
            Source::File => "file",
            Source::Default => "default",
        }
    }
}

/// One compartment's sequences.
#[derive(Debug)]
#[non_exhaustive]
pub struct Compartment {
    /// `nuclear`, `mito`, `plastid`, or another organelle's name.
    pub name: String,
    /// The sequences.
    pub genome: Genome,
    /// Per sequence: is it circular?
    pub circular: Vec<bool>,
    /// Per sequence: how it came here.
    pub source: Vec<Source>,
}

impl Compartment {
    /// A compartment from its parts; `circular` and `source` have one entry per sequence.
    pub fn new(name: impl Into<String>, genome: Genome, circular: Vec<bool>, source: Vec<Source>) -> Compartment {
        assert_eq!(circular.len(), genome.len(), "one circular flag per sequence");
        assert_eq!(source.len(), genome.len(), "one source per sequence");
        Compartment { name: name.into(), genome, circular, source }
    }

    /// Is this the nucleus?
    pub fn is_nuclear(&self) -> bool {
        self.name == NUCLEAR
    }
}

/// The compartments of one genome: the nucleus first, then the organelles
/// (`mito`, `plastid`, then any others by name).
#[derive(Debug)]
#[non_exhaustive]
pub struct Compartments {
    /// The compartments, the nucleus first.
    pub list: Vec<Compartment>,
    /// Sequences of the assembly left out because a file gave their
    /// compartment: (sequence, compartment, length).
    pub dropped: Vec<(String, String, u64)>,
}

impl Compartments {
    /// The compartments from their parts: the nucleus and at least one organelle,
    /// put in the standard order.
    pub fn new(list: Vec<Compartment>) -> Result<Compartments> {
        let mut list = list;
        list.sort_by(|a, b| rank(&a.name).cmp(&rank(&b.name)));
        let n = list.iter().filter(|c| c.is_nuclear()).count();
        if n != 1 || list[0].genome.is_empty() {
            return Err(Error::Invalid("there must be one nuclear compartment, with sequences".into()));
        }
        if list.len() < 2 {
            return Err(Error::Invalid("there are no organelle sequences".into()));
        }
        Ok(Compartments { list, dropped: Vec::new() })
    }

    /// Reads the assembly (and any organelle files) and sorts the sequences.
    /// `threads` inflate BGZF input (0 for the default).
    pub fn read(inputs: &Inputs, threads: usize) -> Result<Compartments> {
        Compartments::load(inputs, threads, true)
    }

    /// [`Compartments::read`] for a genome compared with this one (a
    /// relative's, or another haplotype), which may name no organelle: then
    /// it holds the nucleus alone.
    pub fn read_other(inputs: &Inputs, threads: usize) -> Result<Compartments> {
        Compartments::load(inputs, threads, false)
    }

    fn load(inputs: &Inputs, threads: usize, need_organelle: bool) -> Result<Compartments> {
        let path = inputs.genome.as_path();
        let mut assigned: HashMap<&str, String> = HashMap::new();
        for (comp, names) in &inputs.assign {
            let comp = canonical(comp);
            for n in names {
                if let Some(prev) = assigned.insert(n.as_str(), comp.clone())
                    && prev != comp
                {
                    return Err(Error::Invalid(format!("sequence {n} is assigned to both {prev} and {comp}")));
                }
            }
        }
        let from_files: HashSet<String> = inputs.organelles.iter().map(|(c, _)| canonical(c)).collect();
        if from_files.contains(NUCLEAR) {
            return Err(Error::Invalid("an organelle file can't be the nuclear compartment".into()));
        }

        let input = |e: anyhow::Error| Error::Input { path: path.to_path_buf(), source: e };
        let mut reader = mmft::open_with_threads(path, threads).map_err(input)?;
        let mut orgs: BTreeMap<String, Vec<(String, Vec<u8>, Source)>> = BTreeMap::new();
        let mut nuclear_source = Vec::new();
        let mut dropped = Vec::new();
        let mut seen = HashSet::new();
        // nuclear records are packed on a thread of their own while the next is read, as
        // mmat's Genome::open does
        let (tx, rx) = mpsc::sync_channel::<(Vec<u8>, Vec<u8>)>(1);
        let nuclear = std::thread::scope(|s| -> Result<Genome> {
            let packer = s.spawn(move || Genome::from_seqs(rx));
            let read = (|| -> Result<()> {
                while let Some(rec) = reader.next().map_err(input)? {
                    let id = String::from_utf8_lossy(rec.id()).into_owned();
                    let (comp, src) = if let Some(c) = assigned.get(id.as_str()) {
                        seen.insert(id.clone());
                        (c.clone(), Source::Assigned)
                    } else if let Some(c) = rec.desc().and_then(|d| organelle_of(&String::from_utf8_lossy(d))) {
                        (c, Source::Header)
                    } else {
                        (NUCLEAR.to_string(), Source::Default)
                    };
                    if comp == NUCLEAR {
                        nuclear_source.push(src);
                        if tx.send((rec.id().to_vec(), rec.bases().into_owned())).is_err() {
                            break;
                        }
                    } else if src == Source::Header && from_files.contains(&comp) {
                        dropped.push((id, comp, rec.seq_len() as u64));
                    } else {
                        orgs.entry(comp).or_default().push((id, rec.bases().into_owned(), src));
                    }
                }
                Ok(())
            })();
            drop(tx);
            let nuclear = packer.join().expect("packing the nuclear genome panicked");
            read?;
            Ok(nuclear)
        })?;
        if let Some(n) = assigned.keys().find(|n| !seen.contains(**n)) {
            return Err(Error::Invalid(format!("{}: no sequence named {n} to assign", path.display())));
        }
        for (comp, file) in &inputs.organelles {
            let input = |e: anyhow::Error| Error::Input { path: file.clone(), source: e };
            let mut r = mmft::open_with_threads(file, threads).map_err(input)?;
            let list = orgs.entry(canonical(comp)).or_default();
            while let Some(rec) = r.next().map_err(input)? {
                list.push((String::from_utf8_lossy(rec.id()).into_owned(), rec.bases().into_owned(), Source::File));
            }
        }

        if nuclear.is_empty() {
            return Err(Error::Invalid(format!("{}: no nuclear sequences", path.display())));
        }
        orgs.retain(|_, v| !v.is_empty());
        if orgs.is_empty() && need_organelle {
            return Err(Error::Invalid(format!(
                "{}: no organelle sequences: no header names one ('organelle: mitochondrion', \
                 'organelle: plastid:chloroplast'); give them with --organelle NAME=FILE or --assign NAME=SEQ",
                path.display()
            )));
        }
        let linear: HashSet<&str> = inputs.linear.iter().map(String::as_str).collect();
        let mut found_linear = HashSet::new();
        let mut list = vec![Compartment::new(NUCLEAR, nuclear, vec![false; nuclear_source.len()], nuclear_source)];
        for (name, seqs) in orgs {
            let circular = seqs
                .iter()
                .map(|(id, _, _)| {
                    let lin = linear.contains(id.as_str());
                    if lin {
                        found_linear.insert(id.clone());
                    }
                    !lin
                })
                .collect();
            let source = seqs.iter().map(|s| s.2).collect();
            let genome = Genome::from_seqs(seqs.iter().map(|(id, s, _)| (id.as_bytes(), s.as_slice())));
            list.push(Compartment::new(name, genome, circular, source));
        }
        if let Some(n) = linear.iter().find(|n| !found_linear.contains(**n)) {
            return Err(Error::Invalid(format!("--linear names {n}, which is not an organelle sequence")));
        }
        // the nucleus alone only where no organelle is needed (checked above)
        let mut c = if list.len() == 1 { Compartments { list, dropped: Vec::new() } } else { Compartments::new(list)? };
        c.dropped = dropped;
        Ok(c)
    }

    /// The nuclear compartment.
    pub fn nuclear(&self) -> &Compartment {
        &self.list[0]
    }

    /// The index of the compartment called `name`.
    pub fn find(&self, name: &str) -> Option<usize> {
        self.list.iter().position(|c| c.name == name)
    }

    /// The length of sequence `seq` of compartment `comp`.
    pub fn seq_len(&self, comp: usize, seq: usize) -> u64 {
        self.list[comp].genome.seq_len(seq)
    }

    /// The name of sequence `seq` of compartment `comp`.
    pub fn seq_name(&self, comp: usize, seq: usize) -> &str {
        self.list[comp].genome.name(seq)
    }
}

/// The order of compartments: nuclear, mito, plastid, then the rest by name.
fn rank(name: &str) -> (u8, &str) {
    match name {
        NUCLEAR => (0, ""),
        "mito" => (1, ""),
        "plastid" => (2, ""),
        other => (3, other),
    }
}

/// The compartment a name stands for: mitochondrial names give `mito`, plastid
/// names (chloroplast, apicoplast and the like) `plastid`, `nucleus` gives
/// `nuclear`; anything else is kept, lower case. A qualified name such as
/// `plastid:chloroplast` goes by its first part.
pub fn canonical(name: &str) -> String {
    let lower = name.trim().to_ascii_lowercase();
    let first = lower.split(':').next().unwrap_or("").trim();
    match first {
        "mitochondrion" | "mitochondria" | "mitochondrial" | "mitogenome" | "mito" | "mt" | "mtdna" | "kinetoplast" => {
            "mito".into()
        }
        "plastid" | "plastome" | "chloroplast" | "pltd" | "pt" | "cp" | "apicoplast" | "chromoplast" | "cyanelle"
        | "leucoplast" => "plastid".into(),
        "nucleus" | "nuclear" | "nuc" => NUCLEAR.into(),
        other => other.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' || c == '-' { c } else { '_' }).collect(),
    }
}

/// The organelle a FASTA header's description names, if any. INSDC releases
/// say `organelle: mitochondrion` or `organelle: plastid:chloroplast`; other
/// headers are read for the words mitochondrion, mitochondrial, mitogenome,
/// chloroplast, plastid or plastome.
///
/// ```
/// use mmom::compartment::organelle_of;
/// assert_eq!(organelle_of("Arabidopsis thaliana genome assembly, organelle: mitochondrion").as_deref(), Some("mito"));
/// assert_eq!(organelle_of("Acer genome assembly, organelle: plastid:chloroplast").as_deref(), Some("plastid"));
/// assert_eq!(organelle_of("Homo sapiens mitochondrion, complete genome").as_deref(), Some("mito"));
/// assert_eq!(organelle_of("Acer genome assembly, chromosome: 10"), None);
/// ```
pub fn organelle_of(desc: &str) -> Option<String> {
    let lower = desc.to_ascii_lowercase();
    if let Some(i) = lower.find("organelle:") {
        let rest = lower[i + "organelle:".len()..].trim_start();
        let word = rest.split([',', ';']).next().unwrap_or("").trim();
        let word = word.split_whitespace().next().unwrap_or("");
        return if word.is_empty() { None } else { Some(canonical(word)) };
    }
    let mut mito = false;
    let mut plastid = false;
    for w in lower.split(|c: char| !c.is_ascii_alphanumeric()) {
        match w {
            "mitochondrion" | "mitochondrial" | "mitogenome" => mito = true,
            "chloroplast" | "plastid" | "plastome" => plastid = true,
            _ => {}
        }
    }
    match (mito, plastid) {
        (true, false) => Some("mito".into()),
        (false, true) => Some("plastid".into()),
        _ => None,
    }
}

/// Parses `NAME=VALUE`, as the command's options give compartments.
pub fn name_value(s: &str) -> Result<(String, String)> {
    match s.split_once('=') {
        Some((n, v)) if !n.trim().is_empty() && !v.trim().is_empty() => Ok((n.trim().to_string(), v.trim().to_string())),
        _ => Err(Error::Invalid(format!("expected NAME=VALUE, got '{s}'"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn headers() {
        let cases = [
            ("Arabidopsis thaliana genome assembly, organelle: mitochondrion", Some("mito")),
            ("Daucus carota genome assembly, organelle: plastid:chloroplast", Some("plastid")),
            ("Plasmodium genome assembly, organelle: plastid:apicoplast", Some("plastid")),
            ("Trypanosoma genome assembly, organelle: kinetoplast", Some("mito")),
            ("Some alga, organelle: nucleomorph", Some("nucleomorph")),
            ("Homo sapiens mitochondrion, complete genome", Some("mito")),
            ("Zea mays chloroplast, complete genome", Some("plastid")),
            ("Acer pseudoplatanus genome assembly, chromosome: 10", None),
            ("Acer genome assembly, contig: HAP1_SCAFFOLD_65, whole genome shotgun sequence", None),
            ("", None),
        ];
        for (d, want) in cases {
            assert_eq!(organelle_of(d).as_deref(), want, "{d}");
        }
    }

    #[test]
    fn names() {
        assert_eq!(canonical("MT"), "mito");
        assert_eq!(canonical("Chloroplast"), "plastid");
        assert_eq!(canonical("nucleus"), NUCLEAR);
        assert_eq!(canonical("hydrogenosome"), "hydrogenosome");
        assert!(name_value("mito=mt.fa").is_ok());
        assert!(name_value("mito").is_err());
        assert!(name_value("=x").is_err());
    }
}
