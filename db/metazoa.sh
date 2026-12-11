#!/usr/bin/env bash
# Metazoan gene-set directories for `mmom scan --db DIR`, one per phylum: a mitochondrial set
# built by OatkDB's pipeline (db/oatkdb_refseq) from NCBI RefSeq complete mitogenomes, and a
# nuclear set (db/nuclear.sh): Rfam's rRNA models and the nuclear ATP synthase alpha and beta,
# vertebrate models for Chordata and invertebrate ones for the rest. Phyla with fewer than 20 such genomes
# (2026-12) share `other`: Metazoa outside Arthropoda and Chordata.
#
#   db/metazoa.sh download WORK          on a node with network: GenBank records, nuclear sets
#   db/metazoa.sh build WORK SET         in a job: align and build WORK/SET/mito.fam
#   db/metazoa.sh install WORK OUT SET   where OUT is writable: OUT/SET/{mito,nuclear}.hmm, then
#                                        WORK/SET is removed
#   db/metazoa.sh sets                   the sets and their Entrez queries
#
# WORK must be on a file system the jobs can write (Lustre): the farm's compute nodes see
# /software read-only, so `install` into /software runs on a head or agentic node.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
filter='mitochondrion[Filter] AND refseq[Filter] AND complete genome[Title]'
sets="Chordata Arthropoda Mollusca Cnidaria Nematoda Platyhelminthes Annelida Echinodermata Porifera Nemertea other"
query() {
    case $1 in
        other) echo "(Metazoa[Organism] NOT Arthropoda[Organism] NOT Chordata[Organism]) AND $filter" ;;
        *) echo "$1[Organism] AND $filter" ;;
    esac
}
cmd=${1:?usage: metazoa.sh download WORK | build WORK SET | install WORK OUT SET | sets}
case $cmd in
sets)
    for s in $sets; do printf '%s\t%s\n' "$s" "$(query "$s")"; done
    ;;
download)
    work=${2:?WORK}
    mkdir -p "$work"
    "$here/nuclear_rrna.sh" "$work/rrna.hmm" "$work/rfam" > /dev/null
    for l in vertebrata invertebrata; do
        "$here/nuclear_atp.sh" "$work/atp_$l.hmm" "$work/atp" "$l" > /dev/null
        "$here/nuclear.sh" --join "$work/nuclear_$l.hmm" "$work/rrna.hmm" "$work/atp_$l.hmm" > /dev/null
    done
    for s in $sets; do
        [[ -f $work/$s/1.done ]] && continue
        "$here/oatkdb_refseq" --download-only -q "$(query "$s")" -T "$work/$s" -o "$work/$s/mito" \
            -j 1 -t 3 --log "$work/$s.log" "$s" mitochondrion
        echo "$s: $(wc -l < "$work/$s/rawGBFile.meta") records"
    done
    ;;
build)
    work=${2:?WORK}; s=${3:?SET}
    # one MAFFT per core; MAFFT's own temp files on node-local disk
    export TMPDIR=${TMPDIR_JOB:-/tmp}
    "$here/oatkdb_refseq" --resume -f -q "$(query "$s")" -T "$work/$s" -o "$work/$s/mito" \
        -j "${LSB_DJOB_NUMPROC:-4}" -t 1 --log "$work/$s.log" "$s" mitochondrion
    echo "$s: $(grep -c '^NAME' "$work/$s/mito.fam") models in $work/$s/mito.fam"
    ;;
install)
    work=${2:?WORK}; out=${3:?OUT}; s=${4:?SET}
    [[ -s $work/$s/mito.fam ]] || { echo "no $work/$s/mito.fam: build $s first" >&2; exit 1; }
    mkdir -p "$out/$s"
    cp "$work/$s/mito.fam" "$out/$s/mito.hmm"
    cp "$work/$s/DB.summary" "$out/$s/mito.hmm.genes.tsv"
    l=$([ "$s" = Chordata ] && echo vertebrata || echo invertebrata)
    cp "$work/nuclear_$l.hmm" "$out/$s/nuclear.hmm"
    cp "$work/nuclear_$l.hmm.sources.tsv" "$out/$s/nuclear.hmm.sources.tsv"
    {
        printf 'set\tmodels\tsource\n'
        printf 'mito\t%s\tOatkDB pipeline (mmom db/oatkdb_refseq), %s RefSeq records from NCBI on %s: %s\n' \
            "$(grep -c '^NAME' "$out/$s/mito.hmm")" "$(wc -l < "$work/$s/rawGBFile.meta")" \
            "$(date -r "$work/$s/rawGBFile.meta" +%F)" "$(query "$s")"
        printf 'nuclear\t%s\tRfam seeds and Ensembl Compara (nuclear.hmm.sources.tsv)\n' "$(grep -c '^NAME' "$out/$s/nuclear.hmm")"
    } > "$out/$s/SOURCES.tsv"
    rm -rf "${work:?}/$s"
    cat "$out/$s/SOURCES.tsv"
    ;;
*) echo "unknown command $cmd" >&2; exit 1 ;;
esac
