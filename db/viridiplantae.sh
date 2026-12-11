#!/usr/bin/env bash
# The Viridiplantae gene-set directory for `mmom scan --db DIR`: OatkDB's mitochondrial and
# plastid sets (github.com/c-zhou/OatkDB) and a nuclear set (db/nuclear.sh): Rfam's rRNA models
# and the nuclear ATP synthase beta (a plant's alpha is the mitochondrion's atp1).
#
#   db/viridiplantae.sh DIR [OATKDB_DIR]
#
# Copies (not links) the sets, so DIR stands alone. Writes DIR/SOURCES.tsv.
set -euo pipefail
dir=${1:?usage: viridiplantae.sh DIR [OATKDB_DIR]}
oatk=${2:-/software/team301/OatkDB}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$dir"
mt=$(ls "$oatk"/viridiplantae_mito_v*.fam | sort | tail -1)
pt=$(ls "$oatk"/viridiplantae_pltd_v*.fam | sort | tail -1)
cp "$mt" "$dir/mito.hmm"
cp "$pt" "$dir/plastid.hmm"
"$here/nuclear.sh" "$dir/nuclear.hmm" viridiplantae "$(mktemp -d)" > /dev/null
{
    printf 'set\tmodels\tsource\n'
    printf 'mito\t%s\tOatkDB %s\n' "$(grep -c '^NAME' "$dir/mito.hmm")" "$(basename "$mt")"
    printf 'plastid\t%s\tOatkDB %s\n' "$(grep -c '^NAME' "$dir/plastid.hmm")" "$(basename "$pt")"
    printf 'nuclear\t%s\tRfam seeds and Ensembl Compara (nuclear.hmm.sources.tsv)\n' "$(grep -c '^NAME' "$dir/nuclear.hmm")"
} > "$dir/SOURCES.tsv"
cat "$dir/SOURCES.tsv"
