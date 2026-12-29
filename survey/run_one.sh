#!/usr/bin/env bash
# One genome of a survey manifest: `mmom scan` in node-local space, its output packed into one file.
#
#   run_one.sh MANIFEST OUT [ROW]     ROW: the data row (1 = the first after the header), default
#                                     $LSB_JOBINDEX
#
# Writes OUT/runs/GROUP/ID.tar.gz (ID/: mmom's tables, run.log and job.tsv), or on failure
# OUT/failed/ID.tar.gz and exits 1. A genome already in OUT/runs is skipped (FORCE=1 runs it
# again). Organelles from the organellar database are renamed into OUT/organelles/, where they
# stay: state.tsv names them for `mmom relative RUN` later. MMOM is the binary (default
# OUT/bin/mmom). Huge pages are turned off for mmom (farm22's THP stalls; bench/stage1/thp.sh).
set -euo pipefail
manifest=$1 out=$(cd "$2" && pwd) row=${3:-${LSB_JOBINDEX:?give ROW, or run as an array element}}
mmom=${MMOM:-$out/bin/mmom}
export TMPDIR=${TMPDIR_JOB:-/tmp}

declare -A f
IFS=$'\t' read -r -a head < "$manifest"
IFS=$'\t' read -r -a vals < <(sed -n "$((row + 1))p" "$manifest")
if [ "${#vals[@]}" -ne "${#head[@]}" ]; then
  echo "$manifest row $row: ${#vals[@]} fields against ${#head[@]} in the header" >&2
  exit 2
fi
for i in "${!head[@]}"; do f[${head[$i]}]=${vals[$i]}; done
id=${f[id]} group=${f[group]}
dest=$out/runs/$group/$id.tar.gz
if [ -s "$dest" ] && [ "${FORCE:-0}" != 1 ]; then
  echo "$id: already in $dest" >&2
  exit 0
fi
mkdir -p "$out/runs/$group" "$out/failed"
work=$(mktemp -d "$TMPDIR/mmom_$id.XXXXXX")
trap 'rm -rf "$work"' EXIT
o=$work/$id

args=(scan "${f[fasta]}" -o "$o" -t "${f[threads]}" --db "${f[gene_sets]}")
[ "${f[kmers]}" != - ] && args+=(--kmers "${f[kmers]}")
[ "${f[hap2]}" != - ] && args+=(--haplotype "${f[hap2]}")
if [ "${f[organelle_files]}" != - ]; then
  # the organellar database's contigs are named alike in both organelles (ctg000001c): put the
  # compartment first, as the manifest's linear column does
  mkdir -p "$out/organelles"
  IFS=';' read -r -a xs <<< "${f[organelle_files]}"
  for x in "${xs[@]}"; do
    comp=${x%%=*} fa=$out/organelles/$id.$comp.fa
    sed "s/^>/>${comp}_/" "${x#*=}" > "$fa.part" && mv "$fa.part" "$fa"
    args+=(--organelle "$comp=$fa")
  done
fi
if [ "${f[assign]}" != - ]; then
  IFS=';' read -r -a xs <<< "${f[assign]}"
  for x in "${xs[@]}"; do args+=(--assign "$x"); done
fi
[ "${f[linear]}" != - ] && args+=(--linear "${f[linear]}")
# mmom takes an assembly with a plastid for a plant's; a plant whose plastid is missing still has a
# plant's mitochondrion, which takes up nuclear DNA (copies line) and rearranges (no mosaic line)
[ "${f[kingdom]}" = Viridiplantae ] && [ "${f[plastid_from]}" = none ] && args+=(--copies-in mito --mosaic-in none)

nothp=(python3 -c "import ctypes,os,sys; assert ctypes.CDLL(None).prctl(41,1,0,0,0)==0; os.execv(sys.argv[1], sys.argv[1:])")
set +e
/usr/bin/time -f '%e\t%M\t%U\t%S' -o "$work/time" "${nothp[@]}" "$mmom" "${args[@]}" 2> "$work/run.log"
rc=$?
set -e
mkdir -p "$o"
mv "$work/run.log" "$o/run.log"
{
  printf 'id\texit\twall_s\tmaxrss_kb\tuser_s\tsys_s\thost\tdate\tmmom\n'
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$rc" "$(tail -1 "$work/time")" "$(hostname)" "$(date -Is)" "$("$mmom" --version)"
} > "$o/job.tsv"
if [ "$rc" -eq 0 ]; then
  tar -czf "$dest.part" -C "$work" "$id" && mv "$dest.part" "$dest"
  rm -f "$out/failed/$id.tar.gz"
else
  tar -czf "$out/failed/$id.tar.gz" -C "$work" "$id"
  tail -5 "$o/run.log" >&2
  exit 1
fi
