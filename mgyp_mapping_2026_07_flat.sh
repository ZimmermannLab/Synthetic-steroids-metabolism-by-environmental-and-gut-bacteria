#!/usr/bin/env bash
# MGYP -> biomes + FASTA from MGnify Proteins release 2026_07, flat files only (curl, gunzip, awk).
# Run from the directory containing the *_IDs.txt files:
#   bash mgyp_mapping_2026_07_flat.sh 2>&1 | tee mgyp_mapping_2026_07.log
#
# Release layout (from 2026_07/md5sum.txt):
#   mgy_biomes.tsv.gz                       biome observations per protein
#   mgy_proteins_1..48.fasta.gz             all non-redundant protein sequences
#
# - each remote file is streamed once for all ID sets
# - IDs matched exactly; works whether the files use "MGYP000000000001" or integer IDs ("1")
# - FASTA chunks run in parallel (JOBS, default 4) and are resumable: re-running the
#   script skips chunks that already finished

set -euo pipefail

BASE="${BASE:-https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07}"
SETS=(A0A086P4J8 A0A086PC51 B0NC66)
NCHUNKS="${NCHUNKS:-48}"
JOBS="${JOBS:-8}"
TMP="tmp_mgnify_2026_07"
export BASE TMP
mkdir -p "$TMP"

# ---- 1. lookup table: key(integer, no leading zeros) <tab> MGYP <tab> set --
for s in "${SETS[@]}"; do
  tr -d '\r' < "${s}_IDs.txt" |
    awk -v s="$s" 'NF && $1 ~ /^MGYP[0-9]+$/ {k=substr($1,5); sub(/^0+/,"",k); if(k=="") k="0"; print k"\t"$1"\t"s}'
done | sort -u > "$TMP/ids.tsv"
for s in "${SETS[@]}"; do
  echo "$s: $(awk -F'\t' -v s="$s" '$3==s' "$TMP/ids.tsv" | wc -l) unique IDs"
done

# ---- 2. peek at file formats (logged for reference) -------------------------
echo "--- first lines of mgy_biomes.tsv.gz"
(curl -fsS "$BASE/mgy_biomes.tsv.gz" 2>/dev/null | gunzip -c 2>/dev/null | head -n 3) || true
echo "--- first header of mgy_proteins_1.fasta.gz"
(curl -fsS "$BASE/mgy_proteins_1.fasta.gz" 2>/dev/null | gunzip -c 2>/dev/null | head -n 1) || true
echo "---"

# shared awk code: load IDs, normalise an ID token to the key
AWK_LOAD='BEGIN{FS="\t"}
  FNR==NR{acc[$1]=$2; sets[$1]=sets[$1] (sets[$1]?" ":"") $3; next}
  function key(t){ sub(/^>/,"",t); sub(/^MGYP/,"",t); sub(/^0+/,"",t); return (t==""?"0":t) }'
export AWK_LOAD

# ---- 3. biomes (runs in the background, in parallel with the FASTA chunks) ----
do_biomes() {
if [[ ! -f "$TMP/biomes.done" ]]; then
  echo "$(date '+%F %T') streaming mgy_biomes.tsv.gz"
  for s in "${SETS[@]}"; do : > "$TMP/${s}_biomes.body"; done
  curl -fsS --retry 5 --retry-delay 30 "$BASE/mgy_biomes.tsv.gz" | gunzip -c |
    awk "$AWK_LOAD"'
      FNR==1 && $1 !~ /^(MGYP)?[0-9]+$/ { hdr=$0; sub(/^[^\t]*\t?/,"",hdr); print hdr > "'"$TMP"'/biomes.header"; next }
      { k=key($1) }
      (k in sets){ rest=$0; sub(/^[^\t]*\t?/,"",rest)
                   n=split(sets[k],a," "); for(i=1;i<=n;i++) print acc[k]"\t"rest >> ("'"$TMP"'/" a[i] "_biomes.body") }
    ' "$TMP/ids.tsv" -
  touch "$TMP/biomes.done"; echo "$(date '+%F %T') done  mgy_biomes.tsv.gz"
fi
}
do_biomes &
BIOMES_PID=$!

# ---- 4. FASTA chunks (parallel, resumable) -----------------------------------
do_chunk() {
  local i=$1 f="mgy_proteins_${1}.fasta.gz"
  [[ -f "$TMP/chunk_${i}.done" ]] && { echo "skip $f (done)"; return 0; }
  echo "$(date '+%F %T') start $f"
  rm -f "$TMP"/*."chunk${i}".fa
  set -o pipefail
  if curl -fsS --retry 5 --retry-delay 30 "$BASE/$f" | gunzip -c |
     awk "$AWK_LOAD"'
       /^>/{ split($0,h,/[ \t]/); k=key(h[1]); keep=(k in sets)
             if(keep){ n=split(sets[k],a," "); rest=substr($0,length(h[1])+1); line=">" acc[k] rest } }
       keep{ out=(/^>/ ? line : $0); for(j=1;j<=n;j++) print out >> ("'"$TMP"'/" a[j] ".chunk'"$i"'.fa") }
     ' "$TMP/ids.tsv" -
  then touch "$TMP/chunk_${i}.done"; echo "$(date '+%F %T') done  $f"
  else echo "$(date '+%F %T') FAILED $f (re-run the script to retry)" >&2; return 1
  fi
}
export -f do_chunk

seq 1 "$NCHUNKS" | xargs -P "$JOBS" -I{} bash -c 'do_chunk {}' || true
wait "$BIOMES_PID" || echo "WARNING: biome download failed (re-run to retry)" >&2

# ---- 5. assemble outputs + summary -------------------------------------------
missing_chunks=$(for i in $(seq 1 "$NCHUNKS"); do [[ -f "$TMP/chunk_${i}.done" ]] || echo "$i"; done | paste -sd' ' -)

: > run_info.txt
echo "release: $BASE" >> run_info.txt
echo "finished: $(date '+%F %T')" >> run_info.txt
[[ -n "$missing_chunks" ]] && echo "WARNING: FASTA chunks not completed: $missing_chunks (re-run to retry)" >> run_info.txt

for s in "${SETS[@]}"; do
  # biomes
  { if [[ -s "$TMP/biomes.header" ]]; then printf 'MGYP\t%s\n' "$(cat "$TMP/biomes.header")"; fi
    sort -t$'\t' -k1,1 -k2 "$TMP/${s}_biomes.body"; } > "${s}_biomes.tsv"
  # fasta
  cat /dev/null $(ls "$TMP/${s}".chunk*.fa 2>/dev/null) > "${s}_fasta.fa"
  # missing IDs
  awk -F'\t' -v s="$s" '$3==s{print $2}' "$TMP/ids.tsv" | sort -u > "$TMP/${s}.want"
  grep '^>' "${s}_fasta.fa" | sed 's/^>//; s/[ \t].*//' | sort -u > "$TMP/${s}.fa_ids" || true
  cut -f1 "$TMP/${s}_biomes.body" | sort -u > "$TMP/${s}.bi_ids"
  comm -23 "$TMP/${s}.want" "$TMP/${s}.fa_ids" > "${s}_missing_fasta.txt"
  comm -23 "$TMP/${s}.want" "$TMP/${s}.bi_ids" > "${s}_missing_biomes.txt"
  printf '%s\twanted %s\twith_fasta %s\twith_biomes %s\n' "$s" \
    "$(wc -l < "$TMP/${s}.want")" "$(wc -l < "$TMP/${s}.fa_ids")" "$(wc -l < "$TMP/${s}.bi_ids")" >> run_info.txt
done
cat run_info.txt
