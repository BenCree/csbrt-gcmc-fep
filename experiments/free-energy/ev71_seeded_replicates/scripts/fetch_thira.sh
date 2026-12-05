#!/usr/bin/env bash
# Stage the small records the frame selection and the cost table read, from thira.
#
# Moves files, computes nothing. Everything under /home/moshe is read-only input
# and nothing is written back. Per density-series run of every ligand: the
# production completion record (GCMC seed, ghost-free handoff, output sha256),
# the common-catalog site metrics (trajectory-mean occupancy per hydration site)
# and the per-frame site occupancy series. Also the completed campaign's bound
# frame selection report and manifests, and sacct records of the earlier FEP
# arrays. About 20 MB.
#
# Usage: fetch_thira.sh <raw-dir> <receipt.json>
# Fails soft per ligand: a ligand that will not transfer is reported in the
# receipt and becomes a quarantine row in the frame table.

set -u
set -o pipefail

RAW="${1:?raw directory}"
RECEIPT="${2:?receipt path}"
HOST=thira
SERIES=/home/moshe/cry/project_2/runs/ev71-density-series

# The earlier FEP arrays whose wall time prices this campaign. 5 ns protocol:
# moshe's fep-runs-rep1 (65970, 66026, 66049), rep2 (66104, 66117, 66126), rep3 (66135),
# identified from the job ids in each arm's _logs directory. 2.5 ns
# protocol: /work/ben/fep_ab gcmc_off arm, 78862, 78868, 78874, from arm.json.
JOBS_5NS="65970,66026,66049,66104,66117,66126,66135"
JOBS_25NS="78862,78868,78874"

mkdir -p "$RAW/density" "$RAW/old" "$RAW/sacct"
failed=()

ligands=$(ssh "$HOST" "ls -d $SERIES/x*/ | xargs -n1 basename") || ligands=""
for lig in $ligands; do
  mkdir -p "$RAW/density/$lig"
  if ! rsync -a --prune-empty-dirs \
      --include='rep*/' --include='rep*/production/' --include='rep*/common_site_analysis/' \
      --include='rep*/production/production.complete.json' \
      --include='rep*/common_site_analysis/*-site-metrics.csv' \
      --include='rep*/common_site_analysis/*-frame-site-series.npz' \
      --exclude='*' \
      "$HOST:$SERIES/$lig/" "$RAW/density/$lig/"; then
    echo "QUARANTINE ligand=$lig reason=rsync_failed" >&2
    failed+=("$lig")
  fi
done

rsync -a "$HOST:$SERIES/bound_frames/selection_report.csv" "$RAW/old/selection_report.csv" \
  || failed+=("selection_report")
for r in 1 2 3; do
  rsync -a "$HOST:/home/moshe/cry/project_2/runs/_fits/fep-runs-rep${r}_manifest.tsv" \
    "$RAW/old/fep-runs-rep${r}_manifest.tsv" || failed+=("manifest_rep$r")
done
rsync -a "$HOST:/home/moshe/cry/project_2/scripts/somd2_config.yaml" "$RAW/old/somd2_config.yaml" \
  || failed+=("config")
# The 52-edge manifest the S1 arrays were submitted with (the _fits manifests
# above omit x7317a_to_x7427a, index 48, which has no estimate in S1).
rsync -a "$HOST:/home/moshe/cry/project_2/fep_manifest.tsv" "$RAW/old/fep_manifest_52.tsv" \
  || failed+=("fep_manifest_52")
# The fep_ab manifest is a symlink to /work/ben/fep_ladder/manifest.tsv; copy the target.
rsync -aL "$HOST:/work/ben/fep_ab/manifest.tsv" "$RAW/old/fep_ab_manifest.tsv" \
  || failed+=("fep_ab_manifest")

for pair in "5ns:$JOBS_5NS" "2.5ns:$JOBS_25NS"; do
  label="${pair%%:*}"; jobs="${pair#*:}"
  ssh "$HOST" "sacct -j $jobs -X -P --format=JobID,State,Elapsed,ElapsedRaw,AllocTRES,NodeList" \
    > "$RAW/sacct/sacct_${label}.psv" || failed+=("sacct_$label")
done

{
  echo "{"
  echo "  \"host\": \"$HOST\","
  echo "  \"fetched_utc\": \"$(date -u +%Y-%m-%dT%H:%M:%SZ)\","
  echo "  \"fetched_by_host\": \"$(hostname)\","
  printf '  "failed": ['
  first=1
  for f in "${failed[@]:-}"; do
    [ -z "$f" ] && continue
    [ $first -eq 0 ] && printf ', '
    printf '"%s"' "$f"; first=0
  done
  echo "],"
  echo "  \"files\": {"
  (cd "$RAW" && find . -type f | sort | while read -r f; do
     echo "    \"${f#./}\": \"$(sha256sum "$f" | cut -d' ' -f1)\","
   done) | sed '$ s/,$//'
  echo "  }"
  echo "}"
} > "$RECEIPT"
echo "staged $(find "$RAW" -type f | wc -l) files; failed: ${failed[*]:-none}"
