#!/usr/bin/env bash
# Stage the small run RECORDS of the EV-A71 2A relative-FEP campaign from thira.
#
# This moves files and computes nothing. The run data lives on
# thira:/home/moshe/cry/project_2/runs and is read-only input: the document this
# experiment reproduces was written from it on 2026-09-04 and nothing is written
# back. Only JSON and CSV records come across, never a trajectory or an energy
# parquet, so the staged tree is a few tens of MB against 2.3 GB of run output.
#
# Usage: fetch_thira.sh <raw-dir> <receipt.json>
#
# FAILS SOFT PER ARM. An arm that will not transfer leaves its directory absent,
# which the table rule records as a quarantine row with a reason. One
# unreachable directory must not cost the other twelve.

set -u
set -o pipefail

RAW="${1:?raw directory}"
RECEIPT="${2:?receipt path}"

HOST="thira"
REMOTE="/home/moshe/cry/project_2"

# The twelve candidate FEP arms, plus the no-GCMC smoke item the document names.
ARMS=(
  fep-runs-rep1 fep-runs-rep2 fep-runs-rep3
  rex-rep1 rex-rep2 rex-rep3
  rex2-rep1 rex2-rep2 rex2-rep3
  rex-lambda21-rep1 rex-lambda21-rep2 rex-lambda21-rep3
  _nogcmc_smoke
)

mkdir -p "$RAW"

failed=()

# Per-arm records: the preparation record (bound starting coordinates and their
# sha256), the two per-leg completion records (the GCMC signature, the stream
# sha256 and the output sha256 map), the per-edge analysis (the raw ddG), each
# leg's own written config (which is where a recorded RNG seed WOULD be, and
# there is none: no `seed` line in any leg's config.yaml, in
# scripts/somd2_config.yaml, or in run_fep_leg.py's arguments) and the network
# fit tables.
for arm in "${ARMS[@]}"; do
  mkdir -p "$RAW/runs/$arm"
  if ! rsync -a --prune-empty-dirs \
      --include='*/' \
      --include='fep_preparation.complete.json' \
      --include='fep_leg.complete.json' \
      --include='analysis.json' \
      --include='config.yaml' \
      --include='fep_network_edges.csv' \
      --include='fep_network_analysis.json' \
      --exclude='*' \
      "$HOST:$REMOTE/runs/$arm/" "$RAW/runs/$arm/"; then
    echo "QUARANTINE arm=$arm reason=rsync_failed" >&2
    failed+=("$arm")
  fi
done

# The three manifests the document names. Weak evidence for what the runs
# consumed (dated the same minute as the network fits), staged so that the
# claim about them can be stated rather than assumed.
mkdir -p "$RAW/runs/_fits"
if ! rsync -a \
    "$HOST:$REMOTE/runs/_fits/fep-runs-rep1_manifest.tsv" \
    "$HOST:$REMOTE/runs/_fits/fep-runs-rep2_manifest.tsv" \
    "$HOST:$REMOTE/runs/_fits/fep-runs-rep3_manifest.tsv" \
    "$RAW/runs/_fits/"; then
  echo "QUARANTINE arm=_fits reason=rsync_failed" >&2
  failed+=("_fits")
fi

# The receipt: host, time, counts and a sha256 manifest of every staged file,
# as `fair_sharing` requires of a published artifact.
{
  printf '{\n'
  printf '  "host": "%s",\n' "$HOST"
  printf '  "remote_root": "%s",\n' "$REMOTE"
  printf '  "fetched_utc": "%s",\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf '  "local_host": "%s",\n' "$(hostname)"
  printf '  "n_files": %s,\n' "$(find "$RAW" -type f | wc -l)"
  printf '  "bytes": %s,\n' "$(du -sb "$RAW" | cut -f1)"
  printf '  "failed_arms": ['
  for i in "${!failed[@]}"; do
    [ "$i" -gt 0 ] && printf ', '
    printf '"%s"' "${failed[$i]}"
  done
  printf '],\n'
  printf '  "sha256": {\n'
  first=1
  while IFS= read -r f; do
    h=$(sha256sum "$f" | cut -d' ' -f1)
    rel=${f#"$RAW"/}
    [ "$first" -eq 0 ] && printf ',\n'
    printf '    "%s": "%s"' "$rel" "$h"
    first=0
  done < <(find "$RAW" -type f | sort)
  printf '\n  }\n'
  printf '}\n'
} > "$RECEIPT"

echo "staged $(find "$RAW" -type f | wc -l) files into $RAW"
echo "receipt $RECEIPT"
if [ "${#failed[@]}" -gt 0 ]; then
  echo "WARNING: ${#failed[@]} directory/directories did not transfer: ${failed[*]}" >&2
fi
exit 0
