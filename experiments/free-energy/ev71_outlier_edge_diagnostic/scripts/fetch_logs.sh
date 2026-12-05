#!/usr/bin/env bash
# Stage the SOMD2 leg logs of the EV-A71 2A relative-FEP campaign from thira.
#
# This moves files and computes nothing. thira:/home/moshe/cry/project_2/runs is
# read-only input; nothing is written there. For each of the twelve replicate
# series, every `<edge>/bound/log.txt` and `<edge>/free/log.txt` is packed on
# thira into one gzip tar stream and written here as `<raw>/<series>.tar.gz`, so
# about 770 MB of text crosses as a few tens of MB and is kept byte for byte.
#
# Usage: fetch_logs.sh <raw-dir> <receipt.json>
#
# FAILS SOFT PER SERIES. A series that will not transfer leaves no archive and a
# line in the receipt's `failed_series`; the table rule records it as a
# quarantine row. One unreachable directory must not cost the other eleven.

set -u
set -o pipefail

RAW="${1:?raw directory}"
RECEIPT="${2:?receipt path}"

HOST="thira"
REMOTE="/home/moshe/cry/project_2/runs"

SERIES=(
  fep-runs-rep1 fep-runs-rep2 fep-runs-rep3
  rex-rep1 rex-rep2 rex-rep3
  rex2-rep1 rex2-rep2 rex2-rep3
  rex-lambda21-rep1 rex-lambda21-rep2 rex-lambda21-rep3
)

mkdir -p "$RAW"
failed=()

for s in "${SERIES[@]}"; do
  out="$RAW/$s.tar.gz"
  # `ls` on thira lists exactly the logs that exist, so a missing leg is
  # absent from the archive rather than an error that aborts the stream.
  if ! ssh -o BatchMode=yes "$HOST" \
      "cd $REMOTE && ls $s/*/bound/log.txt $s/*/free/log.txt 2>/dev/null | tar czf - -T -" \
      > "$out.part"; then
    echo "QUARANTINE series=$s reason=transfer_failed" >&2
    rm -f "$out.part"
    failed+=("$s")
    continue
  fi
  if ! tar tzf "$out.part" > /dev/null 2>&1; then
    echo "QUARANTINE series=$s reason=archive_unreadable" >&2
    rm -f "$out.part"
    failed+=("$s")
    continue
  fi
  mv "$out.part" "$out"
done

{
  printf '{\n'
  printf '  "host": "%s",\n' "$HOST"
  printf '  "remote_root": "%s",\n' "$REMOTE"
  printf '  "fetched_utc": "%s",\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf '  "local_host": "%s",\n' "$(hostname)"
  printf '  "failed_series": ['
  for i in "${!failed[@]}"; do
    [ "$i" -gt 0 ] && printf ', '
    printf '"%s"' "${failed[$i]}"
  done
  printf '],\n'
  printf '  "archives": {\n'
  first=1
  for s in "${SERIES[@]}"; do
    f="$RAW/$s.tar.gz"
    [ -f "$f" ] || continue
    h=$(sha256sum "$f" | cut -d' ' -f1)
    n=$(tar tzf "$f" | wc -l)
    b=$(stat -c %s "$f")
    [ "$first" -eq 0 ] && printf ',\n'
    printf '    "%s": {"sha256": "%s", "n_logs": %s, "bytes": %s}' "$s.tar.gz" "$h" "$n" "$b"
    first=0
  done
  printf '\n  }\n'
  printf '}\n'
} > "$RECEIPT"

echo "staged $(ls "$RAW"/*.tar.gz 2>/dev/null | wc -l) archives into $RAW"
if [ "${#failed[@]}" -gt 0 ]; then
  echo "WARNING: ${#failed[@]} series did not transfer: ${failed[*]}" >&2
fi
exit 0
