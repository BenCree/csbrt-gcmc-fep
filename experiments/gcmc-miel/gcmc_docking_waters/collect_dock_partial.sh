#!/usr/bin/env bash
# Bring one docking batch back from the cluster and accept it only on its content.
#
#   collect_dock_partial.sh HOST REMOTE_DOCK REMOTE_DATA MANIFEST_SUBDIR OUTDIR PY CHECK LOCAL_WATERED
#
# Three things are brought back or compared, and each can fail:
#
#   1. The chunk CSVs and poses, from REMOTE_DOCK into OUTDIR/<arm>/.
#   2. The manifests the array actually READ, from REMOTE_DATA/MANIFEST_SUBDIR
#      into OUTDIR/manifests/. These, not the local copies, define the batch:
#      a local manifest can be regenerated after docking and describe a
#      different cell set from the one that was run.
#   3. The md5 of every watered receptor those manifests name, on the cluster
#      and here. The water reports that the analysis joins describe the LOCAL
#      files, so a single byte of difference would attach one receptor's water
#      diagnostics to another receptor's docking. Any mismatch stops the batch.
#
# Then `check_dock_arm.py` reads each arm's rows against its manifest: every
# cell has a rank-1 row, failures under 2%, no absurd RMSD (ERRORS #285: a task
# can exit 0 with every row failed, so file counts decide nothing).
#
# Deliberately no `set -e` around the per-arm checks: every arm is checked and
# reported before the exit status is decided.
set -uo pipefail
host=$1; remote_dock=$2; remote_data=$3; mdir=$4; out=$5; py=$6; check=$7; local_watered=$8
arms="gcmc_self gcmc_perm gcmc_oracle"

mkdir -p "$out/manifests"
echo "== rsync docking rows and poses from $host:$remote_dock"
rsync -a --info=stats1 "$host:$remote_dock/" "$out/" || exit 1
echo "== rsync the manifests the array read from $host:$remote_data/$mdir"
rsync -a "$host:$remote_data/$mdir/" "$out/manifests/" || exit 1
for arm in $arms; do
    echo "  $arm: $(ls "$out/$arm"/*.csv 2>/dev/null | wc -l) chunk files, " \
         "$(ls "$out/$arm/poses" 2>/dev/null | wc -l) pose files, " \
         "$(($(wc -l < "$out/manifests/$arm.csv") - 1)) manifest cells"
done

echo "== md5 of every watered receptor the manifests name, cluster against local"
: > "$out/watered_list.txt"
for arm in $arms; do
    # column 8 is `cell` in the fixed eight-column manifest (dock_manifests.py)
    [ "$(head -1 "$out/manifests/$arm.csv" | cut -d, -f8)" = "cell" ] \
        || { echo "  $arm: column 8 is not 'cell'"; exit 1; }
    awk -F, -v a="$arm" 'NR>1 {print a "/" $8 ".pdb"}' "$out/manifests/$arm.csv" \
        >> "$out/watered_list.txt"
done
ssh "$host" "cd $remote_data/watered && xargs md5sum" \
    < "$out/watered_list.txt" > "$out/watered_md5_cluster.txt" || exit 1
(cd "$local_watered" && xargs md5sum) \
    < "$out/watered_list.txt" > "$out/watered_md5_local.txt" || exit 1
n_files=$(wc -l < "$out/watered_list.txt")
n_diff=$(diff "$out/watered_md5_cluster.txt" "$out/watered_md5_local.txt" | grep -c '^<')
echo "  $n_files files compared, $n_diff differ"
[ "$n_diff" -eq 0 ] || { echo "FAIL: watered receptors differ between cluster and local"; exit 1; }

echo "== acceptance, read from each arm's rows"
status=0
for arm in $arms; do
    "$py" "$check" --arm "$arm" --outdir "$out/$arm" \
        --manifest "$out/manifests/$arm.csv" || status=1
done
exit $status
