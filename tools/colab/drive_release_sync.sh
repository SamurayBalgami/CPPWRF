#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Bring the Drive mirror of the cppwrf-data release (cppwrf-drive:cppwrf-data, see tools/colab/drive_data.py) up to
# date: run `drive_data.py sync` on a cloud machine, so the data go GitHub -> machine -> Drive and never through the
# workstation's disk or home link (GCP: ingress free, egress to Google Drive free).
#
#   tools/colab/drive_release_sync.sh [--check] [--par N] [--only TAR,...] [--box CMD] [--scp CMD] [--out DIR]
#
#   --check  only list what a sync would verify or copy (runs here: Drive metadata and the release's lists only)
#   --par    files at a time (default 3: rclone's shared client ID hits Drive's per-minute quota at 5)
#   --only   these release tars (and their NAME.links) instead of all
#   --box    the ssh-like command that runs a shell command on the machine (default ~/bin/cppbox, the shared GCP
#            spot box); --scp the matching copy command with a "box:" destination prefix (default ~/bin/cppbox-scp,
#            "cppbox:")
#   --out    local log directory (default ${CPPWRF_SCRATCH:-~/cppwrf_scratch}/colab/drive_release_sync_<date>)
#
# The machine gets only the rclone section of cppwrf-drive (scope drive.file), in ~/cppwrf_drive_sync (mode 700),
# deleted at the end together with the script. A spot preemption stops the sync; run the tool again: files already
# on Drive and in MANIFEST.tsv are skipped. Exit 0 when every release file is on Drive, checked against SHA256SUMS.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BOX=$HOME/bin/cppbox SCP=$HOME/bin/cppbox-scp HOST=cppbox PAR=3 ONLY= OUT= CHECK=
while [ $# -gt 0 ]; do
  case $1 in
    --check) CHECK=1; shift ;; --par) PAR=$2; shift 2 ;; --only) ONLY=$2; shift 2 ;;
    --box) BOX=$2; shift 2 ;; --scp) SCP=$2; shift 2 ;; --host) HOST=$2; shift 2 ;; --out) OUT=$2; shift 2 ;;
    *) sed -n '3,20p' "$0"; exit 2 ;;
  esac
done
rclone listremotes | grep -x "cppwrf-drive:" > /dev/null || { echo "no rclone remote cppwrf-drive (tools/colab/drive_sync.sh)"; exit 1; }
if [ -n "$CHECK" ]; then exec python3 "$REPO/tools/colab/drive_data.py" check ${ONLY:+--only "$ONLY"}; fi
OUT=${OUT:-${CPPWRF_SCRATCH:-$HOME/cppwrf_scratch}/colab/drive_release_sync_$(date +%Y%m%d_%H%M%S)}
mkdir -p "$OUT"
D=cppwrf_drive_sync
cleanup() {
  rm -f "$OUT/rclone.conf"
  timeout 300 $BOX "rm -rf ~/$D/rclone.conf ~/$D/drive_data.py" > /dev/null 2>&1 ||
    echo "[drive_release_sync] WARNING: could not remove ~/$D/rclone.conf on the box"
}
trap cleanup EXIT
timeout 600 $BOX "command -v rclone > /dev/null || { sudo apt-get -qq update && sudo DEBIAN_FRONTEND=noninteractive apt-get -qq install -y rclone > /dev/null; }; rclone version | head -1; umask 077; mkdir -p ~/$D; chmod 700 ~/$D; ! { [ -f ~/$D/sync.pid ] && kill -0 \$(cat ~/$D/sync.pid) 2> /dev/null; } || { echo ALREADY_RUNNING; exit 3; }"
(umask 077; rclone config show cppwrf-drive > "$OUT/rclone.conf")
timeout 300 $SCP "$OUT/rclone.conf" "$REPO/tools/colab/drive_data.py" "$HOST:$D/" > /dev/null
rm -f "$OUT/rclone.conf"
timeout 120 $BOX "chmod 600 ~/$D/rclone.conf; cd ~/$D || exit 1; nohup python3 -u drive_data.py sync --conf ~/$D/rclone.conf --par $PAR ${ONLY:+--only $ONLY} < /dev/null > sync.log 2>&1 & echo \$! > sync.pid; echo started"
seen=0
while :; do
  sleep "${CPPWRF_SYNC_POLL_S:-120}"
  st=$(timeout 180 $BOX "cat ~/$D/sync.log; kill -0 \$(cat ~/$D/sync.pid) 2> /dev/null && echo SYNC-RUNNING || echo SYNC-ENDED" 2>/dev/null || echo SYNC-UNREACHABLE)
  printf '%s\n' "$st" | grep '^\[drive_data\]' | tail -n +$((seen + 1)) | tee -a "$OUT/sync.log" || true
  seen=$(grep -c '^\[drive_data\]' "$OUT/sync.log" 2>/dev/null || true)
  case $st in *SYNC-ENDED*) break ;; esac
done
grep -q "all [0-9]* files on Drive and checked" "$OUT/sync.log"
