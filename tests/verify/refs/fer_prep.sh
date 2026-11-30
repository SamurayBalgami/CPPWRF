# SPDX-License-Identifier: GPL-3.0-or-later
# wrfref prep for the Ferrier-Aligo references (tests/verify/refs/fer_refs.txt), run in /w/wrf_runs: base_FER =
# run_P4_r8's tables and namelist (links) with WRF's ETAMPNEW_DATA.expanded_rain_DBL as ETAMPNEW_DATA.expanded_rain
# (fer_hires_init reads that name; the -r8 build needs the real*8 records, as WRF's Makefile links for -r8)
set -e
mkdir -p base_FER
for f in /w/data/wrf_runs/run_P4_r8/*; do
  case $(basename "$f") in wrfout*|wrfrst*|rsl.*|*.log|*.exe) ;; *) ln -s "$(readlink -f "$f")" base_FER/ ;; esac
done
cp /w/wrf/WRF-4.8.0-r8/run/ETAMPNEW_DATA.expanded_rain_DBL base_FER/ETAMPNEW_DATA.expanded_rain
ls -la base_FER | head -50
