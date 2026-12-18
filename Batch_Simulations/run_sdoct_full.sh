#!/bin/zsh
# Full plan coverage (ACQSIM_SET=full): one fresh matlab -batch per medium and protocol.
# Runs whose results already exist are skipped.
B="$(cd "$(dirname "$0")" && pwd)"; R="$B/../Results/SDOCT_Closeout_30-11-2026"
if (( $# )); then MEDIA=("$@"); else MEDIA=(CYL10 CYL06 INC1006 INC0610); fi
for med in $MEDIA; do for p in MB SBM; do
  echo "START $med $p (full) $(date '+%H:%M:%S')" >> "$R/run_log.txt"
  ACQSIM_FORCE=${ACQSIM_FORCE:-0} ACQSIM_SET=full ACQSIM_MEDIUM=$med ACQSIM_PROTOCOLS=$p /Applications/MATLAB_R2026a.app/bin/matlab -batch "cd('$B'); Run_AcqSim_SDOCT_Closeout" >> "$R/matlab_${med}_${p}_full.log" 2>&1
  echo "END $med $p (full) rc=$? $(date '+%H:%M:%S')" >> "$R/run_log.txt"
done; done
echo "FULL FINISHED $(date '+%H:%M:%S')" >> "$R/run_log.txt"
