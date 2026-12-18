#!/bin/zsh
# One fresh matlab -batch per medium and protocol (long MATLAB jobs started
# by Claude died silently in the past). Usage: run_sdoct_closeout.sh [media...]
B="$(cd "$(dirname "$0")" && pwd)"
R="$B/../Results/SDOCT_Closeout_30-11-2026"; mkdir -p "$R"
MATLAB=/Applications/MATLAB_R2026a.app/bin/matlab
MEDIA=(${@:-CYL10 CYL06 INC1006 INC0610})
for med in $MEDIA; do for p in MB SBM; do
  echo "START $med $p $(date '+%H:%M:%S')" >> "$R/run_log.txt"
  ACQSIM_MEDIUM=$med ACQSIM_PROTOCOLS=$p "$MATLAB" -batch "cd('$B'); Run_AcqSim_SDOCT_Closeout" >> "$R/matlab_${med}_${p}.log" 2>&1
  echo "END $med $p rc=$? $(date '+%H:%M:%S')" >> "$R/run_log.txt"
done; done
echo "ALL FINISHED $(date '+%H:%M:%S')" >> "$R/run_log.txt"
