#!/bin/zsh
B="$(cd "$(dirname "$0")" && pwd)"; R="$B/../Results/SDOCT_Closeout_30-11-2026"
for med in CYL10 CYL06 INC1006 INC0610; do
  echo "START $med SBM(fix) $(date '+%H:%M:%S')" >> "$R/run_log.txt"
  ACQSIM_MEDIUM=$med ACQSIM_PROTOCOLS=SBM /Applications/MATLAB_R2026a.app/bin/matlab -batch "cd('$B'); Run_AcqSim_SDOCT_Closeout" >> "$R/matlab_${med}_SBM_fix.log" 2>&1
  echo "END $med SBM(fix) rc=$? $(date '+%H:%M:%S')" >> "$R/run_log.txt"
done
echo "SBM FIX FINISHED $(date '+%H:%M:%S')" >> "$R/run_log.txt"
