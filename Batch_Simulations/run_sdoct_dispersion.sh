#!/bin/zsh
B="$(cd "$(dirname "$0")" && pwd)"; R="$B/../Results/SDOCT_Closeout_30-11-2026"
for med in CYL10 CYL06; do for p in MB SBM; do
  echo "START $med $p (disp) $(date '+%H:%M:%S')" >> "$R/run_log.txt"
  ACQSIM_DISP=1 ACQSIM_MEDIUM=$med ACQSIM_PROTOCOLS=$p /Applications/MATLAB_R2026a.app/bin/matlab -batch "cd('$B'); Run_AcqSim_SDOCT_Closeout" >> "$R/matlab_${med}_${p}_disp.log" 2>&1
  echo "END $med $p (disp) rc=$? $(date '+%H:%M:%S')" >> "$R/run_log.txt"
done; done
echo "DISP FINISHED $(date '+%H:%M:%S')" >> "$R/run_log.txt"
