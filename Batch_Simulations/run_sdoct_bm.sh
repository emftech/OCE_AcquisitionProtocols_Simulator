#!/bin/zsh
# Raster BM baseline (50 x 50 at 1515 Hz) for the four media: one fresh matlab -batch per medium.
B="$(cd "$(dirname "$0")" && pwd)"; R="$B/../Results/SDOCT_Closeout_30-11-2026"
if (( $# )); then MEDIA=("$@"); else MEDIA=(CYL10 CYL06 INC1006 INC0610); fi
for med in $MEDIA; do
  echo "START $med BM $(date '+%H:%M:%S')" >> "$R/run_log.txt"
  ACQSIM_FORCE=${ACQSIM_FORCE:-0} ACQSIM_SET=full ACQSIM_MEDIUM=$med ACQSIM_PROTOCOLS=BM /Applications/MATLAB_R2026a.app/bin/matlab -batch "cd('$B'); Run_AcqSim_SDOCT_Closeout" >> "$R/matlab_${med}_BM.log" 2>&1
  echo "END $med BM rc=$? $(date '+%H:%M:%S')" >> "$R/run_log.txt"
done
echo "BM FINISHED $(date '+%H:%M:%S')" >> "$R/run_log.txt"
