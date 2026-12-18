#!/bin/zsh
# Measured-speed inclusion media (30-11 settings), one fresh matlab -batch per run.
B="$(cd "$(dirname "$0")" && pwd)"; R="$B/../Results/SDOCT_Measured_30-11-2026"; mkdir -p "$R"
for m in INC1006M INC0610M; do for s in SetB SetA; do for t in 1000 660; do for p in SBM MB; do
  echo "START $m $s $p $t $(date '+%H:%M:%S')" | tee -a "$R/run_log.txt"
  ACQSIM_MEDIUM=$m ACQSIM_SETTING=$s ACQSIM_T=$t ACQSIM_PROTOCOLS=$p /Applications/MATLAB_R2026a.app/bin/matlab -batch "cd('$B'); Run_AcqSim_Raster_30_11_2026" > "$R/matlab_${m}_${s}_${p}_${t}us.log" 2>&1 < /dev/null
  echo "END $m $s $p $t rc=$? $(date '+%H:%M:%S')" | tee -a "$R/run_log.txt"
done; done; done; done
echo "ALL FINISHED $(date '+%H:%M:%S')" | tee -a "$R/run_log.txt"
