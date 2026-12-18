#!/bin/zsh
# 30-11-2026: regenerate every figure and video in the thesis orientation (y down, AcqSim_DisplayYDir).
# Summary + report first, then every run again (deterministic, same numbers; the k-Wave fields are not
# stored, so the videos need the wave step), then raster BM, analysis, report and deck.
B="$(cd "$(dirname "$0")" && pwd)"; R="$B/../Results/SDOCT_Closeout_30-11-2026"; M=/Applications/MATLAB_R2026a.app/bin/matlab
echo "REDISPLAY START $(date '+%H:%M:%S')" >> "$R/run_log.txt"
$M -batch "cd('$B'); Analyze_SDOCT_Closeout" >> "$R/matlab_redisplay_analyze1.log" 2>&1
$M -batch "cd('$B'); Build_Report_SDOCT_Closeout" >> "$R/matlab_redisplay_report1.log" 2>&1
echo "REDISPLAY summary+report done $(date '+%H:%M:%S')" >> "$R/run_log.txt"
cp "$R/Summary/SDOCT_Closeout_Sim_Metrics.mat" "$R/Summary/SDOCT_Closeout_Sim_Metrics_before_redisplay.mat"
ACQSIM_FORCE=1 "$B/run_sdoct_full.sh"
ACQSIM_FORCE=1 "$B/run_sdoct_bm.sh"
$M -batch "cd('$B'); Analyze_SDOCT_Closeout" >> "$R/matlab_redisplay_analyze2.log" 2>&1
$M -batch "cd('$B'); Build_Report_SDOCT_Closeout" >> "$R/matlab_redisplay_report2.log" 2>&1
$M -batch "cd('$B'); Build_Deck_SDOCT_Closeout" >> "$R/matlab_redisplay_deck.log" 2>&1
echo "REDISPLAY FINISHED $(date '+%H:%M:%S')" >> "$R/run_log.txt"
