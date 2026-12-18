%% Run_AcqSim_SDOCT_Closeout
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (batch layer written with Claude Code)
% Date of creation (DD/MM/YY): 29-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Experiment-matched simulations of the SD-OCT close-out plan (see
% AcqSim_Config_SDOCT_Closeout). One medium and one protocol per call, so
% each can run in its own fresh `matlab -batch` (run_sdoct_closeout.sh):
%   ACQSIM_MEDIUM = CYL10 | CYL06 | INC1006 | INC0610
%   ACQSIM_PROTOCOLS = MB | SBM | BM | MB,SBM   (BM = raster BM baseline, ACQSIM_SET=full)
% Runs whose results .mat already exists are skipped (resume).
% Results: Results/SDOCT_Closeout_30-11-2026/<Medium>/...
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; close all force;
batch_dir = string(fileparts(mfilename("fullpath")));
addpath(batch_dir);
cfg0 = AcqSim_Config_SDOCT_Closeout();
AcqSim_SetupPaths(cfg0);
set(groot, 'DefaultFigureVisible', 'off');

Media = string({cfg0.Media.Name});
if ~isempty(getenv('ACQSIM_MEDIUM')), Media = split(string(getenv('ACQSIM_MEDIUM')), ',').'; end
Protocols = ["MB" "SBM"];
if ~isempty(getenv('ACQSIM_PROTOCOLS')), Protocols = split(string(getenv('ACQSIM_PROTOCOLS')), ',').'; end

t_all = tic; Log = table();
for med = Media
    M = cfg0.Media(string({cfg0.Media.Name}) == med);
    for proto = Protocols
        Runs = cfg0.(proto).Runs;
        if getenv('ACQSIM_DISP') == "1", Runs = cfg0.(proto).RunsDisp; end
        if getenv('ACQSIM_SET') == "full"
            if proto == "BM", Runs = cfg0.BM.Runs;
            elseif M.Inc == "", Runs = cfg0.(proto).RunsFullCyl; else, Runs = cfg0.(proto).RunsFullInc; end
        end
        for T_us = unique(Runs(:,1), 'stable').'
            sp = cfg0.Speed([cfg0.Speed.T_us] == T_us);
            cfg = cfg0;
            cfg.c_ref = sp.(M.Bkg);
            cfg.MediumLabel = M.Label;
            cfg.results_path = cfg0.results_path + "/" + med;
            MC = struct('background_speed', cfg.c_ref, 'density', cfg.rho, ...
                'apply_smoothing', M.Inc ~= "", 'sigma_smooth_mm', cfg.SmoothSigma_mm * (M.Inc ~= ""), ...
                'inclusions', struct('type',{},'center_x_mm',{},'center_y_mm',{},'size_x_mm',{},'size_y_mm',{},'angle_deg',{},'speed',{}));
            if M.Inc ~= ""
                inc = cfg0.Ellipse; inc.speed = sp.(M.Inc); MC.inclusions = inc;
            end
            cfg.MediumConfig = MC;
            if ~isfolder(cfg.results_path), mkdir(cfg.results_path); end
            save(cfg.results_path + "/AcqSim_Config_used.mat", "cfg");
            sel = Runs(Runs(:,1) == T_us, 2);
            if getenv('ACQSIM_FORCE') ~= "1"   % ACQSIM_FORCE=1: redo existing runs (e.g. to regenerate figures/videos)
                sel = sel(~arrayfun(@(n) runDone(cfg, proto, T_us, n), sel));
            end
            if isempty(sel), fprintf('[%s %s] %d us: done, skipped\n', med, proto, T_us); continue; end
            t_w = tic;
            wproto = proto; if proto == "BM", wproto = "MB"; end   % raster BM uses the MB QH burst
            W = AcqSim_WaveProp(cfg, T_us*1e-6, wproto);
            fprintf('[%s %s] k-Wave %d us (c_bg %.2f) in %.1f min, OG far field %.2f m/s\n', ...
                med, proto, T_us, cfg.c_ref, toc(t_w)/60, W.OG.FarField_median);
            for n = sel.'
                try
                    if proto == "MB",     R = AcqSim_MB_SingleRun(cfg, W, n, "sdoct_closeout");
                    elseif proto == "BM", R = AcqSim_BM_SingleRun(cfg, W, n, "sdoct_closeout");
                    else,                 R = AcqSim_SBM_SingleRun(cfg, W, n, "sdoct_closeout"); end
                    ok = true; msg = string(R.Metadata.results_fullpath);
                catch ME
                    ok = false; msg = string(ME.message);
                    fprintf(2, '[%s %s] %d us / %d FAILED: %s\n', med, proto, T_us, n, getReport(ME, 'basic'));
                end
                Log = [Log; table(med, proto, T_us, n, cfg.c_ref, ok, msg, ...
                    'VariableNames', {'Medium','Protocol','Period_us','Pattern','c_bg','OK','File'})]; %#ok<AGROW>
                close all force;
            end
            clear W R;
        end
    end
end
if ~isempty(Log)
    writetable(Log, cfg0.results_path + "/RunLog_" + strjoin(Media, '_') + "_" + strjoin(Protocols, '_') + string(getenv('ACQSIM_SET')) + ".csv");
end
fprintf('\nFinished in %.1f min (%d runs, %d failed)\n', toc(t_all)/60, height(Log), sum(~Log.OK));

function tf = runDone(cfg, proto, T_us, n)
if proto == "MB"
    f = fullfile(cfg.results_path, "Multimeridian_MB", cfg.MediumLabel, "Quasi_Harmonic", ...
        sprintf("%d Meridians", n), sprintf("Quasi_Harmonic_Ideal_%dus", T_us), sprintf("MB%dMer_Traces_%dus.mat", n, T_us));
    tf = isfile(f);
elseif proto == "BM"
    tf = ~isempty(dir(fullfile(cfg.results_path, "Raster_BM", sprintf("%dx%d_Positions", n, n), ...
        sprintf("Quasi_Harmonic_Ideal_%dus", T_us), "Raster_BM_*_SimResults_*.mat")));
else
    g = cfg.SBM.Geometry([cfg.SBM.Geometry.T_us] == T_us);
    d = fullfile(cfg.results_path, "SBM", sprintf("%d_Ascans_%d_BScans_%d_TurnSamples", g.nAscans, n, g.nTurnSamples), ...
        sprintf("Harmonic_Ideal_%s_%dus", cfg.MediumLabel, T_us));
    tf = ~isempty(dir(fullfile(d, "AcqPhase_and_ST_*.png")));
end
end
