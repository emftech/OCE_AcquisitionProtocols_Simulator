%% Run_AcqSim_StiffInclusion_17_12_2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation (DD/MM/YY): 17-12-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stiff inclusion in a soft background (INC0610: 6 % gelatin + 10 % ellipse)
% with the acquisition settings of the two inclusion sessions of 30-11-2026,
% read from the file headers and SBM sidecars:
%   SetA (as IN06en10): MB 16 mer, 3 cycles; SBM N_B 21, N_F 50 / 44
%   SetB (as IE06en10): MB 24 mer, 5 / 6 cycles; SBM N_B 31, N_F 100 / 66
%   Both: M 600 + sync 50, 100 positions per meridian, raster MB 50 x 50,
%   N_P 4, N_A 350 / 346, N_turn 50, Ts 20 us, at 1000 / 1515 Hz.
% One run per call:
%   ACQSIM_SETTING = SetA | SetB,  ACQSIM_T = 1000 | 660 [us],
%   ACQSIM_PROTOCOLS = MB (also runs the raster MB on the same wave) | SBM
% Results: Results/SDOCT_StiffInclusion_17-12-2026/<Set>/INC0610/...
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; close all force; addpath(string(fileparts(mfilename("fullpath"))));
cfg = AcqSim_Config_SDOCT_Closeout(); AcqSim_SetupPaths(cfg); set(groot, 'DefaultFigureVisible', 'off');
setting = string(getenv('ACQSIM_SETTING')); T_us = str2double(getenv('ACQSIM_T')); proto = string(getenv('ACQSIM_PROTOCOLS'));
S = struct('SetA', struct('mer', 16, 'cyc', [3 3], 'NB', 21, 'NF', [50 44]), 'SetB', struct('mer', 24, 'cyc', [5 6], 'NB', 31, 'NF', [100 66]));
s = S.(setting); it = find([1000 660] == T_us); NA = [350 346];
cfg.results_path = cfg.root_path + "/Results/SDOCT_StiffInclusion_17-12-2026/" + setting + "/INC0610";
cfg.MB.M_repetitions = 600; cfg.MB.N_pulses = s.cyc(it);
cfg.SBM.Geometry = struct('T_us', T_us, 'nAscans', NA(it), 'nTurnSamples', 50, 'nFrames', s.NF(it));
sp = cfg.Speed([cfg.Speed.T_us] == T_us); cfg.c_ref = sp.G06; cfg.MediumLabel = "Non_Cylindrical";
inc = cfg.Ellipse; inc.speed = sp.G10;
cfg.MediumConfig = struct('background_speed', cfg.c_ref, 'density', cfg.rho, 'apply_smoothing', true, 'sigma_smooth_mm', cfg.SmoothSigma_mm, 'inclusions', inc);
if ~isfolder(cfg.results_path), mkdir(cfg.results_path); end
save(cfg.results_path + "/Config_used_" + proto + "_" + T_us + "us.mat", "cfg");
t0 = tic; W = AcqSim_WaveProp(cfg, T_us*1e-6, proto);
fprintf('[%s %s %d us] k-Wave %.1f min, full-field median %.2f m/s\n', setting, proto, T_us, toc(t0)/60, W.OG.FarField_median);
if proto == "MB"
    AcqSim_MB_SingleRun(cfg, W, s.mer, "stiff_17-12"); close all force;
    AcqSim_BM_SingleRun(cfg, W, 50, "stiff_17-12");      % point-wise raster MB
else
    AcqSim_SBM_SingleRun(cfg, W, s.NB, "stiff_17-12");
end
fprintf('RUN OK %s %s %d us in %.1f min\n', setting, proto, T_us, toc(t0)/60);
