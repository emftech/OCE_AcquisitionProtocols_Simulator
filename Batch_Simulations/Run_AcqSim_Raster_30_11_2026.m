%% Run_AcqSim_Raster_30_11_2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation (DD/MM/YY): 17-12-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Inclusion media with the MEASURED speeds of the 30-11-2026 batch and the
% measured inclusion position relative to the needle, with the acquisition
% settings of the two inclusion datasets of 30-11-2026,
% read from the file headers and SBM sidecars:
%   SetA (as IN06en10): MB 16 mer, 3 cycles; SBM N_B 21, N_F 50 / 44
%   SetB (as IE06en10): MB 24 mer, 5 / 6 cycles; SBM N_B 31, N_F 100 / 66
%   Both: M 600 + sync 50, 100 positions per meridian, raster MB 50 x 50,
%   N_P 4, N_A 350 / 346, N_turn 50, Ts 20 us, at 1000 / 1515 Hz.
% One run per call:
%   ACQSIM_SETTING = SetA | SetB,  ACQSIM_T = 1000 | 660 [us],
%   ACQSIM_MEDIUM = INC1006M (soft inclusion, as measured) | INC0610M (stiff, swapped speeds)
%   ACQSIM_PROTOCOLS = MB  -> multimeridian MB + point-wise raster MB (50 x 50, M 600) on the MB wave
%                      SBM -> SBM on the continuous wave, and its steady-state phasor
%                             for the raster BM synthesis (Sim_RasterBM_30_11_2026.m)
% Measured speeds (2D PG-TV, 1.3 mm): background = raster MB (IN + IE), 5.40 / 5.35 m/s;
% inclusion = SBM + raster MB of IE06en10, 3.20 / 3.65 m/s at 1000 / 1515 Hz.
% Inclusion: designed core 4.5 x 3.0 mm (semi-axes 2.25 x 1.50 mm, as the surface outline of IE06en10),
% centred at the measured offset from the needle; galvo frame (y down) SetA (IN06en10) (-3.73, -2.00) mm,
% SetB (IE06en10) (-2.40, -2.92) mm, placed rotated by 180 deg (thesis orientation, +x +y) in the medium.
% Results: Results/SDOCT_Measured_30-11-2026/<Set>/<Medium>/...
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; close all force; addpath(string(fileparts(mfilename("fullpath"))));
cfg = AcqSim_Config_SDOCT_Closeout(); AcqSim_SetupPaths(cfg); set(groot, 'DefaultFigureVisible', 'off');
setting = string(getenv('ACQSIM_SETTING')); T_us = str2double(getenv('ACQSIM_T')); proto = string(getenv('ACQSIM_PROTOCOLS'));
S = struct('SetA', struct('mer', 16, 'cyc', [3 3], 'NB', 21, 'NF', [50 44]), 'SetB', struct('mer', 24, 'cyc', [5 6], 'NB', 31, 'NF', [100 66]));
s = S.(setting); it = find([1000 660] == T_us); NA = [350 346];
med = string(getenv('ACQSIM_MEDIUM')); if med == "", med = "INC1006M"; end
cfg.results_path = cfg.root_path + "/Results/SDOCT_Measured_30-11-2026/" + setting + "/" + med;
cfg.MB.M_repetitions = 600; cfg.MB.N_pulses = s.cyc(it);
cfg.SBM.Geometry = struct('T_us', T_us, 'nAscans', NA(it), 'nTurnSamples', 50, 'nFrames', s.NF(it));
Gm = struct('T_us', {1000, 660}, 'G06', {3.20, 3.65}, 'G10', {5.40, 5.35}); sp = Gm([Gm.T_us] == T_us);
off = struct('SetA', [3.73 2.00], 'SetB', [2.40 2.92]); o = off.(setting);   % thesis orientation (measured offset rotated 180 deg)
inc = cfg.Ellipse; inc.center_x_mm = o(1); inc.center_y_mm = o(2); cfg.MediumLabel = "Non_Cylindrical";
if med == "INC1006M", cfg.c_ref = sp.G10; inc.speed = sp.G06; else, cfg.c_ref = sp.G06; inc.speed = sp.G10; end
cfg.MediumConfig = struct('background_speed', cfg.c_ref, 'density', cfg.rho, 'apply_smoothing', true, 'sigma_smooth_mm', cfg.SmoothSigma_mm, 'inclusions', inc);
if ~isfolder(cfg.results_path), mkdir(cfg.results_path); end
save(cfg.results_path + "/Config_used_" + proto + "_" + T_us + "us.mat", "cfg");
t0 = tic; W = AcqSim_WaveProp(cfg, T_us*1e-6, proto);
fprintf('[%s %s %d us] k-Wave %.1f min, full-field median %.2f m/s\n', setting, proto, T_us, toc(t0)/60, W.OG.FarField_median);
if proto == "MB"
    AcqSim_MB_SingleRun(cfg, W, s.mer, "measured_30-11"); close all force;
    AcqSim_BM_SingleRun(cfg, W, 50, "measured_30-11");   % point-wise raster MB
else
    AcqSim_SBM_SingleRun(cfg, W, s.NB, "measured_30-11"); close all force;                                                   % steady-state phasor of the continuous drive
    P = W.P; nT = floor(size(W.Vid,3)/P)*P; t = reshape((0:nT-1)*cfg.Ts_OCT, 1, 1, []);
    Uh = (2/nT)*sum(double(W.Vid(:,:,1:nT)).*exp(-1j*2*pi/W.T_excitation*t), 3);
    Harm = struct('U_ndgrid', Uh, 'x_mm', W.x_grid*1e3, 'y_mm', W.y_grid*1e3, 'GT_ndgrid', W.GT_SpeedMap, 'T_excitation', W.T_excitation, ...
        'Note', 'U(ix,iy) on ndgrid(x,y): dim 1 = x. Steady-state phasor (2/N) sum v exp(-i w t) over an integer number of periods.');
    save(cfg.results_path + "/Harmonic_Phasor_" + T_us + "us.mat", "Harm", "-v7.3");
end
fprintf('RUN OK %s %s %d us in %.1f min\n', setting, proto, T_us, toc(t0)/60);
