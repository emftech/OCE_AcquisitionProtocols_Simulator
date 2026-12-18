function cfg = AcqSim_Config_SDOCT_Closeout()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (batch layer written with Claude Code)
% Date of creation (DD/MM/YY): 29-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AcqSim_Config_SDOCT_Closeout
%
% Simulations matched to the SD-OCT 1310 nm close-out plan (v3, experiments
% on 30-11 and 01-12-2026; SD-OCT-1310nm/Experiment_Log_SDOCT_1310nm_MB_SBM_Plan.xlsx).
% Starts from AcqSim_Config and changes:
%   - OCT clock Ts = 20 us (50 kHz SD-OCT); k-Wave runs at Ts/SimDecim and
%     the video is decimated back to 20 us (CFL ~1.9 on the 40 um grid).
%   - Grid 300 x 300 on 12 x 12 mm (dx = 40 um; >= 57 points per wavelength).
%   - Four media (gelatin phantoms of the plan): CYL10, CYL06 (homogeneous),
%     INC1006 (10 % background + 6 % ellipse), INC0610 (6 % + 10 %).
%     Ellipse of the thesis non-cylindrical medium: semi-axes 2.25 x 1.50 mm
%     at (+2, +2) mm, smoothing sigma 0.3 mm.
%   - Speeds = REFERENCE values of the older 6 % / 10 % phantoms (28-11
%     gelatin report, Lamb far-field c_R, power-law fit), per frequency
%     (dispersion): 1515 Hz -> 4.33 / 7.06 m/s, 2000 Hz -> 4.60 / 7.40 m/s.
%     Replace them with the new-batch measurements when available.
%   - Periods 660 us (1515.15 Hz, F1) and 500 us (2000 Hz, F2).
%   - MB (QH 3 cycles, M = 450, sync 50, 100 positions): 4/8/16/32 mer at
%     660 us, 16 mer at 500 us. SBM (harmonic causal, N_P = 4): N_B
%     11/21/41/81 at 660 us (N_A 346 + turn 50, N_F 44), N_B 41 at 500 us
%     (N_A 350 + turn 50, N_F 50): the geometry used on the SD-OCT.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cfg = AcqSim_Config();
cfg.Ts_OCT   = 20e-6;
cfg.SimDecim = 2;
cfg.nPoints  = 300;
cfg.FOV_mm   = 12;
cfg.results_path = cfg.root_path + "/Results/SDOCT_Closeout_30-11-2026";
cfg.clim     = [2 10];
cfg.MinK = 100; cfg.MaxK = 4000;   % [rad/m] wavenumber limits of the TV estimator (lambda 1.6 - 63 mm)
cfg.SourceFWHM_mm = 0.65;
cfg.NeedleRadius_mm = AcqSim_NeedleRadius(cfg.SourceFWHM_mm, cfg.NeedleRadiusFloor_mm);
cfg.NeedleExclusion_mm = cfg.NeedleRadius_mm;
cfg.rho = 1150;                    % [kg/m^3] water:glycerol 1:1 + gelatin (28-11 report)

cfg.Periods_us = [660 500];
cfg.Speed = struct('T_us', {660, 500, 1000, 800}, 'G06', {4.33, 4.60, 3.95, 4.15}, 'G10', {7.06, 7.40, 6.58, 6.84});
% Dispersion (29-11-2026): the k-Wave medium is elastic, so c(f) comes from
% running each frequency with the speed of the 28-11 power-law fit
% (1000 / 1250 / 1515 / 2000 Hz). Cylinders only, MB 16 mer + SBM N_B 41
% (ACQSIM_DISP=1 in Run_AcqSim_SDOCT_Closeout).
cfg.MB.RunsDisp  = [1000 16; 800 16];
cfg.SBM.RunsDisp = [1000 41; 800 41];
% Full plan coverage (30-11-2026, ACQSIM_SET=full): every acquisition of the
% v3 plan except validation / calibration / null / drift rows.
%   Cylinders: S0 sweep 1000/1250/1515/2000 Hz with the full meridian and
%   B-line sets. Inclusions: optional rows (MB 16 mer at 1000/1250 Hz, 32 mer
%   at 2000 Hz) plus matched SBM (N_B 41 at 1000/1250 Hz, 81 at 2000 Hz).
[Tm, Nm] = ndgrid([1000 800 660 500], [4 8 16 32]);  cfg.MB.RunsFullCyl  = sortrows([Tm(:) Nm(:)], [-1 2]);
[Ts, Ns] = ndgrid([1000 800 660 500], [11 21 41 81]); cfg.SBM.RunsFullCyl = sortrows([Ts(:) Ns(:)], [-1 2]);
cfg.BM.Runs = [660 50];   % raster BM baseline (plan S5): 50 x 50 positions, M 450 + 50, at 1515 Hz
cfg.Media = struct( ...
    'Name',  {"CYL10", "CYL06", "INC1006", "INC0610"}, ...
    'Bkg',   {"G10",   "G06",   "G10",     "G06"}, ...
    'Inc',   {"",      "",      "G06",     "G10"}, ...
    'Label', {"Cylindrical", "Cylindrical", "Non_Cylindrical", "Non_Cylindrical"});
cfg.Ellipse = struct('type', 'ellipse', 'center_x_mm', 2, 'center_y_mm', 2, ...
    'size_x_mm', 2.25, 'size_y_mm', 1.5, 'angle_deg', 0);
cfg.SmoothSigma_mm = 0.30;

cfg.MB.Runs  = [660 4; 660 8; 660 16; 660 32; 500 16];
cfg.SBM.Runs = [660 11; 660 21; 660 41; 660 81; 500 41];
cfg.MB.RunsFullInc  = [cfg.MB.Runs;  1000 16; 800 16; 500 32];
cfg.SBM.RunsFullInc = [cfg.SBM.Runs; 1000 41; 800 41; 500 81];
cfg.SBM.Geometry = struct('T_us', {660, 500, 1000, 800}, 'nAscans', {346, 350, 350, 350}, ...
    'nTurnSamples', {50, 50, 50, 50}, 'nFrames', {44, 50, 50, 40});
cfg.SBM.SteadyState_s = 3e-3;
% SBM recovery with plain row offsets 0..N_A-1 (Recovery_fromSampledFrames_SBM_Linear).
% The thesis recovery repeats the middle A-line index and drops the last one,
% a one-sample phase error on half of every row that flips side with the
% serpentine direction: on this geometry (N_A = 346/350, P = 33/25) it bands
% the maps row by row (CYL10, 660 us: Ep 17-26 % -> 1.3-2.3 %, Test_SBM_RecoveryOffsets).
cfg.SBM.LinearOffsets = true;      % wave fills the 12 mm domain (corner 8.5 mm at 4.3 m/s = 2 ms)
end
