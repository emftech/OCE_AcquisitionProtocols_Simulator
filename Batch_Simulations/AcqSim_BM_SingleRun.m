function Results = AcqSim_BM_SingleRun(cfg, W, nPos, run_tag)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (batch layer written with Claude Code)
% Date of creation (DD/MM/YY): 30-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AcqSim_BM_SingleRun
%
% Conventional raster BM (M-mode at every point of a square raster), the
% baseline of the SD-OCT close-out plan (S5): nPos x nPos positions over the
% FOV, at each position one quasi-harmonic burst (same 3-cycle QH source as
% MB) and M = cfg.MB.M_repetitions A-lines, then nSyncSamples of idle.
% Ideal case (no motion): every position sees the same repeated burst, so
% sampling uses the MB timing rule of Main_SamplingfromAcqvecs_LoopFunction
% (local time inside an ensemble of M + sync samples, simulation ensemble 2
% of the QH video W from AcqSim_WaveProp(cfg, T, "MB")).
%
% The nPos x nPos movie is interpolated (spline, per frame) onto the same
% cfg.MB.nAscans x cfg.MB.nAscans grid that MB and SBM feed to the 2D
% estimators, the near-field disk is set to NaN, and the movie goes to
% PhaseGradient2D_FromSims_v3 (2D PG) and PhaseGradient2D_TV_FromSims
% (2D PG-TV) with the same kernel and TV settings.
%
% Storage:
%   <results>/Raster_BM/<nPos>x<nPos>_Positions/Quasi_Harmonic_Ideal_<T>us/
%       Raster_BM_<nPos>x<nPos>_SimResults_<Label>_<T>us.mat
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if nargin < 4, run_tag = ""; end
t_run = tic;
T_excitation = W.T_excitation; T_us = round(T_excitation*1e6);
Ts_OCT = cfg.Ts_OCT;
hMin = cfg.horizontalMin; hMax = cfg.horizontalMax; vMin = cfg.verticalMin; vMax = cfg.verticalMax;
GT_SpeedMap = W.GT_SpeedMap; Bkg_Mask = W.Bkg_Mask; Inc_Mask = W.Inc_Mask; Ann_Mask = W.Ann_Mask;
M = cfg.MB.M_repetitions; nSync = cfg.MB.nSyncSamples;
medLabel = "Cylindrical"; if isfield(cfg, "MediumLabel"), medLabel = string(cfg.MediumLabel); end

run_path = fullfile(cfg.results_path, "Raster_BM", sprintf("%dx%d_Positions", nPos, nPos), ...
    sprintf("Quasi_Harmonic_Ideal_%dus", T_us));
if ~isfolder(run_path), mkdir(run_path); end

%% Ideal sampling (MB timing rule)
nEns = M + nSync;
nSimEns = floor(size(W.Vid, 3)/nEns);
ensID = min(2, nSimEns);                                     % ensemble 2 when it exists (MB rule)
tq = (ensID - 1)*nEns*Ts_OCT + (0:M-1)*Ts_OCT;
xs = linspace(hMin, hMax, nPos); ys = linspace(vMin, vMax, nPos);   % [mm]
scale = 1; if max(abs(W.x_grid)) < 1, scale = 1e-3; end      % W grid in metres
F = griddedInterpolant({double(W.x_grid(:)), double(W.y_grid(:)), double(W.t_grid(:))}, double(W.Vid), 'linear', 'none');
[Xq, Yq, Tq] = ndgrid(xs*scale, ys*scale, tq);
Raster = F(Xq, Yq, Tq);                                      % [nPos(x) x nPos(y) x M]
clear Xq Yq Tq F

%% Onto the common 2D-estimator grid, near-field disk removed
nG = cfg.MB.nAscans;
xi = linspace(hMin, hMax, nG); yi = linspace(vMin, vMax, nG);
[XI, YI] = ndgrid(xi, yi);
Movie = zeros(nG, nG, M);
for k = 1:M
    Movie(:,:,k) = interpn(xs, ys, Raster(:,:,k), XI, YI, 'spline');
end
R_nf = cfg.NeedleRadius_mm; Src = cfg.Source_mm;
Near = hypot(XI - Src(1), YI - Src(2)) < R_nf;
Movie_Unblanked = Movie;
Movie(repmat(Near, 1, 1, M)) = NaN;
Inc_R = imresize(Inc_Mask, [nG nG]); Bkg_R = imresize(Bkg_Mask, [nG nG]);

%% 2D PG and 2D PG-TV
[E_PG, R2_PG, EM_PG, X_PG, Y_PG, CF_PG, ~, ~, Kx_PG, Ky_PG, Km_PG] = PhaseGradient2D_FromSims_v3( ...
    Movie, Inc_R, Bkg_R, cfg.kernel_size, Ts_OCT, T_excitation, hMin, hMax, vMin, vMax, ...
    cfg.applyTemporalWindow, cfg.clim);
close all force;
[E_TV, R2_TV, EM_TV, X_TV, Y_TV, CF_TV, ~, ~, Kx_TV, Ky_TV, Km_TV] = PhaseGradient2D_TV_FromSims( ...
    Movie, Inc_R, Bkg_R, cfg.kernel_size, Ts_OCT, T_excitation, hMin, hMax, vMin, vMax, ...
    cfg.applyTemporalWindow, cfg.clim, ...
    'MuTV', cfg.MuTV, 'TVIterations', cfg.TVIterations, 'TVTau', cfg.TVTau, ...
    'TVSigma', cfg.TVSigma, 'TVTheta', cfg.TVTheta, 'MinK', cfg.MinK, 'MaxK', cfg.MaxK, ...
    'R2Threshold', cfg.R2Threshold, 'DisplayFigures', false, 'Verbose', false);
close all force;
E_PG = blankDisk(E_PG, X_PG, Y_PG, Src, R_nf); EM_PG = blankDisk(EM_PG, X_PG, Y_PG, Src, R_nf);
E_TV = blankDisk(E_TV, X_TV, Y_TV, Src, R_nf); EM_TV = blankDisk(EM_TV, X_TV, Y_TV, Src, R_nf);

%% Metrics
Est = struct();
Est.BM_2DPG    = struct('E', EM_PG, 'x', X_PG, 'y', Y_PG);
Est.BM_2DPG_TV = struct('E', EM_TV, 'x', X_TV, 'y', Y_TV);
Metrics = AcqSim_ComputeMetrics(Est, GT_SpeedMap, Inc_Mask, Bkg_Mask, Ann_Mask, W.Far_Mask);

%% Store
TotalAcq_s = nPos^2*nEns*Ts_OCT;
Results = struct();
Results.Metadata = struct('exp_type', "Quasi_Harmonic_Ideal", 'protocol_type', "BM", 'prop_type_medium', char(medLabel), ...
    'nPositions', nPos, 'kernel_size', cfg.kernel_size, 'applyTemporalWindow', cfg.applyTemporalWindow, ...
    'date_saved', string(datetime("now")), 'run_tag', run_tag);
Results.Parameters = struct('c_medium', cfg.c_ref, 'Ts_OCT', Ts_OCT, 'T_excitation', T_excitation, ...
    'f_excitation', 1/T_excitation, 'M_repetitions', M, 'nSyncSamples', nSync, 'SimEnsemble', ensID, ...
    'Step_mm', (hMax - hMin)/(nPos - 1), 'TotalAcqTime_ms', TotalAcq_s*1e3, 'prop_type', W.prop_type, ...
    'MotionCase', "ideal", 'AcqFramework', "BM", 'SourceFWHM_mm', cfg.SourceFWHM_mm, ...
    'NearFieldBlanking', struct('Radius_mm', R_nf, 'Source_mm', Src));
Results.SampledData = struct('Raster', single(Raster), 'x_mm', xs, 'y_mm', ys, 'WavePropSim_3DMat', single(Movie));
Results.GroundTruth = struct('GT_SpeedMap', GT_SpeedMap, 'Inc_Mask', Inc_Mask, 'Bkg_Mask', Bkg_Mask, 'Ann_Mask', Ann_Mask);
Results.BM_2DPG    = struct('Elastogram', E_PG, 'Elastogram_Masked', EM_PG, 'R2_map', R2_PG, 'Xaxis_mm', X_PG, 'Yaxis_mm', Y_PG, ...
    'Complex_Field_Vz', CF_PG, 'Kx', Kx_PG, 'Ky', Ky_PG, 'Kmag', Km_PG);
Results.BM_2DPG_TV = struct('Elastogram', E_TV, 'Elastogram_Masked', EM_TV, 'R2_map', R2_TV, 'Xaxis_mm', X_TV, 'Yaxis_mm', Y_TV, ...
    'Complex_Field_Vz', CF_TV, 'Kx', Kx_TV, 'Ky', Ky_TV, 'Kmag', Km_TV);
fn = fieldnames(Metrics);
for k = 1:numel(fn)
    Results.(fn{k}).AccuracyError  = Metrics.(fn{k}).AccuracyError;
    Results.(fn{k}).PrecisionError = Metrics.(fn{k}).PrecisionError;
    Results.(fn{k}).Annulus        = Metrics.(fn{k}).Annulus;
    Results.(fn{k}).FarField       = Metrics.(fn{k}).FarField;
end
Results.OG_WaveProp  = W.OG;
Results.SummaryTable = AcqSim_SummaryTable(Metrics);
results_filename = sprintf("Raster_BM_%dx%d_SimResults_%s_%dus.mat", nPos, nPos, medLabel, T_us);
Results.Metadata.results_filename = results_filename;
Results.Metadata.results_fullpath = fullfile(run_path, results_filename);
save(fullfile(run_path, results_filename), "Results", "-v7.3");

%% Figures and video
names = {'BM_2DPG','2DPG'; 'BM_2DPG_TV','2DPGTV'};
for k = 1:2
    e = Est.(names{k,1});
    AcqSim_SaveElastogram(e.E, e.x, e.y, cfg.clim, ...
        {sprintf('Raster BM %d x %d - %s - %d \\mus', nPos, nPos, names{k,2}, T_us), ...
         sprintf('mean %.2f m/s (annulus r \\geq %.1f mm)', Metrics.(names{k,1}).Annulus.mean, cfg.NeedleExclusion_mm)}, ...
        fullfile(run_path, sprintf("Elastogram_%s_RasterBM_%dx%d_Masked_R2gt0p7_%dusExc_QH_%s", names{k,2}, nPos, nPos, T_us, medLabel)), Src);
end
vopt = struct('FrameStep', 2, 'FrameRate', 15, 'dt_s', Ts_OCT, 'NaNMask', Near.');
AcqSim_WriteVideo(permute(Movie_Unblanked, [2 1 3]), xi, yi, ...
    sprintf('Raster BM %d x %d (interpolated) - %d \\mus (r < %.2f mm blanked)', nPos, nPos, T_us, R_nf), ...
    fullfile(run_path, sprintf("InterpFrames_RasterBM_%dx%d_%dus", nPos, nPos, T_us)), vopt);
fprintf('[BM] raster %d x %d @ %d us done in %.1f s (acq %.1f s) -> %s\n', nPos, nPos, T_us, toc(t_run), TotalAcq_s, run_path);
end

function E = blankDisk(E, x_mm, y_mm, Src, R)
if isempty(E), return; end
if isequal(size(E), [numel(y_mm) numel(x_mm)]), [X, Y] = meshgrid(x_mm, y_mm); else, [X, Y] = ndgrid(x_mm, y_mm); end
E(hypot(X - Src(1), Y - Src(2)) < R) = NaN;
end
