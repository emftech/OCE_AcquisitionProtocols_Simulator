%[text] # SD-OCT close-out simulations (30-11 / 01-12-2026): viewer
%[text] Experiment-matched simulations of the SD-OCT 1310 nm close-out plan: four gelatin media (CYL10, CYL06, INC1006 = 10 % background + 6 % ellipse, INC0610 = 6 % background + 10 % ellipse), multimeridian MB (4/8/16/32 meridians), SBM (11/21/41/81 B-lines) and raster BM (50 x 50). Every acquisition of the plan except the test / validation rows: the cylinders at 1000/1250/1515/2000 Hz with every meridian and B-line count; the inclusions with the full sets at 1515 Hz, 16/32 meridians and 41/81 B-lines at 2000 Hz, and 16 meridians / 41 B-lines at 1000/1250 Hz; raster BM at 1515 Hz on all four media. Batch: `Batch_Simulations/Run_AcqSim_SDOCT_Closeout.m`; analysis: `Batch_Simulations/Analyze_SDOCT_Closeout.m`.
%[text] Pick a medium, protocol, period and pattern below and run the sections (the exported figures and videos are shown; nothing is recomputed). Maps use the thesis orientation: x to the right, y pointing down (ellipse at (+2, +2) mm bottom right).
Repo = string(fileparts(mfilename("fullpath")));
if Repo == "", Repo = string(fileparts(mfilename("fullpath"))); end
Root = Repo + "/Results/SDOCT_Closeout_30-11-2026";
Medium   = "INC1006";   % CYL10 | CYL06 | INC1006 | INC0610
Protocol = "MB";        % MB | SBM | BM (raster BM: 660 us, Pattern 50)
T_us     = 660;         % 1000 (1000 Hz) | 800 (1250 Hz) | 660 (1515 Hz) | 500 (2000 Hz)
Pattern  = 16;          % MB: 4 8 16 32 | SBM: 11 21 41 81 | BM: 50
                        % (inclusions at 1000/1250 Hz: 16 / 41; at 2000 Hz: 16 32 / 41 81)
%%
%[text] ## Metrics table (all runs)
S = load(Root + "/Summary/SDOCT_Closeout_Sim_Metrics.mat", 'T');
T = S.T;
disp(T(T.Medium == Medium & T.Protocol == Protocol & T.T_us == T_us, ...
    {'Pattern','Estimator','Bkg_mean','Ea_Bkg','Ep_Bkg','Inc_mean','Ea_Inc','CNR','Contrast_GT','Contrast_Meas','AcqTime_s'}))
%%
%[text] ## Ground truth and wave field (k-Wave)
lab = "Cylindrical"; if startsWith(Medium, "INC"), lab = "Non_Cylindrical"; end
if Protocol ~= "SBM", tp = "Quasi_Harmonic"; tag = sprintf("%dusExc_QH_%s", T_us, lab);   % MB and raster BM share the QH burst
else, tp = "Harmonic_Causal"; tag = sprintf("%dusExc_Harmonic_Causal_%s", T_us, lab); end
wp = sprintf("%s/%s/Wave_Propagation/%s/%dus", Root, Medium, tp, T_us);
figure('Color', 'w', 'Position', [50 50 1400 450]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
nexttile; imshow(imread(wp + "/GT_Map_" + tag + ".png")); title('Ground truth');
nexttile; imshow(imread(wp + "/ST_Map_" + tag + ".png")); title('Space-time map, y = 0');
nexttile; imshow(imread(wp + "/2D_PG_Masked_Elastogram_WaveProp_Blanked_" + tag + ".png")); title('2D PG on the full field');
%%
%[text] ## Wave propagation video (plays in a figure)
playVideo(wp + "/WavePropVid_" + tag + ".mp4");
%%
%[text] ## Elastogram panel (all patterns and estimators of this medium / protocol / period)
figure('Color', 'w', 'Position', [50 50 1400 900]);
if Protocol == "BM", imshow(imread(Root + "/Summary/Panel_RasterBM_660us.png"));
else, imshow(imread(sprintf("%s/Summary/Panel_%s_%s_%dus.png", Root, Medium, Protocol, T_us))); end
%%
%[text] ## Sampled and interpolated wave field of the selected pattern
if Protocol == "MB"
    d = sprintf("%s/%s/Multimeridian_MB/%s/Quasi_Harmonic/%d Meridians/Quasi_Harmonic_Ideal_%dus", Root, Medium, lab, Pattern, T_us);
    playVideo(d + "/" + sprintf("InterpFrames_%dMeridians_%s.mp4", Pattern, tag));
elseif Protocol == "BM"
    d = sprintf("%s/%s/Raster_BM/%dx%d_Positions/Quasi_Harmonic_Ideal_%dus", Root, Medium, Pattern, Pattern, T_us);
    playVideo(d + "/" + sprintf("InterpFrames_RasterBM_%dx%d_%dus.mp4", Pattern, Pattern, T_us));
else
    g = struct('T', {660, 500, 1000, 800}, 'NA', {346, 350, 350, 350});
    d = sprintf("%s/%s/SBM/%d_Ascans_%d_BScans_50_TurnSamples/Harmonic_Ideal_%s_%dus", Root, Medium, g([g.T] == T_us).NA, Pattern, lab, T_us);
    v = dir(fullfile(d, "RecoveredFrames_*.mp4"));
    if ~isempty(v), playVideo(fullfile(v(1).folder, v(1).name)); end
end
%%
%[text] ## MB vs SBM summary figures
figure('Color', 'w', 'Position', [50 50 1600 420]); imshow(imread(Root + "/Summary/Metrics_vs_Density_" + Medium + ".png"));
figure('Color', 'w', 'Position', [50 50 1300 500]); imshow(imread(Root + "/Summary/Heatmap_MB_vs_SBM_Ea_Bkg.png"));
figure('Color', 'w', 'Position', [50 50 1300 820]); imshow(imread(Root + "/Summary/Contrast_vs_Frequency.png"));
if startsWith(Medium, "CYL")
    figure('Color', 'w', 'Position', [50 50 1500 820]); imshow(imread(Root + "/Summary/Metrics_vs_Density_AllFreq_" + Medium + ".png"));
end
%%
%[text] ## Dispersion on the cylinders (1000 / 1250 / 1515 / 2000 Hz; figure: MB 16 mer, SBM 41 B-lines; table: every pattern)
figure('Color', 'w', 'Position', [50 50 1250 480]); imshow(imread(Root + "/Summary/Dispersion_Cylinders.png"));
S2 = load(Root + "/Summary/SDOCT_Closeout_Sim_Metrics.mat", 'DT'); disp(S2.DT)
%%
function playVideo(f)
if ~isfile(f), warning('Video not found: %s', f); return; end
v = VideoReader(f); fig = figure('Color', 'w', 'Name', f); ax = axes(fig); im = [];
while hasFrame(v) && isvalid(fig)
    fr = readFrame(v);
    if isempty(im), im = imshow(fr, 'Parent', ax); else, im.CData = fr; end
    drawnow; pause(1/v.FrameRate);
end
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
