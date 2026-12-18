%% Build_Deck_SDOCT_Closeout
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation (DD/MM/YY): 29-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% GIBIO progress-report deck of the SD-OCT close-out simulations (PPTXDeck,
% GIBIO template). Numbers are read from SDOCT_Closeout_Sim_Metrics.mat.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; close all force;
Repo = string(fileparts(fileparts(mfilename("fullpath"))));
addpath(Repo + "/Batch_Simulations");
addpath((string(jbo_paths("data")) + "/Experiments with SS-OCT 1300 nm (Twin OCT)/Codes/PPTX_Tools"));
cfg = AcqSim_Config_SDOCT_Closeout(); AcqSim_SetupPaths(cfg);
set(groot, 'DefaultFigureVisible', 'off');
Template = (string(jbo_paths("data")) + "/Acquisition Protocols Simulator/Batch_Simulations/Deck_Template/GIBIO_Template_TitleOnly.pptx");
Root = cfg.results_path; Sum = Root + "/Summary";
PosterDir = Sum + "/Deck_Posters"; if ~isfolder(PosterDir), mkdir(PosterDir); end
OutFile = Repo + "/Reports/SDOCT_Closeout_Sims/GIBIO Progress Report - Simulations SD-OCT Close-out (MB vs SBM vs raster BM, full plan) - 30-11-2026 - Estefano Machado.pptx";
S = load(Sum + "/SDOCT_Closeout_Sim_Metrics.mat", 'T', 'DT'); T = S.T; DT = S.DT;
Media = ["CYL10" "CYL06" "INC1006" "INC0610"];
Desc = containers.Map(cellstr(Media), {'Homogeneous 10 % gelatin', 'Homogeneous 6 % gelatin', ...
    '10 % background + 6 % ellipse (soft inclusion)', '6 % background + 10 % ellipse (stiff inclusion)'});

WorkDir = char("/private/tmp/AcqSim_deck_sdoct_closeout");   % resolved path (dir() returns /private/var for tempdir)
D = PPTXDeck(Template, WorkDir, 1);
retitle(D, 'Simulations: Monday, November 30', ...
    'Development of an Acquisition Protocol for Non-Cylindrical Wave Propagation in Wave-Based Optical Coherence Elastography – Validation Study', ...
    'Experiment-Matched Simulations of the SD-OCT Close-out Plan: Multimeridian MB vs SBM on Four Gelatin Media');

%% Setup
s = D.newSlide("Simulation setup (matched to the 30-11 / 01-12 SD-OCT plan)");
C = {'Medium', 'Description', 'c_bg 1515 / 2000 Hz', 'c_inc 1515 / 2000 Hz'};
for med = Media
    r1 = T(T.Medium == med & T.T_us == 660, :); r2 = T(T.Medium == med & T.T_us == 500, :);
    ci = '-'; if startsWith(med, "INC"), ci = sprintf('%.2f / %.2f', r1.c_inc_GT(1), r2.c_inc_GT(1)); end
    C(end+1, :) = {char(med), Desc(char(med)), sprintf('%.2f / %.2f', r1.c_bg_GT(1), r2.c_bg_GT(1)), ci}; %#ok<SAGROW>
end
D.addTable(s, C, 0.35, 0.95, 7.4, [1.1 3.4 1.45 1.45], 'FontSize', 11, 'RowHeight', 0.36, 'BoldFirstCol', true);
D.addText(s, {{'Grid / clock: ', '12 × 12 mm, 300 × 300 (40 µm), k-Wave step 10 µs decimated to the SD-OCT clock T_OCT = 20 µs (50 kHz).'}, ...
    {'Source: ', 'Gaussian, FWHM 0.65 mm (needle) at (0, 0); near field r < 1.5 mm blanked as in the experiments.'}, ...
    {'Inclusion: ', 'thesis ellipse, semi-axes 2.25 × 1.50 mm at (+2, +2) mm, σ = 0.3 mm smoothing. Maps drawn in the thesis orientation (x right, y down): the ellipse appears bottom right.'}, ...
    {'Speeds: ', 'reference values of the older 6 % / 10 % phantoms (28-11 report, Lamb far-field c_R, power-law fit); replace with the new batch after Monday.'}, ...
    {'MB: ', 'QH 3 cycles, 100 positions × (450 + 50), 4/8/16/32 meridians at 1515 Hz, 16 at 2000 Hz; 1D PG, 1D PG-TV, 2D PG, 2D PG-TV.'}, ...
    {'SBM: ', 'causal harmonic, N_A 346 + 50 turn, N_F 44 (1515 Hz) / 350 + 50, N_F 50 (2000 Hz) / 40-50 (1250-1000 Hz), N_P = 4; 2D PG, 2D PG-TV.'}, ...
    {'Coverage: ', 'cylinders at 1000/1250/1515/2000 Hz with 4/8/16/32 mer and N_B 11/21/41/81; inclusions full at 1515 Hz, 16/32 mer + N_B 41/81 at 2000 Hz, 16 mer + N_B 41 at 1000/1250 Hz; raster BM 50 x 50 at 1515 Hz (all media).'}, ...
    {'Recovery fix: ', 'plain row offsets in the SBM recovery (thesis version shifts half of every row by one sample; banding on this geometry).'}}, ...
    0.35, 3.0, 12.6, 3.9, 'FontSize', 12, 'Bullets', true);
D.addImage(s, Sum + "/AcqTime_vs_Density.png", 8.0, 0.95, 5.0, 2.0);

%% Wave fields
for T_us = [660 500]
    s = D.newSlide(sprintf("k-Wave wave fields · %.0f Hz (MB QH bursts)", 1e6/T_us));
    for k = 1:4
        med = Media(k); lab = ternary(startsWith(med, "INC"), "Non_Cylindrical", "Cylindrical");
        wp = sprintf("%s/%s/Wave_Propagation/Quasi_Harmonic/%dus", Root, med, T_us);
        tag = sprintf("%dusExc_QH_%s", T_us, lab);
        mp4 = wp + "/WavePropVid_" + tag + ".mp4";
        x0 = 0.25 + (k-1)*3.25;
        D.addText(s, char(med), x0, 0.9, 3.1, 0.3, 'FontSize', 13, 'Bold', true, 'Align', 'ctr', 'Color', PPTXDeck.Ink);
        D.addVideo(s, char(mp4), poster(mp4, PosterDir), x0, 1.2, 3.1, 2.7);
        D.addImage(s, wp + "/2D_PG_Masked_Elastogram_WaveProp_Blanked_" + tag + ".png", x0, 4.0, 3.1, 2.7);
    end
    D.addText(s, 'Top: k-Wave video (click to play). Bottom: 2D PG on the fully sampled field (no protocol), near field blanked: the best any protocol can do.', 0.35, 6.75, 12.6, 0.3, 'FontSize', 10);
end

%% Elastogram panels (one slide per medium and protocol at 1515 Hz)
for med = Media
    for proto = ["MB" "SBM"]
        s = D.newSlide(sprintf("%s · %s · 1515 Hz · %s", med, proto, Desc(char(med))));
        D.addImage(s, Sum + sprintf("/Panel_%s_%s_660us.png", med, proto), 0.3, 0.9, 12.7, 6.3);
    end
end

%% Raster BM baseline
if isfile(Sum + "/Panel_RasterBM_660us.png")
    s = D.newSlide("Raster BM 50 x 50 baseline · 1515 Hz (25 s per acquisition)");
    D.addImage(s, Sum + "/Panel_RasterBM_660us.png", 0.3, 0.9, 12.7, 6.3);
end

s = D.newSlide("Raster BM vs SBM: how the two simulations differ");
C = {'', 'Raster BM (point-wise M-mode)', 'SBM (synchronized BM)'; ...
    'Excitation', 'one 3-cycle QH burst per position (k-Wave QH source)', 'one continuous harmonic excitation, steady state after 3 ms'; ...
    'Phase reference', 'each trace phase-locked to its own trigger: no compensation', 'accumulated acquisition phase 2πt/T removed row by row'; ...
    'Sampling', '50 × 50 points (0.245 mm), M = 450 at 20 µs + 50 sync', 'N_B B-lines × N_A A-lines (35 µm), N_F frames, phase step N_φ'; ...
    'Time axis', 'real time, f_exc on nearest bin (111 Hz bins)', 'equivalent time N_φ·T_s, f_exc exactly on bin N_P'; ...
    'Estimators / grid', '2D PG, 2D PG-TV on 100 × 100', '2D PG, 2D PG-TV on 100 × 100'; ...
    'Time at 1515 Hz', '25 s', '3.9 / 7.4 / 14.4 / 28.3 s (11/21/41/81 B)'};
D.addTable(s, C, 0.35, 0.95, 12.6, [2.2 5.2 5.2], 'FontSize', 11, 'RowHeight', 0.36, 'BoldFirstCol', true);
D.addText(s, {{'Agree in the sims: ', 'linear, noiseless, identical bursts: both phases at f_exc are exact; differences come from the source type, the time window and the interpolation.'}, ...
    {'Separate in the lab: ', 'BM is 2500 independent bursts over 25 s, so drift and coupling changes become pixel-to-pixel phase noise. SBM drift shows as row banding and depends on exact clock/trigger sync. SBM runs at |u| < 75 nm (lower SNR, N_P-period averaging). Transients and wall reflections are seen differently.'}}, ...
    0.35, 4.0, 12.6, 3.0, 'FontSize', 12, 'Bullets', true);

%% Cylinders: every frequency of the sweep, full sets
for med = ["CYL10" "CYL06"]
    for T_us = [1000 800 500]
        s = D.newSlide(sprintf("%s · %.0f Hz · MB (top) and SBM (bottom), full sets", med, 1e6/T_us));
        D.addImage(s, Sum + sprintf("/Panel_%s_MB_%dus.png", med, T_us), 0.3, 0.9, 12.7, 3.6);
        D.addImage(s, Sum + sprintf("/Panel_%s_SBM_%dus.png", med, T_us), 2.4, 4.55, 8.5, 2.65);
    end
    s = D.newSlide(sprintf("%s · accuracy and precision vs density at every frequency", med));
    D.addImage(s, Sum + "/Metrics_vs_Density_AllFreq_" + med + ".png", 0.3, 0.9, 12.7, 6.3);
end

%% Inclusions at 1000 / 1250 / 2000 Hz
for T_us = [1000 800 500]
    s = D.newSlide(sprintf("Inclusions · %.0f Hz (MB top, SBM bottom)", 1e6/T_us));
    for k = 3:4
        x0 = 0.3 + (k-3)*6.4;
        D.addText(s, char(Media(k)), x0, 0.9, 6.2, 0.3, 'FontSize', 13, 'Bold', true, 'Align', 'ctr', 'Color', PPTXDeck.Ink);
        D.addImage(s, Sum + sprintf("/Panel_%s_MB_%dus.png", Media(k), T_us), x0, 1.25, 6.2, 2.9);
        D.addImage(s, Sum + sprintf("/Panel_%s_SBM_%dus.png", Media(k), T_us), x0, 4.25, 6.2, 2.9);
    end
end

%% Metrics vs density
for med = Media
    s = D.newSlide(sprintf("%s · metrics vs density, MB (solid) vs SBM (dashed), 1515 Hz", med));
    D.addImage(s, Sum + "/Metrics_vs_Density_" + med + ".png", 0.3, 1.0, 12.7, 4.2);
    r = T(T.Medium == med & T.T_us == 660 & T.Estimator == "2D PG-TV", :);
    C = {'Protocol', 'Pattern', 'c_bg', 'Ea_bg [%]', 'Ep_bg [%]', 'c_inc', 'CNR', 't_acq [s]'};
    for i = 1:height(r)
        C(end+1, :) = {char(r.Protocol(i)), sprintf('%d', r.Pattern(i)), sprintf('%.2f', r.Bkg_mean(i)), sprintf('%.1f', r.Ea_Bkg(i)), ...
            sprintf('%.1f', r.Ep_Bkg(i)), nanStr(r.Inc_mean(i)), nanStr(r.CNR(i)), sprintf('%.1f', r.AcqTime_s(i))}; %#ok<SAGROW>
    end
    D.addTable(s, C, 0.35, 5.25, 12.6, [1 1 1 1 1 1 1 1], 'FontSize', 9, 'RowHeight', 0.2);
end

%% Heatmaps and contrast
for mt = ["Ea_Bkg" "Ep_Bkg" "CNR"]
    s = D.newSlide("MB vs SBM heatmap · " + strrep(mt, "_", " ") + " (1515 Hz, 2D estimators)");
    D.addImage(s, Sum + "/Heatmap_MB_vs_SBM_" + mt + ".png", 0.3, 0.95, 12.7, 5.9);
end
s = D.newSlide("Dispersion on the cylinders: recovered c(f) vs input (MB 16 mer, SBM 41 B)");
D.addImage(s, Sum + "/Dispersion_Cylinders.png", 0.3, 0.95, 12.7, 4.6);
D.addText(s, cellstr(dispText(DT)), 0.35, 5.65, 12.6, 1.3, 'FontSize', 12, 'Bullets', true);
s = D.newSlide("Inclusion contrast and CNR vs frequency (1000-2000 Hz)");
D.addImage(s, Sum + "/Contrast_vs_Frequency.png", 0.3, 0.95, 12.7, 5.0);

%% Take-aways (computed)
s = D.newSlide("Take-aways for the experiments");
D.addText(s, cellstr(takeaways(T)), 0.35, 0.95, 12.6, 6.0, 'FontSize', 14, 'Bullets', true);

if ~isfolder(fileparts(OutFile)), mkdir(fileparts(OutFile)); end
D.save(char(OutFile));
fprintf('Deck: %s\n', OutFile);

%% ------------------------------------------------------------------------
function L = takeaways(T)
g = @(m, p, tus, n, e, f) T.(f)(T.Medium == m & T.Protocol == p & T.T_us == tus & T.Pattern == n & T.Estimator == e);
L = strings(0);
L(end+1) = sprintf("Homogeneous 10 %%: MB 1D PG Ea %.1f %% at 32 mer; SBM 2D PG-TV Ea %.1f %% / Ep %.1f %% at 81 B-lines.", ...
    g("CYL10","MB",660,32,"1D PG","Ea_Bkg"), g("CYL10","SBM",660,81,"2D PG-TV","Ea_Bkg"), g("CYL10","SBM",660,81,"2D PG-TV","Ep_Bkg"));
L(end+1) = sprintf("Homogeneous 6 %%: MB 1D PG Ea %.1f %% at 32 mer; SBM 2D PG-TV Ea %.1f %% / Ep %.1f %% at 81 B-lines; 11 B-lines undersample (Ea %.1f %%).", ...
    g("CYL06","MB",660,32,"1D PG","Ea_Bkg"), g("CYL06","SBM",660,81,"2D PG-TV","Ea_Bkg"), g("CYL06","SBM",660,81,"2D PG-TV","Ep_Bkg"), g("CYL06","SBM",660,11,"2D PG-TV","Ea_Bkg"));
L(end+1) = sprintf("Stiff inclusion (INC0610): contrast %.2f (MB 2D PG, 32 mer) and %.2f (SBM 2D PG, 81 B) vs %.2f true; CNR %.1f / %.1f.", ...
    g("INC0610","MB",660,32,"2D PG","Contrast_Meas"), g("INC0610","SBM",660,81,"2D PG","Contrast_Meas"), g("INC0610","MB",660,32,"2D PG","Contrast_GT"), ...
    g("INC0610","MB",660,32,"2D PG","CNR"), g("INC0610","SBM",660,81,"2D PG","CNR"));
L(end+1) = sprintf("Soft inclusion (INC1006): contrast %.2f (MB 2D PG, 32 mer) and %.2f (SBM 2D PG, 81 B) vs %.2f true at 1515 Hz; %.2f with MB 16 mer at 2000 Hz.", ...
    g("INC1006","MB",660,32,"2D PG","Contrast_Meas"), g("INC1006","SBM",660,81,"2D PG","Contrast_Meas"), g("INC1006","MB",660,32,"2D PG","Contrast_GT"), ...
    g("INC1006","MB",500,16,"2D PG","Contrast_Meas"));
L(end+1) = "1D estimators along meridians are the most accurate on cylindrical media but break down around the soft inclusion (diffraction); use 2D PG / PG-TV for the inclusion maps.";
L(end+1) = "Acquisition time: MB 4/8/16/32 mer = 4/8/16/32 s; SBM 11/21/41/81 B-lines = 3.9/7.4/14.4/28.3 s at 1515 Hz; raster BM 50 x 50 = 25 s.";
b = T(T.Protocol == "BM" & T.Estimator == "2D PG-TV", :);
if ~isempty(b)
    L(end+1) = sprintf("Raster BM 50 x 50 (2D PG-TV, 1515 Hz): Ea %.1f / %.1f %% and Ep %.1f / %.1f %% on CYL10 / CYL06; contrast %.2f (INC1006) and %.2f (INC0610).", ...
        b.Ea_Bkg(b.Medium == "CYL10"), b.Ea_Bkg(b.Medium == "CYL06"), b.Ep_Bkg(b.Medium == "CYL10"), b.Ep_Bkg(b.Medium == "CYL06"), ...
        b.Contrast_Meas(b.Medium == "INC1006"), b.Contrast_Meas(b.Medium == "INC0610"));
end
end
function L = dispText(DT)
g = @(m, p, n, e) DT(DT.Medium == m & DT.Protocol == p & DT.Pattern == n & DT.Estimator == e, :);
a = g("CYL10", "SBM", 41, "2D PG-TV"); b = g("CYL06", "SBM", 41, "2D PG-TV");
c = g("CYL10", "MB", 16, "2D PG-TV"); d = g("CYL06", "MB", 16, "2D PG-TV");
e = g("CYL10", "MB", 16, "1D PG"); f = g("CYL06", "MB", 16, "1D PG");
L = strings(0);
L(end+1) = sprintf("Each sweep frequency uses the speed of the 28-11 power-law fit (the elastic k-Wave medium cannot disperse within one run). Input slopes %.2f (10 %%) and %.2f (6 %%) m/s per kHz.", a.InputSlope_m_s_per_kHz, b.InputSlope_m_s_per_kHz);
L(end+1) = sprintf("SBM 41 B, 2D PG-TV: slope %+.0f %% / %+.0f %%; MB 16 mer 2D PG-TV: %+.0f %% / %+.0f %%; MB 1D PG: %+.0f %% / %+.0f %% (10 %% / 6 %%). Full table per pattern in the report.", ...
    a.SlopeErr_pct, b.SlopeErr_pct, c.SlopeErr_pct, d.SlopeErr_pct, e.SlopeErr_pct, f.SlopeErr_pct);
end
function s = nanStr(v)
if isfinite(v), s = sprintf('%.2f', v); else, s = '-'; end
end
function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
function retitle(D, dateTxt, oldTitle, newSubtitle)
fT = fullfile(D.WorkDir, 'ppt', 'slides', D.Slides(1).file);
tT = fileread(fT);
tT = strrep(tT, 'Experiments: Tuesday, October 6', dateTxt);
tT = strrep(tT, oldTitle, newSubtitle);
fid = fopen(fT, 'w', 'n', 'UTF-8'); fwrite(fid, tT, 'char'); fclose(fid);
end
function p = poster(mp4, outDir)
parts = split(string(mp4), "/"); nm = strjoin(parts(end-4:end), "_"); nm = erase(nm, ".mp4");
p = fullfile(outDir, nm + ".png");
if isfile(p), return; end
v = VideoReader(mp4); v.CurrentTime = 0.4*v.Duration;
imwrite(readFrame(v), p);
end
