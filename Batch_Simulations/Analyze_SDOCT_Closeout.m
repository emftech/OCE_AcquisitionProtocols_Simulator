%% Analyze_SDOCT_Closeout
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (batch layer written with Claude Code)
% Date of creation (DD/MM/YY): 29-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Thesis-style analysis of the SD-OCT close-out simulations
% (Run_AcqSim_SDOCT_Closeout): one long table of metrics per run and
% estimator (accuracy Ea and precision Ep on the background and inclusion
% ROIs of the thesis, CNR, recovered speeds and contrast), elastogram
% panels (MB 4 estimators x 4 meridians, SBM 2 estimators x 4 B-line
% counts), metric-vs-density plots MB vs SBM with matched densities
% (4/8/16/32 meridians <-> 11/21/41/81 B-lines), MB-vs-SBM heatmaps and the
% 1515 vs 2000 Hz inclusion comparison.
% 30-11-2026: full plan coverage (cylinder sweep 1000/1250/1515/2000 Hz with
% every meridian / B-line count, inclusion rows at 1000/1250/2000 Hz, raster
% BM baseline): panels for every period, density curves per frequency,
% contrast and CNR vs frequency, raster BM in the comparisons.
% Output: Results/SDOCT_Closeout_30-11-2026/Summary/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; close all force;
batch_dir = string(fileparts(mfilename("fullpath"))); addpath(batch_dir);
cfg = AcqSim_Config_SDOCT_Closeout(); AcqSim_SetupPaths(cfg);
set(groot, 'DefaultFigureVisible', 'off');
Root = cfg.results_path; Out = Root + "/Summary"; if ~isfolder(Out), mkdir(Out); end
Media = string({cfg.Media.Name});
MBp = [4 8 16 32]; SBp = [11 21 41 81];
EstMB = ["MB_1DPG" "MB_1DPG_TV" "MB_2DPG" "MB_2DPG_TV"]; EstSB = ["SBM_2DPG" "SBM_2DPG_TV"]; EstBM = ["BM_2DPG" "BM_2DPG_TV"];
Lbl = containers.Map({'MB_1DPG','MB_1DPG_TV','MB_2DPG','MB_2DPG_TV','SBM_2DPG','SBM_2DPG_TV','BM_2DPG','BM_2DPG_TV'}, ...
    {'1D PG','1D PG-TV','2D PG','2D PG-TV','2D PG','2D PG-TV','2D PG','2D PG-TV'});
AllT = [1000 800 660 500];   % 1000 / 1250 / 1515 / 2000 Hz

%% 1. Collect
rows = {}; Maps = struct('Medium', {}, 'Protocol', {}, 'T_us', {}, 'Pattern', {}, 'Est', {}, 'E', {}, 'x', {}, 'y', {}, 'GT', {});
for med = Media
    for proto = ["MB" "SBM" "BM"]
        if proto == "MB", d = Root + "/" + med + "/Multimeridian_MB"; pat = "MB_SimResults_*.mat"; ests = EstMB;
        elseif proto == "BM", d = Root + "/" + med + "/Raster_BM"; pat = "Raster_BM_*_SimResults_*.mat"; ests = EstBM;
        else, d = Root + "/" + med + "/SBM"; pat = "SBM_SimResults_*.mat"; ests = EstSB; end
        if ~isfolder(d), continue; end
        files = dir(fullfile(d, "**", pat));
        for i = 1:numel(files)
            S = load(fullfile(files(i).folder, files(i).name), 'Results'); R = S.Results;
            T_us = round(R.Parameters.T_excitation*1e6);
            if proto == "MB"
                n = R.Metadata.Number_Meridians; tAcq = n*cfg.MB.nAscans*(cfg.MB.M_repetitions + cfg.MB.nSyncSamples)*cfg.Ts_OCT;
                dens = find(MBp == n);
            elseif proto == "BM"
                n = R.Metadata.nPositions; tAcq = R.Parameters.TotalAcqTime_ms/1e3; dens = NaN;
            else
                n = R.Metadata.nBscans; tAcq = R.Parameters.TotalAcqTime_ms/1e3; dens = find(SBp == n);
            end
            GT = R.GroundTruth.GT_SpeedMap; Inc = R.GroundTruth.Inc_Mask; Bkg = R.GroundTruth.Bkg_Mask;
            c_bg = mode(round(GT(Bkg), 6)); c_inc = NaN; if any(Inc(:)), c_inc = mode(round(GT(Inc), 6)); end
            for e = ests
                M = R.(e);
                CNR = NaN; cI = NaN; cIsd = NaN; conM = NaN; EaI = NaN; EpI = NaN;
                bk = roi(M.Elastogram_Masked, Bkg);
                if any(Inc(:))   % thesis ROIs (Get_Bkg_ROI_Masks) on the estimator grid
                    EaI = M.AccuracyError.Ea_Inc; EpI = M.PrecisionError.Ep_Inc;
                    ic = roi(M.Elastogram_Masked, Inc); cI = ic.mean; cIsd = ic.std;
                    CNR = abs(bk.mean - ic.mean) / sqrt((bk.std^2 + ic.std^2)/2);   % Compute_CNR_Masks definition
                    conM = ic.mean / bk.mean;
                end
                rows(end+1, :) = {med, proto, T_us, 1e6/T_us, n, dens, Lbl(char(e)), c_bg, c_inc, ...
                    bk.mean, bk.std, M.AccuracyError.Ea_Bkg, M.PrecisionError.Ep_Bkg, bk.cov, ...
                    cI, cIsd, EaI, EpI, CNR, c_inc/c_bg, conM, ...
                    M.FarField.mean, M.FarField.Ea, M.FarField.Ep, tAcq, string(files(i).name)}; %#ok<AGROW>
                Maps(end+1) = struct('Medium', med, 'Protocol', proto, 'T_us', T_us, 'Pattern', n, 'Est', Lbl(char(e)), ...
                    'E', M.Elastogram_Masked, 'x', M.Xaxis_mm, 'y', M.Yaxis_mm, 'GT', []); %#ok<AGROW>
            end
        end
    end
end
vn = {'Medium','Protocol','T_us','f_Hz','Pattern','Density','Estimator','c_bg_GT','c_inc_GT', ...
      'Bkg_mean','Bkg_std','Ea_Bkg','Ep_Bkg','Bkg_Cov','Inc_mean','Inc_std','Ea_Inc','Ep_Inc','CNR', ...
      'Contrast_GT','Contrast_Meas','Far_mean','Far_Ea','Far_Ep','AcqTime_s','File'};
T = cell2table(rows, 'VariableNames', vn); T.Estimator = string(T.Estimator); T.File = string(T.File);
T = sortrows(T, {'Medium','Protocol','T_us','Density','Estimator'});
if isfile(Out + "/SDOCT_Closeout_Sim_Metrics.xlsx"), delete(Out + "/SDOCT_Closeout_Sim_Metrics.xlsx"); end
writetable(T, Out + "/SDOCT_Closeout_Sim_Metrics.xlsx", 'Sheet', 'AllRuns');
save(Out + "/SDOCT_Closeout_Sim_Metrics.mat", 'T', 'Maps', 'cfg');
fprintf('%d rows collected\n', height(T));

%% 2. Elastogram panels (thesis layout), one per medium and period
for med = Media
    for T_us = AllT
        for proto = ["MB" "SBM"]
            sel = Maps(strcmp([Maps.Medium], med) & [Maps.Protocol] == proto & [Maps.T_us] == T_us);
            if isempty(sel), continue; end
            pats = unique([sel.Pattern]); ests = unique(string({sel.Est}), 'stable');
            f = figure('Color', 'w', 'Position', [50 50 300*numel(pats)+120 280*numel(ests)+80]);
            tl = tiledlayout(f, numel(ests), numel(pats), 'TileSpacing', 'compact', 'Padding', 'compact');
            for ie = 1:numel(ests)
                for ip = 1:numel(pats)
                    ax = nexttile(tl);
                    m = sel(string({sel.Est}) == ests(ie) & [sel.Pattern] == pats(ip));
                    if isempty(m), axis(ax, 'off'); continue; end
                    im = imagesc(ax, m.x, m.y, m.E); set(im, 'AlphaData', isfinite(m.E)); axis(ax, 'image'); set(ax, 'YDir', AcqSim_DisplayYDir(), 'Color', [0.15 0.15 0.15]);
                    colormap(ax, turbo); clim(ax, cfg.clim); hold(ax, 'on'); drawEllipse(ax, cfg, med); hold(ax, 'off');
                    r = T(T.Medium == med & T.Protocol == proto & T.T_us == T_us & T.Pattern == pats(ip) & T.Estimator == ests(ie), :);
                    if isfinite(r.CNR(1)), tt = sprintf('c_{bg} %.2f, c_{inc} %.2f, CNR %.1f', r.Bkg_mean(1), r.Inc_mean(1), r.CNR(1));
                    else, tt = sprintf('c %.2f m/s, Ea %.1f %%, Ep %.1f %%', r.Bkg_mean(1), r.Ea_Bkg(1), r.Ep_Bkg(1)); end
                    title(ax, {sprintf('%s · %d %s', ests(ie), pats(ip), ternary(proto == "MB", "mer", "B-lines")), tt}, 'FontSize', 9);
                    set(ax, 'FontSize', 8);
                end
            end
            cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb, 'Phase speed [m/s]');
            title(tl, sprintf('%s · %s · %.0f Hz (T = %d \\mus)', med, proto, 1e6/T_us, T_us), 'FontWeight', 'bold');
            fn = Out + sprintf("/Panel_%s_%s_%dus", med, proto, T_us);
            exportgraphics(f, fn + ".png", 'Resolution', 150); savefig(f, fn + ".fig"); close(f);
        end
    end
end

%% 3. Metrics vs density, MB (solid) vs SBM (dashed), F1 = 660 us
mets = {'Ea_Bkg', 'Ea_{bkg} [%]'; 'Ep_Bkg', 'Ep_{bkg} [%]'; 'Ea_Inc', 'Ea_{inc} [%]'; 'CNR', 'CNR'};
for med = Media
    isInc = any(T.Medium == med & isfinite(T.CNR));
    nm = 2 + 2*isInc;
    f = figure('Color', 'w', 'Position', [50 50 420*nm 420]);
    tl = tiledlayout(f, 1, nm, 'TileSpacing', 'compact');
    for k = 1:nm
        ax = nexttile(tl); hold(ax, 'on');
        for proto = ["MB" "SBM"]
            ests = unique(T.Estimator(T.Medium == med & T.Protocol == proto), 'stable');
            for e = ests.'
                r = T(T.Medium == med & T.Protocol == proto & T.T_us == 660 & T.Estimator == e, :);
                r = sortrows(r, 'Density');
                plot(ax, r.Density, r.(mets{k,1}), ternary(proto == "MB", "-o", "--s"), 'LineWidth', 2, 'DisplayName', proto + " " + e);
            end
        end
        rb = T(T.Medium == med & T.Protocol == "BM" & T.T_us == 660, :);
        for j = 1:height(rb)
            yline(ax, rb.(mets{k,1})(j), ':', "BM 50x50 " + rb.Estimator(j), 'LineWidth', 1.5, 'DisplayName', "raster BM " + rb.Estimator(j));
        end
        set(ax, 'XTick', 1:4, 'XTickLabel', {'4 / 11', '8 / 21', '16 / 41', '32 / 81'}); xlabel(ax, 'MB meridians / SBM B-lines');
        ylabel(ax, mets{k,2}); grid(ax, 'on'); set(ax, 'FontWeight', 'bold');
        if k == 1, legend(ax, 'Location', 'best', 'FontSize', 8); end
    end
    title(tl, sprintf('%s · 1515 Hz · matched densities', med), 'FontWeight', 'bold');
    exportgraphics(f, Out + "/Metrics_vs_Density_" + med + ".png", 'Resolution', 150); savefig(f, Out + "/Metrics_vs_Density_" + med + ".fig"); close(f);
end

%% 4. Heatmaps MB vs SBM (thesis style): 2D PG and 2D PG-TV, density x medium
for mt = ["Ea_Bkg" "Ep_Bkg" "CNR"]
    f = figure('Color', 'w', 'Position', [50 50 1300 520]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact');
    for est = ["2D PG" "2D PG-TV"]
        H = nan(2*numel(Media), 4); yl = strings(0);
        for im = 1:numel(Media)
            for ip = 1:2
                proto = ternary(ip == 1, "MB", "SBM");
                r = sortrows(T(T.Medium == Media(im) & T.Protocol == proto & T.T_us == 660 & T.Estimator == est, :), 'Density');
                if ~isempty(r), H(2*(im-1)+ip, r.Density) = r.(mt); end
                yl(end+1) = Media(im) + " " + proto; %#ok<SAGROW>
            end
        end
        h = heatmap(tl, {'4/11','8/21','16/41','32/81'}, cellstr(yl), round(H, 2)); h.Layout.Tile = find(est == ["2D PG" "2D PG-TV"]);
        h.Title = est + " · " + strrep(mt, '_', ' '); h.Colormap = parula;
    end
    exportgraphics(f, Out + "/Heatmap_MB_vs_SBM_" + mt + ".png", 'Resolution', 150); savefig(f, Out + "/Heatmap_MB_vs_SBM_" + mt + ".fig"); close(f);
end

%% 5. Inclusion: contrast and CNR vs frequency (MB 16 mer / SBM 41 B; 2000 Hz also 32 mer / 81 B)
f = figure('Color', 'w', 'Position', [50 50 1300 820]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact'); Fq = 1e6./AllT;
combos = {"MB", 16, "1D PG", '-o'; "MB", 16, "2D PG", '-s'; "MB", 16, "2D PG-TV", '-d'; "SBM", 41, "2D PG", '--^'; "SBM", 41, "2D PG-TV", '--v'};
for med = ["INC1006" "INC0610"]
    for mt = ["Contrast_Meas" "CNR"]
        ax = nexttile(tl); hold(ax, 'on');
        for k = 1:size(combos, 1)
            r = sortrows(T(T.Medium == med & T.Protocol == combos{k,1} & T.Pattern == combos{k,2} & T.Estimator == combos{k,3}, :), 'f_Hz');
            if isempty(r) || all(~isfinite(r.(mt))), continue; end
            plot(ax, r.f_Hz, r.(mt), combos{k,4}, 'LineWidth', 1.8, 'MarkerSize', 7, 'DisplayName', combos{k,1} + " " + combos{k,3});
        end
        for proto = ["MB" "SBM"]   % 2000 Hz dense patterns
            n = ternary(proto == "MB", 32, 81);
            r = T(T.Medium == med & T.Protocol == proto & T.T_us == 500 & T.Pattern == n & T.Estimator == "2D PG-TV", :);
            if ~isempty(r), plot(ax, r.f_Hz, r.(mt), 'p', 'MarkerSize', 13, 'LineWidth', 1.5, 'DisplayName', sprintf('%s %d, 2D PG-TV', proto, n)); end
        end
        rb = T(T.Medium == med & T.Protocol == "BM" & T.Estimator == "2D PG-TV", :);
        if ~isempty(rb), plot(ax, rb.f_Hz, rb.(mt), 'kh', 'MarkerSize', 13, 'MarkerFaceColor', 'y', 'DisplayName', 'raster BM 50x50, 2D PG-TV'); end
        if mt == "Contrast_Meas"
            g = sortrows(unique(T(T.Medium == med & isfinite(T.Contrast_GT), {'f_Hz','Contrast_GT'}), 'rows'), 'f_Hz');
            plot(ax, g.f_Hz, g.Contrast_GT, 'k-', 'LineWidth', 3, 'DisplayName', 'ground truth');
            ylabel(ax, 'c_{inc} / c_{bg} recovered');
        else, ylabel(ax, 'CNR'); end
        xlabel(ax, 'Frequency [Hz]'); xlim(ax, [900 2100]); set(ax, 'XTick', round(Fq)); grid(ax, 'on'); set(ax, 'FontWeight', 'bold');
        title(ax, med + " · " + ternary(mt == "CNR", "CNR", "contrast")); if mt == "Contrast_Meas", legend(ax, 'Location', 'best', 'FontSize', 7); end
    end
end
title(tl, 'Inclusion recovery vs frequency (wavelength vs ellipse size)', 'FontWeight', 'bold');
exportgraphics(f, Out + "/Contrast_vs_Frequency.png", 'Resolution', 150); savefig(f, Out + "/Contrast_vs_Frequency.fig"); close(f);

%% 5b. Cylinders: Ea and Ep vs density at every frequency (MB 1D PG, MB 2D PG-TV, SBM 2D PG-TV)
for med = ["CYL10" "CYL06"]
    f = figure('Color', 'w', 'Position', [50 50 1500 820]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact');
    cs = {"MB", "1D PG"; "MB", "2D PG-TV"; "SBM", "2D PG-TV"}; cols = lines(4);
    for im = 1:2
        mt = ternary(im == 1, "Ea_Bkg", "Ep_Bkg");
        for k = 1:3
            ax = nexttile(tl); hold(ax, 'on');
            for it = 1:numel(AllT)
                r = sortrows(T(T.Medium == med & T.Protocol == cs{k,1} & T.Estimator == cs{k,2} & T.T_us == AllT(it), :), 'Density');
                if isempty(r), continue; end
                plot(ax, r.Density, r.(mt), '-o', 'Color', cols(it,:), 'LineWidth', 2, 'DisplayName', sprintf('%.0f Hz', 1e6/AllT(it)));
            end
            set(ax, 'XTick', 1:4, 'XTickLabel', ternary(cs{k,1} == "MB", {'4','8','16','32'}, {'11','21','41','81'}), 'YScale', 'log');
            xlabel(ax, ternary(cs{k,1} == "MB", "meridians", "B-lines")); ylabel(ax, strrep(mt, '_', ' ') + " [%]");
            title(ax, cs{k,1} + " " + cs{k,2}); grid(ax, 'on'); set(ax, 'FontWeight', 'bold');
            if im == 1 && k == 1, legend(ax, 'Location', 'best'); end
        end
    end
    title(tl, med + " · accuracy (top) and precision (bottom) vs density at each frequency", 'FontWeight', 'bold');
    exportgraphics(f, Out + "/Metrics_vs_Density_AllFreq_" + med + ".png", 'Resolution', 150); savefig(f, Out + "/Metrics_vs_Density_AllFreq_" + med + ".fig"); close(f);
end

%% 5c. Raster BM panel (2D PG / 2D PG-TV, four media, 1515 Hz)
sel = Maps([Maps.Protocol] == "BM");
if ~isempty(sel)
    f = figure('Color', 'w', 'Position', [50 50 1300 640]);
    tl = tiledlayout(f, 2, numel(Media), 'TileSpacing', 'compact', 'Padding', 'compact');
    for est = ["2D PG" "2D PG-TV"]
        for med = Media
            ax = nexttile(tl); m = sel(strcmp([sel.Medium], med) & string({sel.Est}) == est);
            if isempty(m), axis(ax, 'off'); continue; end
            im = imagesc(ax, m.x, m.y, m.E); set(im, 'AlphaData', isfinite(m.E)); axis(ax, 'image'); set(ax, 'YDir', AcqSim_DisplayYDir(), 'Color', [0.15 0.15 0.15]);
            colormap(ax, turbo); clim(ax, cfg.clim); hold(ax, 'on'); drawEllipse(ax, cfg, med); hold(ax, 'off');
            r = T(T.Medium == med & T.Protocol == "BM" & T.Estimator == est, :);
            if isfinite(r.CNR(1)), tt = sprintf('c_{bg} %.2f, c_{inc} %.2f, CNR %.1f', r.Bkg_mean(1), r.Inc_mean(1), r.CNR(1));
            else, tt = sprintf('c %.2f m/s, Ea %.1f %%, Ep %.1f %%', r.Bkg_mean(1), r.Ea_Bkg(1), r.Ep_Bkg(1)); end
            title(ax, {med + " · " + est, tt}, 'FontSize', 9); set(ax, 'FontSize', 8);
        end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb, 'Phase speed [m/s]');
    title(tl, 'Raster BM 50 x 50 baseline · 1515 Hz', 'FontWeight', 'bold');
    exportgraphics(f, Out + "/Panel_RasterBM_660us.png", 'Resolution', 150); savefig(f, Out + "/Panel_RasterBM_660us.fig"); close(f);
end

%% 6. Acquisition time vs density
f = figure('Color', 'w', 'Position', [50 50 620 420]); ax = axes(f); hold(ax, 'on');
for proto = ["MB" "SBM"]
    r = unique(T(T.Protocol == proto & T.T_us == 660, {'Density','AcqTime_s'}), 'rows');
    plot(ax, r.Density, r.AcqTime_s, ternary(proto == "MB", "-o", "--s"), 'LineWidth', 2.5, 'DisplayName', proto);
end
rb = unique(T.AcqTime_s(T.Protocol == "BM"));
if ~isempty(rb), yline(ax, rb(1), 'k:', sprintf('raster BM 50x50 (%.0f s)', rb(1)), 'LineWidth', 2, 'DisplayName', 'raster BM 50x50'); end
set(ax, 'XTick', 1:4, 'XTickLabel', {'4 / 11','8 / 21','16 / 41','32 / 81'}, 'YScale', 'log'); grid(ax, 'on');
xlabel(ax, 'MB meridians / SBM B-lines'); ylabel(ax, 'Acquisition time [s]'); legend(ax); title(ax, 'Acquisition time at 1515 Hz (SD-OCT, 50 kHz)');
set(ax, 'FontWeight', 'bold'); exportgraphics(f, Out + "/AcqTime_vs_Density.png", 'Resolution', 150); close(f);

%% 6b. Dispersion on the cylinders: c(f) recovered vs input (MB 16 mer, SBM 41 B)
f = figure('Color', 'w', 'Position', [50 50 1250 480]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact'); DispRows = {};
for med = ["CYL10" "CYL06"]
    ax = nexttile(tl); hold(ax, 'on');
    sp = cfg.Speed; mat = cfg.Media(string({cfg.Media.Name}) == med).Bkg;
    [fi, io] = sort(1e6./[sp.T_us]); ci = [sp.(mat)]; ci = ci(io);
    plot(ax, fi, ci, 'k-', 'LineWidth', 3, 'DisplayName', 'input c(f) (28-11 power law)');
    combos = {"MB", 16, "1D PG", '-o'; "MB", 16, "2D PG", '-s'; "MB", 16, "2D PG-TV", '-d'; "SBM", 41, "2D PG", '--^'; "SBM", 41, "2D PG-TV", '--v'};
    for k = 1:size(combos, 1)
        r = sortrows(T(T.Medium == med & T.Protocol == combos{k,1} & T.Pattern == combos{k,2} & T.Estimator == combos{k,3}, :), 'f_Hz');
        if height(r) < 2, continue; end
        plot(ax, r.f_Hz, r.Bkg_mean, combos{k,4}, 'LineWidth', 1.8, 'MarkerSize', 7, 'DisplayName', combos{k,1} + " " + combos{k,3});
    end
    pin = polyfit(fi/1e3, ci, 1);
    for proto = ["MB" "SBM"]   % slope table for every pattern and estimator
        for e = unique(T.Estimator(T.Medium == med & T.Protocol == proto), 'stable').'
            for n = unique(T.Pattern(T.Medium == med & T.Protocol == proto)).'
                r = sortrows(T(T.Medium == med & T.Protocol == proto & T.Pattern == n & T.Estimator == e, :), 'f_Hz');
                if height(r) < 2, continue; end
                pf = polyfit(r.f_Hz/1e3, r.Bkg_mean, 1);
                DispRows(end+1, :) = {med, proto, n, e, height(r), pf(1), pin(1), 100*(pf(1)/pin(1) - 1), ...
                    100*mean(abs(r.Bkg_mean - interp1(fi, ci, r.f_Hz))./interp1(fi, ci, r.f_Hz))}; %#ok<SAGROW>
            end
        end
    end
    xlabel(ax, 'Frequency [Hz]'); ylabel(ax, 'Phase speed [m/s]'); title(ax, med); grid(ax, 'on'); set(ax, 'FontWeight', 'bold');
    legend(ax, 'Location', 'northwest', 'FontSize', 8);
end
title(tl, 'Dispersion recovered by each protocol / estimator (cylinders)', 'FontWeight', 'bold');
exportgraphics(f, Out + "/Dispersion_Cylinders.png", 'Resolution', 150); savefig(f, Out + "/Dispersion_Cylinders.fig"); close(f);
if ~isempty(DispRows)
    DT = cell2table(DispRows, 'VariableNames', {'Medium','Protocol','Pattern','Estimator','N_freq','Slope_m_s_per_kHz','InputSlope_m_s_per_kHz','SlopeErr_pct','MeanAbsErr_pct'});
    writetable(DT, Out + "/SDOCT_Closeout_Sim_Metrics.xlsx", 'Sheet', 'Dispersion');
    save(Out + "/SDOCT_Closeout_Sim_Metrics.mat", 'DT', '-append');
end

%% 7. Compact summary tables (xlsx sheets)
S2 = T(T.Estimator == "2D PG-TV", {'Medium','Protocol','f_Hz','Pattern','Bkg_mean','Ea_Bkg','Ep_Bkg','Inc_mean','Ea_Inc','CNR','Contrast_GT','Contrast_Meas','AcqTime_s'});
writetable(S2, Out + "/SDOCT_Closeout_Sim_Metrics.xlsx", 'Sheet', '2DPG_TV');
fprintf('Analysis done: %s\n', Out);

%% ------------------------------------------------------------------------
function S = roi(E, Mask)
Mask = imresize(logical(Mask), size(E), 'nearest'); v = E(Mask & isfinite(E));
S = struct('mean', mean(v), 'std', std(v), 'cov', numel(v)/max(1, nnz(Mask))*100);
end
function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
function drawEllipse(ax, cfg, med)
if ~startsWith(med, "INC"), return; end
t = linspace(0, 2*pi, 200); e = cfg.Ellipse;
plot(ax, e.center_x_mm + e.size_x_mm*cos(t), e.center_y_mm + e.size_y_mm*sin(t), 'w--', 'LineWidth', 1.2);
plot(ax, 1.5*cos(t), 1.5*sin(t), 'w:', 'LineWidth', 1);
end
