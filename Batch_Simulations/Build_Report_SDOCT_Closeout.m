%% Build_Report_SDOCT_Closeout
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation (DD/MM/YY): 29-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LaTeX report of the SD-OCT close-out simulations. Writes the generated
% parts (tables, figure blocks) next to the hand-written main file
% Reports/SDOCT_Closeout_Sims/SDOCT_Closeout_Simulations.tex and compiles
% it with pdflatex (twice). Every number comes from
% Results/SDOCT_Closeout_30-11-2026/Summary/SDOCT_Closeout_Sim_Metrics.mat
% (Analyze_SDOCT_Closeout).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; close all force;
Repo = string(fileparts(fileparts(mfilename("fullpath"))));
Rep  = Repo + "/Reports/SDOCT_Closeout_Sims"; if ~isfolder(Rep), mkdir(Rep); end
Sum  = Repo + "/Results/SDOCT_Closeout_30-11-2026/Summary";
S = load(Sum + "/SDOCT_Closeout_Sim_Metrics.mat", 'T', 'DT'); T = S.T; DT = S.DT;
AllT = [1000 800 660 500];
Media = ["CYL10" "CYL06" "INC1006" "INC0610"];

%% Tables: one per medium (all runs, all estimators)
for med = Media
    isInc = startsWith(med, "INC");
    R = T(T.Medium == med, :);
    R = sortrows(R, {'Protocol','T_us','Density','Estimator'}, {'ascend','descend','ascend','ascend'});
    fid = fopen(Rep + "/tab_" + med + ".tex", 'w', 'n', 'UTF-8');
    if isInc
        fprintf(fid, '\\begin{longtable}{llrlrrrrrrr}\n\\toprule\nProt. & $f$ [Hz] & Pattern & Estimator & $\\bar c_{bg}$ & $E_a^{bg}$ [\\%%] & $E_p^{bg}$ [\\%%] & $\\bar c_{inc}$ & $E_a^{inc}$ [\\%%] & CNR & $c_{inc}/c_{bg}$ \\\\\n\\midrule\\endhead\n');
    else
        fprintf(fid, '\\begin{longtable}{llrlrrrrr}\n\\toprule\nProt. & $f$ [Hz] & Pattern & Estimator & $\\bar c$ [m/s] & $E_a$ [\\%%] & $E_p$ [\\%%] & Coverage [\\%%] & $t_{acq}$ [s] \\\\\n\\midrule\\endhead\n');
    end
    for i = 1:height(R)
        r = R(i, :);
        if r.Protocol == "BM", pat = sprintf('%dx%d', r.Pattern, r.Pattern);
        else, pat = sprintf('%d %s', r.Pattern, ternary(r.Protocol == "MB", "mer", "B")); end
        if isInc
            fprintf(fid, '%s & %.0f & %s & %s & %.2f & %.1f & %.1f & %.2f & %.1f & %.2f & %.2f \\\\\n', r.Protocol, r.f_Hz, pat, r.Estimator, ...
                r.Bkg_mean, r.Ea_Bkg, r.Ep_Bkg, r.Inc_mean, r.Ea_Inc, r.CNR, r.Contrast_Meas);
        else
            fprintf(fid, '%s & %.0f & %s & %s & %.2f & %.1f & %.1f & %.0f & %.1f \\\\\n', r.Protocol, r.f_Hz, pat, r.Estimator, ...
                r.Bkg_mean, r.Ea_Bkg, r.Ep_Bkg, r.Bkg_Cov, r.AcqTime_s);
        end
    end
    gt = sprintf('Ground truth: $c_{bg}$ = %.2f m/s at 1515 Hz', R.c_bg_GT(find(R.T_us == 660, 1)));
    if isInc, gt = sprintf('%s, $c_{inc}$ = %.2f m/s, $c_{inc}/c_{bg}$ = %.2f', gt, R.c_inc_GT(find(R.T_us == 660, 1)), R.Contrast_GT(find(R.T_us == 660, 1))); end
    fprintf(fid, '\\bottomrule\n\\caption{%s: all runs and estimators. %s.}\\label{tab:%s}\n\\end{longtable}\n', med, gt, med);
    fclose(fid);
end

%% Compact MB-vs-SBM table at matched densities (2D PG-TV, 1515 Hz)
fid = fopen(Rep + "/tab_matched.tex", 'w', 'n', 'UTF-8');
fprintf(fid, '\\begin{tabular}{lcrrrrrr}\n\\toprule\nMedium & Density (mer / B) & \\multicolumn{3}{c}{MB 2D PG-TV} & \\multicolumn{3}{c}{SBM 2D PG-TV} \\\\\n');
fprintf(fid, ' & & $E_a$ [\\%%] & $E_p$ [\\%%] & CNR & $E_a$ [\\%%] & $E_p$ [\\%%] & CNR \\\\\n\\midrule\n');
for med = Media
    for d = 1:4
        a = T(T.Medium == med & T.Protocol == "MB" & T.T_us == 660 & T.Density == d & T.Estimator == "2D PG-TV", :);
        b = T(T.Medium == med & T.Protocol == "SBM" & T.T_us == 660 & T.Density == d & T.Estimator == "2D PG-TV", :);
        if isempty(a) || isempty(b), continue; end
        fprintf(fid, '%s & %d / %d & %.1f & %.1f & %s & %.1f & %.1f & %s \\\\\n', ternary(d == 1, med, ""), a.Pattern, b.Pattern, ...
            a.Ea_Bkg, a.Ep_Bkg, cnr(a.CNR), b.Ea_Bkg, b.Ep_Bkg, cnr(b.CNR));
    end
    if med ~= Media(end), fprintf(fid, '\\midrule\n'); end
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n'); fclose(fid);

%% Cylinders: accuracy / precision at every frequency (MB 1D PG, MB 2D PG-TV, SBM 2D PG-TV)
fid = fopen(Rep + "/tab_freq.tex", 'w', 'n', 'UTF-8');
fprintf(fid, '\\begin{longtable}{llrrrrrrr}\n\\toprule\nMedium & $f$ [Hz] & Density & \\multicolumn{2}{c}{MB 1D PG} & \\multicolumn{2}{c}{MB 2D PG-TV} & \\multicolumn{2}{c}{SBM 2D PG-TV} \\\\\n');
fprintf(fid, ' & & (mer / B) & $E_a$ & $E_p$ & $E_a$ & $E_p$ & $E_a$ & $E_p$ \\\\\n\\midrule\\endhead\n');
for med = ["CYL10" "CYL06"]
    for T_us = AllT
        for d = 1:4
            a = T(T.Medium == med & T.Protocol == "MB" & T.T_us == T_us & T.Density == d & T.Estimator == "1D PG", :);
            b = T(T.Medium == med & T.Protocol == "MB" & T.T_us == T_us & T.Density == d & T.Estimator == "2D PG-TV", :);
            c = T(T.Medium == med & T.Protocol == "SBM" & T.T_us == T_us & T.Density == d & T.Estimator == "2D PG-TV", :);
            if isempty(a) || isempty(c), continue; end
            fprintf(fid, '%s & %s & %d / %d & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f \\\\\n', ternary(T_us == AllT(1) && d == 1, med, ""), ...
                ternary(d == 1, sprintf('%.0f', 1e6/T_us), ""), a.Pattern, c.Pattern, a.Ea_Bkg, a.Ep_Bkg, b.Ea_Bkg, b.Ep_Bkg, c.Ea_Bkg, c.Ep_Bkg);
        end
        fprintf(fid, '\\addlinespace\n');
    end
    if med == "CYL10", fprintf(fid, '\\midrule\n'); end
end
fprintf(fid, '\\bottomrule\n\\caption{Cylinders at every frequency of the plan sweep: background accuracy $E_a$ and precision $E_p$ [\\%%] per density.}\\label{tab:freq}\n\\end{longtable}\n');
fclose(fid);

%% Dispersion slopes (every pattern and estimator)
fid = fopen(Rep + "/tab_dispersion.tex", 'w', 'n', 'UTF-8');
fprintf(fid, '\\begin{longtable}{lllrrrr}\n\\toprule\nMedium & Protocol & Estimator & Pattern & slope [m/s/kHz] & slope error [\\%%] & mean $|$err$|$ [\\%%] \\\\\n\\midrule\\endhead\n');
D = sortrows(DT, {'Medium','Protocol','Estimator','Pattern'}, {'descend','ascend','ascend','ascend'});
for i = 1:height(D)
    fprintf(fid, '%s & %s & %s & %d & %.3f & %+.1f & %.1f \\\\\n', D.Medium(i), D.Protocol(i), D.Estimator(i), D.Pattern(i), D.Slope_m_s_per_kHz(i), D.SlopeErr_pct(i), D.MeanAbsErr_pct(i));
end
fprintf(fid, '\\bottomrule\n\\caption{Dispersion recovered on the cylinders (1000--2000 Hz, linear fit). Input slopes: %.3f (CYL10) and %.3f (CYL06) m/s per kHz.}\\label{tab:disp}\n\\end{longtable}\n', ...
    D.InputSlope_m_s_per_kHz(find(D.Medium == "CYL10", 1)), D.InputSlope_m_s_per_kHz(find(D.Medium == "CYL06", 1)));
fclose(fid);

%% Figure blocks
fid = fopen(Rep + "/figs_panels.tex", 'w', 'n', 'UTF-8');
for med = Media
    for T_us = AllT
        for proto = ["MB" "SBM"]
            f = sprintf("Panel_%s_%s_%dus.png", med, proto, T_us);
            if ~isfile(Sum + "/" + f), continue; end
            fprintf(fid, '\\begin{figure}[p]\\centering\\includegraphics[width=\\textwidth,height=0.85\\textheight,keepaspectratio]{%s}\n', "../../Results/SDOCT_Closeout_30-11-2026/Summary/" + f);
            fprintf(fid, '\\caption{%s, %s, %.0f Hz: masked elastograms ($R^2 \\geq 0.7$, near field $r < 1.5$ mm blanked). White dashed: ellipse; dotted: blank.}\n\\end{figure}\n', med, proto, 1e6/T_us);
        end
    end
end
fclose(fid);

%% Compile
old = cd(Rep);
for k = 1:2
    [st, out] = system('/Library/TeX/texbin/pdflatex -interaction=nonstopmode SDOCT_Closeout_Simulations.tex');
end
cd(old);
if st ~= 0, disp(out(max(1, end-3000):end)); error('pdflatex failed'); end
fprintf('Report: %s/SDOCT_Closeout_Simulations.pdf\n', Rep);

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
function s = cnr(v)
if isfinite(v), s = sprintf('%.2f', v); else, s = '--'; end
end
