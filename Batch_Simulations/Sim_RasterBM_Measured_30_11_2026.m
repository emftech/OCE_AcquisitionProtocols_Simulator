%% Sim_RasterBM_Measured_30_11_2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation (DD/MM/YY): 17-12-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Raster BM (continuous scanning, drive NOT synchronized to the scan) on the
% soft-inclusion medium with the MEASURED speeds and inclusion position
% (INC1006M of Run_AcqSim_Raster_30_11_2026), synthesized in the galvo frame
% (the thesis-orientation field rotated by 180 deg) so that the fast scan runs
% along +x as in the experiment, with the
% acquisition of 30-11-2026 taken from the measured runs:
%   SetA (as IN06en10): 21 B-scans x 350 A-lines, M = 16
%   SetB (as IE06en10): 31 B-scans x 350 A-lines, M = 64
%   sweep starts = measured sidecar timestamps (8.4 ms sweeps, batch gaps),
%   A-line period Ts = 20 us inside each sweep (physical time).
% Wave: steady-state phasor of the continuous k-Wave drive
% (Run_AcqSim_Raster_30_11_2026, protocol SBM). The generator runs on its
% own clock: phase = w (1 + eps) t. Sweep of eps: 0, measured, +-10x measured.
% Displacement phase per A-line and sweep = A Re{U e^{i w (1+eps) t}} + bulk
% per sweep + white phase noise, with A and the noise set to the measured
% amplitude / residual of the 1000 Hz runs.
% Processing as for the experiment: per-pixel LS fit with bulk per sweep,
% eps estimated by maximum outward cylindrical coherence and removed,
% 100 x 100 grid (movmean 5 A-lines + decimation, spline), 2D PG / PG-TV,
% kernel 11 px = 1.3 mm. Two time models in the fit: 'aline' (physical,
% sweep start + (x-1) Ts) and 'sweep' (sweep start only, as the experiment
% needed), to show what each produces on physically timed data.
% Moving-beam (Doppler) check: the apparent wavenumber along x on the left and
% right of the source (rows within 1.2 mm of it), in the simulation and in the
% measured runs processed with both time models. With physical 20 us timing,
% processing with the sweep-start time adds k_D = w / v_scan (v_scan = 12 mm / (N_A Ts))
% with opposite signs on the two sides.
% Output: Results/SDOCT_Measured_30-11-2026/RasterBM_Sim.mat, Sim_RasterBM.csv, RasterBM_Doppler.csv
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); T = fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)');
addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing')));
B = [jbo_paths('sim_results') '/SDOCT_Measured_30-11-2026'];
D = fullfile(L,'SD-OCT-1310nm','Data','Inclusions 30-11-2026'); RR = fullfile(L,'SD-OCT-1310nm','Results','Inclusions_30-11-2026_RasterBM');
set(0,'DefaultFigureVisible','off'); rng(30112026);
Ts = 20e-6; nA = 350; Grid = 100; Ell = struct('SetA', [-3.73 -2.00 2.25 1.5], 'SetB', [-2.40 -2.92 2.25 1.5]);   % galvo frame
Set = struct('Name', {"SetA","SetB"}, 'nB', {21, 31}, 'M', {16, 64}, ...
    'Ref1000', {"IN06en10_BM_1000Hz_NB21_M16_40mV_r1", "IE06en10_BM_1000Hz_NB31_M64_65mV_r1"}, ...
    'Ref1515', {"IN06en10_BM_1515Hz_NB21_M16_80mV_r1", "IE06en10_BM_1515Hz_NB31_M64_140mV_r1"});
Rows = {}; Store = struct(); Dop = {};
for Tu = [1000 660]
    gt = [5.40 3.20]; if Tu == 660, gt = [5.35 3.65]; end
    for s = 1:2
        S = Set(s); ref = S.Ref1000; if Tu == 660, ref = S.Ref1515; end; e = Ell.(S.Name);
        H = load(fullfile(B, S.Name, 'INC1006M', sprintf('Harmonic_Phasor_%dus.mat', Tu)), 'Harm'); H = H.Harm;
        f = 1/H.T_excitation; w = 2*pi*f; Ug = H.U_ndgrid.'; xs = H.x_mm(:)'; ys = H.y_mm(:)';   % meshgrid: rows = y
        J = jsondecode(fileread(fullfile(D, ref + "_BM_tiempos.json"))); tsw = reshape(J.clusters(1).sweep_start_s, S.M, S.nB); tsw = tsw - tsw(1);
        x = linspace(-6, 6, nA); y = linspace(-6, 6, S.nB); [X, Y] = meshgrid(x, y);
        Ut = interp2(xs, ys, Ug, -X, -Y, 'spline'); r = hypot(X, Y);   % galvo frame = thesis frame rotated 180 deg
        Ut = Ut/median(abs(Ut(r > 1.5 & r < 5)));                         % unit median amplitude in the background ring
        % measured amplitude and residual (1000 Hz reference run of this setting)
        Qe = load(fullfile(RR, char(S.Ref1000), 'Results_Raster.mat'), 'Info'); epsMeas = Qe.Info.Eps.ppm;
        Amp = 0.2; sig = 0.45;                                            % rad: median |U| and phase residual of the measured IN/IE 1000 Hz runs
        for epsv = unique([0 epsMeas -10*abs(epsMeas) 10*abs(epsMeas)])
            Dm = zeros(S.nB, nA, S.M);
            for b = 1:S.nB
                t = tsw(:,b)' + (0:nA-1)'*Ts;                             % physical time [nA x M]
                Dm(b,:,:) = Amp*real(Ut(b,:).' .* exp(1j*w*(1 + epsv*1e-6)*t)) + 0.3*randn(1,S.M) + sig*randn(nA, S.M);
            end
            for tm = ["aline" "sweep"]
                U = complex(nan(S.nB, nA));
                for b = 1:S.nB
                    t = repmat(tsw(:,b)', nA, 1); if tm == "aline", t = t + (0:nA-1)'*Ts; end
                    U(b,:) = fitBM(squeeze(Dm(b,:,:)), t, w);
                end
                % eps estimate (outward cylindrical coherence, source at the origin as in the medium)
                tB = mean(tsw, 1)'; tt = repmat(tB - tB(1), 1, nA); ok = r > 2 & r < 5.5; u = U(ok)./abs(U(ok)); wg = abs(U(ok)); rq = r(ok); tq = tt(ok);
                ppm = -300:2:300; if abs(epsv) > 250, ppm = -1.2*abs(epsv):2:1.2*abs(epsv); end
                kk = 0.2:0.01:4; Coh = zeros(numel(ppm),1);
                for i = 1:numel(ppm)
                    ui = u.*exp(-1j*w*ppm(i)*1e-6*tq);
                    Coh(i) = max(max(abs(sum(wg.*ui.*exp(1j*rq*kk),1)), abs(sum(wg.*conj(ui).*exp(1j*rq*kk),1))))/sum(wg);
                end
                [~, i] = max(Coh); eh = ppm(i); U = U.*exp(-1j*w*eh*1e-6*tt);
                if epsv == epsMeas, [kL, kR] = kLR(U, x, y, [0 0]); Dop(end+1,:) = {'sim', S.Name, round(f), char(tm), kL, kR, w/abs(kL)/1e3, w/abs(kR)/1e3, gt(1)}; end %#ok<AGROW>
                % grid preparation and estimators (as for the experiment)
                Vs = movmean(U, round(nA/Grid), 2); ix = round(linspace(1, nA, Grid));
                [Uq, xq, yq] = SBM_InterpolateSquare(Vs(:, ix), linspace(x(ix(1)), x(ix(end)), Grid), y, 'spline', Grid);
                [Xq, Yq] = meshgrid(xq, yq); Uq(hypot(Xq, Yq) < 1.5) = NaN; ws = warning('off','all');
                O = OCE_PG2D(Uq, xq, yq, 1/Ts, f, 'InputIsPhasor', true, 'KernelSize_px', 11, 'R2Threshold', .7, 'SpeedLimits', [.5 40], ...
                    'MuTVRel', .1, 'TVIterations', 500, 'Verbose', false); warning(ws);
                for est = ["PG" "TV"]
                    E = O.Elastogram_2DPG_Masked; if est == "TV", E = O.Elastogram_2DPG_TV_Masked; end
                    a = st(E, xq, yq, e, gt);
                    Rows(end+1,:) = [{S.Name, round(f), char(tm), epsv, eh, char(est), S.nB, S.M, tsw(end) + 8.4e-3}, a]; %#ok<SAGROW>
                end
                k = sprintf('%s_%d_%s_eps%d', S.Name, round(f), tm, round(epsv)); k = strrep(k, '-', 'm');
                Store.(k) = struct('U', U, 'x', x, 'y', y, 'Uq', Uq, 'xq', xq, 'yq', yq, 'TV', O.Elastogram_2DPG_TV_Masked, 'PG', O.Elastogram_2DPG_Masked, ...
                    'eps_true', epsv, 'eps_est', eh, 'TimeModel', tm, 'gt', gt);
                fprintf('%s %d Hz %s eps %g -> est %g ppm | TV bg %.2f inc %.2f ratio %.2f CNR %.2f\n', S.Name, round(f), tm, epsv, eh, Rows{end,12}, Rows{end,15}, Rows{end,17}, Rows{end,19});
            end
        end
    end
end
C = cell2table(Rows, 'VariableNames', {'Setting','f_Hz','TimeModel','eps_true_ppm','eps_est_ppm','Estimator','nB','M','AcqTime_s', ...
    'c_bg_true','c_inc_true','c_bg','Ea_bg','Ep_bg','c_inc','Ea_inc','ratio','ratio_true','CNR','bg_mm2','inc_mm2'});
for v = 10:21, C.(v) = round(C.(v), 3); end
writetable(C, fullfile(B, 'Sim_RasterBM.csv'));
% measured runs, both time models
for s = 1:2, for Tu = [1000 660]
    S = Set(s); ref = S.Ref1000; if Tu == 660, ref = S.Ref1515; end; gt = [5.40 3.20]; if Tu == 660, gt = [5.35 3.65]; end
    for tm = ["sweep" "aline"]
        fo = RR; if tm == "aline", fo = [RR '_AlineTiming']; end
        Q = load(fullfile(fo, char(ref), 'Results_Raster.mat'), 'U', 'x', 'y', 'Info'); w = 2*pi*Q.Info.f_Hz;
        [kL, kR] = kLR(Q.U, Q.x, Q.y, Q.Info.Source_mm); Dop(end+1,:) = {'measured', S.Name, round(Q.Info.f_Hz), char(tm), kL, kR, w/abs(kL)/1e3, w/abs(kR)/1e3, gt(1)}; %#ok<AGROW>
    end
end, end
Dop = cell2table(Dop, 'VariableNames', {'Source','Setting','f_Hz','TimeModel','kLeft_radpermm','kRight_radpermm','cLeft_mps','cRight_mps','c_bg_ref'});
vscan = 12/(nA*Ts)/1e3;                                                   % m/s
Dop.kD_radpermm = 2*pi*Dop.f_Hz/(vscan*1e3); Dop.k_true_radpermm = 2*pi*Dop.f_Hz./(Dop.c_bg_ref*1e3);
Dop.c_pred_slow = 2*pi*Dop.f_Hz./((Dop.k_true_radpermm + Dop.kD_radpermm)*1e3); Dop.c_pred_fast = 2*pi*Dop.f_Hz./(abs(Dop.k_true_radpermm - Dop.kD_radpermm)*1e3);
writetable(Dop, fullfile(B, 'RasterBM_Doppler.csv')); disp(Dop); fprintf('v_scan = %.2f m/s\n', vscan); save(fullfile(B, 'RasterBM_Sim.mat'), 'Store', 'C', '-v7.3'); disp(C);

function [kL, kR] = kLR(U, x, y, s0)
% median phase slope along x (rad/mm) left and right of the source, rows within 1.2 mm of it
rows = find(abs(y - s0(2)) <= 1.2); sL = []; sR = [];
for b = rows(:)'
    u = movmean(U(b,:), 9, 'omitnan');
    for side = [-1 1]
        m = (side*(x - s0(1)) >= 1.5) & (side*(x - s0(1)) <= 5.5) & isfinite(u);
        if nnz(m) < 40, continue, end
        p = polyfit(x(m), unwrap(angle(u(m))), 1);
        if side < 0, sL(end+1) = p(1); else, sR(end+1) = p(1); end %#ok<AGROW>
    end
end
kL = median(sL); kR = median(sR); if isempty(sL), kL = NaN; end; if isempty(sR), kR = NaN; end
end
function u = fitBM(d, t, w)
[nA, M] = size(d); beta = zeros(1, M); u = complex(nan(1, nA));
for it = 1:4
    Rm = nan(nA, M);
    for a = 1:nA
        yv = d(a,:) - beta; A = [cos(w*t(a,:))' sin(w*t(a,:))' ones(M,1)]; p = A\yv'; Rm(a,:) = (A*p)' - p(3);
        if it == 4, u(a) = p(1) - 1j*p(2); end
    end
    beta = median(d - Rm - median(d - Rm, 2), 1);
end
end
function a = st(E, x, y, e, gt)
[X, Y] = meshgrid(x, y); rs = hypot(X, Y); v = isfinite(E) & rs >= 1.5; r = ((X-e(1))/e(3)).^2 + ((Y-e(2))/e(4)).^2;
bg = v & rs <= 5 & r >= 1.69; in = v & r <= 1; b = E(bg); s = E(in); m = mean(b); dA = mean(diff(x))*mean(diff(y));
a = {gt(1), gt(2), median(b), 100*abs(m-gt(1))/gt(1), 100*std(b)/m, median(s), 100*abs(mean(s)-gt(2))/gt(2), median(s)/median(b), gt(2)/gt(1), ...
    abs(m-mean(s))/sqrt((var(b)+var(s))/2), nnz(bg)*dA, nnz(in)*dA};
end
