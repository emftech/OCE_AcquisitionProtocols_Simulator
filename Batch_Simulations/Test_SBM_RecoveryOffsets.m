%% Test_SBM_RecoveryOffsets (29-11-2026): thesis vs plain row offsets in the SBM recovery
cfg0 = AcqSim_Config_SDOCT_Closeout(); AcqSim_SetupPaths(cfg0); set(groot, 'DefaultFigureVisible', 'off');
for lin = [false true]
    cfg = cfg0; cfg.c_ref = 7.06; cfg.MediumLabel = "Cylindrical";
    cfg.MediumConfig = struct('background_speed', 7.06, 'density', cfg.rho, 'apply_smoothing', false, 'sigma_smooth_mm', 0, ...
        'inclusions', struct('type',{},'center_x_mm',{},'center_y_mm',{},'size_x_mm',{},'size_y_mm',{},'angle_deg',{},'speed',{}));
    cfg.SBM.LinearOffsets = lin;
    cfg.results_path = cfg0.results_path + "/_Test_RecoveryOffsets/" + string(lin);
    if ~exist('W', 'var'), W = AcqSim_WaveProp(cfg, 660e-6, "SBM"); end
    for nb = [21 41]
        R = AcqSim_SBM_SingleRun(cfg, W, nb, "test");
        M = R.SBM_2DPG;
        fprintf('LINEAR=%d NB=%d  Ea_bkg %.2f  Ep_bkg %.2f\n', lin, nb, M.AccuracyError.Ea_Bkg, M.PrecisionError.Ep_Bkg);
    end
end
