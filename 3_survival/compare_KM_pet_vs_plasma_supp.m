function ABC_table_KM = compare_KM_pet_vs_plasma_supp(group)
% ABC_table_KM = compare_KM_pet_vs_plasma_supp(group)
%
% Supplementary figure: Kaplan-Meier cumulative incidence, biomarker vs
% amyloid PET reference, one row per biomarker family, in the same
% column/row order and title style as the article figures and as
% KM_Density_survival_biomarkers.m (Table 4):
%   Row 1: PET amyloid (ref) | CSF p-tau/Abeta42
%   Row 2: PET amyloid (ref) | Plasma p-tau217 | Plasma p-tau217/Abeta42
%   Row 3: PET amyloid (ref) | Plasma p-tau181
%
% Unlike the article figures (where the PET reference is used only
% internally, not plotted), here the PET-stratified KM curve is shown
% explicitly as the first panel of each row, so the reference itself is
% visible in the supplementary material.
%
% Input:
%   group - 1: CU to MCI transition (CN/SMC)
%           2: MCI to Dementia transition (EMCI/LMCI)
%
% Output:
%   ABC_table_KM - table with bootstrap ABC-KM results, one row per
%                  biomarker (PET reference excluded), columns for A+,
%                  A- and Sum, each reported as bootstrap mean (SD) over
%                  N_BOOT resamples. Also saved to CSV.
%
% -------------------------------------------------------------------------
% Author: Carlos Platero (with the assistance of Claude, Anthropic)
% Affiliation: Universidad Politecnica de Madrid (UPM)
% Contact: carlos.platero@upm.es
%
% Companion code for the article:
%   "ABC-in-disease-time: metrics for the discrete and continuous
%   validation of biomarkers in disease progression, applied to fluid
%   amyloid burden biomarkers versus amyloid PET"
%
% Repository: https://github.com/cplatero/plasmaAD
% -------------------------------------------------------------------------
%

addpath('../utils/');
warning('off');

% --- Thresholds ---
TH = struct('PET', 0, 'pT217', 0.183, 'pT217_AB42', 0.0073, 'CSF_ptau_AB', 0.021, 'pT181', 14.46);

% --- KM parameters ---
MAX_CONVERT_TIME = 4;

% --- Bootstrap parameters (ABC-KM confidence intervals) ---
N_BOOT    = 200;
BOOT_SEED = 42;
rng(BOOT_SEED, 'twister');   % set once so all biomarkers use consecutive,
                              % reproducible draws from the same stream

clc;

% --- Load and prepare data ---
ADNI_data = prepare_all_biomarkers_data(group);
ADNI_bl   = ADNI_data(ADNI_data.M == 0, :);

TITLE_COMP = get_title_comparison(group);
STR_GROUP  = get_group_string(group);

figure('Name', ['Supplementary: KM Survival Analysis, PET vs Plasma/CSF - ' STR_GROUP], ...
       'Color', 'w', 'Units', 'normalized', 'Position', [0.05 0.05 0.9 0.85]);

% =========================================================================
% Row datasets. Each row uses subjects with valid amyloid PET status AND
% valid data for the biomarker(s) shown in that row (same subject subsets
% as the density supplementary figure, compare_Density_pet_vs_plasma.m).
% =========================================================================

fprintf('\n=== ABC-KM ANALYSIS (bootstrap, N_BOOT=%d) ===\n', N_BOOT);

% --- ROW 1: CSF p-tau/Abeta42 ---
fprintf('\n--- Row 1: CSF p-tau/Abeta42 ---\n');
mask_F1 = ~isnan(ADNI_bl.AMYLOID_STATUS_bl) & ~isnan(ADNI_bl.ptauAB_bl);
T1 = ADNI_bl(mask_F1, :);
mask_PET_F1 = T1.AMYLOID_STATUS_bl > TH.PET;
km_reference_subplot(T1, mask_PET_F1, 'PET amyloid', TITLE_COMP, MAX_CONVERT_TIME, 1);
stats_CSF = km_subplot(T1, T1.ptauAB_bl > TH.CSF_ptau_AB, mask_PET_F1, ...
    'CSF p-tau/A\beta_{42}', TITLE_COMP, MAX_CONVERT_TIME, 2, N_BOOT);

% --- ROW 2: Plasma p-tau217 and p-tau217/Abeta42 ---
fprintf('\n--- Row 2: Plasma p-tau217 ---\n');
mask_F2 = ~isnan(ADNI_bl.AMYLOID_STATUS_bl) & ~isnan(ADNI_bl.pT217_bl) & ~isnan(ADNI_bl.pT217_AB42_bl);
T2 = ADNI_bl(mask_F2, :);
mask_PET_F2 = T2.AMYLOID_STATUS_bl > TH.PET;
km_reference_subplot(T2, mask_PET_F2, 'PET amyloid', TITLE_COMP, MAX_CONVERT_TIME, 4);
stats_217 = km_subplot(T2, T2.pT217_bl > TH.pT217, mask_PET_F2, ...
    'Plasma p-tau217', TITLE_COMP, MAX_CONVERT_TIME, 5, N_BOOT);
stats_ratio = km_subplot(T2, T2.pT217_AB42_bl > TH.pT217_AB42, mask_PET_F2, ...
    'Plasma p-tau217/A\beta_{42}', TITLE_COMP, MAX_CONVERT_TIME, 6, N_BOOT);

% --- ROW 3: Plasma p-tau181 ---
fprintf('\n--- Row 3: Plasma p-tau181 ---\n');
mask_F3 = ~isnan(ADNI_bl.AMYLOID_STATUS_bl) & ~isnan(ADNI_bl.pT181_bl);
T3 = ADNI_bl(mask_F3, :);
mask_PET_F3 = T3.AMYLOID_STATUS_bl > TH.PET;
km_reference_subplot(T3, mask_PET_F3, 'PET amyloid', TITLE_COMP, MAX_CONVERT_TIME, 7);
stats_181 = km_subplot(T3, T3.pT181_bl > TH.pT181, mask_PET_F3, ...
    'Plasma p-tau181', TITLE_COMP, MAX_CONVERT_TIME, 8, N_BOOT);

% =========================================================================
% Summary table (bootstrap ABC-KM), row order matches the figure.
% =========================================================================
ABC_table_KM = build_ABC_table([stats_CSF, stats_217, stats_ratio, stats_181]);

fprintf('\n=== SUPPLEMENTARY TABLE: ABC-KM bootstrap summary (mean (SD), N_BOOT=%d) ===\n', N_BOOT);
disp(ABC_table_KM);

csv_name = sprintf('TableS_ABC_KM_PETvsPlasma_%s.csv', STR_GROUP);
writetable(ABC_table_KM, csv_name);
fprintf('Table saved to: %s\n', csv_name);

rmpath('../utils/');

end % main function


% =========================================================================
% LOCAL FUNCTION: PET reference subplot (PET stratified by itself)
% Shown only for context; no ABC is computed here (a curve compared to
% itself is trivially zero and uninformative).
% =========================================================================
function km_reference_subplot(data, mask_Apos_PET, lbl, title_comp, max_time, pos)
    subplot(3, 3, pos);

    T_grid  = (0:0.1:max_time)';
    n_total = size(data, 1);

    tP = data.convertTime_bl(mask_Apos_PET);   eP = data.Convert(mask_Apos_PET);
    tN = data.convertTime_bl(~mask_Apos_PET);  eN = data.Convert(~mask_Apos_PET);
    nApos = sum(mask_Apos_PET);
    nAneg = sum(~mask_Apos_PET);

    incP = km_inc(tP, eP, T_grid, max_time);
    incN = km_inc(tN, eN, T_grid, max_time);
    rate4y_Apos = incP(end) * 100;
    rate4y_Aneg = incN(end) * 100;

    logrank_KM_comparison(tN, eN, tP, eP, max_time, title_comp);

    info_str = sprintf('%s (N=%d)\nConv. 4y: A+: %.1f%% | A-: %.1f%%', ...
        lbl, n_total, rate4y_Apos, rate4y_Aneg);
    title(info_str, 'FontSize', 7.5);

    fprintf('-> %s (REFERENCE):  N=%d (A+:%d, A-:%d)\n', lbl, n_total, nApos, nAneg);
    fprintf('   4-year conversion: A+: %.1f%% | A-: %.1f%%\n', rate4y_Apos, rate4y_Aneg);
end


% =========================================================================
% LOCAL FUNCTION: KM subplot — biomarker curve + ABC-KM (bootstrap) vs PET
% Same methodology and title style as km_subplot in
% KM_Density_survival_biomarkers.m (Table 4).
% =========================================================================
function stats = km_subplot(data, mask_Apos, mask_Apos_PET, lbl, title_comp, max_time, pos, n_boot)
    subplot(3, 3, pos);

    T_grid  = (0:0.1:max_time)';
    n_total = size(data, 1);

    % --- Biomarker A+/A- ---
    tP = data.convertTime_bl(mask_Apos);   eP = data.Convert(mask_Apos);
    tN = data.convertTime_bl(~mask_Apos);  eN = data.Convert(~mask_Apos);
    nApos = sum(mask_Apos);
    nAneg = sum(~mask_Apos);

    incP_bio = km_inc(tP, eP, T_grid, max_time);
    incN_bio = km_inc(tN, eN, T_grid, max_time);

    rate4y_Apos = incP_bio(end) * 100;
    rate4y_Aneg = incN_bio(end) * 100;

    % --- PET A+/A- (reference for ABC, same subject set) ---
    tP_pet = data.convertTime_bl(mask_Apos_PET);   eP_pet = data.Convert(mask_Apos_PET);
    tN_pet = data.convertTime_bl(~mask_Apos_PET);  eN_pet = data.Convert(~mask_Apos_PET);

    incP_pet = km_inc(tP_pet, eP_pet, T_grid, max_time);
    incN_pet = km_inc(tN_pet, eN_pet, T_grid, max_time);

    % --- ABC error vs PET (point estimate, full sample) ---
    validP = ~isnan(incP_pet) & ~isnan(incP_bio);
    validN = ~isnan(incN_pet) & ~isnan(incN_bio);
    abc_Apos_point = trapz(T_grid(validP), abs(incP_pet(validP) - incP_bio(validP)));
    abc_Aneg_point = trapz(T_grid(validN), abs(incN_pet(validN) - incN_bio(validN)));

    % --- Bootstrap: case resampling (subject-level, with replacement) ---
    [abc_Apos_boot, abc_Aneg_boot] = bootstrap_ABC_KM(data, mask_Apos, mask_Apos_PET, T_grid, max_time, n_boot);
    abc_sum_boot = abc_Apos_boot + abc_Aneg_boot;

    abc_Apos_mean = mean(abc_Apos_boot);  abc_Apos_std = std(abc_Apos_boot);
    abc_Aneg_mean = mean(abc_Aneg_boot);  abc_Aneg_std = std(abc_Aneg_boot);
    abc_sum_mean  = mean(abc_sum_boot);   abc_sum_std  = std(abc_sum_boot);

    % --- Plot (biomarker curves only; PET reference is not plotted here,
    % it has its own panel via km_reference_subplot) ---
    logrank_KM_comparison(tN, eN, tP, eP, max_time, title_comp);

    % --- Title ---
    info_str = sprintf('%s (N=%d)\nConv. 4y: A+: %.1f%% | A-: %.1f%%\nABC (boot n=%d) A+: %.3f (%.3f) | A-: %.3f (%.3f)', ...
        lbl, n_total, rate4y_Apos, rate4y_Aneg, n_boot, abc_Apos_mean, abc_Apos_std, abc_Aneg_mean, abc_Aneg_std);
    title(info_str, 'FontSize', 7.5);

    % --- Console ---
    fprintf('-> %s:  N=%d (A+:%d, A-:%d)\n', lbl, n_total, nApos, nAneg);
    fprintf('   4-year conversion: A+: %.1f%% | A-: %.1f%%\n', rate4y_Apos, rate4y_Aneg);
    fprintf('   ABC point estimate (full sample): A+: %.4f | A-: %.4f\n', abc_Apos_point, abc_Aneg_point);
    fprintf('   ABC bootstrap (n=%d): A+: %.4f (%.4f) | A-: %.4f (%.4f) | Sum: %.4f (%.4f)\n', ...
        n_boot, abc_Apos_mean, abc_Apos_std, abc_Aneg_mean, abc_Aneg_std, abc_sum_mean, abc_sum_std);

    % --- Output struct for the summary table ---
    stats = struct( ...
        'Biomarker', {lbl}, 'N', n_total, 'N_Apos', nApos, 'N_Aneg', nAneg, ...
        'ABC_Apos_point', abc_Apos_point, 'ABC_Aneg_point', abc_Aneg_point, ...
        'ABC_Apos_mean', abc_Apos_mean, 'ABC_Apos_std', abc_Apos_std, ...
        'ABC_Aneg_mean', abc_Aneg_mean, 'ABC_Aneg_std', abc_Aneg_std, ...
        'ABC_Sum_mean',  abc_sum_mean,  'ABC_Sum_std',  abc_sum_std);
end


% =========================================================================
% HELPER: interpolated cumulative incidence from a KM survivor curve
% =========================================================================
function inc = km_inc(t_vec, e_vec, T_grid, max_time)
    if isempty(t_vec) || sum(e_vec) == 0
        inc = zeros(size(T_grid));
        return;
    end
    [f, t_raw] = ecdf(t_vec, 'censoring', ~e_vec, 'function', 'survivor');
    [tu, iu]   = fix_ecdf_for_interp(t_raw, 1-f, max_time);
    inc        = interp1(tu, iu, T_grid, 'previous', 'extrap');
end


% =========================================================================
% HELPER: case-resampling bootstrap for ABC-KM
%
% Method: nonparametric bootstrap, subject-level resampling with
% replacement (n_total subjects drawn per replicate, same n as the
% original sample). Biomarker status, PET status, conversion time and
% event indicator are resampled jointly (same row indices) so that
% within-subject associations are preserved. For each replicate, the
% ABC error (biomarker KM curve vs PET KM curve) is recomputed for the
% A+ and A- strata separately, exactly as in the point-estimate
% calculation. rng seeding is handled once by the caller (main function)
% for reproducibility across the four biomarkers. Same procedure as
% KM_Density_survival_biomarkers.m (Table 4).
% =========================================================================
function [abc_Apos_boot, abc_Aneg_boot] = bootstrap_ABC_KM(data, mask_Apos, mask_Apos_PET, T_grid, max_time, n_boot)
    n_total     = size(data, 1);
    convertTime = data.convertTime_bl;
    convertEvt  = data.Convert;

    abc_Apos_boot = nan(n_boot, 1);
    abc_Aneg_boot = nan(n_boot, 1);

    % Some resamples (with replacement) produce degenerate strata -- e.g.
    % heavy ties or all events collapsing onto a single time point -- for
    % which ecdf's Kaplan-Meier computation can return F and X vectors of
    % mismatched length. Such replicates are discarded and redrawn rather
    % than allowed to crash the loop; this does not affect the
    % point-estimate computation above, which uses the full,
    % non-resampled sample.
    b            = 1;
    attempt      = 0;
    max_attempts = n_boot * 50;   % safety cap against pathological data
    n_discarded  = 0;

    while b <= n_boot && attempt < max_attempts
        attempt = attempt + 1;
        idx_b   = randi(n_total, n_total, 1);

        mA_b   = mask_Apos(idx_b);
        mPET_b = mask_Apos_PET(idx_b);
        t_b    = convertTime(idx_b);
        e_b    = convertEvt(idx_b);

        try
            incP_bio = km_inc(t_b(mA_b),    e_b(mA_b),    T_grid, max_time);
            incN_bio = km_inc(t_b(~mA_b),   e_b(~mA_b),   T_grid, max_time);
            incP_pet = km_inc(t_b(mPET_b),  e_b(mPET_b),  T_grid, max_time);
            incN_pet = km_inc(t_b(~mPET_b), e_b(~mPET_b), T_grid, max_time);

            validP = ~isnan(incP_pet) & ~isnan(incP_bio);
            validN = ~isnan(incN_pet) & ~isnan(incN_bio);

            abc_Apos_boot(b) = trapz(T_grid(validP), abs(incP_pet(validP) - incP_bio(validP)));
            abc_Aneg_boot(b) = trapz(T_grid(validN), abs(incN_pet(validN) - incN_bio(validN)));
            b = b + 1;
        catch
            n_discarded = n_discarded + 1;
        end
    end

    if b <= n_boot
        warning('bootstrap_ABC_KM: only %d/%d valid resamples obtained after %d attempts.', b-1, n_boot, attempt);
    end
    if n_discarded > 0
        fprintf('   (bootstrap: %d degenerate resample(s) discarded and redrawn)\n', n_discarded);
    end
end


% =========================================================================
% HELPER: assemble summary table (ABC-KM bootstrap) from the stats
% structs returned by km_subplot for the four biomarkers.
% =========================================================================
function T = build_ABC_table(stats_array)
    Biomarker = {stats_array.Biomarker}';
    N         = [stats_array.N]';

    fmt = @(m, s) arrayfun(@(mm, ss) sprintf('%.3f (%.3f)', mm, ss), m, s, 'UniformOutput', false);

    ABC_Aplus_meanSD  = fmt([stats_array.ABC_Apos_mean]', [stats_array.ABC_Apos_std]');
    ABC_Aminus_meanSD = fmt([stats_array.ABC_Aneg_mean]', [stats_array.ABC_Aneg_std]');
    ABC_Sum_meanSD    = fmt([stats_array.ABC_Sum_mean]',  [stats_array.ABC_Sum_std]');

    ABC_Aplus_mean  = [stats_array.ABC_Apos_mean]';  ABC_Aplus_std  = [stats_array.ABC_Apos_std]';
    ABC_Aminus_mean = [stats_array.ABC_Aneg_mean]';  ABC_Aminus_std = [stats_array.ABC_Aneg_std]';
    ABC_Sum_mean    = [stats_array.ABC_Sum_mean]';   ABC_Sum_std    = [stats_array.ABC_Sum_std]';

    T = table(Biomarker, N, ABC_Aplus_meanSD, ABC_Aminus_meanSD, ABC_Sum_meanSD, ...
        ABC_Aplus_mean, ABC_Aplus_std, ABC_Aminus_mean, ABC_Aminus_std, ABC_Sum_mean, ABC_Sum_std);
end


% =========================================================================
% HELPER: fix ECDF for interpolation
% =========================================================================
function [tu, iu] = fix_ecdf_for_interp(t, i, max_t)
    [tu, idx] = unique(t, 'last');
    iu = i(idx);

    if tu(1) > 0
        tu = [0; tu];
        iu = [iu(1); iu];
    end

    if tu(end) < max_t
        tu = [tu; max_t];
        iu = [iu(end); iu(end)];
    end
end


% =========================================================================
% HELPER: title strings for KM plot
% =========================================================================
function title_comparison = get_title_comparison(group)
    if group == 1
        title_comparison = ["Cumulative probability of conversion from CU to MCI"; ...
            "CU A- CI"; "CU A-"; "CU A+ CI"; "CU A+"; "sCU"; "pCU"];
    elseif group == 2
        title_comparison = ["Cumulative probability of conversion from MCI to Dementia"; ...
            "MCI A- CI"; "MCI A-"; "MCI A+ CI"; "MCI A+"; "sMCI"; "pMCI"];
    else
        title_comparison = ["KM Plot"; "A- CI"; "A-"; "A+ CI"; "A+"; "Stable"; "Progressing"];
    end
end


% =========================================================================
% HELPER: group string
% =========================================================================
function strGroup = get_group_string(group)
    if group == 1
        strGroup = 'CU';
    elseif group == 2
        strGroup = 'MCI';
    else
        strGroup = 'Unknown';
    end
end


% =========================================================================
% HELPER: load ADNI base data
% =========================================================================
% load_adni_base() ya no se usa: prepare_all_biomarkers_data() lee el CSV
% consolidado directamente, sin tocar ADNIMERGE. convertTime_bl viene ya
% calculada en ese CSV (ver build_survival_data_table.m); compute_baseline_conversion_time()
% ya no se llama en este fichero.


% =========================================================================
% HELPER: load and merge all biomarker data
% =========================================================================
function T_subset = prepare_all_biomarkers_data(group)
    % Lee la tabla de biomarcadores ya unida y con las variables
    % derivadas (ver build_survival_data_table.m). El CSV ya trae DX_bl,
    % AGE, Convert, ConvertTime, onset y convertTime_bl, asi que no hace
    % falta cargar ADNIMERGE por separado.
    %
    % IMPORTANTE: convertTime_bl viene YA CALCULADA en el CSV, sobre la
    % poblacion clinica completa (ver build_survival_data_table.m). NO
    % recalcular aqui con compute_baseline_conversion_time(T_all): T_all ya esta
    % restringido a visitas con algun biomarcador (filtro 'hasAny' del
    % CSV), y compute_baseline_conversion_time toma el valor de 'onset' de la PRIMERA
    % fila de cada sujeto -- que en una tabla ya filtrada podria no ser
    % su verdadera visita basal clinica, dando un convertTime_bl
    % distinto (y por tanto un filtro > 0 distinto) del original. Esto
    % ya causo una discrepancia real de tamanio muestral, comprobada.
    T_all = readtable('../data/ADNI_survival_biomarkers.csv');
    T_all = coerce_text_columns_to_string(T_all);

    T_all = T_all(T_all.convertTime_bl > 0, :);

    %% Filter by clinical group
    if group == 1
        mask_G = (T_all.DX_bl == "CN") | (T_all.DX_bl == "SMC");
    elseif group == 2
        mask_G = (T_all.DX_bl == "EMCI") | (T_all.DX_bl == "LMCI");
    end
    T_subset = T_all(mask_G, :);
end
