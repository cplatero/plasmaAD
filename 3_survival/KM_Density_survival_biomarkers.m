function [ABC_table_KM, Conv4y_table, ABC_table_Density] = KM_Density_survival_biomarkers(group)
% [ABC_table_KM, Conv4y_table, ABC_table_Density] = KM_Density_survival_biomarkers(group)
%
% Generates a 2x4 subplot figure.
%   Row 1: Kaplan-Meier cumulative incidence curves.
%   Row 2: KDE density of conversion times.
%   Col 1: CSF p-tau/Abeta42
%   Col 2: Plasma p-tau217
%   Col 3: Plasma p-tau217/Abeta42
%   Col 4: Plasma p-tau181
%
% Input:
%   group - 1: CU to MCI transition (CN/SMC)
%           2: MCI to Dementia transition (EMCI/LMCI)
%
% Output:
%   ABC_table_KM      - table with bootstrap ABC-KM results (Table 4):
%                  one row per biomarker, columns for A+, A- and Sum,
%                  each reported as bootstrap mean (SD) over N_BOOT
%                  resamples. Also saved to CSV.
%   Conv4y_table - table with the 4-year conversion rate (%), reported
%                  as bootstrap mean (SD) over N_BOOT resamples, for the
%                  A+ and A- population defined both by amyloid PET and
%                  by each liquid biomarker, computed two ways: from the
%                  KM cumulative incidence at 4 years, and from the
%                  integral of the KDE conversion-time density over
%                  [0, CUTOFF_DENS]. One row per biomarker (PET is
%                  re-evaluated on that biomarker's own subject pool, as
%                  in the ABC comparisons above). Also saved to CSV and
%                  exported as a standalone LaTeX table.
%   ABC_table_Density - table with ABC-Density results (Table 4b), same
%                  layout as ABC_table_KM but computed from the KDE
%                  conversion-time density instead of the KM cumulative
%                  incidence. Reported as full-sample POINT estimate
%                  (Option A) with bootstrap SD over N_BOOT resamples
%                  (mean (SD) column format is kept for compatibility,
%                  but the "mean" here is the point estimate, not the
%                  bootstrap mean -- see note below). Also saved to CSV.
%
% Note: Amyloid PET reference is NOT shown in the plots. Each biomarker
% is plotted independently with its A+/A- classification. ABC-KM values
% (row 1) are computed via case-resampling bootstrap
% (subject-level resampling with replacement, N_BOOT=200), consistent
% with the bootstrap procedure, and reported as bootstrap mean (SD): the
% KM cumulative-incidence curves are bounded, monotone step functions,
% so the bootstrap mean tracks the point estimate closely and the usual
% bootstrap mean (SD) reporting is adequate.
% ABC-Density values (row 2) use the SAME case-resampling
% bootstrap procedure applied to the KDE density curves, and the same
% bootstrap replicates are used to draw 95% percentile confidence bands
% around the A+/A- density curves shown in row 2 of the figure. However,
% for a KDE-based L1 distance the bootstrap MEAN is upward-biased
% relative to the full-sample point estimate (each replicate re-estimates
% both densities from resampled, largely uncorrelated subsets, and |x-y|
% is convex, so resampling noise can only inflate E|x-y|; a smaller,
% re-optimized KDE bandwidth per replicate adds further roughness). This
% bias is small in CU biomarkers with few converters (e.g. CSF). Table 4b
% therefore reports the full-sample POINT estimate as the central value,
% with the bootstrap SD as its uncertainty (Option A); the bootstrap mean
% remains available in the console output as a diagnostic only.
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
TH = struct('pT217', 0.183, 'pT217_AB42', 0.0073, 'CSF_ptau_AB', 0.021, 'pT181', 14.46);

% --- KM parameters ---
MAX_CONVERT_TIME = 4;

% --- Bootstrap parameters (Table 4: ABC-KM confidence intervals) ---
N_BOOT    = 200;
BOOT_SEED = 42;
rng(BOOT_SEED, 'twister');   % set once so the four biomarkers use
                              % consecutive, reproducible draws from
                              % the same stream

% --- Density parameters ---
MAX_TIME_DENS = 15;
CUTOFF_DENS   = 4;

% --- Load and prepare data ---
ADNI_data = prepare_all_biomarkers_data(group);
ADNI_bl   = ADNI_data(ADNI_data.M == 0, :);

TITLE_COMP = get_title_comparison(group);
STR_GROUP  = get_group_string(group);

% --- Figure ---
figure('Name', ['Supplementary: Survival Analysis - ' STR_GROUP], ...
       'Color', 'w', 'Units', 'normalized', 'Position', [0.03 0.05 0.94 0.85]);

% =========================================================================
% Define per-biomarker data subsets.
% Each column uses subjects with valid data for that biomarker AND valid
% amyloid PET status (needed to compute the PET reference for ABC error).
% =========================================================================

% Col 1: CSF p-tau/Abeta42
mask_CSF   = ~isnan(ADNI_bl.ptauAB_bl) & ~isnan(ADNI_bl.AMYLOID_STATUS_bl);
TCSF       = ADNI_bl(mask_CSF, :);
mask_Apos_CSF     = TCSF.ptauAB_bl > TH.CSF_ptau_AB;
mask_Apos_PET_CSF = TCSF.AMYLOID_STATUS_bl > 0;

% Col 2: Plasma p-tau217
mask_217   = ~isnan(ADNI_bl.pT217_bl) & ~isnan(ADNI_bl.AMYLOID_STATUS_bl);
T217       = ADNI_bl(mask_217, :);
mask_Apos_217     = T217.pT217_bl > TH.pT217;
mask_Apos_PET_217 = T217.AMYLOID_STATUS_bl > 0;

% Col 3: Plasma p-tau217/Abeta42
mask_ratio   = ~isnan(ADNI_bl.pT217_AB42_bl) & ~isnan(ADNI_bl.AMYLOID_STATUS_bl);
Tratio       = ADNI_bl(mask_ratio, :);
mask_Apos_ratio     = Tratio.pT217_AB42_bl > TH.pT217_AB42;
mask_Apos_PET_ratio = Tratio.AMYLOID_STATUS_bl > 0;


% Col 4: Plasma p-tau181
mask_181   = ~isnan(ADNI_bl.pT181_bl) & ~isnan(ADNI_bl.AMYLOID_STATUS_bl);
T181       = ADNI_bl(mask_181, :);
mask_Apos_181     = T181.pT181_bl > TH.pT181;
mask_Apos_PET_181 = T181.AMYLOID_STATUS_bl > 0;

% =========================================================================
% ROW 1: Kaplan-Meier cumulative incidence (subplot positions 1-4)
% =========================================================================

fprintf('\n=== KM ANALYSIS (ABC-KM with bootstrap, N_BOOT=%d) ===\n', N_BOOT);

% Column order: CSF p-tau/Abeta42, Plasma p-tau217, Plasma p-tau217/Abeta42, Plasma p-tau181
stats_CSF   = km_subplot(TCSF,   mask_Apos_CSF,   mask_Apos_PET_CSF,   'CSF p-tau/Ab42',       TITLE_COMP, MAX_CONVERT_TIME, 1, N_BOOT);
stats_217   = km_subplot(T217,   mask_Apos_217,   mask_Apos_PET_217,   'Plasma p-tau217',      TITLE_COMP, MAX_CONVERT_TIME, 2, N_BOOT);
stats_ratio = km_subplot(Tratio, mask_Apos_ratio, mask_Apos_PET_ratio, 'Plasma p-tau217/Ab42', TITLE_COMP, MAX_CONVERT_TIME, 3, N_BOOT);
stats_181   = km_subplot(T181,   mask_Apos_181,   mask_Apos_PET_181,   'Plasma p-tau181',      TITLE_COMP, MAX_CONVERT_TIME, 4, N_BOOT);

% =========================================================================
% Build Table 4: ABC-KM bootstrap summary (mean (SD), N_BOOT resamples)
% Row order matches the figure's left-to-right column order.
% =========================================================================
ABC_table_KM = build_ABC_table([stats_CSF, stats_217, stats_ratio, stats_181]);

fprintf('\n=== TABLE 4: ABC-KM bootstrap summary (mean (SD), N_BOOT=%d) ===\n', N_BOOT);
disp(ABC_table_KM);

csv_name = sprintf('Table4_ABC_KM_bootstrap_%s.csv', STR_GROUP);
writetable(ABC_table_KM, csv_name);
fprintf('Table 4 saved to: %s\n', csv_name);

% =========================================================================
% ROW 2: KDE density of conversion times (subplot positions 5-8)
% Pre-pass: compute all KDEs to find a shared ylim across the four columns.
% =========================================================================

fprintf('\n=== DENSITY (KDE) ANALYSIS (ABC-Density with bootstrap, N_BOOT=%d) ===\n', N_BOOT);

xi_grid_shared = linspace(0, MAX_TIME_DENS, 200);

datasets    = {TCSF, T217, Tratio, T181};
masks_bio   = {mask_Apos_CSF, mask_Apos_217, mask_Apos_ratio, mask_Apos_181};

y_max_global = 0;
for k = 1:4
    d = datasets{k};  mb = masks_bio{k};
    idx_conv = d.Convert == 1;
    t_p = d.convertTime_bl(mb  & idx_conv);
    t_m = d.convertTime_bl(~mb & idx_conv);
    if numel(t_p) > 1
        [fp, ~] = ksdensity(t_p, xi_grid_shared);
        y_max_global = max(y_max_global, max(fp));
    end
    if numel(t_m) > 1
        [fm, ~] = ksdensity(t_m, xi_grid_shared);
        y_max_global = max(y_max_global, max(fm));
    end
end
y_lim_shared = [0, y_max_global * 1.12]; % 12% headroom for text annotations

% Column order matches Row 1 (KM): CSF, p-tau217, p-tau217/Ab42, p-tau181
stats_dens_CSF   = density_subplot(TCSF,   mask_Apos_CSF,   mask_Apos_PET_CSF,   'CSF p-tau/Ab42',       5, MAX_TIME_DENS, CUTOFF_DENS, y_lim_shared, N_BOOT);
stats_dens_217   = density_subplot(T217,   mask_Apos_217,   mask_Apos_PET_217,   'Plasma p-tau217',      6, MAX_TIME_DENS, CUTOFF_DENS, y_lim_shared, N_BOOT);
stats_dens_ratio = density_subplot(Tratio, mask_Apos_ratio, mask_Apos_PET_ratio, 'Plasma p-tau217/Ab42', 7, MAX_TIME_DENS, CUTOFF_DENS, y_lim_shared, N_BOOT);
stats_dens_181   = density_subplot(T181,   mask_Apos_181,   mask_Apos_PET_181,   'Plasma p-tau181',      8, MAX_TIME_DENS, CUTOFF_DENS, y_lim_shared, N_BOOT);

% =========================================================================
% Build Table 4b: ABC-Density bootstrap summary (mean (SD), N_BOOT resamples)
% Row order matches the figure's left-to-right column order. Reuses the
% same table builder as Table 4 (ABC-KM), since density_subplot returns
% a stats struct with identical field names to km_subplot.
% =========================================================================
ABC_table_Density = build_ABC_table([stats_dens_CSF, stats_dens_217, stats_dens_ratio, stats_dens_181]);

fprintf('\n=== TABLE 4b: ABC-Density point estimate (boot SD, N_BOOT=%d) ===\n', N_BOOT);
disp(ABC_table_Density);

csv_name_dens = sprintf('Table4b_ABC_Density_bootstrap_%s.csv', STR_GROUP);
writetable(ABC_table_Density, csv_name_dens);
fprintf('Table 4b saved to: %s\n', csv_name_dens);

% =========================================================================
% 4-YEAR CONVERSION RATE TABLE (KM vs Density, bootstrap)
%
% For each biomarker, and for amyloid PET evaluated on that same subject
% pool, computes the bootstrap mean (SD) of the 4-year conversion rate
% (%) for the A+ and A- population, via two independent estimators:
%   - KM:      Kaplan-Meier cumulative incidence at 4 years.
%   - Density: proportion who ever converted x integral of the KDE
%              conversion-time density over [0, CUTOFF_DENS], i.e. the
%              same window shown shaded in the density subplots above.
% Both estimators use the same case-resampling bootstrap (subject-level,
% with replacement, N_BOOT=200) as the ABC-KM computation above, but
% resampled independently (fresh draws), so their SDs are not expected
% to coincide exactly with the ABC bootstrap SDs.
% =========================================================================

fprintf('\n=== TABLE: 4-year conversion rate, KM vs Density (bootstrap, N_BOOT=%d) ===\n', N_BOOT);

T_grid_km = (0:0.1:MAX_CONVERT_TIME)';

conv4y_rows(1) = conversion_rate_row(TCSF,   mask_Apos_PET_CSF,   mask_Apos_CSF,   'CSF p-tau/Ab42',       T_grid_km, MAX_CONVERT_TIME, CUTOFF_DENS, N_BOOT);
conv4y_rows(2) = conversion_rate_row(T217,   mask_Apos_PET_217,   mask_Apos_217,   'Plasma p-tau217',      T_grid_km, MAX_CONVERT_TIME, CUTOFF_DENS, N_BOOT);
conv4y_rows(3) = conversion_rate_row(Tratio, mask_Apos_PET_ratio, mask_Apos_ratio, 'Plasma p-tau217/Ab42', T_grid_km, MAX_CONVERT_TIME, CUTOFF_DENS, N_BOOT);
conv4y_rows(4) = conversion_rate_row(T181,   mask_Apos_PET_181,   mask_Apos_181,   'Plasma p-tau181',      T_grid_km, MAX_CONVERT_TIME, CUTOFF_DENS, N_BOOT);

Conv4y_table = build_conv4y_table(conv4y_rows);
disp(Conv4y_table);

csv_name_conv4y = sprintf('Table_Conv4y_KM_vs_Density_%s.csv', STR_GROUP);
writetable(Conv4y_table, csv_name_conv4y);
fprintf('4-year conversion rate table saved to: %s\n', csv_name_conv4y);

if group == 1
    transition_label_es = 'CU$\to$MCI';
elseif group == 2
    transition_label_es = 'MCI$\to$Demencia';
else
    transition_label_es = STR_GROUP;
end

tex_name_conv4y = sprintf('Table_Conv4y_KM_vs_Density_%s.tex', STR_GROUP);
write_latex_conv4y_table(conv4y_rows, transition_label_es, tex_name_conv4y, STR_GROUP);
fprintf('4-year conversion rate LaTeX table saved to: %s\n', tex_name_conv4y);

rmpath('../utils/');

end % main function


% =========================================================================
% LOCAL FUNCTION: KM subplot — biomarker curve + ABC error vs PET reference
% =========================================================================
function stats = km_subplot(data, mask_Apos, mask_Apos_PET, lbl, title_comp, max_time, col, n_boot)
    subplot(2, 4, col);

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
    % Same subjects (rows) are resampled jointly for biomarker status,
    % PET status, and survival time/event, preserving within-subject
    % correlation. Each replicate yields ABC A+, ABC A-; the sum is
    % computed per replicate before averaging, to propagate any
    % correlation between the A+ and A- error terms.
    [abc_Apos_boot, abc_Aneg_boot] = bootstrap_ABC_KM(data, mask_Apos, mask_Apos_PET, T_grid, max_time, n_boot);
    abc_sum_boot = abc_Apos_boot + abc_Aneg_boot;

    abc_Apos_mean = mean(abc_Apos_boot);  abc_Apos_std = std(abc_Apos_boot);
    abc_Aneg_mean = mean(abc_Aneg_boot);  abc_Aneg_std = std(abc_Aneg_boot);
    abc_sum_mean  = mean(abc_sum_boot);   abc_sum_std  = std(abc_sum_boot);

    % --- Plot (biomarker curves only) ---
    logrank_KM_comparison(tN, eN, tP, eP, max_time, title_comp);

    % --- Title ---
    info_str = sprintf('%s (N=%d)\nConv. 4y: A+: %.1f%% | A-: %.1f%%\nABC (boot n=%d) A+: %.3f (%.3f) | A-: %.3f (%.3f)', ...
        latex_label(lbl), n_total, rate4y_Apos, rate4y_Aneg, n_boot, abc_Apos_mean, abc_Apos_std, abc_Aneg_mean, abc_Aneg_std);
    title(info_str, 'FontSize', 7.5);

    % --- Console ---
    fprintf('-> %s:  N=%d (A+:%d, A-:%d)\n', lbl, n_total, nApos, nAneg);
    fprintf('   4-year conversion: A+: %.1f%% | A-: %.1f%%\n', rate4y_Apos, rate4y_Aneg);
    fprintf('   ABC point estimate (full sample): A+: %.4f | A-: %.4f\n', abc_Apos_point, abc_Aneg_point);
    fprintf('   ABC bootstrap (n=%d): A+: %.4f (%.4f) | A-: %.4f (%.4f) | Sum: %.4f (%.4f)\n', ...
        n_boot, abc_Apos_mean, abc_Apos_std, abc_Aneg_mean, abc_Aneg_std, abc_sum_mean, abc_sum_std);

    % --- Output struct for Table 4 ---
    stats = struct( ...
        'Biomarker', {lbl}, 'N', n_total, 'N_Apos', nApos, 'N_Aneg', nAneg, ...
        'ABC_Apos_point', abc_Apos_point, 'ABC_Aneg_point', abc_Aneg_point, ...
        'ABC_Apos_mean', abc_Apos_mean, 'ABC_Apos_std', abc_Apos_std, ...
        'ABC_Aneg_mean', abc_Aneg_mean, 'ABC_Aneg_std', abc_Aneg_std, ...
        'ABC_Sum_mean',  abc_sum_mean,  'ABC_Sum_std',  abc_sum_std);
end


% =========================================================================
% LOCAL FUNCTION: KDE density subplot — biomarker + ABC error vs PET,
% with bootstrap ABC-Density (mean/SD) and 95% percentile confidence
% bands around the A+/A- density curves.
% =========================================================================
function stats = density_subplot(data, mask_Apos, mask_Apos_PET, lbl, pos, max_t, cutoff, y_lim, n_boot)
    subplot(2, 4, pos);
    hold on;

    xi_grid   = linspace(0, max_t, 200);
    color_pos = [0.8 0.2 0.2];
    color_neg = [0.4 0.4 0.4];

    % --- Only converters for density ---
    idx_conv     = data.Convert == 1;
    t_Aplus      = data.convertTime_bl(mask_Apos     & idx_conv);
    t_Aminus     = data.convertTime_bl(~mask_Apos    & idx_conv);
    t_PET_Aplus  = data.convertTime_bl(mask_Apos_PET  & idx_conv);
    t_PET_Aminus = data.convertTime_bl(~mask_Apos_PET & idx_conv);

    % --- KDE: biomarker (point estimate, full sample) ---
    f_p = zeros(size(xi_grid));
    f_m = zeros(size(xi_grid));
    if numel(t_Aplus)  > 1, f_p = ksdensity(t_Aplus,  xi_grid); end
    if numel(t_Aminus) > 1, f_m = ksdensity(t_Aminus, xi_grid); end

    % --- KDE: PET reference (point estimate, not plotted) ---
    f_pet_p = zeros(size(xi_grid));
    f_pet_m = zeros(size(xi_grid));
    if numel(t_PET_Aplus)  > 1, f_pet_p = ksdensity(t_PET_Aplus,  xi_grid); end
    if numel(t_PET_Aminus) > 1, f_pet_m = ksdensity(t_PET_Aminus, xi_grid); end

    % --- ABC error vs PET (point estimate, full sample) ---
    abc_Apos_point = trapz(xi_grid, abs(f_p - f_pet_p));
    abc_Aneg_point = trapz(xi_grid, abs(f_m - f_pet_m));

    % --- Bootstrap: case resampling (subject-level, with replacement) ---
    % Mirrors bootstrap_ABC_KM: same subjects (rows) are resampled
    % jointly for biomarker status, PET status and conversion time/event,
    % preserving within-subject correlation. Also returns the resampled
    % A+/A- density curves, used below to draw 95% percentile confidence
    % bands. rng seeding is handled once by the caller (main function).
    %
    % OPTION A (bootstrap SE only, not bootstrap mean, as the central
    % value): for a KDE-based L1 distance (ABC-Density), the bootstrap
    % mean is upward-biased relative to the full-sample point estimate.
    % Each replicate re-estimates BOTH the biomarker and the PET density
    % from resampled (largely uncorrelated) subsets, and |x-y| is convex,
    % so any added resampling noise can only inflate E|x-y| (Jensen's
    % inequality) -- on top of that, ksdensity re-optimizes its bandwidth
    % on fewer unique observations per replicate, further roughening the
    % curves. This inflation is small for the KM-based ABC (bounded,
    % monotone step functions) but substantial here, especially for
    % biomarkers with few converters (e.g. CSF in CU). The bootstrap
    % replicates therefore report the SD only (uncertainty), while the
    % central value shown in the title/table/CSV is the full-sample point
    % estimate, exactly as already done for the KM 4-year rate reported
    % in Table 3.
    [abc_Apos_boot, abc_Aneg_boot, F_Aplus_boot, F_Aminus_boot] = ...
        bootstrap_ABC_Density(data, mask_Apos, mask_Apos_PET, xi_grid, n_boot);
    abc_sum_boot = abc_Apos_boot + abc_Aneg_boot;

    abc_Apos_bootmean = mean(abc_Apos_boot, 'omitnan');  abc_Apos_std = std(abc_Apos_boot, 'omitnan');
    abc_Aneg_bootmean = mean(abc_Aneg_boot, 'omitnan');  abc_Aneg_std = std(abc_Aneg_boot, 'omitnan');
    abc_sum_bootmean  = mean(abc_sum_boot,  'omitnan');  abc_sum_std  = std(abc_sum_boot,  'omitnan');

    abc_sum_point = abc_Apos_point + abc_Aneg_point;

    % --- 95% percentile confidence bands for the density curves ---
    ci_lo_p = prctile(F_Aplus_boot,  2.5, 1);  ci_hi_p = prctile(F_Aplus_boot,  97.5, 1);
    ci_lo_m = prctile(F_Aminus_boot, 2.5, 1);  ci_hi_m = prctile(F_Aminus_boot, 97.5, 1);

    valid_p = ~isnan(ci_lo_p) & ~isnan(ci_hi_p);
    valid_m = ~isnan(ci_lo_m) & ~isnan(ci_hi_m);

    if any(valid_p)
        fill([xi_grid(valid_p), fliplr(xi_grid(valid_p))], ...
             [ci_lo_p(valid_p), fliplr(ci_hi_p(valid_p))], ...
             color_pos, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if any(valid_m)
        fill([xi_grid(valid_m), fliplr(xi_grid(valid_m))], ...
             [ci_lo_m(valid_m), fliplr(ci_hi_m(valid_m))], ...
             color_neg, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end

    % --- Point-estimate curves (drawn on top of the CI bands) ---
    if numel(t_Aplus) > 1
        plot(xi_grid, f_p, 'Color', color_pos, 'LineWidth', 2.5, 'DisplayName', 'A+');
        fill([xi_grid(xi_grid <= cutoff), cutoff, 0], ...
             [f_p(xi_grid <= cutoff), 0, 0], ...
             color_pos, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if numel(t_Aminus) > 1
        plot(xi_grid, f_m, 'Color', color_neg, 'LineWidth', 1.5, ...
             'LineStyle', '--', 'DisplayName', 'A-');
    end

    % --- Statistics ---
    % NOTE: t_Aplus/t_Aminus (used above for the KDE curve) include every
    % converter observed up to max_t (MAX_TIME_DENS, e.g. 15 years), so the
    % curve reflects the full conversion-time distribution. The reported
    % conversion percentages, however, must match the same 4-year window
    % used by the KM analysis (Table 4) and by Table 3; otherwise they
    % count a strictly larger set of converters (anyone who converted at
    % any point up to max_t) and come out inflated relative to the KM
    % 4-year rate. Restrict them here to conversions within `cutoff`.
    idx_conv_cut = idx_conv & (data.convertTime_bl <= cutoff);

    n_total      = size(data, 1);
    n_Apos       = sum(mask_Apos);
    n_Aneg       = sum(~mask_Apos);
    n_conv_cut   = sum(idx_conv_cut);
    p_conv_Apos  = (sum(mask_Apos  & idx_conv_cut) / max(1, n_Apos)) * 100;
    p_conv_Aneg  = (sum(~mask_Apos & idx_conv_cut) / max(1, n_Aneg)) * 100;
    p_conv_total = (n_conv_cut / n_total) * 100;

    % --- Annotation ---
    y_ref = y_lim(2) * 0.75;
    stats_txt = {sprintf('P(Conv|All): %.1f%%', p_conv_total), ...
                 sprintf('P(Conv|A+): %.1f%%',  p_conv_Apos), ...
                 sprintf('P(Conv|A-): %.1f%%',  p_conv_Aneg)};
    text(max_t * 0.52, y_ref, stats_txt, ...
         'FontSize', 7, 'BackgroundColor', [1 1 1 0.7]);

    % --- Title (Option A: point estimate ± bootstrap SD) ---
    title_str = sprintf('%s (N=%d)\nABC (boot SD, n=%d) A+: %.3f (%.3f) | A-: %.3f (%.3f)', ...
        latex_label(lbl), n_total, n_boot, abc_Apos_point, abc_Apos_std, abc_Aneg_point, abc_Aneg_std);
    title(title_str, 'FontSize', 7.5);

    xlabel('Years');
    ylabel('Density');
    xline(cutoff, ':k', 'HandleVisibility', 'off');
    grid on;
    xlim([0 max_t]);
    ylim(y_lim);

    if pos == 5
        legend('Location', 'northeast', 'FontSize', 7);
    end

    % --- Console ---
    fprintf('-> %s:  N=%d (A+:%d, A-:%d)\n', lbl, n_total, n_Apos, n_Aneg);
    fprintf('   4-year conversion: A+: %.1f%% | A-: %.1f%%\n', p_conv_Apos, p_conv_Aneg);
    fprintf('   ABC point estimate (full sample): A+: %.4f | A-: %.4f | Sum: %.4f\n', ...
        abc_Apos_point, abc_Aneg_point, abc_sum_point);
    fprintf('   ABC reported (point +/- boot SD, n=%d): A+: %.4f (%.4f) | A-: %.4f (%.4f) | Sum: %.4f (%.4f)\n', ...
        n_boot, abc_Apos_point, abc_Apos_std, abc_Aneg_point, abc_Aneg_std, abc_sum_point, abc_sum_std);
    fprintf('   ABC bootstrap mean (diagnostic only, upward-biased for KDE -- see Option A note above): A+: %.4f | A-: %.4f | Sum: %.4f\n', ...
        abc_Apos_bootmean, abc_Aneg_bootmean, abc_sum_bootmean);

    drawnow;

    % --- Output struct for Table 4b (same field names as km_subplot's
    % stats, so build_ABC_table can be reused directly). Per Option A,
    % the "_mean" fields hold the full-sample POINT estimate (not the
    % bootstrap mean); "_std" holds the bootstrap SD. ---
    stats = struct( ...
        'Biomarker', {lbl}, 'N', n_total, 'N_Apos', n_Apos, 'N_Aneg', n_Aneg, ...
        'ABC_Apos_point', abc_Apos_point, 'ABC_Aneg_point', abc_Aneg_point, ...
        'ABC_Apos_mean', abc_Apos_point, 'ABC_Apos_std', abc_Apos_std, ...
        'ABC_Aneg_mean', abc_Aneg_point, 'ABC_Aneg_std', abc_Aneg_std, ...
        'ABC_Sum_mean',  abc_sum_point,  'ABC_Sum_std',  abc_sum_std);
end


% =========================================================================
% HELPER: interpolated cumulative incidence from a KM survivor curve
% (standalone version of the old nested km_inc, reused by km_subplot and
% by the bootstrap loop below)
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
% HELPER: case-resampling bootstrap for ABC-KM (Table 4 confidence
% intervals)
%
% Method: nonparametric bootstrap, subject-level resampling with
% replacement (n_total subjects drawn per replicate, same n as the
% original sample). Biomarker status, PET status, conversion time and
% event indicator are resampled jointly (same row indices) so that
% within-subject associations are preserved. For each replicate, the
% ABC error (biomarker KM curve vs PET KM curve) is recomputed for the
% A+ and A- strata separately, exactly as in the point-estimate
% calculation. rng seeding is handled once by the caller (main
% function) for reproducibility across the four biomarkers.
% =========================================================================
function [abc_Apos_boot, abc_Aneg_boot] = bootstrap_ABC_KM(data, mask_Apos, mask_Apos_PET, T_grid, max_time, n_boot)
    n_total     = size(data, 1);
    convertTime = data.convertTime_bl;
    convertEvt  = data.Convert;

    abc_Apos_boot = nan(n_boot, 1);
    abc_Aneg_boot = nan(n_boot, 1);

    % Some resamples (with replacement) produce degenerate strata --
    % e.g. heavy ties or all events collapsing onto a single time point
    % -- for which ecdf's Kaplan-Meier computation can return F and X
    % vectors of mismatched length. Such replicates are discarded and
    % redrawn rather than allowed to crash the loop; this does not
    % affect the point-estimate computation above, which uses the full,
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
% HELPER: case-resampling bootstrap for ABC-Density (Table 4b confidence
% intervals), mirroring bootstrap_ABC_KM.
%
% Method: nonparametric bootstrap, subject-level resampling with
% replacement (n_total subjects drawn per replicate, same n as the
% original sample). Biomarker status, PET status, conversion time and
% event indicator are resampled jointly (same row indices) so that
% within-subject associations are preserved. For each replicate, only
% converters (event==1) are used to re-estimate the KDE density for the
% A+/A- biomarker strata and the A+/A- PET strata, exactly as in the
% point-estimate calculation in density_subplot; the ABC error (biomarker
% density vs PET density, integrated absolute difference) is then
% recomputed for A+ and A- separately. rng seeding is handled once by
% the caller (main function) for reproducibility across the four
% biomarkers, continuing the same stream used for the KM bootstrap.
%
% Replicates where any of the four strata (biomarker A+/A-, PET A+/A-)
% end up with fewer than 2 converters -- for which ksdensity cannot
% return a stable estimate -- are discarded and redrawn, analogous to
% the degenerate-resample handling in bootstrap_ABC_KM.
%
% Output:
%   abc_Apos_boot, abc_Aneg_boot - n_boot x 1 vectors of bootstrap
%       ABC-Density values for the A+ and A- strata.
%   F_Aplus_boot, F_Aminus_boot  - n_boot x numel(xi_grid) matrices of
%       the resampled biomarker A+/A- density curves, used to derive the
%       95%% percentile confidence bands shown in the figure.
% =========================================================================
function [abc_Apos_boot, abc_Aneg_boot, F_Aplus_boot, F_Aminus_boot] = ...
        bootstrap_ABC_Density(data, mask_Apos, mask_Apos_PET, xi_grid, n_boot)
    n_total     = size(data, 1);
    convertTime = data.convertTime_bl;
    convertEvt  = data.Convert;
    n_grid      = numel(xi_grid);

    abc_Apos_boot = nan(n_boot, 1);
    abc_Aneg_boot = nan(n_boot, 1);
    F_Aplus_boot  = nan(n_boot, n_grid);
    F_Aminus_boot = nan(n_boot, n_grid);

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
        idx_conv_b = e_b == 1;

        t_Aplus_b      = t_b(mA_b    & idx_conv_b);
        t_Aminus_b     = t_b(~mA_b   & idx_conv_b);
        t_PET_Aplus_b  = t_b(mPET_b  & idx_conv_b);
        t_PET_Aminus_b = t_b(~mPET_b & idx_conv_b);

        try
            if numel(t_Aplus_b) < 2 || numel(t_Aminus_b) < 2 || ...
               numel(t_PET_Aplus_b) < 2 || numel(t_PET_Aminus_b) < 2
                error('bootstrap_ABC_Density:degenerate', ...
                      'too few converters in one stratum for this resample');
            end

            fp_b    = ksdensity(t_Aplus_b,      xi_grid);
            fm_b    = ksdensity(t_Aminus_b,     xi_grid);
            fpetp_b = ksdensity(t_PET_Aplus_b,  xi_grid);
            fpetm_b = ksdensity(t_PET_Aminus_b, xi_grid);

            abc_Apos_boot(b) = trapz(xi_grid, abs(fp_b - fpetp_b));
            abc_Aneg_boot(b) = trapz(xi_grid, abs(fm_b - fpetm_b));
            F_Aplus_boot(b, :)  = fp_b;
            F_Aminus_boot(b, :) = fm_b;
            b = b + 1;
        catch
            n_discarded = n_discarded + 1;
        end
    end

    if b <= n_boot
        warning('bootstrap_ABC_Density: only %d/%d valid resamples obtained after %d attempts.', b-1, n_boot, attempt);
    end
    if n_discarded > 0
        fprintf('   (bootstrap: %d degenerate resample(s) discarded and redrawn)\n', n_discarded);
    end
end


% =========================================================================
% HELPER: assemble Table 4 (ABC-KM bootstrap summary) from the stats
% structs returned by km_subplot for the four biomarkers.
% Format: "mean (SD)" strings ready to drop into the LaTeX table, plus
% the underlying numeric columns for further processing.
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
% LOCAL FUNCTION: one row of the 4-year conversion rate table, for a
% single biomarker. Computes bootstrap KM and Density-based rates both
% for PET (evaluated on this biomarker's subject pool) and for the
% biomarker itself.
% =========================================================================
function row = conversion_rate_row(data, mask_Apos_PET, mask_Apos_bio, lbl, T_grid_km, max_time_km, cutoff_dens, n_boot)
    pet_stats = bootstrap_group_rate(data, mask_Apos_PET, T_grid_km, max_time_km, cutoff_dens, n_boot);
    bio_stats = bootstrap_group_rate(data, mask_Apos_bio, T_grid_km, max_time_km, cutoff_dens, n_boot);

    row = struct('Biomarker', {lbl}, 'PET', pet_stats, 'Bio', bio_stats);

    fprintf('-> %s:\n', lbl);
    fprintf('   PET       (N+=%d, N-=%d): KM A+: %.1f (%.1f) | A-: %.1f (%.1f)  ||  Dens A+: %.1f (%.1f) | A-: %.1f (%.1f)\n', ...
        pet_stats.N_pos, pet_stats.N_neg, pet_stats.KM_pos_mean, pet_stats.KM_pos_std, pet_stats.KM_neg_mean, pet_stats.KM_neg_std, ...
        pet_stats.Dens_pos_mean, pet_stats.Dens_pos_std, pet_stats.Dens_neg_mean, pet_stats.Dens_neg_std);
    fprintf('   %-9s (N+=%d, N-=%d): KM A+: %.1f (%.1f) | A-: %.1f (%.1f)  ||  Dens A+: %.1f (%.1f) | A-: %.1f (%.1f)\n', ...
        lbl, bio_stats.N_pos, bio_stats.N_neg, bio_stats.KM_pos_mean, bio_stats.KM_pos_std, bio_stats.KM_neg_mean, bio_stats.KM_neg_std, ...
        bio_stats.Dens_pos_mean, bio_stats.Dens_pos_std, bio_stats.Dens_neg_mean, bio_stats.Dens_neg_std);
end


% =========================================================================
% LOCAL FUNCTION: case-resampling bootstrap of the 4-year conversion rate
% for a single grouping mask (either PET positivity or biomarker
% positivity), computed two ways per replicate:
%   - KM:      Kaplan-Meier cumulative incidence at max_time_km (=4y).
%   - Density: raw proportion of subjects who converted within
%              cutoff_dens years (Convert==1 & convertTime_bl<=cutoff),
%              with no censoring correction. This is exactly the
%              definition already used for the P(Conv|...) annotation in
%              density_subplot -- it is not derived from the KDE curve
%              itself, only reported alongside it. Kept as a distinct
%              branch from KM (censoring-corrected) so their difference
%              reflects the effect of censoring, not a different metric.
% Both branches (mask==true / mask==false) are computed from the SAME
% resampled indices per replicate. Degenerate resamples (e.g. KM ecdf
% length mismatch) are discarded and redrawn, as in bootstrap_ABC_KM.
% =========================================================================
function stats = bootstrap_group_rate(data, mask, T_grid_km, max_time_km, cutoff_dens, n_boot)
    n_total     = size(data, 1);
    convertTime = data.convertTime_bl;
    convertEvt  = data.Convert;

    KM_pos_boot   = nan(n_boot, 1);  KM_neg_boot   = nan(n_boot, 1);
    Dens_pos_boot = nan(n_boot, 1);  Dens_neg_boot = nan(n_boot, 1);

    b            = 1;
    attempt      = 0;
    max_attempts = n_boot * 50;
    n_discarded  = 0;

    while b <= n_boot && attempt < max_attempts
        attempt = attempt + 1;
        idx_b = randi(n_total, n_total, 1);

        m_b = mask(idx_b);
        t_b = convertTime(idx_b);
        e_b = convertEvt(idx_b);

        try
            % --- KM branch (censoring-corrected) ---
            incP = km_inc(t_b(m_b),  e_b(m_b),  T_grid_km, max_time_km);
            incN = km_inc(t_b(~m_b), e_b(~m_b), T_grid_km, max_time_km);
            KM_pos_boot(b) = incP(end) * 100;
            KM_neg_boot(b) = incN(end) * 100;

            % --- Density branch (raw count within cutoff, no censoring
            % correction -- matches density_subplot's P(Conv|...)) ---
            n_pos = sum(m_b);  n_neg = sum(~m_b);
            conv_pos_cut = sum(m_b  & e_b == 1 & t_b <= cutoff_dens);
            conv_neg_cut = sum(~m_b & e_b == 1 & t_b <= cutoff_dens);

            Dens_pos_boot(b) = conv_pos_cut / max(1, n_pos) * 100;
            Dens_neg_boot(b) = conv_neg_cut / max(1, n_neg) * 100;

            b = b + 1;
        catch
            n_discarded = n_discarded + 1;
        end
    end

    if b <= n_boot
        warning('bootstrap_group_rate: only %d/%d valid resamples obtained after %d attempts.', b-1, n_boot, attempt);
    end
    if n_discarded > 0
        fprintf('   (bootstrap: %d degenerate resample(s) discarded and redrawn)\n', n_discarded);
    end

    stats = struct( ...
        'N_pos', sum(mask), 'N_neg', sum(~mask), ...
        'KM_pos_mean',   mean(KM_pos_boot,   'omitnan'), 'KM_pos_std',   std(KM_pos_boot,   'omitnan'), ...
        'KM_neg_mean',   mean(KM_neg_boot,   'omitnan'), 'KM_neg_std',   std(KM_neg_boot,   'omitnan'), ...
        'Dens_pos_mean', mean(Dens_pos_boot, 'omitnan'), 'Dens_pos_std', std(Dens_pos_boot, 'omitnan'), ...
        'Dens_neg_mean', mean(Dens_neg_boot, 'omitnan'), 'Dens_neg_std', std(Dens_neg_boot, 'omitnan'));
end


% =========================================================================
% LOCAL FUNCTION: assemble the 4-year conversion rate table (MATLAB
% table, for CSV export / console display) from the per-biomarker rows
% returned by conversion_rate_row.
% =========================================================================
function T = build_conv4y_table(rows)
    fmt = @(m, s) sprintf('%.1f (%.1f)', m, s);

    Biomarker           = {rows.Biomarker}';
    PET_N_pos           = arrayfun(@(r) r.PET.N_pos, rows)';
    PET_N_neg           = arrayfun(@(r) r.PET.N_neg, rows)';
    PET_KM_Apos_meanSD   = arrayfun(@(r) fmt(r.PET.KM_pos_mean,   r.PET.KM_pos_std),   rows, 'UniformOutput', false)';
    PET_KM_Aneg_meanSD   = arrayfun(@(r) fmt(r.PET.KM_neg_mean,   r.PET.KM_neg_std),   rows, 'UniformOutput', false)';
    PET_Dens_Apos_meanSD = arrayfun(@(r) fmt(r.PET.Dens_pos_mean, r.PET.Dens_pos_std), rows, 'UniformOutput', false)';
    PET_Dens_Aneg_meanSD = arrayfun(@(r) fmt(r.PET.Dens_neg_mean, r.PET.Dens_neg_std), rows, 'UniformOutput', false)';

    Bio_N_pos           = arrayfun(@(r) r.Bio.N_pos, rows)';
    Bio_N_neg           = arrayfun(@(r) r.Bio.N_neg, rows)';
    Bio_KM_Apos_meanSD   = arrayfun(@(r) fmt(r.Bio.KM_pos_mean,   r.Bio.KM_pos_std),   rows, 'UniformOutput', false)';
    Bio_KM_Aneg_meanSD   = arrayfun(@(r) fmt(r.Bio.KM_neg_mean,   r.Bio.KM_neg_std),   rows, 'UniformOutput', false)';
    Bio_Dens_Apos_meanSD = arrayfun(@(r) fmt(r.Bio.Dens_pos_mean, r.Bio.Dens_pos_std), rows, 'UniformOutput', false)';
    Bio_Dens_Aneg_meanSD = arrayfun(@(r) fmt(r.Bio.Dens_neg_mean, r.Bio.Dens_neg_std), rows, 'UniformOutput', false)';

    T = table(Biomarker, ...
        PET_N_pos, PET_N_neg, PET_KM_Apos_meanSD, PET_KM_Aneg_meanSD, PET_Dens_Apos_meanSD, PET_Dens_Aneg_meanSD, ...
        Bio_N_pos, Bio_N_neg, Bio_KM_Apos_meanSD, Bio_KM_Aneg_meanSD, Bio_Dens_Apos_meanSD, Bio_Dens_Aneg_meanSD);
end


% =========================================================================
% LOCAL FUNCTION: export the 4-year conversion rate table as a
% standalone LaTeX table (Spanish decimal comma, grouped column headers:
% PET amiloide | Biomarcador, each split into KM | Densidad and A+ | A-).
% =========================================================================
function write_latex_conv4y_table(rows, caption_transition, filename, str_group)
    es = @(x) strrep(sprintf('%.1f', x), '.', ',');  % Spanish decimal comma
    fmt = @(m, s) sprintf('%s (%s)', es(m), es(s));

    fid = fopen(filename, 'w');
    fprintf(fid, '%% Auto-generated by KM_Density_survival_biomarkers.m -- do not edit by hand.\n');
    fprintf(fid, '\\begin{table}[ht]\n\\centering\n');
    fprintf(fid, '\\caption{Tasa de conversi\\''on a 4 a\\~nos (\\%%), seg\\''un el PET amiloide y el biomarcador l\\''iquido, para la poblaci\\''on A+ y A- (%s). PET amiloide (KM): incidencia acumulada de Kaplan--Meier a 4 a\\~nos, evaluada sobre el mismo subgrupo de sujetos que el biomarcador de esa fila. KM: incidencia acumulada de Kaplan--Meier a 4 a\\~nos del biomarcador. Densidad: proporci\\''on de conversi\\''on a 4 a\\~nos sin correcci\\''on por censura (recuento directo, mismo criterio que la anotaci\\''on P(Conv$|\\cdot$) de las figuras de densidad). Media (DT) sobre 200 r\\''eplicas \\textit{bootstrap} de remuestreo por casos.}\n', caption_transition);
    fprintf(fid, '\\label{tab:Conv4y_KM_vs_Density_%s}\n', str_group);
    fprintf(fid, '\\begin{tabular}{l|ccc|ccc}\n\\hline\n');
    fprintf(fid, ' & \\multicolumn{3}{c|}{A+} & \\multicolumn{3}{c}{A-} \\\\\n');
    fprintf(fid, 'Biomarcador & PET amiloide (KM) & KM & Densidad & PET amiloide (KM) & KM & Densidad \\\\\n\\hline\n');

    for k = 1:numel(rows)
        r = rows(k);
        fprintf(fid, '%s & %s & %s & %s & %s & %s & %s \\\\\n', ...
            latex_label(r.Biomarker), ...
            fmt(r.PET.KM_pos_mean, r.PET.KM_pos_std), fmt(r.Bio.KM_pos_mean, r.Bio.KM_pos_std), fmt(r.Bio.Dens_pos_mean, r.Bio.Dens_pos_std), ...
            fmt(r.PET.KM_neg_mean, r.PET.KM_neg_std), fmt(r.Bio.KM_neg_mean, r.Bio.KM_neg_std), fmt(r.Bio.Dens_neg_mean, r.Bio.Dens_neg_std));
    end

    fprintf(fid, '\\hline\n\\end{tabular}\n\\end{table}\n');
    fclose(fid);
end


% =========================================================================
% HELPER: LaTeX-style biomarker label for plot titles only
% Renders "Ab42" as A-beta with a 42 subscript using MATLAB's default
% TeX title interpreter (\beta_{42}). Console/struct labels are left
% untouched so that fprintf output and ABC_table_KM stay plain text.
% Note: titles here are built with embedded '\n' line breaks, which the
% default 'tex' interpreter honors; switching to Interpreter='latex'
% would require passing a cell array per line instead, so 'tex' markup
% is used here to keep the existing multi-line title layout.
% =========================================================================
function s = latex_label(lbl)
    s = strrep(lbl, 'Ab42', 'A\beta_{42}');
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


% compute_baseline_conversion_time() ya no se usa aqui: convertTime_bl viene ya
% calculada en ./data/ADNI_survival_biomarkers.csv (ver
% build_survival_data_table.m).


% =========================================================================
% HELPER: load and merge all biomarker data
% =========================================================================
function T_subset = prepare_all_biomarkers_data(group)
    % Lee la tabla de biomarcadores ya unida y con las variables
    % derivadas (ver build_survival_data_table.m). No hace falta cargar
    % ADNIMERGE aparte -- el CSV ya trae DX_bl, AGE, Convert, ConvertTime,
    % onset y convertTime_bl, que es todo lo que este script necesita.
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
