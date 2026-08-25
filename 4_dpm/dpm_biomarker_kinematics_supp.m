function dpm_biomarker_kinematics_supp(group, poly_degree, n_boot)
% dpm_biomarker_kinematics_supp(group, poly_degree, n_boot)
%
%   group       : 1 = CU->MCI  (Leaspy_preAD)
%                 2 = MCI->dem (Leaspy_MCI2AD)
%   poly_degree : polynomial degree for population trend (default: 2)
%   n_boot      : bootstrap repetitions (default: 200), used both for
%                 the ABC/Pearson-r metrics of all four biomarkers and
%                 for the population-trend CI band.
%

% Dispersion diagnostics (RMSEbio, R2bio, RMSEratio): ABC and Pearson r
%   are computed only between the two FITTED population curves
%   (biomarker vs. Centiloids); neither says how far the raw individual
%   observations scatter around their own curve. Two biomarkers can have
%   near-identical ABC while one's individual trajectories hug its trend
%   tightly and the other's are widely scattered around a trend that
%   happens to sit close to Centiloids' on average. Three new bootstrap
%   outputs address this, all mean(SD) over the same 200 replicates as
%   ABC and r:
%     RMSEbio  : residual RMSE of the resampled biomarker points around
%                their own refit curve (z-score scale).
%     R2bio    : coefficient of determination of that same fit --
%                self-contained, no external denominator.
%     RMSEratio: RMSEbio / RMSEref_common. RMSEref_common is Centiloids'
%                own RMSE, but -- unlike an earlier version of this
%                diagnostic -- it is computed ONCE per transition, via
%                compute_rmse_bootstrap_reference(), over ALL subjects
%                with Centiloids available in t_range, NOT recomputed on
%                each biomarker's own paired subpopulation. A per-
%                biomarker denominator would confound the ratio with
%                each biomarker's differing subgroup composition (e.g.
%                the p-tau217 CU high-risk enrichment,
%                Tabla~\ref{tab:rep_baseline_sintetico}); the common
%                denominator isolates genuine differences in the
%                biomarker's own dispersion. A ratio well above 1 flags
%                a low-ABC biomarker whose population-mean match is not
%                representative of its individual-level behaviour (see
%                compute_ABC_corr_bootstrap_subject_paired).
%
% Metrics vs. Centiloids -- subject-level pairing (ABC and Pearson r,
% 3 decimal places):
%   For each biomarker (evaluated pairwise against Centiloids, no
%   cross-biomarker size matching), a subject qualifies if they have
%   AT LEAST ONE valid Centiloids observation AND AT LEAST ONE valid
%   biomarker observation, each within t_range -- regardless of
%   whether they occur at the same visit. All of that subject's
%   available visits are then used, separately, to fit the biomarker
%   trend and the Centiloids trend (the two curves need not share the
%   same time points).
%   - ABC (Area Between Curves): trapz(|y_trend_bio - y_trend_centiloids|).
%     Lower = more similar.
%   - r   : Pearson r between the two trend curves. Higher = more similar.
%
%
% CI band on the population trend: always shown, single bootstrap of
% data-sampling variability only. tau_i (and therefore Time_to_Event)
% is fixed at its point-estimate value -- the mean across DPM bootstrap
% model columns -- for every replicate; it is NOT redrawn per
% iteration. Each replicate resamples the (Time_to_Event, marker)
% observation pairs with replacement and refits the trend.
%
% Examples:
%   dpm_biomarker_kinematics_supp(1)              % degree 2, 200 boots
%   dpm_biomarker_kinematics_supp(1, 2, 500)      % degree 2, 500 boots
%   dpm_biomarker_kinematics_supp(2)              % MCI->dem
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

if nargin < 2, poly_degree = 2;   end
if nargin < 3, n_boot      = 200; end

% Fixed seed for reproducibility: 
rng(42);

if group == 1
    name_DPM  = "Leaspy_preAD";
    event_str = 'CU to MCI';
elseif group == 2
    name_DPM  = "Leaspy_MCI2AD";
    event_str = 'MCI to Dementia';
end

addpath('../utils/');

% -------------------------------------------------------------------------
% Load full cohort and compute GLOBAL z-score parameters BEFORE group filter
% -------------------------------------------------------------------------
% prepare_all_biomarkers_data_global returns the full merged table (all DX)
% so that µ and σ are estimated from the complete ADNI cohort.
T_all_merged = prepare_all_biomarkers_data_global();

vars_zscore = {'CENTILOIDS','pT217_F','pT217AB42','ptauAB','PLASMAPTAU181'};
zscore_params = struct();
for v = 1:numel(vars_zscore)
    col = vars_zscore{v};
    zscore_params.(col).mu = mean(T_all_merged.(col), 'omitmissing');
    zscore_params.(col).sg = std(T_all_merged.(col),  'omitmissing');
end

% -------------------------------------------------------------------------
% Apply STRICT baseline-diagnosis filter, join DPM estimations, compute
% Time_to_Event
% -------------------------------------------------------------------------
ADNI_group = apply_group_filter_baseline_dx(T_all_merged, group);

tau_estimations = load_tau_estimations(name_DPM);
[~, ADNI_select] = join_estimation_tau(ADNI_group, tau_estimations);

colsEst         = contains(ADNI_select.Properties.VariableNames, 'Modelo_');
matrizModelos   = ADNI_select{:, colsEst};
edadEventoMedia = mean(matrizModelos, 2, 'omitnan');
ADNI_select.Time_to_Event = (ADNI_select.AGE + ADNI_select.M / 12) - edadEventoMedia;

t_range = [-10, 5];

% -------------------------------------------------------------------------
% Subject-level tau-range filter: keep a subject only if AT LEAST ONE of
% their visits has Time_to_Event within t_range. Subjects whose entire
% disease-time trajectory falls outside the window are dropped
% completely (all their rows), not just masked visit-by-visit -- so
% every subsequent step (point estimates, bootstrap, CI band, and the
% individual-trajectory plot) works on the same population.
% -------------------------------------------------------------------------
mask_tau_range = ~isnan(ADNI_select.Time_to_Event) & ...
                  ADNI_select.Time_to_Event >= t_range(1) & ...
                  ADNI_select.Time_to_Event <= t_range(2);
RIDs_in_range  = unique(ADNI_select.RID(mask_tau_range));
ADNI_select    = ADNI_select(ismember(ADNI_select.RID, RIDs_in_range), :);

% -------------------------------------------------------------------------
% Apply GLOBAL z-score to the group subset (params from full cohort above)
% -------------------------------------------------------------------------
for v = 1:numel(vars_zscore)
    col = vars_zscore{v};
    mu  = zscore_params.(col).mu;
    sg  = zscore_params.(col).sg;
    ADNI_select.(col) = (ADNI_select.(col) - mu) / sg;
end

% -------------------------------------------------------------------------
% Point estimates and bootstrap: SUBJECT-level pairing with Centiloids.
% For each biomarker, a subject qualifies if they have AT LEAST ONE
% valid Centiloids observation AND AT LEAST ONE valid biomarker
% observation (each within t_range; biomarker additionally 3*IQR
% clipped) -- regardless of whether they come from the same visit. All
% of that subject's available visits (for each variable separately)
% are then used to fit the two trend curves. This is done independently
% per biomarker (pairwise vs. Centiloids); no common sample size is
% imposed across the four biomarkers.
% Presentation order: CSF, p-tau217, p-tau217/Abeta42, p-tau181.
% -------------------------------------------------------------------------
markers_order = {'ptauAB', 'pT217_F', 'pT217AB42', 'PLASMAPTAU181'};
n_markers     = numel(markers_order);

ABC_point  = nan(1, n_markers);
r_point    = nan(1, n_markers);
nsubj_pt   = nan(1, n_markers);
nobsB_pt   = nan(1, n_markers);
nobsC_pt   = nan(1, n_markers);

for i = 1:n_markers
    [ABC_point(i), r_point(i), nsubj_pt(i), nobsB_pt(i), nobsC_pt(i)] = ...
        compute_ABC_corr_subject_paired_point( ...
            ADNI_select, markers_order{i}, 'CENTILOIDS', t_range, poly_degree);
end

ABC_mean = nan(1, n_markers);  ABC_sd = nan(1, n_markers);
r_mean   = nan(1, n_markers);  r_sd   = nan(1, n_markers);
RMSEbio_mean = nan(1, n_markers);  RMSEbio_sd = nan(1, n_markers);
R2bio_mean   = nan(1, n_markers);  R2bio_sd   = nan(1, n_markers);
RMSEratio_mean = nan(1, n_markers);  RMSEratio_sd = nan(1, n_markers);

% Common, biomarker-independent reference denominator: Centiloids' own
% RMSE bootstrap, computed ONCE per transition over all subjects with
% Centiloids available in t_range (not restricted to any biomarker's own
% paired subpopulation). Reused as the denominator for all four
% biomarkers below, so the ratio is not confounded by each biomarker's
% differing subgroup composition.
boot_rmse_ref_common = compute_rmse_bootstrap_reference( ...
    ADNI_select, 'CENTILOIDS', t_range, poly_degree, n_boot);
RMSEref_common_mean = mean(boot_rmse_ref_common, 'omitnan');
RMSEref_common_sd   = std(boot_rmse_ref_common,  'omitnan');

for i = 1:n_markers
    [ABC_mean(i), ABC_sd(i), r_mean(i), r_sd(i), ...
     RMSEbio_mean(i), RMSEbio_sd(i), R2bio_mean(i), R2bio_sd(i), ...
     RMSEratio_mean(i), RMSEratio_sd(i)] = ...
        compute_ABC_corr_bootstrap_subject_paired( ...
            ADNI_select, markers_order{i}, 'CENTILOIDS', t_range, poly_degree, ...
            n_boot, boot_rmse_ref_common);
end

% -------------------------------------------------------------------------
% Console output
% -------------------------------------------------------------------------
sep  = repmat('-', 1, 118);
sep2 = repmat('=', 1, 118);

fprintf('\n%s\n', sep2);
fprintf('  Biomarker metrics vs. CENTILOIDS  [%s]  (poly=%d)\n', event_str, poly_degree);
fprintf('%s\n', sep2);
fprintf('  Subject-level pairing (same subject, any visit), pairwise per biomarker.\n');
fprintf('  Bootstrap: n_boot=%d, subject-level cluster resampling (with replacement)\n', n_boot);
fprintf('  RMSEbio: RMSE of biomarker points around own trend (z-score). R2bio: coefficient\n');
fprintf('  of determination of that same fit. RMSEratio = RMSEbio / RMSEref_common, where\n');
fprintf('  RMSEref_common = %.3f (%.3f) is Centiloids'' own RMSE, computed ONCE over all\n', ...
    RMSEref_common_mean, RMSEref_common_sd);
fprintf('  subjects with Centiloids in range (not per-biomarker paired subpopulation).\n');
fprintf('%s\n', sep);
fprintf('%-16s %6s %8s %8s  %14s  %14s  %14s  %14s  %14s\n', ...
    'Biomarker', 'N_subj', 'N_obs_B', 'N_obs_CL', 'ABC mean (SD)', 'r mean (SD)', ...
    'RMSEbio (SD)', 'R2bio (SD)', 'RMSEratio (SD)');
fprintf('%s\n', sep);
for i = 1:n_markers
    fprintf('%-16s %6d %8d %8d  %6.3f (%.3f)  %6.3f (%.3f)  %6.3f (%.3f)  %6.3f (%.3f)  %6.3f (%.3f)\n', ...
        markers_order{i}, nsubj_pt(i), nobsB_pt(i), nobsC_pt(i), ...
        ABC_mean(i), ABC_sd(i), r_mean(i), r_sd(i), ...
        RMSEbio_mean(i), RMSEbio_sd(i), R2bio_mean(i), R2bio_sd(i), ...
        RMSEratio_mean(i), RMSEratio_sd(i));
end
fprintf('%s\n\n', sep2);

% -------------------------------------------------------------------------
% Figure: one row per biomarker family. Column 1 of each row is
% Centiloids refit on that row's biomarker-paired population (not the
% full group); the remaining columns are the biomarker(s) of that row.
% Row order matches the paper's canonical biomarker ordering: CSF,
% p-tau217 (+ratio), p-tau181. The p-tau217 row has an extra column for
% its ratio with Abeta42.
% -------------------------------------------------------------------------
figure; clf;
z_range = [-1, 3];

% Plain labels (fed to plot_natural_history_trajectory, which applies
% latex_label() internally -- AB42 becomes $A\beta_{42}$, underscores
% get escaped). Do NOT pass already-LaTeX-formatted strings here, or
% the underscore inside \beta_{42} would get re-escaped and break.
% Parallel to markers_order = {'ptauAB','pT217_F','pT217AB42','PLASMAPTAU181'}.
marker_labels_plain = {'CSF p-tau/AB42', 'Plasma p-tau217', ...
                        'Plasma p-tau217/AB42', 'Plasma p-tau181'};

% Pre-formatted LaTeX labels, used only for the external title override
% below (built directly as a cell array with 'Interpreter','latex').
marker_labels = {'CSF p-tau/A$\beta_{42}$', 'Plasma p-tau217', ...
                  'Plasma p-tau217/A$\beta_{42}$', 'Plasma p-tau181'};

% One row per biomarker family; each entry lists the markers_order
% indices that belong to that row, in display order.
row_marker_idx  = {1, [2 3], 4};             % {CSF}, {p-tau217, ratio}, {p-tau181}
row_labels_plain = {'CSF p-tau/AB42', 'Plasma p-tau217', 'Plasma p-tau181'};

n_rows = numel(row_marker_idx);
n_cols = 1 + max(cellfun(@numel, row_marker_idx));   % 1 (Centiloids) + up to 2
set(gcf, 'Position', [50, 50, 340*n_cols, 300*n_rows]);

for r = 1:n_rows
    idx_row  = row_marker_idx{r};
    idx_primary = idx_row(1);   % row's Centiloids pairs with this marker

    % Row's Centiloids column: refit on the subject-paired population of
    % the row's primary biomarker (p-tau217 for that row; the sole
    % marker for the CSF and p-tau181 rows), not the full group.
    [~, ~, RIDs_row] = get_subject_paired_masks( ...
        ADNI_select, markers_order{idx_primary}, 'CENTILOIDS', t_range);
    ADNI_row_ref = ADNI_select(ismember(ADNI_select.RID, RIDs_row), :);

    subplot(n_rows, n_cols, (r-1)*n_cols + 1);
    plot_natural_history_trajectory(ADNI_row_ref, 'CENTILOIDS', ...
        group, t_range, z_range, poly_degree, [], n_boot);
    title(sprintf('Centiloids (paired w/ %s)', row_labels_plain{r}), ...
          'FontSize', 9);

    for c = 1:numel(idx_row)
        i = idx_row(c);   % index into markers_order / ABC_mean / r_mean

        % Biomarker column: refit on ITS OWN subject-paired population
        % (independent of the row's primary marker when c > 1, i.e. for
        % the ratio column of the p-tau217 row).
        [~, ~, RIDs_bio] = get_subject_paired_masks( ...
            ADNI_select, markers_order{i}, 'CENTILOIDS', t_range);
        ADNI_bio = ADNI_select(ismember(ADNI_select.RID, RIDs_bio), :);

        subplot(n_rows, n_cols, (r-1)*n_cols + 1 + c);
        plot_natural_history_trajectory(ADNI_bio, markers_order{i}, ...
            group, t_range, z_range, poly_degree, marker_labels_plain{i}, n_boot);
        title({marker_labels{i}, ...
               sprintf('ABC = %.3f (%.3f)   r = %.3f (%.3f)', ...
                       ABC_mean(i), ABC_sd(i), r_mean(i), r_sd(i))}, ...
              'Interpreter', 'latex', 'FontSize', 9);
    end
end

rmpath('../utils/');
end


% =========================================================================
%  HELPER: SUBJECT-LEVEL PAIRED MASKS (marker vs. reference column)
% =========================================================================

function [mask_bio, mask_ref, RIDs_common] = get_subject_paired_masks( ...
        tabla, marcador, ref_col, t_range)
% GET_SUBJECT_PAIRED_MASKS
%   A subject qualifies ("paired") if they have AT LEAST ONE valid
%   'marcador' observation AND AT LEAST ONE valid 'ref_col' observation,
%   each within t_range (marcador additionally 3*IQR-clipped),
%   regardless of whether they occur at the same visit. Returns
%   row-level masks (mask_bio, mask_ref) restricted to ALL visits of
%   those qualifying subjects for each variable separately, plus the
%   list of qualifying subject IDs.

    mask_bio_raw = ~isnan(tabla.(marcador)) & ~isnan(tabla.Time_to_Event) & ...
                   tabla.Time_to_Event >= t_range(1) & tabla.Time_to_Event <= t_range(2);

    if sum(mask_bio_raw) > 0
        y_raw   = tabla.(marcador)(mask_bio_raw);
        q1      = prctile(y_raw,25);  q3 = prctile(y_raw,75);  iqr_v = q3 - q1;
        keep    = (y_raw >= q1-3*iqr_v) & (y_raw <= q3+3*iqr_v);
        idx_raw = find(mask_bio_raw);
        mask_bio_raw = false(height(tabla), 1);
        mask_bio_raw(idx_raw(keep)) = true;
    end

    mask_ref_raw = ~isnan(tabla.(ref_col)) & ~isnan(tabla.Time_to_Event) & ...
                   tabla.Time_to_Event >= t_range(1) & tabla.Time_to_Event <= t_range(2);

    RIDs_bio    = unique(tabla.RID(mask_bio_raw));
    RIDs_ref    = unique(tabla.RID(mask_ref_raw));
    RIDs_common = intersect(RIDs_bio, RIDs_ref);

    mask_bio = mask_bio_raw & ismember(tabla.RID, RIDs_common);
    mask_ref = mask_ref_raw & ismember(tabla.RID, RIDs_common);
end


% =========================================================================
%  METRICS: ABC and Pearson r, subject-level paired, FULL data point estimate
% =========================================================================

function [ABC_val, corr_val, n_subj, n_obs_bio, n_obs_ref] = ...
        compute_ABC_corr_subject_paired_point(tabla, marcador, ref_col, t_range, poly_degree)
% COMPUTE_ABC_CORR_SUBJECT_PAIRED_POINT
%   Point estimate (no subsampling) on the subject-level paired
%   criterion: the biomarker trend is fit on ALL visits of qualifying
%   subjects (subjects with >=1 valid marcador obs AND >=1 valid
%   ref_col obs), and the reference trend is fit on ALL of those same
%   subjects' ref_col visits -- not necessarily the same rows/visits.

    x_eval = linspace(t_range(1), t_range(2), 200);

    ABC_val = NaN;  corr_val = NaN;
    n_subj  = 0;    n_obs_bio = 0;  n_obs_ref = 0;

    [mask_bio, mask_ref, RIDs_common] = get_subject_paired_masks(tabla, marcador, ref_col, t_range);

    n_subj    = numel(RIDs_common);
    n_obs_bio = sum(mask_bio);
    n_obs_ref = sum(mask_ref);

    if n_obs_bio < poly_degree + 2 || n_obs_ref < poly_degree + 2, return; end

    y_tb = fit_population_trajectory( ...
        tabla.Time_to_Event(mask_bio), tabla.(marcador)(mask_bio), x_eval, poly_degree);
    y_tr = fit_population_trajectory( ...
        tabla.Time_to_Event(mask_ref), tabla.(ref_col)(mask_ref), x_eval, poly_degree);

    ok = ~isnan(y_tb) & ~isnan(y_tr);
    if sum(ok) > 2
        ABC_val = trapz(x_eval(ok), abs(y_tr(ok) - y_tb(ok)));
        r = corrcoef(y_tb(ok), y_tr(ok));
        corr_val = r(1,2);
    end
end


% =========================================================================
%  METRICS: RMSE ratio, common reference denominator (computed once per
%  transition, independent of any biomarker's own paired subpopulation)
% =========================================================================

function boot_rmse_ref = compute_rmse_bootstrap_reference(tabla, ref_col, t_range, poly_degree, n_boot)
% COMPUTE_RMSE_BOOTSTRAP_REFERENCE
%   Bootstrap distribution (n_boot replicates) of Centiloids' own RMSE
%   around its own fitted trend, computed ONCE per transition over ALL
%   subjects with a valid ref_col observation in t_range -- independent
%   of which biomarker will later use it as a denominator. Fixing this
%   denominator avoids confounding the RMSE ratio with the differing
%   subpopulation composition of each biomarker's own subject-paired
%   sample (e.g. the p-tau217 CU subgroup enrichment for high-risk
%   subjects, Tabla~\ref{tab:rep_baseline_sintetico}), which could
%   otherwise shrink or inflate RMSE_ref independently of any real
%   difference in Centiloids' own dispersion.

    mask_ref_all = ~isnan(tabla.(ref_col)) & ~isnan(tabla.Time_to_Event) & ...
                   tabla.Time_to_Event >= t_range(1) & tabla.Time_to_Event <= t_range(2);
    RIDs_all = unique(tabla.RID(mask_ref_all));
    n_R = numel(RIDs_all);

    boot_rmse_ref = nan(n_boot, 1);
    if n_R < 3, return; end

    rid_ref = tabla.RID(mask_ref_all);
    x_ref   = tabla.Time_to_Event(mask_ref_all);
    y_ref   = tabla.(ref_col)(mask_ref_all);

    for b = 1:n_boot
        sel_subj = RIDs_all(randi(n_R, n_R, 1));   % subjects, with replacement

        x_r_boot = [];  y_r_boot = [];
        for s = 1:n_R
            rid_s = sel_subj(s);
            x_r_boot = [x_r_boot; x_ref(rid_ref == rid_s)]; %#ok<AGROW>
            y_r_boot = [y_r_boot; y_ref(rid_ref == rid_s)]; %#ok<AGROW>
        end

        if numel(x_r_boot) < poly_degree + 2, continue; end

        [~, rmse_r] = fit_population_trajectory(x_r_boot, y_r_boot, x_r_boot, poly_degree);
        boot_rmse_ref(b) = rmse_r;
    end
end


% =========================================================================
%  METRICS: ABC and Pearson r, subject-level paired, cluster bootstrap
% =========================================================================

function [ABC_mean, ABC_sd, corr_mean, corr_sd, ...
          RMSEbio_mean, RMSEbio_sd, R2bio_mean, R2bio_sd, ...
          RMSEratio_mean, RMSEratio_sd] = ...
        compute_ABC_corr_bootstrap_subject_paired( ...
            tabla, marcador, ref_col, t_range, poly_degree, n_boot, boot_rmse_ref_common)
% COMPUTE_ABC_CORR_BOOTSTRAP_SUBJECT_PAIRED
%   Subject-level cluster bootstrap: each replicate draws n_subj
%   qualifying subjects WITH replacement (native N, no cross-biomarker
%   size matching). For each drawn subject (repeated if drawn more than
%   once), ALL their marcador visits and ALL their ref_col visits are
%   pooled -- the two trend curves are refit independently on their own
%   pooled (time, value) pairs, so visits do not need to coincide.
%
%   Dispersion diagnostics, orthogonal to ABC and r. ABC and r compare
%   only the two FITTED population curves; neither says anything about
%   how far the raw individual observations scatter around their own
%   curve.
%     RMSEbio_mean/SD : residual RMSE of the resampled marcador points
%                        around their own refit trend (z-score scale),
%                        mean(SD) over the n_boot replicates.
%     R2bio_mean/SD   : coefficient of determination of that same fit
%                        (self-contained, no external denominator).
%     RMSEratio_mean/SD : RMSE_bio / RMSE_ref, where RMSE_ref comes from
%                        boot_rmse_ref_common -- a bootstrap distribution
%                        of Centiloids' own RMSE computed ONCE per
%                        transition over ALL subjects with Centiloids
%                        available (compute_rmse_bootstrap_reference),
%                        NOT recomputed on this biomarker's own paired
%                        subpopulation. Replicate b of RMSEbio is divided
%                        by replicate b of boot_rmse_ref_common; since
%                        the two bootstraps are independent, this yields
%                        a valid empirical distribution for the ratio.
%                        Using a common, biomarker-independent
%                        denominator avoids confounding the ratio with
%                        each biomarker's differing subpopulation
%                        composition (e.g. the p-tau217 CU high-risk
%                        enrichment, Tabla~\ref{tab:rep_baseline_sintetico}).
%                        A ratio well above 1 flags a low-ABC biomarker
%                        whose population-mean match is not
%                        representative of its individual-level
%                        behaviour.

    x_eval = linspace(t_range(1), t_range(2), 200);

    [mask_bio, mask_ref, RIDs_common] = get_subject_paired_masks(tabla, marcador, ref_col, t_range);
    n_R = numel(RIDs_common);

    ABC_mean = NaN; ABC_sd = NaN; corr_mean = NaN; corr_sd = NaN;
    RMSEbio_mean = NaN; RMSEbio_sd = NaN; R2bio_mean = NaN; R2bio_sd = NaN;
    RMSEratio_mean = NaN; RMSEratio_sd = NaN;
    if n_R < 3, return; end

    rid_bio = tabla.RID(mask_bio);
    x_bio   = tabla.Time_to_Event(mask_bio);
    y_bio   = tabla.(marcador)(mask_bio);

    rid_ref = tabla.RID(mask_ref);
    x_ref   = tabla.Time_to_Event(mask_ref);
    y_ref   = tabla.(ref_col)(mask_ref);

    boot_area = nan(n_boot, 1);
    boot_corr = nan(n_boot, 1);
    boot_rmse = nan(n_boot, 1);
    boot_R2   = nan(n_boot, 1);

    for b = 1:n_boot
        sel_subj = RIDs_common(randi(n_R, n_R, 1));   % subjects, with replacement

        % Cluster bootstrap: loop over the (possibly repeated) drawn
        % subjects and pool each one's rows once per draw, so a subject
        % drawn twice contributes its visits twice.
        x_b_boot = [];  y_b_boot = [];
        x_r_boot = [];  y_r_boot = [];
        for s = 1:n_R
            rid_s = sel_subj(s);
            x_b_boot = [x_b_boot; x_bio(rid_bio == rid_s)]; %#ok<AGROW>
            y_b_boot = [y_b_boot; y_bio(rid_bio == rid_s)]; %#ok<AGROW>
            x_r_boot = [x_r_boot; x_ref(rid_ref == rid_s)]; %#ok<AGROW>
            y_r_boot = [y_r_boot; y_ref(rid_ref == rid_s)]; %#ok<AGROW>
        end

        if numel(x_b_boot) < poly_degree + 2 || numel(x_r_boot) < poly_degree + 2
            continue;
        end

        [y_tb, rmse_b, R2_b] = fit_population_trajectory(x_b_boot, y_b_boot, x_eval, poly_degree);
        y_tr = fit_population_trajectory(x_r_boot, y_r_boot, x_eval, poly_degree);

        ok = ~isnan(y_tb) & ~isnan(y_tr);
        if sum(ok) > 2
            boot_area(b) = trapz(x_eval(ok), abs(y_tr(ok) - y_tb(ok)));
            r = corrcoef(y_tb(ok), y_tr(ok));
            boot_corr(b) = r(1,2);
        end

        boot_rmse(b) = rmse_b;
        boot_R2(b)   = R2_b;
    end

    ABC_mean  = mean(boot_area, 'omitnan');
    ABC_sd    = std(boot_area,  'omitnan');
    corr_mean = mean(boot_corr, 'omitnan');
    corr_sd   = std(boot_corr,  'omitnan');

    RMSEbio_mean = mean(boot_rmse, 'omitnan');
    RMSEbio_sd   = std(boot_rmse,  'omitnan');
    R2bio_mean   = mean(boot_R2,   'omitnan');
    R2bio_sd     = std(boot_R2,    'omitnan');

    n_pair = min(numel(boot_rmse), numel(boot_rmse_ref_common));
    boot_ratio = nan(n_pair, 1);
    for b = 1:n_pair
        if ~isnan(boot_rmse(b)) && ~isnan(boot_rmse_ref_common(b)) && boot_rmse_ref_common(b) > 0
            boot_ratio(b) = boot_rmse(b) / boot_rmse_ref_common(b);
        end
    end
    RMSEratio_mean = mean(boot_ratio, 'omitnan');
    RMSEratio_sd   = std(boot_ratio,  'omitnan');
end


% =========================================================================
%  CORE: POLYNOMIAL TREND FITTING
% =========================================================================

function [y_plot, rmse_fit, R2_fit] = fit_population_trajectory(x_fit, y_fit, x_plot, poly_degree)
% FIT_POPULATION_TRAJECTORY
%   y_plot   : polynomial fit evaluated at x_plot (as before).
%   rmse_fit : (optional 2nd output) RMSE of the individual (x_fit,
%              y_fit) points that survived the 3*IQR clip, relative to
%              the fitted curve evaluated at their own x. Quantifies how
%              tightly individual observations hug their own population
%              trend -- orthogonal to ABC (level match between two
%              trends) and to the curve-to-curve r (shape match between
%              two trends): see compute_ABC_corr_bootstrap_subject_paired.
%   R2_fit   : (optional 3rd output) coefficient of determination of the
%              same fit, 1 - SS_res/SS_tot on the clipped points. Self-
%              contained dispersion diagnostic: does not require any
%              reference/denominator biomarker, unlike an RMSE ratio.

    if nargin < 4, poly_degree = 2; end

    q1 = prctile(y_fit,25);  q3 = prctile(y_fit,75);  iqr_v = q3-q1;
    keep = y_fit >= (q1-3*iqr_v) & y_fit <= (q3+3*iqr_v);
    x_c = x_fit(keep);  y_c = y_fit(keep);

    if numel(x_c) < poly_degree + 2
        y_plot   = nan(size(x_plot));
        rmse_fit = NaN;
        R2_fit   = NaN;
        return;
    end
    p      = polyfit(x_c, y_c, poly_degree);
    y_plot = polyval(p, x_plot);

    if nargout > 1
        y_c_fit  = polyval(p, x_c);
        ss_res   = sum((y_c - y_c_fit).^2);
        rmse_fit = sqrt(ss_res / numel(y_c));

        if nargout > 2
            ss_tot = sum((y_c - mean(y_c)).^2);
            if ss_tot > 0
                R2_fit = 1 - ss_res / ss_tot;
            else
                R2_fit = NaN;
            end
        end
    end
end


% =========================================================================
%  VISUALIZATION (unchanged logic from v1_6)
% =========================================================================

function plot_natural_history_trajectory(tablaADNI, marcador, ...
        group, t_range, z_range, poly_degree, lbl, n_boot)
% PLOT_NATURAL_HISTORY_TRAJECTORY
%
%   lbl    : display label for the title/axis (LaTeX-rendered, e.g. for
%            'AB42' biomarkers). Defaults to the raw column name in
%            marcador if not given.
%   n_boot : number of bootstrap replicates for the CI band (default 200).
%
%   CI band: always shown, SINGLE bootstrap of data-sampling variability
%   only. tau_i (hence tablaADNI.Time_to_Event, already computed upstream
%   as the mean across DPM bootstrap models) is fixed for every replicate
%   -- it is not redrawn. Each replicate resamples, with replacement, the
%   (Time_to_Event, marker) observation pairs within t_range and refits
%   the population trend. No DPM model-uncertainty draw is performed here
%   (no double bootstrap).

    if nargin < 5,  z_range     = [];   end
    if nargin < 6,  poly_degree = 2;    end
    if nargin < 7 || isempty(lbl), lbl = marcador; end
    if nargin < 8,  n_boot      = 200;  end

    % Colour scheme -- two categories only: stable vs. progressor. The
    % third ("already converted at baseline") category used by earlier
    % versions -- sMCI for group=1, Dementia for group=2 -- no longer
    % applies: apply_group_filter_baseline_dx() excludes exactly that
    % population (baseline-stable-MCI for group=1, baseline-AD for
    % group=2) upstream, so no subject in tablaADNI can satisfy it.
    if group == 1
        col_green = [0.15, 0.65, 0.15];  lbl_green = 'sCU';
        col_blue  = [0.15, 0.15, 0.80];  lbl_blue  = 'pCU';
        event_lbl = 'CU to MCI';
    else
        col_green = [0.15, 0.65, 0.15];  lbl_green = 'sMCI';
        col_blue  = [0.15, 0.15, 0.80];  lbl_blue  = 'pMCI';
        event_lbl = 'MCI to Dementia';
    end
    alpha_ind = 0.25;

    hold on;

    % Individual trajectories (ALL available data for the marker)
    RIDs = unique(tablaADNI.RID);
    for i = 1:length(RIDs)
        idxSubj = tablaADNI.RID == RIDs(i);
        sub     = sortrows(tablaADNI(idxSubj,:), 'M');

        if any(sub.Convert == 1)
            clr = [col_blue,  alpha_ind];
        else
            clr = [col_green, alpha_ind];
        end

        maskV = ~isnan(sub.Time_to_Event) & ~isnan(sub.(marcador));
        if sum(maskV) >= 2
            plot(sub.Time_to_Event(maskV), sub.(marcador)(maskV), ...
                 'Color', clr, 'LineWidth', 0.5, 'HandleVisibility', 'off');
        end
    end

    % Population trend (full data)
    validData = ~isnan(tablaADNI.(marcador)) & ~isnan(tablaADNI.Time_to_Event);
    x_all     = tablaADNI.Time_to_Event(validData);
    y_all     = tablaADNI.(marcador)(validData);
    maskRange = x_all >= t_range(1) & x_all <= t_range(2);
    x_fit     = x_all(maskRange);
    y_fit     = y_all(maskRange);
    x_plot    = linspace(t_range(1), t_range(2), 200);

    if numel(x_fit) >= poly_degree + 2
        y_trend = fit_population_trajectory(x_fit, y_fit, x_plot, poly_degree);
        plot(x_plot, y_trend, 'k', 'LineWidth', 3.5, 'DisplayName', 'Population trend');

        % --- CI band: single bootstrap, data-sampling variability only ---
        % tau_i (Time_to_Event) is fixed at its point-estimate value for
        % every replicate -- x_fit/y_fit (already restricted to t_range)
        % are simply resampled with replacement and refit. No DPM
        % model-uncertainty draw, no double bootstrap.
        n_obs_fit = numel(x_fit);
        if n_obs_fit >= poly_degree + 2
            boot_mat = nan(n_boot, numel(x_plot));

            for b = 1:n_boot
                idx_b = randi(n_obs_fit, n_obs_fit, 1);
                boot_mat(b,:) = fit_population_trajectory( ...
                    x_fit(idx_b), y_fit(idx_b), x_plot, poly_degree);
            end

            ci_lo = prctile(boot_mat, 2.5,  1);
            ci_hi = prctile(boot_mat, 97.5, 1);
            fill([x_plot, fliplr(x_plot)], [ci_lo, fliplr(ci_hi)], ...
                 [0.3 0.3 0.3], 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');
        end
    end

    % Aesthetics
    xlim(t_range);
    if ~isempty(z_range), ylim(z_range); end
    grid on; box on;
    xline(0, '--k', 'LineWidth', 1.5, ...
          'Label', event_lbl, 'LabelVerticalAlignment', 'bottom', ...
          'HandleVisibility', 'off');
    xlabel('Years relative to event (T = 0)');
    ylabel([latex_label(lbl) ' (z-score)'], 'Interpreter', 'latex');
    title(latex_label(lbl), 'Interpreter', 'latex');

    plot(nan, nan, 'Color', col_green, 'LineWidth', 1.5, 'DisplayName', lbl_green);
    plot(nan, nan, 'Color', col_blue,  'LineWidth', 1.5, 'DisplayName', lbl_blue);
    legend('Location', 'best', 'FontSize', 8);
end


% =========================================================================
%  INFRASTRUCTURE (unchanged from v1_6)
% =========================================================================

% =========================================================================
% HELPER: LaTeX-style biomarker label for axis/title text.
% Renders "AB42" (or "Ab42") as A-beta-42 using real LaTeX math mode,
% for use with title(...,'Interpreter','latex') / ylabel(...). Also
% escapes any other literal underscores (e.g. raw column names like
% 'pT217_F') so the string is always valid LaTeX -- an unescaped '_'
% outside math mode throws "String ... must have valid interpreter
% syntax" and silently fails to render.
% =========================================================================
function s = latex_label(lbl)
    s = regexprep(lbl, 'Ab42|AB42', '@@BETA42@@');   % protect before escaping
    s = strrep(s, '_', '\_');                         % escape literal underscores
    s = strrep(s, '@@BETA42@@', '$A\beta_{42}$');     % insert the math snippet
end

function age_onset = load_tau_estimations(name_DPM)
    % Lee el CSV producido por export_dpm_tau_estimates.m (columnas RID,
    % tau_hat_boot1..tau_hat_bootN, tau_hat_mean) y lo reconstruye como
    % la misma matriz numerica [RID, tau_hat_boot1..N] que antes venia
    % del .mat original -- se descarta tau_hat_mean.
    if name_DPM == "Leaspy_preAD"
        T_onset = readtable('../data/dpm_tau_estimates_preAD.csv');
    elseif name_DPM == "Leaspy_MCI2AD"
        T_onset = readtable('../data/dpm_tau_estimates_MCI2AD.csv');
    end
    bootCols = startsWith(T_onset.Properties.VariableNames, 'tau_hat_boot');
    age_onset = [T_onset.RID, table2array(T_onset(:, bootCols))];
    age_onset(age_onset == inf) = nan;
    filas_vacias = all(isnan(age_onset(:,2:end)), 2);
    age_onset    = age_onset(~filas_vacias, :);
end

function [tablaFinal, tablaFiltrada] = join_estimation_tau(tablaADNI, matrizEstimaciones)
    numEst  = size(matrizEstimaciones, 2) - 1;
    nombres = [{'RID'}, arrayfun(@(x) sprintf('Modelo_%d', x), 1:numEst, 'UniformOutput', false)];
    tablaEst = array2table(matrizEstimaciones, 'VariableNames', nombres);
    tablaFinal = outerjoin(tablaADNI, tablaEst, ...
        'Keys', 'RID', 'MergeKeys', true, 'Type', 'left');
    colsEst          = contains(tablaFinal.Properties.VariableNames, 'Modelo_');
    matrizSoloEst    = tablaFinal{:, colsEst};
    maskCualquierEst = any(~isnan(matrizSoloEst), 2);
    tablaFiltrada    = tablaFinal(maskCualquierEst, :);
end

function strGroup = get_group_string(group)
    names = {'CN/SMC', 'MCI', 'Unknown'};
    strGroup = names{min(group, 3)};
end

% load_adni_base() ya no se usa: prepare_all_biomarkers_data_global() lee
% el CSV consolidado directamente, sin tocar ADNIMERGE.

function convertTime_bl = compute_baseline_conversion_time(ADNI)
    convertTime_bl = nan(size(ADNI,1),1);
    converTime_p   = -ADNI.onset/12;
    RID = unique(ADNI.RID);
    for i = 1:length(RID)
        mask_RID = ADNI.RID == RID(i);
        vals     = converTime_p(mask_RID);
        convertTime_bl(mask_RID) = vals(1);
    end
end

function T_all = prepare_all_biomarkers_data_global()
% PREPARE_ALL_BIOMARKERS_DATA_GLOBAL
%   Lee la tabla de biomarcadores ya unida y con las variables derivadas
%   (ver build_dpm_kinematics_data_table.m). No hace falta cargar
%   ADNIMERGE aparte ni restringir por (RID, M): el CSV ya es la cohorte
%   completa. No se aplica filtro de grupo clinico aqui.

    T_all = readtable('../data/ADNI_dpm_kinematics_biomarkers.csv');
    T_all = coerce_text_columns_to_string(T_all);
    T_all = normalize_biomarker_column_names(T_all);
    % No group filter — returns the complete merged cohort
end

function T = normalize_biomarker_column_names(T)
% Este script espera columnas concretas (ver vars_zscore/markers_order
% mas abajo: CENTILOIDS, pT217_F, pT217AB42 -SIN guion bajo-, ptauAB,
% PLASMAPTAU181). Si ./data/ADNI_dpm_kinematics_biomarkers.csv se
% genero con una version anterior de build_dpm_kinematics_data_table.m
% (por ejemplo, con la columna llamada pT217_AB42, CON guion bajo, o con
% el sufijo de outerjoin sin resolver del todo), esta funcion renombra
% lo que encuentre a los nombres que el resto del script usa, en vez de
% fallar con "Unrecognized table variable name". Si de verdad falta el
% dato (no esta con ningun nombre razonable), lanza un error explicito
% en vez de continuar con una tabla incompleta.
    aliases = { ...
        'pT217AB42',       {'pT217AB42','pT217_AB42'}; ...
        'pT217_F',         {'pT217_F'}; ...
        'CENTILOIDS',      {'CENTILOIDS'}; ...
        'ptauAB',          {'ptauAB'}; ...
        'PLASMAPTAU181',   {'PLASMAPTAU181'} ...
    };
    for i = 1:size(aliases, 1)
        target = aliases{i, 1};
        if ismember(target, T.Properties.VariableNames)
            continue;  % ya tiene el nombre esperado
        end
        found = false;
        for cand = aliases{i, 2}
            if ismember(cand{1}, T.Properties.VariableNames)
                T.Properties.VariableNames{cand{1}} = target;
                found = true;
                break;
            end
        end
        if ~found
            error('prepare_all_biomarkers_data_global:missingColumn', ...
                ['No se encuentra la columna "%s" (ni sus alias conocidos) en\n' ...
                 './data/ADNI_dpm_kinematics_biomarkers.csv.\nColumnas ' ...
                 'disponibles: %s\nRegenera el CSV con la version actual ' ...
                 'de build_dpm_kinematics_data_table.m.'], ...
                target, strjoin(T.Properties.VariableNames, ', '));
        end
    end
end


function T_subset = apply_group_filter_baseline_dx(T_all, group)
% APPLY_GROUP_FILTER_BASELINE_DX
%   Filters the full merged table to subjects whose BASELINE (first
%   visit) diagnosis matches strictly the starting stage of 'group' --
%   no adjacent-stage reference arm is pulled in.
%   group = 1 : CU->MCI       -- DX_bl == CN or SMC only    (sCU or pCU)
%   group = 2 : MCI->Dementia -- DX_bl == EMCI or LMCI only (sMCI or pMCI)
%   Baseline-AD subjects (already demented at entry) and baseline-stable-
%   MCI subjects used as a reference arm in earlier versions are
%   excluded here.

    if group == 1
        mask_G = (T_all.DX_bl == "CN") | (T_all.DX_bl == "SMC");
    elseif group == 2
        mask_G = (T_all.DX_bl == "EMCI") | (T_all.DX_bl == "LMCI");
    end
    T_subset = T_all(mask_G, :);
end
