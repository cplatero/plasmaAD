function compare_Density_pet_vs_plasma_supp(group)
% compare_Density_pet_vs_plasma_supp(group)
% group: 1 (CU), 2 (MCI)
%
% Supplementary figure: KDE density of conversion times, biomarker vs
% amyloid PET reference, one row per biomarker family, following the
% same column order and nomenclature as the article figures (Figs. 1-2):
%   Row 1: CSF p-tau/Abeta42   (PET reference | CSF p-tau/Abeta42)
%   Row 2: Plasma p-tau217     (PET reference | p-tau217 | p-tau217/Abeta42)
%   Row 3: Plasma p-tau181     (PET reference | p-tau181)
%
% Bootstrap (added): every panel's ABC (Area Between Curves, biomarker
% density vs the PET reference density) uses a case-resampling bootstrap
% over N_BOOT=200 subject-level resamples with replacement, mirroring the
% procedure used elsewhere for ABC-KM/ABC-Density (see
% KM_Density_survival_biomarkers.m). The same bootstrap replicates are
% used to draw 95%% percentile confidence bands around every density
% curve shown in the figure, including the PET reference panels.
%
% Reporting convention (Option A): the ABC value shown in the title and
% console is the full-sample POINT estimate, with the bootstrap SD as its
% uncertainty -- NOT the bootstrap mean. For a KDE-based L1 distance, the
% bootstrap mean is upward-biased relative to the point estimate (each
% replicate re-estimates both densities from resampled, largely
% uncorrelated subsets; |x-y| is convex, so resampling noise can only
% inflate E|x-y|, and ksdensity's re-optimized bandwidth on fewer unique
% points per replicate adds further roughness). This bias can be
% substantial for biomarkers with few converters (e.g. CSF in CU). The
% bootstrap mean is still printed to the console as a diagnostic only.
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
    MAX_TIME = 15; % X-axis display limit (years)
    CUTOFF   = 4;  % 4-year threshold used for the reported statistics

    clc; warning('off');

    % --- Bootstrap parameters (ABC and confidence bands) ---
    N_BOOT    = 200;
    BOOT_SEED = 42;
    rng(BOOT_SEED, 'twister');   % set once so all panels use consecutive,
                                  % reproducible draws from the same stream

    % --- 1. Threshold configuration ---
    TH = struct('PET', 0, 'pT217', 0.183, 'pT217_AB42', 0.0073, 'CSF_ptau_AB', 0.021, 'pT181', 14.46);

    % --- 2. Data loading and preparation ---
    ADNI_data = prepare_all_biomarkers_data(group);
    ADNI_bl   = ADNI_data(ADNI_data.M == 0, :);

    STR_GROUP = get_group_string(group);

    % Density y-axis range depends on the transition, matching the article
    % figures (Figs. 1-2): CU->MCI conversions are more spread out in time
    % (lower peak density), MCI->Demencia conversions cluster earlier
    % (higher peak density).
    if group == 1
        Y_LIM = [0, 0.16]; % CU -> MCI
    elseif group == 2
        Y_LIM = [0, 0.40]; % MCI -> Demencia
    else
        Y_LIM = [0, 0.16]; % fallback default
    end

    figure('Name', ['Density of conversion times: PET vs plasma/CSF biomarkers - ' STR_GROUP], ...
           'Color', 'w', 'Units', 'normalized', 'Position', [0.05 0.05 0.9 0.85]);

    fprintf('\n=== DENSITY (KDE) ANALYSIS: PET vs plasma/CSF (bootstrap, N_BOOT=%d) ===\n', N_BOOT);

    % 3x3 grid. Row order matches the article: CSF, p-tau217 (+ ratio), p-tau181.
    % The PET reference mask for each row is passed explicitly to every
    % panel in that row (both as its own mask, for the PET panel, and as
    % the comparison reference, for the biomarker panels), so no
    % persistent state is needed across calls.

    % --- ROW 1: CSF p-tau/Abeta42 ---
    mask_F1 = ~isnan(ADNI_bl.AMYLOID_STATUS_bl) & ~isnan(ADNI_bl.ptauAB_bl);
    T1 = ADNI_bl(mask_F1, :);
    mask_PET_1 = T1.AMYLOID_STATUS_bl > TH.PET;
    density_biomarker(T1, mask_PET_1,                    mask_PET_1, 'PET amyloid',           1, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);
    density_biomarker(T1, T1.ptauAB_bl > TH.CSF_ptau_AB,  mask_PET_1, 'CSF p-tau/A\beta_{42}', 2, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);

    % --- ROW 2: Plasma p-tau217 and p-tau217/Abeta42 ---
    mask_F2 = ~isnan(ADNI_bl.AMYLOID_STATUS_bl) & ~isnan(ADNI_bl.pT217_bl) & ~isnan(ADNI_bl.pT217_AB42_bl);
    T2 = ADNI_bl(mask_F2, :);
    mask_PET_2 = T2.AMYLOID_STATUS_bl > TH.PET;
    density_biomarker(T2, mask_PET_2,                       mask_PET_2, 'PET amyloid',                 4, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);
    density_biomarker(T2, T2.pT217_bl > TH.pT217,            mask_PET_2, 'Plasma p-tau217',             5, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);
    density_biomarker(T2, T2.pT217_AB42_bl > TH.pT217_AB42,  mask_PET_2, 'Plasma p-tau217/A\beta_{42}', 6, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);

    % --- ROW 3: Plasma p-tau181 ---
    mask_F3 = ~isnan(ADNI_bl.AMYLOID_STATUS_bl) & ~isnan(ADNI_bl.pT181_bl);
    T3 = ADNI_bl(mask_F3, :);
    mask_PET_3 = T3.AMYLOID_STATUS_bl > TH.PET;
    density_biomarker(T3, mask_PET_3,                mask_PET_3, 'PET amyloid',     7, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);
    density_biomarker(T3, T3.pT181_bl > TH.pT181,     mask_PET_3, 'Plasma p-tau181', 8, MAX_TIME, CUTOFF, Y_LIM, N_BOOT);

    rmpath('../utils/');
end

% =========================================================================
% LOCAL FUNCTION: KDE density panel — biomarker (or PET reference) with
% bootstrap ABC vs PET (mean/SD) and 95% percentile confidence bands
% around the A+/A- density curves.
% =========================================================================
function density_biomarker(data, mask_Apos, mask_Apos_PET, lbl, pos, max_t, cutoff, Y_LIM, n_boot)
    subplot(3, 3, pos);
    hold on;

    % Y_LIM: fixed density range for this transition, matching the article
    % figures (Figs. 1-2); passed in by the caller so it can differ
    % between CU->MCI ([0,0.16]) and MCI->Demencia ([0,0.40]).

    color_main = [0.8 0.2 0.2]; % Red for A+
    color_neg  = [0.4 0.4 0.4]; % Gray for A-
    xi_grid    = linspace(0, max_t, 200);

    is_pet_panel = strcmp(lbl, 'PET amyloid');

    % --- 1. Conversion-time data (converters only) ---
    idx_conv       = data.Convert == 1;
    data_conv      = data(idx_conv, :);
    mask_Apos_conv = mask_Apos(idx_conv);

    t_Aplus  = data_conv.convertTime_bl(mask_Apos_conv);
    t_Aminus = data_conv.convertTime_bl(~mask_Apos_conv);

    % --- 2. KDE density estimation (point estimate, this panel) ---
    f_p = zeros(size(xi_grid)); f_m = zeros(size(xi_grid));
    if numel(t_Aplus)  > 1, f_p = ksdensity(t_Aplus,  xi_grid); end
    if numel(t_Aminus) > 1, f_m = ksdensity(t_Aminus, xi_grid); end

    % --- 3. PET reference density (point estimate). For the PET panel
    % itself, mask_Apos_PET == mask_Apos, so this simply reproduces f_p/f_m
    % (ABC against itself is trivially 0 and is not reported below). ---
    t_PET_Aplus  = data.convertTime_bl(mask_Apos_PET  & idx_conv);
    t_PET_Aminus = data.convertTime_bl(~mask_Apos_PET & idx_conv);
    f_pet_p = zeros(size(xi_grid)); f_pet_m = zeros(size(xi_grid));
    if numel(t_PET_Aplus)  > 1, f_pet_p = ksdensity(t_PET_Aplus,  xi_grid); end
    if numel(t_PET_Aminus) > 1, f_pet_m = ksdensity(t_PET_Aminus, xi_grid); end

    % --- 4. Bootstrap: case resampling (subject-level, with replacement) ---
    % Returns the bootstrap ABC (this panel's density vs the PET reference
    % density) and the bootstrap replicate curves for THIS panel's own
    % A+/A- density, used below to draw 95% percentile confidence bands.
    % Same subjects (rows) are resampled jointly for the biomarker mask,
    % the PET mask, and the conversion time/event, preserving within-
    % subject correlation. rng seeding is handled once by the caller
    % (main function) for reproducibility across all panels.
    %
    % OPTION A (bootstrap SE only, not bootstrap mean, as the central
    % value): for a KDE-based L1 distance (ABC), the bootstrap mean is
    % upward-biased relative to the full-sample point estimate. Each
    % replicate re-estimates BOTH the biomarker and the PET density from
    % resampled (largely uncorrelated) subsets, and |x-y| is convex, so
    % any added resampling noise can only inflate E|x-y| (Jensen's
    % inequality) -- compounded by ksdensity re-optimizing its bandwidth
    % on fewer unique observations per replicate. This inflation is
    % substantial for biomarkers with few converters (e.g. CSF in CU).
    % The bootstrap replicates therefore supply the SD only (uncertainty);
    % the central value reported below is the full-sample point estimate.
    [abc_Apos_boot, abc_Aneg_boot, F_Aplus_boot, F_Aminus_boot] = ...
        bootstrap_ABC_Density(data, mask_Apos, mask_Apos_PET, xi_grid, n_boot);

    abc_Apos_bootmean = mean(abc_Apos_boot, 'omitnan');  abc_Apos_std = std(abc_Apos_boot, 'omitnan');
    abc_Aneg_bootmean = mean(abc_Aneg_boot, 'omitnan');  abc_Aneg_std = std(abc_Aneg_boot, 'omitnan');

    % --- 5. 95% percentile confidence bands, drawn before the point-
    % estimate curves so the lines stay on top ---
    ci_lo_p = prctile(F_Aplus_boot,  2.5, 1);  ci_hi_p = prctile(F_Aplus_boot,  97.5, 1);
    ci_lo_m = prctile(F_Aminus_boot, 2.5, 1);  ci_hi_m = prctile(F_Aminus_boot, 97.5, 1);
    valid_p = ~isnan(ci_lo_p) & ~isnan(ci_hi_p);
    valid_m = ~isnan(ci_lo_m) & ~isnan(ci_hi_m);

    if any(valid_p)
        fill([xi_grid(valid_p), fliplr(xi_grid(valid_p))], ...
             [ci_lo_p(valid_p), fliplr(ci_hi_p(valid_p))], ...
             color_main, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if any(valid_m)
        fill([xi_grid(valid_m), fliplr(xi_grid(valid_m))], ...
             [ci_lo_m(valid_m), fliplr(ci_hi_m(valid_m))], ...
             color_neg, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end

    % --- 6. Point-estimate curves (drawn on top of the CI bands) ---
    if numel(t_Aplus) > 1
        plot(xi_grid, f_p, 'Color', color_main, 'LineWidth', 2.5, 'DisplayName', 'A+');
        fill([xi_grid(xi_grid <= cutoff), cutoff, 0], [f_p(xi_grid <= cutoff), 0, 0], ...
            color_main, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if numel(t_Aminus) > 1
        plot(xi_grid, f_m, 'Color', color_neg, 'LineWidth', 1.5, 'LineStyle', '--', 'DisplayName', 'A-');
    end

    % --- 7. Conversion statistics (restricted to the cutoff window) ---
    n_total = size(data, 1);
    n_Apos  = sum(mask_Apos);
    n_Aneg  = sum(~mask_Apos);

    p_conv_Aplus  = (sum(t_Aplus  <= cutoff) / max(1, n_Apos)) * 100;
    p_conv_Aminus = (sum(t_Aminus <= cutoff) / max(1, n_Aneg)) * 100;
    p_conv_total  = (sum(data_conv.convertTime_bl <= cutoff) / n_total) * 100;

    % --- 8. Title and console report (Option A: point estimate +/-
    % bootstrap SD as the reported ABC; bootstrap mean is diagnostic only)
    if is_pet_panel
        title_str = sprintf('%s (N=%d)', lbl, n_total);

        fprintf('\n======================================================\n');
        fprintf('REFERENCE: %s\n', lbl);
        fprintf('  - N subjects: %d (A+: %d, A-: %d)\n', n_total, n_Apos, n_Aneg);
        fprintf('  - Conversion at %d years: A+: %.2f%% | A-: %.2f%%\n', cutoff, p_conv_Aplus, p_conv_Aminus);
        fprintf('======================================================\n');
    else
        abc_Apos_point = trapz(xi_grid, abs(f_p - f_pet_p));
        abc_Aneg_point = trapz(xi_grid, abs(f_m - f_pet_m));

        title_str = sprintf('%s (N=%d)\nABC (boot SD, n=%d) A+: %.3f (%.3f) | A-: %.3f (%.3f)', ...
            lbl, n_total, n_boot, abc_Apos_point, abc_Apos_std, abc_Aneg_point, abc_Aneg_std);

        fprintf('BIOMARKER: %s\n', lbl);
        fprintf('  - N subjects: %d (A+: %d, A-: %d)\n', n_total, n_Apos, n_Aneg);
        fprintf('  - Conversion at %d years: A+: %.2f%% | A-: %.2f%%\n', cutoff, p_conv_Aplus, p_conv_Aminus);
        fprintf('  - ABC reported (point +/- boot SD, n=%d) vs PET: A+: %.4f (%.4f) | A-: %.4f (%.4f)\n', ...
            n_boot, abc_Apos_point, abc_Apos_std, abc_Aneg_point, abc_Aneg_std);
        fprintf('  - ABC bootstrap mean (diagnostic only, upward-biased for KDE -- see Option A note above): A+: %.4f | A-: %.4f\n', ...
            abc_Apos_bootmean, abc_Aneg_bootmean);
        fprintf('------------------------------------------------------\n');
    end

    % --- 9. Annotation, labels and axes ---
    y_ref = Y_LIM(2) * 0.75;
    stats_txt = {sprintf('P(Conv|All): %.1f%%', p_conv_total), ...
                 sprintf('P(Conv|A+): %.1f%%',  p_conv_Aplus), ...
                 sprintf('P(Conv|A-): %.1f%%',  p_conv_Aminus)};

    text(max_t * 0.55, y_ref, stats_txt, 'FontSize', 7, 'BackgroundColor', [1 1 1 0.7]);
    title(title_str, 'FontSize', 8);
    xlabel('Years'); ylabel('Density');
    xline(cutoff, ':k', 'HandleVisibility', 'off');
    grid on;
    xlim([0 max_t]);
    ylim(Y_LIM);

    if pos == 1, legend('Location', 'northeast', 'FontSize', 7); end

    drawnow; % ensures console output flushes as MATLAB renders plots
end


% =========================================================================
% HELPER: case-resampling bootstrap for ABC-Density (biomarker density vs
% PET reference density), mirroring bootstrap_ABC_KM /
% bootstrap_ABC_Density in KM_Density_survival_biomarkers.m.
%
% Method: nonparametric bootstrap, subject-level resampling with
% replacement (n_total subjects drawn per replicate, same n as the
% original sample). The biomarker mask (mask_Apos), the PET mask
% (mask_Apos_PET), and the conversion time/event indicator are resampled
% jointly (same row indices) so that within-subject associations are
% preserved. For each replicate, only converters (event==1) are used to
% re-estimate the KDE density for the A+/A- biomarker strata and the
% A+/A- PET strata; the ABC error (integrated absolute difference between
% biomarker and PET density) is then recomputed for A+ and A- separately.
% When mask_Apos_PET == mask_Apos (i.e. this panel IS the PET reference),
% the two sets of resampled times coincide exactly in every replicate, so
% the returned ABC values are identically zero and are not reported by
% the caller; only the returned curves (F_Aplus_boot / F_Aminus_boot) are
% used, to draw the reference panel's own confidence bands.
%
% Replicates where any of the four strata (biomarker A+/A-, PET A+/A-)
% end up with fewer than 2 converters -- for which ksdensity cannot
% return a stable estimate -- are discarded and redrawn.
%
% Output:
%   abc_Apos_boot, abc_Aneg_boot - n_boot x 1 vectors of bootstrap
%       ABC-Density values for the A+ and A- strata.
%   F_Aplus_boot, F_Aminus_boot  - n_boot x numel(xi_grid) matrices of
%       the resampled mask_Apos A+/A- density curves, used to derive the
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
% ADAPTED HELPER FUNCTIONS
% =========================================================================

function strGroup = get_group_string(group)
    if (group == 1)
        strGroup = 'CN/SMC';
    elseif (group == 2)
        strGroup = 'MCI';
    else
        strGroup = 'Unknown';
    end
end

% load_adni_base() ya no se usa: prepare_all_biomarkers_data() lee el CSV
% consolidado directamente, sin tocar ADNIMERGE. convertTime_bl viene ya
% calculada en ese CSV (ver build_survival_data_table.m); compute_baseline_conversion_time()
% ya no se llama en este fichero.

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
    if (group == 1)
        mask_G = (T_all.DX_bl == "CN") | (T_all.DX_bl == "SMC");
    elseif (group == 2)
        mask_G = (T_all.DX_bl == "EMCI") | (T_all.DX_bl == "LMCI");
    end
    T_subset = T_all(mask_G, :);
end
