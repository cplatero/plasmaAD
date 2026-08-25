function ROC_plasma_CSF_PET_ADNI_supp(group)
% ROC_PLASMA_CSF_PET_ADNI_supp  ROC comparison of the four liquid AD
% biomarkers against PET amyloid status.
%
% Reproduces Supplementary Table S2 and Figure S1: AUC, Youden-optimal
% threshold, sensitivity, specificity, and accuracy (bootstrap 95% CI)
% for CSF p-tau/Abeta42, plasma p-tau217, plasma p-tau217/Abeta42, and
% plasma p-tau181, each classified against the binary PET amyloid status
% (A-/A+). Pairwise AUC comparisons (DeLong test) are run against the
% plasma p-tau217/Abeta42 ratio as reference, matching Table S2.
%
% INPUT
%   group : clinical group filter
%           0 - All (CN/SMC, MCI, AD)
%           1 - CN / SMC
%           2 - MCI (EMCI/LMCI)
%           3 - AD / Dementia
%
% Amyloid positivity is defined exclusively by PET amyloid status
% (ADNI AMYLOID_STATUS field, Centiloid-based).
%
% REQUIRES
%   ../utils  (resolve_column)
%
% DATA
%   ../data/ADNI_raw_population_biomarkers.csv (ver
%   build_raw_population_biomarkers_data_table.m)
%
% USAGE
%   ROC_plasma_CSF_PET_ADNI_supp(0)   % all participants
%   ROC_plasma_CSF_PET_ADNI_supp(1)   % CU only
%   ROC_plasma_CSF_PET_ADNI_supp(2)   % MCI only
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

addpath('../utils');
clc;
set(0, 'DefaultFigureWindowStyle', 'docked');

%% 1. Load data
T_all = readtable('../data/ADNI_raw_population_biomarkers.csv');
T_all = coerce_text_columns_to_string(T_all);

ptauCSF_col = resolve_column(T_all, {'PTAU','PTAU_CSF','PTAU_tlb_CSF'}, 'PTAU de CSF');
if ~strcmp(ptauCSF_col, 'PTAU')
    T_all.PTAU = T_all.(ptauCSF_col);
end

%% 2. Reference: PET amyloid status
T = T_all(~isnan(T_all.AMYLOID_STATUS), :);
T.truth = T.AMYLOID_STATUS == 1;

% Clinical group filter
if group > 0
    dx_map = {["CN", "SMC"], ["MCI", "EMCI", "LMCI"], ["AD", "Dementia"]};
    T = T(ismember(T.DX, dx_map{group}), :);
end

%% 3. Biomarker analysis
% Canonical order: CSF p-tau/Abeta42, plasma p-tau217,
% plasma p-tau217/Abeta42, plasma p-tau181.
markers = {
    'CSF pTau/AB',           T.PTAU ./ T.ABETA42,     [0.47 0.67 0.19];
    'Plasma pTau217',        T.pT217_F,               [0    0.45 0.74];
    'Plasma pTau217/AB42',   T.pT217_F ./ T.AB42_F,   [0.93 0.69 0.13];
    'Plasma pTau181',        T.PLASMAPTAU181,         [0.49 0.18 0.56]
};

figure('Color', 'w'); hold on;
for i = 1:size(markers, 1)
    name  = markers{i, 1};
    val   = markers{i, 2};
    color = markers{i, 3};

    % Only subjects with both the marker and the PET reference available
    valid_idx = ~isnan(val) & ~isnan(T.truth);

    if sum(valid_idx) > 20
        get_final_metrics(val(valid_idx), T.truth(valid_idx), name, 0.05, 1000);
        show_ROC_AUC_boot_overlay(val(valid_idx), T.truth(valid_idx), name, color, 0.05, 100);
    end
end

plot([0 1], [0 1], 'k--', 'HandleVisibility', 'off');
xlabel('1 - Specificity'); ylabel('Sensitivity');
title('ROC Analysis: Liquid Biomarkers vs PET Amyloid');
legend('Location', 'southeast'); grid on; axis square;

%% 4. Pairwise AUC comparisons (DeLong test)
% Reference marker: plasma p-tau217/Abeta42, matching Table S2.
fprintf('\n=========================================\n');
fprintf('   AUC COMPARISONS (DELONG TEST)   \n');
fprintf('=========================================\n');

ref_idx  = 3;
name_ref = markers{ref_idx, 1};
val_ref  = markers{ref_idx, 2};

for i = [1, 2, 4]  % CSF pTau/AB, plasma pTau217, plasma pTau181
    name_comp = markers{i, 1};
    val_comp  = markers{i, 2};

    % Only subjects with the reference marker, the comparison marker,
    % and the PET truth all available.
    idx_common = ~isnan(val_ref) & ~isnan(val_comp) & ~isnan(T.truth);

    if sum(idx_common) > 20
        fprintf('%s vs %s (n=%d): ', name_ref, name_comp, sum(idx_common));
        delong_test(T.truth(idx_common), val_ref(idx_common), val_comp(idx_common));
    end
end

rmpath('../utils');
end


%% Local function: AUC, Youden threshold, sensitivity, specificity, accuracy
function stats = get_final_metrics(marker, labels, name, alpha, n_boot)
% Assumes marker and labels are already NaN-free and synchronized.
n_subj = numel(labels);

[X, Y, Th, AUC] = perfcurve(labels, marker, 1);

% Youden index: max(sensitivity + specificity - 1)
[~, idx_opt] = max(Y - X);
best_th = Th(idx_opt);

% Accuracy computed on the same N as sensitivity/specificity
acc_final = sum((marker >= best_th) == labels) / n_subj;

% Bootstrap for 95% CI
boot_res = zeros(n_boot, 4);
for b = 1:n_boot
    idx_b = randi(n_subj, n_subj, 1);
    m_b = marker(idx_b); l_b = labels(idx_b);
    [Xb, Yb, Tb, Ab] = perfcurve(l_b, m_b, 1);
    [~, ib] = max(Yb - Xb);
    boot_res(b, :) = [Ab, Yb(ib), 1 - Xb(ib), sum((m_b >= Tb(ib)) == l_b) / n_subj];
end
ci = prctile(boot_res, [alpha / 2, 1 - alpha / 2] * 100);

fprintf('\n=========================================\n');
fprintf('RESULTS: %s (n=%d)\n', name, n_subj);
fprintf('AUC: %.3f [%.3f, %.3f]\n', AUC, ci(1, 1), ci(2, 1));
fprintf('Optimal threshold (Youden): %.5f\n', best_th);
fprintf('Sensitivity: %.3f [%.3f, %.3f]\n', Y(idx_opt), ci(1, 2), ci(2, 2));
fprintf('Specificity: %.3f [%.3f, %.3f]\n', 1 - X(idx_opt), ci(1, 3), ci(2, 3));
fprintf('Accuracy: %.3f [%.3f, %.3f]\n', acc_final, ci(1, 4), ci(2, 4));

stats.auc = AUC; stats.th = best_th; stats.acc = acc_final;
end


%% Local function: ROC curve with bootstrap confidence band
function show_ROC_AUC_boot_overlay(marker, labels, name, color, alpha, n_boot)
marker = marker(:); labels = labels(:);

% Original curve
[X0, Y0, ~, AUC] = perfcurve(labels, marker, 1);
[X0, idx] = unique(X0, 'stable');
Y0 = Y0(idx);

% Resample onto a common grid for smoothing
gridX = linspace(0, 1, 200);
Y0i = interp1(X0, Y0, gridX, 'linear', 'extrap');
Y0i = max(0, min(1, Y0i));

% Bootstrap for the shaded confidence band (stratified resampling)
pos = find(labels == 1); neg = find(labels == 0);
n_pos = numel(pos); n_neg = numel(neg);
bootY = nan(n_boot, numel(gridX));

for b = 1:n_boot
    idx_b = [pos(randi(n_pos, n_pos, 1)); neg(randi(n_neg, n_neg, 1))];
    [Xb, Yb] = perfcurve(labels(idx_b), marker(idx_b), 1);
    [Xb, idx_unique] = unique(Xb, 'stable');
    Yb = Yb(idx_unique);
    bootY(b, :) = interp1(Xb, Yb, gridX, 'linear', 'extrap');
end

bootY = max(0, min(1, bootY));
lo = prctile(bootY, (alpha / 2) * 100);
hi = prctile(bootY, (1 - alpha / 2) * 100);

fill([gridX, fliplr(gridX)], [lo, fliplr(hi)], color, ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(gridX, Y0i, 'Color', color, 'LineWidth', 2, ...
    'DisplayName', sprintf('%s (AUC=%.3f)', name, AUC));
end


%% Local function: DeLong test for two correlated AUCs
function p = delong_test(y_true, y_pred1, y_pred2)
% H0: AUC1 = AUC2. y_true is binary (0/1); y_pred1/y_pred2 are the two
% marker scores for the same subjects.

[~, ~, ~, AUC1] = perfcurve(y_true, y_pred1, 1);
[~, ~, ~, AUC2] = perfcurve(y_true, y_pred2, 1);

pos1 = y_pred1(y_true == 1);
neg1 = y_pred1(y_true == 0);
pos2 = y_pred2(y_true == 1);
neg2 = y_pred2(y_true == 0);

m = length(pos1);
n = length(neg1);

V10 = zeros(m, 1);
V20 = zeros(m, 1);
for i = 1:m
    V10(i) = mean(pos1(i) > neg1) + 0.5 * mean(pos1(i) == neg1);
    V20(i) = mean(pos2(i) > neg2) + 0.5 * mean(pos2(i) == neg2);
end

V01 = zeros(n, 1);
V02 = zeros(n, 1);
for j = 1:n
    V01(j) = mean(pos1 > neg1(j)) + 0.5 * mean(pos1 == neg1(j));
    V02(j) = mean(pos2 > neg2(j)) + 0.5 * mean(pos2 == neg2(j));
end

S10 = cov([V10 V20]);
S01 = cov([V01 V02]);

var1  = S10(1, 1) / m + S01(1, 1) / n;
var2  = S10(2, 2) / m + S01(2, 2) / n;
cov12 = S10(1, 2) / m + S01(1, 2) / n;

diff_auc = AUC1 - AUC2;
var_diff = var1 + var2 - 2 * cov12;
Z = diff_auc / sqrt(var_diff);

p = 2 * (1 - normcdf(abs(Z)));

fprintf('AUC1 = %.3f, AUC2 = %.3f, p = %.4f\n', AUC1, AUC2, p);
end
