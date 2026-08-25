function table2_Plasma_Analysis_supp(group)
% TABLE2_PLASMA_ANALYSIS_SUPP  Baseline biomarker levels by PET
% amyloid status (A-/A+), for CSF p-tau/Abeta42, plasma p-tau217, plasma
% p-tau217/Abeta42, and plasma p-tau181.
%
% Reproduces Supplementary Table S1 ("Diff_plasma_Status"): median [IQR]
% of each liquid biomarker, stratified by PET amyloid status, computed
% both at the true baseline visit (M == 0) and at the synthetic baseline
% (first visit with an available amyloid measurement).
%
% INPUT
%   group : clinical group filter
%           0 - All (CN, SMC, EMCI, LMCI)
%           1 - CN / SMC
%           2 - EMCI / LMCI (MCI)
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
%   table2_Plasma_Analysis_supp(0)   % all participants
%   table2_Plasma_Analysis_supp(1)   % CU only
%   table2_Plasma_Analysis_supp(2)   % MCI only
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

%% 1. Load data
T_all = readtable('../data/ADNI_raw_population_biomarkers.csv');
T_all = coerce_text_columns_to_string(T_all);

ptauCSF_col = resolve_column(T_all, {'PTAU_CSF','PTAU_tlb_CSF','PTAU'}, 'PTAU de CSF');
if ~strcmp(ptauCSF_col, 'PTAU_CSF')
    T_all.PTAU_CSF = T_all.(ptauCSF_col);
end

T_all.ptau217_AB42 = T_all.pT217_F ./ T_all.AB42_F;

switch group
    case 1
        mask = (T_all.DX_bl == "CN") | (T_all.DX_bl == "SMC");
    case 2
        mask = (T_all.DX_bl == "EMCI") | (T_all.DX_bl == "LMCI");
    otherwise
        mask = (T_all.DX_bl == "CN") | (T_all.DX_bl == "SMC") | ...
               (T_all.DX_bl == "EMCI") | (T_all.DX_bl == "LMCI");
end
T_all = T_all(mask, :);

fprintf('\n=============================================================\n');
fprintf(' AMYLOID STATUS CRITERION: PET amyloid (AMYLOID_STATUS)\n');
fprintf(' CLINICAL GROUP: %d (0:All, 1:CN/SMC, 2:MCI)\n', group);
fprintf('=============================================================\n');

%% 3. Table 1: true baseline (M == 0)
fprintf('\n--- TABLE 1: TRUE BASELINE (M == 0) ---\n');
T_m0 = T_all(T_all.M == 0, :);
GT_0 = T_m0.AMYLOID_STATUS;
ptau_AB_m0 = T_m0.PTAU_CSF ./ T_m0.ABETA42;

print_biomarker_stats(ptau_AB_m0,     GT_0, T_m0.RID, 'CSF ptau-AB');
print_biomarker_stats(T_m0.pT217_F,   GT_0, T_m0.RID, 'ptau217');
print_biomarker_stats(T_m0.pT217_F ./ T_m0.AB42_F, GT_0, T_m0.RID, 'ptau217/AB42');
print_biomarker_stats(T_m0.PLASMAPTAU181, GT_0, T_m0.RID, 'ptau181');

%% 4. Table 2: synthetic baseline (first available visit per biomarker)
fprintf('\n--- TABLE 2: SYNTHETIC BASELINE (compute_synthetic_baseline) ---\n');
T_all.pTau_AB_CSF_bl   = compute_synthetic_baseline(T_all.PTAU_CSF ./ T_all.ABETA42, T_all.RID, T_all.M);
T_all.pT217_bl         = compute_synthetic_baseline(T_all.pT217_F, T_all.RID, T_all.M);
T_all.ptau217_AB42_bl  = compute_synthetic_baseline(T_all.ptau217_AB42, T_all.RID, T_all.M);
T_all.pT181_bl         = compute_synthetic_baseline(T_all.PLASMAPTAU181, T_all.RID, T_all.M);
T_all.status_PET_bl    = compute_synthetic_baseline(T_all.AMYLOID_STATUS, T_all.RID, T_all.M);

T_bl = T_all(T_all.M == 0, :);
GT_bl = T_bl.status_PET_bl;

print_biomarker_stats(T_bl.pTau_AB_CSF_bl,  GT_bl, T_bl.RID, 'CSF ptau-AB');
print_biomarker_stats(T_bl.pT217_bl,        GT_bl, T_bl.RID, 'ptau217');
print_biomarker_stats(T_bl.ptau217_AB42_bl, GT_bl, T_bl.RID, 'ptau217/AB42');
print_biomarker_stats(T_bl.pT181_bl,        GT_bl, T_bl.RID, 'ptau181');

rmpath('../utils');
end

%% Local function: median [IQR] by amyloid status, plus percent difference
function print_biomarker_stats(marker, pet_status, id, marker_name)
% Amyloid status is binary (0/1); positive is pet_status == 1.
mask = ~isnan(marker) & ~isnan(pet_status);
valid_id = nan(size(id));
valid_id(mask) = id(mask);

[~, first_idx] = unique(valid_id(~isnan(valid_id)), 'stable');
idx = find(~isnan(valid_id));
idx = idx(first_idx);

m = marker(idx);
status = pet_status(idx);

if isempty(m)
    return;
end

fprintf('%-13s all %3d: %.3f [%.3f %.3f],\t', marker_name, length(m), ...
    median(m), prctile(m, 25), prctile(m, 75));

m_neg = m(status == 0);
med_neg = median(m_neg);
fprintf(' A- %3d: %.3f [%.3f %.3f],\t', length(m_neg), ...
    med_neg, prctile(m_neg, 25), prctile(m_neg, 75));

m_pos = m(status == 1);
med_pos = median(m_pos);
fprintf(' A+ %3d: %.3f [%.3f %.3f]\t', length(m_pos), ...
    med_pos, prctile(m_pos, 25), prctile(m_pos, 75));

fprintf('diff: %6.2f%%\n', (med_pos - med_neg) / med_neg * 100);
end
