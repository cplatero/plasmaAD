function table1_amyloid_status_characterization(group, bEstimatedBaseline, bAlternative, bLong)
% TABLE1_AMYLOID_STATUS_CHARACTERIZATION
% Reproduces Table 1: sociodemographic and cognitive characteristics of
% the baseline population, stratified by clinical group (CU/MCI) and by
% amyloid status (A+/A-) as defined by the amyloid PET (Centiloid-based
% AMYLOID_STATUS field), using the synthetic-baseline criterion.
%
% Run once per clinical group to reproduce both halves of Table 1:
%   table1_amyloid_status_characterization(1, 1, 1, 1); % CU
%   table1_amyloid_status_characterization(2, 1, 1, 1); % MCI
%
% Inputs:
%   group               : 1 (CU), 2 (MCI)
%   bEstimatedBaseline  : 0 (observed baseline), 1 (synthetic baseline)
%   bAlternative        : 0 (ADNIMERGE CSF), 1 (Roche CSF)
%   bLong               : 0 (all subjects), 1 (subjects with >=2 visits)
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

clc;
addpath('../utils/');
set(0, 'DefaultFigureWindowStyle', 'docked');

strGroup = ["CU", "MCI", "Dementia"];

%% Load data
% Amyloid status (A+/A-) in Table 1 is always PET-defined, so
% biomarkerType is fixed to 'PET' regardless of which fluid biomarkers
% are analyzed downstream in Table 3.
ADNI = load_baseline_characterization_cohort(group, bAlternative, bLong);
ADNI_bl = ADNI(ADNI.M == 0, :);

%% Restrict to subjects with a valid amyloid PET measurement
if bEstimatedBaseline
    mask_PET = (ADNI_bl.AMYLOID_STATUS_bl == 0) | (ADNI_bl.AMYLOID_STATUS_bl == 1);
else
    mask_PET = (ADNI_bl.AMYLOID_STATUS == 0) | (ADNI_bl.AMYLOID_STATUS == 1);
end
ADNI_PET_bl = ADNI_bl(mask_PET, :);

fprintf('\n--- TABLE 1: %s, N = %d (amyloid PET available) ---\n', ...
    strGroup(group), size(ADNI_PET_bl, 1));

%% Characterize A+/A- subgroups
characterize_amyloid_pet_subgroups(ADNI_PET_bl, bEstimatedBaseline);

end


function characterize_amyloid_pet_subgroups(data, bEstimatedBaseline)
% Splits the population into A+/A- by amyloid PET status and reports
% demographic and cognitive descriptive statistics plus group comparisons.
% This reproduces the columns of Table 1: N, Age, Sex, APOE4, Education,
% CDRSB, MEM, EF, LAN, VS, with Wilcoxon / chi-square p-values.

if bEstimatedBaseline
    mask_Aminus = data.AMYLOID_STATUS_bl == 0;
    mask_Aplus  = data.AMYLOID_STATUS_bl == 1;
else
    mask_Aminus = data.AMYLOID_STATUS == 0;
    mask_Aplus  = data.AMYLOID_STATUS == 1;
end

n_all = size(data, 1);
n_Aminus = sum(mask_Aminus);
n_Aplus  = sum(mask_Aplus);
fprintf('N: %d, A-: %d (%.1f%%), A+: %d (%.1f%%)\n', ...
    n_all, n_Aminus, (n_Aminus / n_all) * 100, n_Aplus, (n_Aplus / n_all) * 100);
fprintf('------------------------------------------\n');

% Descriptive statistics per subgroup
stat_float(data, mask_Aminus, 'A-', n_all, false);
stat_float_WU(data, mask_Aminus, 'A-', n_all);

stat_float(data, mask_Aplus, 'A+', n_all, false);
stat_float_WU(data, mask_Aplus, 'A+', n_all);

% Group comparison (p-values)
mask_all = true(n_all, 1);
compare_features(data, mask_all, mask_Aplus, 'A+ vs A-');
compare_features_WU(data, mask_all, mask_Aplus, 'A+ vs A-');
fprintf('------------------------------------------\n');

end


function stat_float(t, mask, selected, n_group, bWMH)
% Demographic / clinical descriptive statistics (mean, SD) for CDRSB,
% Age, Education, and prevalence (%) of APOE4 carriers and female sex.

population = sum(mask);
CDRSB_m   = mean(t.CDRSB_bl(mask), 'omitmissing');
CDRSB_std = std(t.CDRSB_bl(mask), 'omitmissing');

AGE_m   = mean(t.AGE(mask), 'omitmissing');
AGE_std = std(t.AGE(mask), 'omitmissing');

Educ_m   = mean(t.PTEDUCAT(mask), 'omitmissing');
Educ_std = std(t.PTEDUCAT(mask), 'omitmissing');

n_APOE4  = sum(t.APOE4(mask) > 0);
n_Female = sum(t.PTGENDER(mask) == 'Female');

if bWMH
    WMH_m   = mean(t.TOTAL_WMH(mask), 'omitmissing');
    WMH_std = std(t.TOTAL_WMH(mask), 'omitmissing');
    fprintf('%s with size %d (%.1f): CDRSB: %.2f(%.2f); AGE: %.2f(%.2f); EDUC: %.2f(%.2f); WMH: %.2f(%.2f); APOE4: %.1f; Female: %.1f\n', ...
        selected, population, population / n_group * 100, CDRSB_m, CDRSB_std, AGE_m, AGE_std, Educ_m, Educ_std, WMH_m, WMH_std, ...
        n_APOE4 / population * 100, n_Female / population * 100);
else
    fprintf('%s with size %d (%.1f): CDRSB: %.2f(%.2f); AGE: %.2f(%.2f); EDUC: %.2f(%.2f); APOE4: %.1f; Female: %.1f\n', ...
        selected, population, population / n_group * 100, CDRSB_m, CDRSB_std, AGE_m, AGE_std, Educ_m, Educ_std, ...
        n_APOE4 / population * 100, n_Female / population * 100);
end

end


function stat_float_WU(t, mask, selected, n_group)
% Cognitive domain composite scores (Washington University harmonization):
% Memory (MEM), Executive Function (EF, EF2), Language (LAN), Visuospatial (VS).

population = sum(mask);
MEM_m   = mean(t.ADNI_MEM(mask), 'omitmissing');
MEM_std = std(t.ADNI_MEM(mask), 'omitmissing');

EF_m   = mean(t.ADNI_EF(mask), 'omitmissing');
EF_std = std(t.ADNI_EF(mask), 'omitmissing');

EF2_m   = mean(t.ADNI_EF2(mask), 'omitmissing');
EF2_std = std(t.ADNI_EF2(mask), 'omitmissing');

LAN_m   = mean(t.ADNI_LAN(mask), 'omitmissing');
LAN_std = std(t.ADNI_LAN(mask), 'omitmissing');

VS_m   = mean(t.ADNI_VS(mask), 'omitmissing');
VS_std = std(t.ADNI_VS(mask), 'omitmissing');

fprintf('%s with size %d (%.1f): MEM: %.2f(%.2f); EF: %.2f(%.2f); EF2: %.2f(%.2f); LAN: %.2f(%.2f); VS: %.2f(%.2f);\n', ...
    selected, population, population / n_group * 100, MEM_m, MEM_std, EF_m, EF_std, EF2_m, EF2_std, LAN_m, LAN_std, ...
    VS_m, VS_std);

end


function compare_features(t, mask_AT, mask_V, selected)
% Wilcoxon rank-sum tests (CDRSB, Age, Education) and chi-square tests
% (APOE4 positivity, female sex) between A- and A+ subgroups.

CDR_minus = t.CDRSB_bl(mask_AT & mask_V == 0);
CDR_plus  = t.CDRSB_bl(mask_AT & mask_V);
group1 = CDR_minus(~isnan(CDR_minus));
group2 = CDR_plus(~isnan(CDR_plus));
p_CDRSB = ranksum(group1, group2);

AGE_minus = t.AGE(mask_AT & mask_V == 0);
AGE_plus  = t.AGE(mask_AT & mask_V);
group1 = AGE_minus(~isnan(AGE_minus));
group2 = AGE_plus(~isnan(AGE_plus));
p_AGE = ranksum(group1, group2);

Educ_minus = t.PTEDUCAT(mask_AT & mask_V == 0);
Educ_plus  = t.PTEDUCAT(mask_AT & mask_V);
group1 = Educ_minus(~isnan(Educ_minus));
group2 = Educ_plus(~isnan(Educ_plus));
p_Educ = ranksum(group1, group2);

APOE4_minus = t.APOE4(mask_AT & mask_V == 0) > 0;
APOE4_minus = APOE4_minus(~isnan(APOE4_minus));
APOE4_plus  = t.APOE4(mask_AT & mask_V) > 0;
APOE4_plus  = APOE4_plus(~isnan(APOE4_plus));
group1 = zeros(length(APOE4_minus), 1);
group2 = ones(length(APOE4_plus), 1);
[~, ~, p_APOE4] = crosstab([group1; group2], double([APOE4_minus; APOE4_plus]));

Gender_minus = t.PTGENDER(mask_AT & mask_V == 0) == 'Female';
Gender_minus = Gender_minus(~isnan(Gender_minus));
Gender_plus  = t.PTGENDER(mask_AT & mask_V) == 'Female';
Gender_plus  = Gender_plus(~isnan(Gender_plus));
group1 = zeros(length(Gender_minus), 1);
group2 = ones(length(Gender_plus), 1);
[~, ~, p_Gender] = crosstab([group1; group2], double([Gender_minus; Gender_plus]));

fprintf('%s p-value: %.3f (CDRSB), %.3f (AGE), %.3f (EDUC), %.3f (APOE4), %.3f (Female)\n', ...
    selected, p_CDRSB, p_AGE, p_Educ, p_APOE4, p_Gender);

end


function compare_features_WU(t, mask_AT, mask_V, selected)
% Wilcoxon rank-sum tests for the cognitive domain composites
% (MEM, EF, EF2, LAN, VS) between A- and A+ subgroups.

MEM_minus = t.ADNI_MEM(mask_AT & mask_V == 0);
MEM_plus  = t.ADNI_MEM(mask_AT & mask_V);
group1 = MEM_minus(~isnan(MEM_minus));
group2 = MEM_plus(~isnan(MEM_plus));
p_MEM = ranksum(group1, group2);

EF_minus = t.ADNI_EF(mask_AT & mask_V == 0);
EF_plus  = t.ADNI_EF(mask_AT & mask_V);
group1 = EF_minus(~isnan(EF_minus));
group2 = EF_plus(~isnan(EF_plus));
p_EF = ranksum(group1, group2);

EF2_minus = t.ADNI_EF2(mask_AT & mask_V == 0);
EF2_plus  = t.ADNI_EF2(mask_AT & mask_V);
group1 = EF2_minus(~isnan(EF2_minus));
group2 = EF2_plus(~isnan(EF2_plus));
p_EF2 = ranksum(group1, group2);

LAN_minus = t.ADNI_LAN(mask_AT & mask_V == 0);
LAN_plus  = t.ADNI_LAN(mask_AT & mask_V);
group1 = LAN_minus(~isnan(LAN_minus));
group2 = LAN_plus(~isnan(LAN_plus));
p_LAN = ranksum(group1, group2);

VS_minus = t.ADNI_VS(mask_AT & mask_V == 0);
VS_plus  = t.ADNI_VS(mask_AT & mask_V);
group1 = VS_minus(~isnan(VS_minus));
group2 = VS_plus(~isnan(VS_plus));
p_VS = ranksum(group1, group2);

fprintf('%s p-value: %.3f (MEM), %.3f (EF), %.3f (EF2), %.3f (LAN), %.3f (VS)\n', ...
    selected, p_MEM, p_EF, p_EF2, p_LAN, p_VS);

end
