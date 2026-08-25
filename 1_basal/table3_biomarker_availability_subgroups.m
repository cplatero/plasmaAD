function table3_biomarker_availability_subgroups(group,bEstimatedBaseline, bAlternative, bLong)
% TABLE3_BIOMARKER_AVAILABILITY_SUBGROUPS
% Reproduces Table 3: longitudinal risk profile (N, % stable, % 4-year
% converters, % amyloid-PET-positive) of the population subgroups defined
% by which amyloid biomarker source is available (TOTAL, PET, CSF
% p-tau/Abeta42, plasma p-tau217, plasma p-tau181), each with a "+PET"
% variant restricted to subjects who additionally have a concurrent
% amyloid PET.
%
%
% example: table3_biomarker_availability_subgroups(1, 1, 1, 1);
%
% Inputs:
%   group               : 1 (CU), 2 (MCI)
%   bEstimatedBaseline  : 0 (observed baseline), 1 (synthetic baseline)
%   bAlternative        : 0 (ADNIMERGE CSF, NO soportado desde el CSV), 1 (Roche CSF)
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

%% Load data
ADNI = load_baseline_characterization_cohort(group, bAlternative, bLong);
ADNI_bl = ADNI(ADNI.M == 0, :);

%% Row 1: TOTAL population (no % A+: PET not required for this row)
run_experiment_block(ADNI_bl, group, 'TOTAL', bEstimatedBaseline, false);
fprintf('------------------------------------------\n');

%% Row 2: PET subgroup (amyloid PET available)
if bEstimatedBaseline
    mask_PET = (ADNI_bl.AMYLOID_STATUS_bl == 0) | (ADNI_bl.AMYLOID_STATUS_bl == 1);
else
    mask_PET = (ADNI_bl.AMYLOID_STATUS == 0) | (ADNI_bl.AMYLOID_STATUS == 1);
end
ADNI_PET_bl = ADNI_bl(mask_PET, :);
run_experiment_block(ADNI_PET_bl, group, 'PET', bEstimatedBaseline, true);
fprintf('------------------------------------------\n');

%% Row 3-4: CSF p-tau/Abeta42 (only, and +PET)
if bEstimatedBaseline
    mask_ptauAB = ~isnan(ADNI_bl.ptauAB_bl);
    mask_ptauAB_PET = ~isnan(ADNI_PET_bl.ptauAB_bl);
else
    mask_ptauAB = ~isnan(ADNI_bl.ptauAB);
    mask_ptauAB_PET = ~isnan(ADNI_PET_bl.ptauAB);
end

ADNI_bl_ptauAB = ADNI_bl(mask_ptauAB, :);
run_experiment_block(ADNI_bl_ptauAB, group, 'CSF p-tau/Abeta42', bEstimatedBaseline, false);
fprintf('------------------------------------------\n');

ADNI_bl_ptauAB_PET = ADNI_PET_bl(mask_ptauAB_PET, :);
run_experiment_block(ADNI_bl_ptauAB_PET, group, 'CSF p-tau/Abeta42 +PET', bEstimatedBaseline, true);
fprintf('------------------------------------------\n');

%% Row 5-6: Plasma p-tau217 (only, and +PET)
if bEstimatedBaseline
    mask_ptau217 = ~isnan(ADNI_bl.pT217_bl);
    mask_ptau217_PET = ~isnan(ADNI_PET_bl.pT217_bl);
else
    mask_ptau217 = ~isnan(ADNI_bl.pT217_F);
    mask_ptau217_PET = ~isnan(ADNI_PET_bl.pT217_F);
end

ADNI_bl_ptau217 = ADNI_bl(mask_ptau217, :);
run_experiment_block(ADNI_bl_ptau217, group, 'Plasma p-tau217', bEstimatedBaseline, false);
fprintf('------------------------------------------\n');

ADNI_bl_ptau217_PET = ADNI_PET_bl(mask_ptau217_PET, :);
run_experiment_block(ADNI_bl_ptau217_PET, group, 'Plasma p-tau217 +PET', bEstimatedBaseline, true);
fprintf('------------------------------------------\n');

%% Row 7-8: Plasma p-tau181 (only, and +PET)
if bEstimatedBaseline
    mask_ptau181 = ~isnan(ADNI_bl.pT181_bl);
    mask_ptau181_PET = ~isnan(ADNI_PET_bl.pT181_bl);
else
    mask_ptau181 = ~isnan(ADNI_bl.PLASMAPTAU181);
    mask_ptau181_PET = ~isnan(ADNI_PET_bl.PLASMAPTAU181);
end

ADNI_bl_ptau181 = ADNI_bl(mask_ptau181, :);
run_experiment_block(ADNI_bl_ptau181, group, 'Plasma p-tau181', bEstimatedBaseline, false);
fprintf('------------------------------------------\n');

ADNI_bl_ptau181_PET = ADNI_PET_bl(mask_ptau181_PET, :);
run_experiment_block(ADNI_bl_ptau181_PET, group, 'Plasma p-tau181 +PET', bEstimatedBaseline, true);
fprintf('------------------------------------------\n');

end


function run_experiment_block(data, groupID, label, bEstimatedBaseline, bReportAplus)
% Prints the Table 3 metrics for one subgroup: N, % stable (no clinical
% conversion), % converters at 4 years, and, only when bReportAplus is
% true, % amyloid-PET-positive.
%
% No graphics objects are created here (previous versions used
% histogram(...,'Visible','off') to bin conversion times, which still
% opened an empty figure). Conversion counts are computed directly.

strGroup = ["CU", "MCI", "Dementia"];
n = size(data, 1);

fprintf('\n--- TABLE 3 ROW: %s (%s) ---\n', label, strGroup(groupID));

% Diagnostic stability / clinical conversion
n_stable = sum(data.Convert == 0);
fprintf('N: %d, Stable: %d (%.1f%%)\n', n, n_stable, (n_stable / n) * 100);

% 4-year conversion rate (no histogram/plot needed for a simple count)
convertTimeYears = data.ConvertTime(data.Convert == 1) / 12;
n_conv_4y = sum(convertTimeYears <= 4);
fprintf('Converters (4-year follow-up): %d (%.1f%%)\n', n_conv_4y, n_conv_4y / n * 100);

% Amyloid PET positivity (% A+) - only for rows where PET is available
if bReportAplus
    if bEstimatedBaseline
        mask_Aplus_PET = data.AMYLOID_STATUS_bl == 1;
    else
        mask_Aplus_PET = data.AMYLOID_STATUS == 1;
    end
    n_Aplus_PET = sum(mask_Aplus_PET);
    fprintf('A+ (PET): %d (%.1f%% of N=%d)\n', n_Aplus_PET, n_Aplus_PET / n * 100, n);
else
    fprintf('A+ (PET): not applicable (-)\n');
end

end
