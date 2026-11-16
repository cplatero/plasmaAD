function export_dpm_tau_csv(histDir, outDir)
%EXPORT_DPM_TAU_CSV  Write the transition-age estimates of the two DPMs as CSV.
%
%   export_dpm_tau_csv(histDir, outDir)
%
%   histDir  folder with the age_onset_*.mat files (originally ../data/)
%   outDir   destination, normally <repo>/data
%
%   Each age_onset matrix has the subject RID in column 1 and the L = 10
%   Leaspy estimates of the transition age (one per bootstrap model) in
%   columns 2:end. Inf is written as NaN. Subjects without any valid
%   estimate are KEPT (the consumers drop them: see load_tau_estimations
%   in 4_dpm/dpm_biomarker_kinematics.m).
%
%       age_onset_leaspy578_preAD.mat   -> dpm_tau_estimates_preAD.csv   (CU -> MCI)
%       age_onset_leaspy_MCI2AD_7_8.mat -> dpm_tau_estimates_MCI2AD.csv  (MCI -> dementia)
%
%   Columns: RID, tau_hat_boot1, ..., tau_hat_bootL, tau_hat_mean
%   (tau_hat_mean = mean of the L estimates, omitting NaN; not read by
%   the analyses, which recompute it).
%
%   These two files are included in the repository: they hold the
%   author's model output, not ADNI source data (see data/README.md).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 2, error('export_dpm_tau_csv:args', 'Usage: export_dpm_tau_csv(histDir, outDir)'); end
if ~exist(outDir, 'dir'), mkdir(outDir); end

IN  = {'age_onset_leaspy578_preAD.mat', 'age_onset_leaspy_MCI2AD_7_8.mat'};
OUT = {'dpm_tau_estimates_preAD.csv',   'dpm_tau_estimates_MCI2AD.csv'};
for k = 1:numel(IN)
    S = load(fullfile(histDir, IN{k}), 'age_onset');
    A = double(S.age_onset);
    A(isinf(A)) = NaN;
    L = size(A, 2) - 1;
    names = [{'RID'}, arrayfun(@(j) sprintf('tau_hat_boot%d', j), 1:L, 'UniformOutput', false)];
    T = array2table(A, 'VariableNames', names);
    T.tau_hat_mean = mean(A(:, 2:end), 2, 'omitnan');
    writetable(T, fullfile(outDir, OUT{k}));
    fprintf('[export tau] %-32s -> %-30s %5d subjects (%d with an estimate), L = %d\n', ...
        IN{k}, OUT{k}, height(T), sum(~all(isnan(A(:, 2:end)), 2)), L);
end
end
