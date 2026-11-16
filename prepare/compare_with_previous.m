function R = compare_with_previous(oldDir, newDataDir)
%COMPARE_WITH_PREVIOUS  Check data/ADNI_visits.csv against the CSV files of the previous release.
%
%   R = compare_with_previous(oldDir, newDataDir)
%
%   oldDir      folder with the CSV files read by the previous release:
%                 ADNI_baseline_characterization.csv   (clinical view)
%                 ADNI_raw_population_biomarkers.csv   (population view)
%                 ADNI_survival_biomarkers.csv         (clinical view)
%                 ADNI_dpm_kinematics_biomarkers.csv   (clinical view)
%                 dpm_tau_estimates_preAD.csv, dpm_tau_estimates_MCI2AD.csv
%               Missing files are skipped.
%   newDataDir  folder with the new ADNI_visits.csv and tau files
%               (normally <repo>/data)
%
%   Each old file is compared with the view of utils/load_adni_cohort.m
%   that replaces it, visit by visit (key RID, M) and column by column
%   (columns present in both; PTAU_tlb_CSF is compared with PTAU_CSF and
%   pT217AB42 with pT217_AB42). New visits are restricted to the DX_bl
%   values present in the old file, since some old files were already
%   restricted to CU and MCI subjects.
%
%   Expected result: no visit only in the old file, no duplicated visit in
%   the old file, and max |diff| = 0 (up to CSV rounding) with no NaN
%   mismatch in every column. Visits only in the new file are expected
%   when the old file dropped visits without any biomarker (the
%   'with biomarker' count must then be 0): those visits do not enter any
%   analysis. Any other difference must be explained before the analyses
%   are rerun.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 2, error('compare_with_previous:args', 'Usage: compare_with_previous(oldDir, newDataDir)'); end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'utils'));

newCsv = fullfile(newDataDir, 'ADNI_visits.csv');
V.population = load_adni_cohort('population', newCsv);
V.clinical   = load_adni_cohort('clinical',   newCsv);

files = {'ADNI_baseline_characterization.csv', 'clinical';
         'ADNI_raw_population_biomarkers.csv', 'population';
         'ADNI_survival_biomarkers.csv',       'clinical';
         'ADNI_dpm_kinematics_biomarkers.csv', 'clinical'};
bioCols = {'PTAU_CSF', 'pT217_F', 'PLASMAPTAU181', 'AMYLOID_STATUS', 'CENTILOIDS'};
R = struct('file', {}, 'nOld', {}, 'nNew', {}, 'nCommon', {}, 'nOnlyOld', {}, ...
           'nOnlyNew', {}, 'nOnlyNewWithBiomarker', {}, 'nDupOld', {}, 'columns', {});

for f = 1:size(files, 1)
    fo = fullfile(oldDir, files{f, 1});
    if ~exist(fo, 'file')
        fprintf('%-38s skipped (not found)\n', files{f, 1});
        continue
    end
    O = readtable(fo, 'TextType', 'string');
    O = apply_aliases(O);
    N = V.(files{f, 2});
    if ismember('DX_bl', O.Properties.VariableNames)
        N = N(ismember(N.DX_bl, unique(O.DX_bl(~ismissing(O.DX_bl)))), :);
    end

    kO = [O.RID, O.M];  kN = [N.RID, N.M];
    nDupOld = height(O) - size(unique(kO, 'rows'), 1);
    [~, io, in] = intersect(kO, kN, 'rows');
    onlyOld = setdiff(kO, kN, 'rows');
    [onlyNew, iOnlyNew] = setdiff(kN, kO, 'rows');
    hasBio = false(numel(iOnlyNew), 1);
    for c = intersect(bioCols, N.Properties.VariableNames)
        hasBio = hasBio | ~isnan(N.(c{1})(iOnlyNew));
    end

    cols = setdiff(intersect(O.Properties.VariableNames, N.Properties.VariableNames), {'RID', 'M'});
    C = struct('name', {}, 'maxAbsDiff', {}, 'maxRelDiff', {}, 'nNaNMismatch', {}, 'nTextMismatch', {});
    for c = 1:numel(cols)
        a = O.(cols{c})(io);  b = N.(cols{c})(in);
        if islogical(a), a = double(a); end
        if isnumeric(a) && isnumeric(b)
            nanMis = sum(xor(isnan(a), isnan(b)));
            ok = ~isnan(a) & ~isnan(b);
            d = abs(a(ok) - b(ok));
            mx = 0;  rel = 0;
            if ~isempty(d), mx = max(d);  rel = max(d ./ max(1, abs(a(ok)))); end
            C(end+1) = struct('name', cols{c}, 'maxAbsDiff', mx, 'maxRelDiff', rel, ...
                              'nNaNMismatch', nanMis, 'nTextMismatch', NaN); %#ok<AGROW>
        else
            a = fillmissing(string(a), 'constant', "");
            b = fillmissing(string(b), 'constant', "");
            C(end+1) = struct('name', cols{c}, 'maxAbsDiff', NaN, 'maxRelDiff', NaN, ...
                              'nNaNMismatch', NaN, 'nTextMismatch', sum(a ~= b)); %#ok<AGROW>
        end
    end

    R(end+1) = struct('file', files{f, 1}, 'nOld', height(O), 'nNew', height(N), ...
        'nCommon', numel(io), 'nOnlyOld', size(onlyOld, 1), 'nOnlyNew', size(onlyNew, 1), ...
        'nOnlyNewWithBiomarker', sum(hasBio), 'nDupOld', nDupOld, 'columns', C); %#ok<AGROW>

    fprintf('\n%s  (view: %s)\n', files{f, 1}, files{f, 2});
    fprintf('  visits: old %d, new %d, common %d | only old %d | only new %d (with biomarker %d) | duplicated in old %d\n', ...
        height(O), height(N), numel(io), size(onlyOld, 1), size(onlyNew, 1), sum(hasBio), nDupOld);
    bad = 0;
    for c = 1:numel(C)
        isBad = C(c).maxRelDiff > 1e-9 || C(c).nNaNMismatch > 0 || C(c).nTextMismatch > 0;
        if isBad
            bad = bad + 1;
            fprintf('  DIFF %-20s max|diff| = %.3g, NaN mismatch = %g, text mismatch = %g\n', ...
                C(c).name, C(c).maxAbsDiff, C(c).nNaNMismatch, C(c).nTextMismatch);
        end
    end
    fprintf('  %d columns compared, %d with differences\n', numel(C), bad);
end

% Transition-age estimates
tauFiles = {'dpm_tau_estimates_preAD.csv', 'dpm_tau_estimates_MCI2AD.csv'};
for k = 1:numel(tauFiles)
    fo = fullfile(oldDir, tauFiles{k});  fn = fullfile(newDataDir, tauFiles{k});
    if ~exist(fo, 'file') || ~exist(fn, 'file')
        fprintf('\n%-38s skipped (missing in one folder)\n', tauFiles{k});
        continue
    end
    O = readtable(fo);  N = readtable(fn);
    [~, io, in] = intersect(O.RID, N.RID);
    cols = intersect(O.Properties.VariableNames(startsWith(O.Properties.VariableNames, 'tau_hat')), ...
                     N.Properties.VariableNames);
    mx = 0;  nanMis = 0;
    for c = 1:numel(cols)
        a = O.(cols{c})(io);  b = N.(cols{c})(in);
        nanMis = nanMis + sum(xor(isnan(a), isnan(b)));
        d = abs(a - b);  d = d(~isnan(d));
        if ~isempty(d), mx = max(mx, max(d)); end
    end
    fprintf('\n%s: old %d, new %d, common %d subjects | max|diff| = %.3g, NaN mismatch = %d\n', ...
        tauFiles{k}, height(O), height(N), numel(io), mx, nanMis);
end
end


function T = apply_aliases(T)
% Column names used by the previous release -> names of ADNI_visits.csv.
% CSF p-tau was PTAU_tlb_CSF (outerjoin suffix) or PTAU in some files.
names = T.Properties.VariableNames;
if ~ismember('PTAU_CSF', names)
    if ismember('PTAU_tlb_CSF', names)
        T.Properties.VariableNames{'PTAU_tlb_CSF'} = 'PTAU_CSF';
    elseif ismember('PTAU', names)
        T.Properties.VariableNames{'PTAU'} = 'PTAU_CSF';
    end
end
if ~ismember('pT217_AB42', T.Properties.VariableNames) && ismember('pT217AB42', T.Properties.VariableNames)
    T.Properties.VariableNames{'pT217AB42'} = 'pT217_AB42';
end
end
