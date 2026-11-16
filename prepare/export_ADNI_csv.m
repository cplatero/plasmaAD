function T = export_ADNI_csv(srcDir, outDir)
%EXPORT_ADNI_CSV  Write the single ADNI visit table read by the analyses.
%
%   T = export_ADNI_csv(srcDir, outDir)
%
%   Author-side script. It needs the original ADNI files, which cannot be
%   redistributed, and is not needed to run the analyses once the CSV
%   file exists. The CSV file must NOT be uploaded to GitHub (data/*.csv
%   is in .gitignore).
%
%   srcDir  folder from which the original scripts were run, so that
%           '../data/' contains
%             ADNIMERGE_250321.mat                    (variable ADNI)
%             uwnpsychsum.xlsx                        (UW cognitive composites)
%             UPENNBIOMK_ROCHE_ELECSYS_Jun2025.csv    (CSF, Roche Elecsys)
%             ADNI4_PLASMA_BIOMARKER_DATA_06Feb2025.csv (plasma p-tau217, Lumipulse)
%             UGOTPTAU181_06_18_20_10Jun2024.csv      (plasma p-tau181, Simoa)
%             PET_Amyloid_ADNI.mat                    (variable tbl_PET: AMYLOID_STATUS)
%             PET_Amyloid_ADNI_260224.mat             (variable tbl_PET: CENTILOIDS)
%   outDir  destination, normally <repo>/data
%
%   Output: <outDir>/ADNI_visits.csv, one row per ADNIMERGE visit (RID, M),
%   with the columns described in data/README.md.
%
%   This single file replaces the four CSV files of the previous release
%   (ADNI_baseline_characterization.csv, ADNI_raw_population_biomarkers.csv,
%   ADNI_survival_biomarkers.csv, ADNI_dpm_kinematics_biomarkers.csv).
%   Those four files were different views of the same joins:
%
%     view          rows                                  used by
%     population    every ADNIMERGE visit                 2_classification
%     clinical      visits kept by getDataADNIMERGE_v1_3b 1_basal, 3_survival,
%                   (CLIN_VISIT == 1)                     4_dpm
%
%   The CSV stores only measured values, the clinical selection flag and
%   the conversion fields of getDataADNIMERGE_v1_3b. utils/load_adni_cohort.m
%   builds each view and derives the ratios (ptauAB, pT217_AB42), the
%   synthetic baselines (*_bl, first valid value of each subject within
%   the view) and convertTime_bl, exactly as the original loaders did.
%
%   Source tables are joined to ADNIMERGE by (RID, M) with left joins, as
%   in the original loaders. Each source is reduced to one row per
%   (RID, M) before the join, so that the CSV has one row per visit. For
%   the plasma tables this is deleteDuplicates_VISCODE, as in the
%   original loaders. For the other sources (UW composites, CSF, PET) the
%   original loaders did not remove duplicates: here the first row of
%   each duplicated (RID, M) is kept and a warning reports how many
%   clinical visits were affected. If no warning is printed, the CSV
%   reproduces the original joins exactly.
%
%   Check after running: prepare/compare_with_previous.m, then the tables
%   and figures of the paper.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 2, error('export_ADNI_csv:args', 'Usage: export_ADNI_csv(srcDir, outDir)'); end
if ~is_absolute(outDir), outDir = fullfile(pwd, outDir); end   % cd(srcDir) follows
if ~exist(outDir, 'dir'), mkdir(outDir); end
here = pwd;  cleanupDir = onCleanup(@() cd(here));
addpath(fullfile(fileparts(mfilename('fullpath')), 'aux_ADNI'));
cd(srcDir);
dataDir = fullfile('..', 'data');

%% 1. ADNIMERGE, every visit (population view)
S = load(fullfile(dataDir, 'ADNIMERGE_250321.mat'), 'ADNI');
ADNI = sortrows(S.ADNI, {'RID', 'M'});
check_unique_visits(ADNI, 'ADNIMERGE_250321.mat');
T = ADNI(:, {'RID', 'M', 'DX_bl', 'DX', 'AGE', 'PTGENDER', 'PTEDUCAT', ...
             'APOE4', 'CDRSB', 'CDRSB_bl'});

%% 2. Clinical selection and conversion fields (getDataADNIMERGE_v1_3b)
% Same call as every original loader of the clinical blocks:
% getDataADNIMERGE_v1_3b('CAM', false). It keeps the visits with a valid
% DX of CN, SMC, MCI and AD subjects at baseline, removes MCI subjects who
% revert to CN at their last visit, and adds Convert, ConvertTime, onset
% and stMCI.
[CLIN, ~, ~, ~, ~] = getDataADNIMERGE_v1_3b('CAM', false);
check_unique_visits(CLIN, 'getDataADNIMERGE_v1_3b output');
C = CLIN(:, {'RID', 'M', 'stMCI', 'Convert', 'ConvertTime', 'onset'});
C.Convert    = double(C.Convert);        % logical -> double, NaN outside the selection
C.CLIN_VISIT = ones(height(C), 1);
T = outerjoin(T, C, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');
T.CLIN_VISIT(isnan(T.CLIN_VISIT)) = 0;
if sum(T.CLIN_VISIT) ~= height(C)
    error('export_ADNI_csv:clinical', ...
        'The clinical selection has visits that are not in ADNIMERGE.');
end

%% 3. UW cognitive composites (Table 1)
WU = readtable(fullfile(dataDir, 'uwnpsychsum.xlsx'));
WU = WU(:, 3:end);
WU.M = convertVISCODE_v1(WU.VISCODE);
WU = sortrows(WU, {'RID', 'M'});
compCols = {'ADNI_MEM', 'ADNI_EF', 'ADNI_EF2', 'ADNI_LAN', 'ADNI_VS'};
inWU = intersect(compCols, WU.Properties.VariableNames, 'stable');
WU = one_row_per_visit(WU(:, [{'RID', 'M'}, inWU]), 'uwnpsychsum.xlsx', T);
T = outerjoin(T, WU, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');
% A composite absent from the UW file is taken from ADNIMERGE if it is
% there (the original join had each composite in only one of the two).
[~, loc] = ismember([T.RID, T.M], [ADNI.RID, ADNI.M], 'rows');
for c = setdiff(compCols, inWU, 'stable')
    if ismember(c{1}, ADNI.Properties.VariableNames)
        T.(c{1}) = ADNI.(c{1})(loc);
    else
        warning('export_ADNI_csv:composite', '%s is neither in uwnpsychsum.xlsx nor in ADNIMERGE.', c{1});
        T.(c{1}) = nan(height(T), 1);
    end
end

%% 4. CSF, Roche Elecsys (UPenn)
tlb_CSF = readtable(fullfile(dataDir, 'UPENNBIOMK_ROCHE_ELECSYS_Jun2025.csv'));
tlb_CSF.M = convertVISCODE_v1(tlb_CSF.VISCODE2);
tlb_CSF = sortrows(tlb_CSF, {'RID', 'M'});
CSF = tlb_CSF(:, {'RID', 'M', 'PTAU', 'ABETA42'});
CSF.Properties.VariableNames{'PTAU'} = 'PTAU_CSF';   % explicit name, no outerjoin suffix
CSF = one_row_per_visit(CSF, 'UPENNBIOMK_ROCHE_ELECSYS_Jun2025.csv', T);
T = outerjoin(T, CSF, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');

%% 5. Plasma p-tau217 and Abeta42, Lumipulse (ADNI4)
tlb_plasma = readtable(fullfile(dataDir, 'ADNI4_PLASMA_BIOMARKER_DATA_06Feb2025.csv'));
tlb_plasma.VISCODE = [];
tlb_plasma.Properties.VariableNames{'VISCODE2'} = 'VISCODE';
tlb_plasma.M = convertVISCODE_v1(tlb_plasma.VISCODE);
tlb_plasma(isnan(tlb_plasma.M), :) = [];
tlb_plasma = sortrows(tlb_plasma, {'RID', 'M'});
tlb_plasma = deleteDuplicates_VISCODE(tlb_plasma, false);
P217 = tlb_plasma(:, {'RID', 'M', 'pT217_F', 'AB42_F', 'AB42_AB40_F'});
P217 = one_row_per_visit(sortrows(P217, {'RID', 'M'}), ...
    'ADNI4_PLASMA_BIOMARKER_DATA_06Feb2025.csv', T);
T = outerjoin(T, P217, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');

%% 6. Plasma p-tau181, Simoa (University of Gothenburg)
tlb_plasma181 = readtable(fullfile(dataDir, 'UGOTPTAU181_06_18_20_10Jun2024.csv'));
tlb_plasma181.VISCODE = [];
tlb_plasma181.Properties.VariableNames{'VISCODE2'} = 'VISCODE';
tlb_plasma181.M = convertVISCODE_v1(tlb_plasma181.VISCODE);
tlb_plasma181(isnan(tlb_plasma181.M), :) = [];
tlb_plasma181 = sortrows(tlb_plasma181, {'RID', 'M'});
tlb_plasma181 = deleteDuplicates_VISCODE(tlb_plasma181, false);
P181 = tlb_plasma181(:, {'RID', 'M', 'PLASMAPTAU181'});
P181 = one_row_per_visit(sortrows(P181, {'RID', 'M'}), ...
    'UGOTPTAU181_06_18_20_10Jun2024.csv', T);
T = outerjoin(T, P181, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');

%% 7. Amyloid PET: status (blocks 1-3) and Centiloids (DPM block)
% Two snapshots, as in the original loaders: AMYLOID_STATUS comes from
% PET_Amyloid_ADNI.mat (Tables 1-3, Table S1, Table S2, survival block);
% CENTILOIDS comes from PET_Amyloid_ADNI_260224.mat (DPM block, which
% never used AMYLOID_STATUS).
S = load(fullfile(dataDir, 'PET_Amyloid_ADNI.mat'), 'tbl_PET');
PET = sortrows(S.tbl_PET, {'RID', 'M'});
PET = one_row_per_visit(PET(:, {'RID', 'M', 'AMYLOID_STATUS'}), 'PET_Amyloid_ADNI.mat', T);
T = outerjoin(T, PET, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');

S = load(fullfile(dataDir, 'PET_Amyloid_ADNI_260224.mat'), 'tbl_PET');
CL = sortrows(S.tbl_PET, {'RID', 'M'});
CL = one_row_per_visit(CL(:, {'RID', 'M', 'CENTILOIDS'}), 'PET_Amyloid_ADNI_260224.mat', T);
T = outerjoin(T, CL, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');

%% 8. Column order and write
T = sortrows(T, {'RID', 'M'});
cols = {'RID', 'M', 'CLIN_VISIT', 'DX_bl', 'DX', 'AGE', 'PTGENDER', 'PTEDUCAT', ...
        'APOE4', 'CDRSB', 'CDRSB_bl', 'stMCI', 'Convert', 'ConvertTime', 'onset', ...
        'ADNI_MEM', 'ADNI_EF', 'ADNI_EF2', 'ADNI_LAN', 'ADNI_VS', ...
        'PTAU_CSF', 'ABETA42', 'pT217_F', 'AB42_F', 'AB42_AB40_F', ...
        'PLASMAPTAU181', 'AMYLOID_STATUS', 'CENTILOIDS'};
T = T(:, cols);
check_unique_visits(T, 'final table');
f = fullfile(outDir, 'ADNI_visits.csv');
writetable(T, f);

%% 9. Summary
isC = T.CLIN_VISIT == 1;
fprintf('\n[export ADNI] %s\n', f);
fprintf('  population view: %6d visits, %5d subjects\n', height(T), numel(unique(T.RID)));
fprintf('  clinical view  : %6d visits, %5d subjects\n', sum(isC), numel(unique(T.RID(isC))));
meas = {'ADNI_MEM', 'PTAU_CSF', 'pT217_F', 'PLASMAPTAU181', 'AMYLOID_STATUS', 'CENTILOIDS'};
for k = 1:numel(meas)
    v = ~isnan(T.(meas{k}));
    fprintf('  %-15s population %5d visits %5d subjects | clinical %5d visits %5d subjects\n', ...
        meas{k}, sum(v), numel(unique(T.RID(v))), sum(v & isC), numel(unique(T.RID(v & isC))));
end
end


function R = one_row_per_visit(R, label, T)
% Keep one row per (RID, M) of a source table. Rows with M = NaN never
% match a visit and are dropped. If a (RID, M) is duplicated, the first
% row (table order, R already sorted by RID and M) is kept, and a warning
% reports how many clinical visits of T had a duplicated key: there the
% original left join produced more than one row per visit.
R = R(~isnan(R.M), :);
[~, ia] = unique([R.RID, R.M], 'rows', 'first');
nDup = height(R) - numel(ia);
if nDup > 0
    keep = false(height(R), 1);  keep(ia) = true;
    dupKeys = unique([R.RID(~keep), R.M(~keep)], 'rows');
    isC = T.CLIN_VISIT == 1;
    nHitC = sum(ismember(dupKeys, [T.RID(isC), T.M(isC)], 'rows'));
    nHitP = sum(ismember(dupKeys, [T.RID, T.M], 'rows'));
    warning('export_ADNI_csv:duplicates', ...
        ['%s: %d duplicated (RID, M) keys (%d extra rows); %d hit ADNIMERGE ' ...
         'visits, %d hit clinical visits. The first row of each key is kept.'], ...
        label, size(dupKeys, 1), nDup, nHitP, nHitC);
end
R = R(sort(ia), :);
end


function check_unique_visits(T, label)
if any(isnan(T.M))
    error('export_ADNI_csv:missingM', '%s has visits with M = NaN.', label);
end
if size(unique([T.RID, T.M], 'rows'), 1) ~= height(T)
    error('export_ADNI_csv:duplicates', '%s has duplicated (RID, M) visits.', label);
end
end


function tf = is_absolute(p)
p = char(p);
tf = ~isempty(p) && (p(1) == '/' || p(1) == '\' || (numel(p) > 1 && p(2) == ':'));
end
