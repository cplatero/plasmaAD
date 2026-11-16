function T = load_adni_cohort(view, csvFile)
% LOAD_ADNI_COHORT  Read data/ADNI_visits.csv and return one analysis view.
%
%   T = load_adni_cohort(view)
%   T = load_adni_cohort(view, csvFile)
%
%   view
%     'population' : every ADNIMERGE visit. Used by 2_classification
%                    (Table S1, Table S2 / Figure S1), which, as the
%                    original scripts, joined the biomarkers to the
%                    unfiltered ADNIMERGE.
%     'clinical'   : visits kept by the clinical selection of
%                    getDataADNIMERGE_v1_3b (CLIN_VISIT == 1). Used by
%                    1_basal (Tables 1-3), 3_survival and 4_dpm.
%   csvFile  optional, default '../data/ADNI_visits.csv' (the analysis
%            scripts are run from their own folder).
%
%   Rows are sorted by RID and M. No clinical-group filter is applied:
%   each script filters by DX_bl itself.
%
%   Derived columns, both views:
%     ptauAB      = PTAU_CSF ./ ABETA42   (CSF p-tau181/Abeta42)
%     pT217_AB42  = pT217_F  ./ AB42_F    (plasma p-tau217/Abeta42)
%   Derived columns, 'clinical' view only (computed on the clinical
%   visits, as getMarker_bl and putConvertTime_bl did in the original
%   loaders):
%     AMYLOID_STATUS_bl, ptauAB_bl, pT217_bl, pT181_bl, pT217_AB42_bl,
%     AB42_AB40_bl : first non-missing value of each subject, in visit
%                    order (synthetic baseline), copied to all his rows
%     convertTime_bl : -onset/12 at the first clinical visit of each
%                    subject (years from that visit to conversion, or to
%                    the last visit for stable subjects)
%   The 'population' view has no *_bl columns: table2_Plasma_Analysis_supp
%   computes them itself after its own group filter.
%
%   See data/README.md for the CSV columns and prepare/ for how the file
%   is built.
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

if nargin < 1 || isempty(view),    view = 'clinical'; end
if nargin < 2 || isempty(csvFile), csvFile = fullfile('..', 'data', 'ADNI_visits.csv'); end
if ~exist(csvFile, 'file')
    error('load_adni_cohort:missingFile', ...
        ['%s not found. It is built from the ADNI files by prepare/run_prepare.m ' ...
         '(see data/README.md).'], csvFile);
end

% Text columns as string, every other column as double, whatever readtable
% would guess from the first rows.
textCols = {'DX_bl', 'DX', 'PTGENDER'};
opts = detectImportOptions(csvFile);
numCols = setdiff(opts.VariableNames, textCols, 'stable');
opts = setvartype(opts, intersect(textCols, opts.VariableNames, 'stable'), 'string');
opts = setvartype(opts, numCols, 'double');
T = readtable(csvFile, opts);
T = sortrows(T, {'RID', 'M'});

T.ptauAB     = T.PTAU_CSF ./ T.ABETA42;
T.pT217_AB42 = T.pT217_F  ./ T.AB42_F;

switch lower(view)
    case 'population'
        % every ADNIMERGE visit, nothing else to derive

    case 'clinical'
        T = T(T.CLIN_VISIT == 1, :);
        T.AMYLOID_STATUS_bl = first_valid_per_subject(T.AMYLOID_STATUS, T.RID);
        T.ptauAB_bl         = first_valid_per_subject(T.ptauAB,         T.RID);
        T.pT217_bl          = first_valid_per_subject(T.pT217_F,        T.RID);
        T.pT181_bl          = first_valid_per_subject(T.PLASMAPTAU181,  T.RID);
        T.pT217_AB42_bl     = first_valid_per_subject(T.pT217_AB42,     T.RID);
        T.AB42_AB40_bl      = first_valid_per_subject(T.AB42_AB40_F,    T.RID);
        T.convertTime_bl    = first_row_per_subject(-T.onset / 12,      T.RID);

    otherwise
        error('load_adni_cohort:view', ...
            'Unknown view "%s" (use ''population'' or ''clinical'').', view);
end
end


function v = first_valid_per_subject(x, rid)
% First non-NaN value of x for each subject, in row order, copied to all
% the subject's rows (NaN if the subject has none). Rows must be sorted by
% RID and M: then this equals getMarker_bl of the original loaders and
% utils/compute_synthetic_baseline.
[~, ~, g] = unique(rid);
ok = find(~isnan(x));
[gs, ia] = unique(g(ok), 'first');
vg = nan(max(g), 1);
vg(gs) = x(ok(ia));
v = vg(g);
end


function v = first_row_per_subject(x, rid)
% Value of x at the first row of each subject, copied to all his rows.
% Rows sorted by RID and M: this equals putConvertTime_bl of the original
% loaders, applied to all the clinical visits.
[~, i1, g] = unique(rid, 'first');
v = x(i1(g));
end
