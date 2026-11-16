% run_prepare.m
% Author-side step: converts the original ADNI tables and the DPM
% transition-age estimates into the CSV files read by the analyses.
% Run it once, from any folder, after editing the paths below. Nobody
% else needs to run it: researchers with ADNI access can instead build
% data/ADNI_visits.csv with their own tools, following data/README.md.
%
% Outputs (in <repo>/data):
%   ADNI_visits.csv                 not versioned (ADNI Data Use Agreement)
%   dpm_tau_estimates_preAD.csv     versioned (author's DPM output)
%   dpm_tau_estimates_MCI2AD.csv    versioned (author's DPM output)
%
% Authorship: Carlos Platero (UPM), with the collaboration of Claude
% (Anthropic).

SRC_DIR = 'C:\path\to\src_Plasma';      % folder from which the original scripts were run;
                                        % ../data must hold the ADNI files listed in export_ADNI_csv.m
OLD_DIR = '';                           % optional: folder with the CSV files of the previous
                                        % release (four ADNI_*.csv + two dpm_tau_*.csv);
                                        % not <repo>/data, whose tau files are rewritten below

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'prepare'));
dataDir = fullfile(root, 'data');

export_dpm_tau_csv(fullfile(SRC_DIR, '..', 'data'), dataDir);
export_ADNI_csv(SRC_DIR, dataDir);

% Check 1: export_ADNI_csv must print no 'duplicates' warning. A warning
% means that a source table has more than one row for some visits; the
% original left joins then repeated those visits, while ADNI_visits.csv
% keeps the first row. compare_with_previous shows whether it matters.
%
% Check 2: compare with the CSV files of the previous release.
if ~isempty(OLD_DIR)
    compare_with_previous(OLD_DIR, dataDir);
end
%
% Check 3: rerun the analyses (each script from its own folder) and
% compare the console tables and figures with the paper.
