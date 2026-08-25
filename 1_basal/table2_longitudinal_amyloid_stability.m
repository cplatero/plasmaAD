function results = table2_longitudinal_amyloid_stability(group)
% TABLE2_LONGITUDINAL_AMYLOID_STABILITY
% Reproduces Table 2: longitudinal stability of the synthetic-baseline
% amyloid status, per clinical group and biomarker source.
%
% Adapted from tbl_2_Estimate_Amyloid_Plasma_Status.m: that source
% computed, per biomarker, the raw per-patient consistency/progression/
% reversion statistics and a separate visit-count frequency table. This
% version additionally derives and prints the published Table 2 columns
% (Measurements, visits/patient, % with 1 visit, % with >=4 visits)
% from that same raw output, and loops over all four biomarkers for a
% given clinical group so one call reproduces one full half of Table 2.
%
%
% example: results = table2_longitudinal_amyloid_stability(1); % CU
%
% Inputs:
%   group : 1 (CU), 2 (MCI)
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

biomarkerList = {'PET', 'CSF', 'ptau217', 'ptau181'};
biomarkerLabel = {'PET', 'CSF p-tau/Abeta42', 'Plasma p-tau217', 'Plasma p-tau181'};

nRows = numel(biomarkerList);
Group = strings(nRows, 1);
Biomarker = strings(nRows, 1);
N = zeros(nRows, 1);
Measurements = zeros(nRows, 1);
VisitsPerPatient = zeros(nRows, 1);
Pct1Visit = zeros(nRows, 1);
Pct4PlusVisits = zeros(nRows, 1);
PctStable = zeros(nRows, 1);
PctProgression = zeros(nRows, 1);
PctReversion = zeros(nRows, 1);

strGroup = ["CU", "MCI"];

for k = 1:nRows
    raw = analyze_biomarker_status(group, biomarkerList{k});

    Group(k) = strGroup(group);
    Biomarker(k) = biomarkerLabel{k};
    N(k) = raw.numPacientes;
    Measurements(k) = raw.numVisitas;
    VisitsPerPatient(k) = raw.numVisitas / raw.numPacientes;

    freq = raw.frecuenciaVisitas; % columns: NumVisits, NumPatients, Fre
    mask1 = freq.NumVisitas == 1;
    if any(mask1)
        Pct1Visit(k) = freq.Frecuencia(mask1);
    else
        Pct1Visit(k) = 0;
    end
    Pct4PlusVisits(k) = sum(freq.Frecuencia(freq.NumVisitas >= 4));

    PctStable(k) = raw.pctConsistencia;
    PctProgression(k) = raw.totalProgresores;
    PctReversion(k) = raw.totalReversores;
end

results = table(Group, Biomarker, N, Measurements, VisitsPerPatient, Pct1Visit, Pct4PlusVisits, ...
    PctStable, PctProgression, PctReversion, ...
    'VariableNames', {'Group', 'Biomarker', 'N', 'Measurements', 'VisitsPerPatient', ...
    'Pct1Visit', 'Pct4PlusVisits', 'PctStable', 'PctProgression', 'PctReversion'});

fprintf('\n--- TABLE 2: %s ---\n', strGroup(group));
disp(results);

end


function raw = analyze_biomarker_status(group, biomarkerType)
% Per-biomarker raw statistics, adapted from
% tbl_2_Estimate_Amyloid_Plasma_Status.m: visit-count frequency table,
% % of patients whose status stayed at their synthetic-baseline value
% across all visits ("stable"), % who progressed (baseline A- with any
% later A+), and % who reverted (baseline A+ with any later A-).

%bEstimatedBaseline = 1;
bAlternative = 1;
bLong = 1;

%% Load data
ADNI = load_baseline_characterization_cohort(group, bAlternative, bLong);

switch biomarkerType
    case 'PET'
        mask_valid = ADNI.AMYLOID_STATUS == 0 | ADNI.AMYLOID_STATUS == 1;
    case 'CSF'
        mask_valid = ~isnan(ADNI.ptauAB);
    case 'ptau217'
        mask_valid = ~isnan(ADNI.pT217_F);
    case 'ptau181'
        mask_valid = ~isnan(ADNI.PLASMAPTAU181);
    otherwise
        error('Unknown biomarkerType: %s', biomarkerType);
end
T = ADNI(mask_valid, :);

%% Per-patient analysis
listRID = unique(T.RID);
numPacientes = numel(listRID);
numVisitas = size(T, 1);

visitsPerPatient = zeros(numPacientes, 1);
isConsistent = false(numPacientes, 1);
isProgressor = false(numPacientes, 1);
isReversor = false(numPacientes, 1);

% Customer
th_ptauAB = 0.028;
th_ptau217 = 0.2;
th_ptau181 = 17.7;

for i = 1:numPacientes
    idCurrent = listRID(i);
    patientData = T(T.RID == idCurrent, :);
    patientData = sortrows(patientData, 'M');

    switch biomarkerType
        case 'PET'
            status = patientData.AMYLOID_STATUS;
            baseline = patientData.AMYLOID_STATUS_bl;
        case 'CSF'
            status = patientData.ptauAB > th_ptauAB;
            baseline = patientData.ptauAB_bl > th_ptauAB;
        case 'ptau217'
            status = patientData.pT217_F > th_ptau217;
            baseline = patientData.pT217_bl > th_ptau217;
        case 'ptau181'
            status = patientData.PLASMAPTAU181 > th_ptau181;
            baseline = patientData.pT181_bl > th_ptau181;
    end

    visitsPerPatient(i) = height(patientData);
    isConsistent(i) = all(status == baseline);

    if baseline(1) == 0 && any(status == 1)
        isProgressor(i) = true;
    end
    if baseline(1) == 1 && any(status == 0)
        isReversor(i) = true;
    end
end

%% Results
[counts, values] = groupcounts(visitsPerPatient);
raw.frecuenciaVisitas = table(values, counts, counts / numPacientes * 100, ...
    'VariableNames', {'NumVisitas', 'NumPacientes', 'Frecuencia'});

raw.numPacientes = numPacientes;
raw.numVisitas = numVisitas;
raw.pctConsistencia = (sum(isConsistent) / numPacientes) * 100;
raw.totalProgresores = (sum(isProgressor) / numPacientes) * 100;
raw.totalReversores = (sum(isReversor) / numPacientes) * 100;

end
