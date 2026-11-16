function ADNI = load_baseline_characterization_cohort(group, bAlternative, bLong)
% LOAD_BASELINE_CHARACTERIZATION_COHORT
%   Cohort of table1_amyloid_status_characterization.m,
%   table2_longitudinal_amyloid_stability.m and
%   table3_biomarker_availability_subgroups.m. Reads the clinical view of
%   ../data/ADNI_visits.csv (load_adni_cohort) and applies the two
%   filters of the original prepare_ADNI_Amyloid.m: bLong (subjects with
%   convertTime_bl > 0, i.e. with follow-up after their first clinical
%   visit) and the clinical group of the baseline diagnosis.
%
%   group        : 1 (CU: DX_bl CN or SMC), 2 (MCI: DX_bl EMCI or LMCI),
%                  otherwise CU and MCI
%   bAlternative : must be 1 (CSF from the Roche Elecsys UPenn table,
%                  columns PTAU_CSF and ABETA42). The ADNIMERGE CSF branch
%                  (bAlternative = 0, PTAU_bl/ABETA_bl) is not in the CSV.
%   bLong        : 1 keeps only subjects with convertTime_bl > 0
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

    if bAlternative ~= 1
        error('load_baseline_characterization_cohort:unsupportedBranch', ...
            ['bAlternative = %d is not supported: ADNI_visits.csv only holds ' ...
             'the Roche Elecsys CSF branch (bAlternative = 1).'], bAlternative);
    end

    ADNI = load_adni_cohort('clinical');

    if bLong
        ADNI = ADNI(ADNI.convertTime_bl > 0, :);
    end

    if group == 1
        mask_cog = (ADNI.DX_bl == "CN") | (ADNI.DX_bl == "SMC");
    elseif group == 2
        mask_cog = (ADNI.DX_bl == "EMCI") | (ADNI.DX_bl == "LMCI");
    else
        mask_cog = (ADNI.DX_bl == "CN") | (ADNI.DX_bl == "SMC");
        mask_cog = (ADNI.DX_bl == "EMCI") | (ADNI.DX_bl == "LMCI") | mask_cog;
    end

    ADNI = ADNI(mask_cog, :);
end
