# Data

## Included in this repository

These two files are **not** ADNI data. They are the author's own output from fitting the Leaspy Disease Progression Model to the ADNI cohort, and are included directly in this repository (see `data/`):

| File | Used by | Purpose |
|---|---|---|
| `dpm_tau_estimates_preAD.csv` | `4_dpm/dpm_biomarker_kinematics*.m` (`load_tau_estimations`, CU→MCI branch) | Per-subject disease-time origin (`tau_i`), estimated by the author's own Leaspy DPM fit (`Leaspy_preAD` model), for the CU→MCI transition. |
| `dpm_tau_estimates_MCI2AD.csv` | `4_dpm/dpm_biomarker_kinematics*.m` (`load_tau_estimations`, MCI→Dementia branch) | Per-subject disease-time origin (`tau_i`), estimated by the author's own Leaspy DPM fit (`Leaspy_MCI2AD` model), for the MCI→Dementia transition. |

Note: these files retain the ADNI `RID` as the subject key (needed to join with the biomarker tables below). The `tau_i` values themselves are the author's own derived model output, not redistributed ADNI source data.

## Not included (ADNI Data Use Agreement)

The remaining four files are governed by the [ADNI Data Use Agreement](https://adni.loni.usc.edu/data-samples/access-data/) and cannot be redistributed. To run the scripts that need them you must have your own approved ADNI access and rebuild these consolidated CSVs yourself, placing them in this folder.

| File | Used by | Purpose |
|---|---|---|
| `ADNI_baseline_characterization.csv` | `utils/load_baseline_characterization_cohort.m` (→ `1_basal/table1_*`, `table2_*`, `table3_*`) | Baseline sociodemographic/cognitive fields plus PET/CSF/plasma amyloid status, one row per subject-visit, used for Tables 1-3. |
| `ADNI_raw_population_biomarkers.csv` | `2_classification/ROC_plasma_CSF_PET_ADNI_supp.m`, `2_classification/table2_Plasma_Analysis_supp.m` | Per-visit CSF and plasma biomarker values (p-tau/Aβ42, p-tau217, p-tau217/Aβ42, p-tau181) plus PET amyloid status, for ROC/classification analysis. |
| `ADNI_dpm_kinematics_biomarkers.csv` | `4_dpm/dpm_biomarker_kinematics.m`, `4_dpm/dpm_biomarker_kinematics_supp.m` | Longitudinal biomarker and Centiloid values used to compute biomarker kinematics on the DPM disease-time axis. |
| `ADNI_survival_biomarkers.csv` | `3_survival/KM_Density_survival_biomarkers.m`, `3_survival/compare_KM_pet_vs_plasma_supp.m`, `3_survival/compare_Density_pet_vs_plasma_supp.m` | Per-subject conversion time/event fields plus baseline biomarker values, used for the Kaplan-Meier and KDE survival analyses (ABC-KM, ABC-Density). |

## Building the files

The four ADNI-restricted CSVs above are produced by a set of data-preparation scripts. None of these preparation scripts are part of this repository — this repo only contains the downstream analysis code that consumes their output. If you need to regenerate the ADNI-restricted CSVs from raw ADNI exports, please contact the author (carlos.platero@upm.es).
