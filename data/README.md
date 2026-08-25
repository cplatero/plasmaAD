# Data

**No data files are included in this repository.** ADNI data is governed by the [ADNI Data Use Agreement](https://adni.loni.usc.edu/data-samples/access-data/) and cannot be redistributed. To run these scripts you need your own approved ADNI access and must rebuild the six consolidated CSV files listed below and place them in this folder.

## Required files

| File | Used by | Purpose |
|---|---|---|
| `ADNI_baseline_characterization.csv` | `utils/load_baseline_characterization_cohort.m` (→ `1_basal/table1_*`, `table2_*`, `table3_*`) | Baseline sociodemographic/cognitive fields plus PET/CSF/plasma amyloid status, one row per subject-visit, used for Tables 1-3. |
| `ADNI_raw_population_biomarkers.csv` | `2_classification/ROC_plasma_CSF_PET_ADNI_supp.m`, `2_classification/table2_Plasma_Analysis_supp.m` | Per-visit CSF and plasma biomarker values (p-tau/Aβ42, p-tau217, p-tau217/Aβ42, p-tau181) plus PET amyloid status, for ROC/classification analysis. |
| `ADNI_dpm_kinematics_biomarkers.csv` | `3_dpm/dpm_biomarker_kinematics.m`, `3_dpm/dpm_biomarker_kinematics_supp.m` | Longitudinal biomarker and Centiloid values used to compute biomarker kinematics on the DPM disease-time axis. |
| `dpm_tau_estimates_preAD.csv` | `3_dpm/dpm_biomarker_kinematics*.m` (`load_tau_estimations`, CU→MCI branch) | Per-subject disease-time origin (`tau_i`) estimated by the Leaspy DPM (`Leaspy_preAD` model). |
| `dpm_tau_estimates_MCI2AD.csv` | `3_dpm/dpm_biomarker_kinematics*.m` (`load_tau_estimations`, MCI→Dementia branch) | Per-subject disease-time origin (`tau_i`) estimated by the Leaspy DPM (`Leaspy_MCI2AD` model). |
| `ADNI_survival_biomarkers.csv` | `4_survival/KM_Density_survival_biomarkers.m`, `4_survival/compare_KM_pet_vs_plasma_supp.m`, `4_survival/compare_Density_pet_vs_plasma_supp.m` | Per-subject conversion time/event fields plus baseline biomarker values, used for the Kaplan-Meier and KDE survival analyses (ABC-KM, ABC-Density). |

## Building the files

These CSVs are produced by a set of data-preparation scripts referenced in the code comments (`build_baseline_characterization_data_table.m`, `build_raw_population_biomarkers_data_table.m`, `build_dpm_kinematics_data_table.m`, `build_survival_data_table.m`, `export_dpm_tau_estimates.m`). They are **not part of this repository** — this repo only contains the downstream analysis code that consumes their output. If you need to regenerate the CSVs from raw ADNI exports, please contact the author (carlos.platero@upm.es).
