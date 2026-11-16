# Input data

The analyses read three CSV files from this folder:

| File | In the repository | Read by |
|---|---|---|
| `ADNI_visits.csv` | **No** (ADNI Data Use Agreement) | `utils/load_adni_cohort.m`, i.e. every script of `1_basal/`, `2_classification/`, `3_survival/` and `4_dpm/` |
| `dpm_tau_estimates_preAD.csv` | Yes | `4_dpm/*.m`, CU→MCI (`group = 1`) |
| `dpm_tau_estimates_MCI2AD.csv` | Yes | `4_dpm/*.m`, MCI→Dementia (`group = 2`) |

`ADNI_visits.csv` contains ADNI data and cannot be redistributed: `data/*.csv` is in `.gitignore`. Researchers with approved [ADNI](https://adni.loni.usc.edu/data-samples/access-data/) access can build it with their own tools from the layout below. `prepare/` contains the scripts the author used (see [Building the files](#building-the-files)).

The two `dpm_tau_estimates_*.csv` files are not ADNI source data. They hold the author's own output of the Leaspy disease progression models (one transition age per subject and model), keyed by the ADNI `RID`.

All files are comma-separated, with one header row. An empty cell is a missing value. Column names are case-sensitive.

## `ADNI_visits.csv`

One row per ADNIMERGE visit. The pair (`RID`, `M`) is unique. Rows sorted by `RID` and `M` (the loader sorts them anyway).

Header row, in this order (extra columns are ignored by the loader; the ones listed are all required):

```
RID,M,CLIN_VISIT,DX_bl,DX,AGE,PTGENDER,PTEDUCAT,APOE4,CDRSB,CDRSB_bl,stMCI,Convert,ConvertTime,onset,ADNI_MEM,ADNI_EF,ADNI_EF2,ADNI_LAN,ADNI_VS,PTAU_CSF,ABETA42,pT217_F,AB42_F,AB42_AB40_F,PLASMAPTAU181,AMYLOID_STATUS,CENTILOIDS
```

`DX_bl`, `DX` and `PTGENDER` are text. Every other column is numeric.

### Visit key and clinical selection

| Column | Type / units | Source | Meaning |
|---|---|---|---|
| `RID` | integer | ADNIMERGE `RID` | ADNI subject identifier. |
| `M` | months | ADNIMERGE `M` | Months from the ADNIMERGE baseline visit. Join key of every source table: their visit codes (`VISCODE2`; `VISCODE` for the UW composites) are converted to months with `convertVISCODE_v1` (`bl`, `sc`, `scmri` → 0; `mNN` → NN; `yN` → 12·N; anything else is dropped). |
| `CLIN_VISIT` | 0 / 1 | `getDataADNIMERGE_v1_3b('CAM', false)` | 1 if the visit belongs to the clinical selection: `DX` is CN, MCI or Dementia, and `DX_bl` is CN, SMC, EMCI, LMCI or AD. EMCI/LMCI subjects whose last visit is CN, and AD subjects whose last visit is MCI or CN, are removed (all their visits have 0). |

### Demographic and clinical data (ADNIMERGE_250321)

| Column | Type / units | Meaning |
|---|---|---|
| `DX_bl` | text: `CN`, `SMC`, `EMCI`, `LMCI`, `AD` | Baseline diagnosis. Clinical groups of the analyses: CU = `CN` or `SMC`; MCI = `EMCI` or `LMCI`. |
| `DX` | text: `CN`, `MCI`, `Dementia`, empty | Diagnosis at the visit. |
| `AGE` | years | Age at the baseline visit. Age at a visit is `AGE + M/12`. |
| `PTGENDER` | text: `Female`, `Male` | Sex. |
| `PTEDUCAT` | years | Education. |
| `APOE4` | 0, 1, 2 | Number of APOE ε4 alleles. |
| `CDRSB` | points | CDR Sum of Boxes at the visit. |
| `CDRSB_bl` | points | CDR Sum of Boxes at baseline (Table 1). |

### Clinical conversion (`getDataADNIMERGE_v1_3b`; empty when `CLIN_VISIT = 0`)

| Column | Type / units | Meaning |
|---|---|---|
| `stMCI` | −1, 0, 1, 2 | Clinical block of the subject: −1 SMC, 0 CN, 1 MCI (EMCI or LMCI), 2 AD. |
| `Convert` | 0 / 1 | Same value on all the subject's visits. CN/SMC: 1 if the last visit is MCI or Dementia. MCI: 1 if the last visit is Dementia. AD: always 0. |
| `ConvertTime` | months | Converters: `M` of the first visit with the next diagnosis. Stable subjects: `M` of the last clinical visit. |
| `onset` | months | Time from this visit to conversion, from `EXAMDATE`: converters, (date of the visit − date of the first visit with the next diagnosis + half the interval to the previous visit) / 30.4167; stable CN/SMC/MCI, (date of the visit − date of the last visit) / 30.4167; AD, (date of the visit − date of the first visit) / 30.4167. Negative before conversion. |

### Cognitive composites (UW neuropsychological summary scores, `uwnpsychsum.xlsx`)

| Column | Type / units | Meaning |
|---|---|---|
| `ADNI_MEM` | z-score | Memory composite. |
| `ADNI_EF` | z-score | Executive function composite. |
| `ADNI_EF2` | z-score | Executive function composite, `ADNI_EF2` version of the UW file. |
| `ADNI_LAN` | z-score | Language composite. |
| `ADNI_VS` | z-score | Visuospatial composite. |

### Fluid biomarkers

| Column | Type / units | Source file: column | Meaning |
|---|---|---|---|
| `PTAU_CSF` | pg/mL | `UPENNBIOMK_ROCHE_ELECSYS_Jun2025.csv`: `PTAU` | CSF p-tau181, Roche Elecsys (UPenn). |
| `ABETA42` | pg/mL | `UPENNBIOMK_ROCHE_ELECSYS_Jun2025.csv`: `ABETA42` | CSF Aβ42, Roche Elecsys. |
| `pT217_F` | pg/mL | `ADNI4_PLASMA_BIOMARKER_DATA_06Feb2025.csv`: `pT217_F` | Plasma p-tau217, Fujirebio Lumipulse. |
| `AB42_F` | pg/mL | `ADNI4_PLASMA_BIOMARKER_DATA_06Feb2025.csv`: `AB42_F` | Plasma Aβ42, Fujirebio Lumipulse. |
| `AB42_AB40_F` | ratio | `ADNI4_PLASMA_BIOMARKER_DATA_06Feb2025.csv`: `AB42_AB40_F` | Plasma Aβ42/Aβ40, Fujirebio Lumipulse (not used in the paper tables). |
| `PLASMAPTAU181` | pg/mL | `UGOTPTAU181_06_18_20_10Jun2024.csv`: `PLASMAPTAU181` | Plasma p-tau181, Simoa (University of Gothenburg). |

### Amyloid PET (UC Berkeley)

| Column | Type / units | Source file: column | Meaning |
|---|---|---|---|
| `AMYLOID_STATUS` | 0 / 1 | `PET_Amyloid_ADNI.mat` (`tbl_PET`): `AMYLOID_STATUS` | Amyloid PET status, 1 = A+. Reference of Tables 1–3, Table S1, Table S2 and the survival block. |
| `CENTILOIDS` | Centiloids | `PET_Amyloid_ADNI_260224.mat` (`tbl_PET`): `CENTILOIDS` | Continuous amyloid PET. Reference of the DPM block. |

The two PET columns come from two snapshots of the UC Berkeley table, as in the analyses of the paper.

### Variables derived by `utils/load_adni_cohort.m`

The CSV holds measured values only. The loader adds:

| Column | View | Definition |
|---|---|---|
| `ptauAB` | both | `PTAU_CSF ./ ABETA42` |
| `pT217_AB42` | both | `pT217_F ./ AB42_F` (renamed `pT217AB42` inside `4_dpm/`) |
| `AMYLOID_STATUS_bl`, `ptauAB_bl`, `pT217_bl`, `pT181_bl`, `pT217_AB42_bl`, `AB42_AB40_bl` | clinical | Synthetic baseline: first non-missing value of the subject over his clinical visits, in visit order, copied to all his rows. |
| `convertTime_bl` | clinical | `−onset/12` at the first clinical visit of the subject (years). Survival block and `bLong = 1` keep subjects with `convertTime_bl > 0`. |

The two views are:

- **population**: every row. Used by `2_classification/` (Table S1, Table S2 and Figure S1), which joins the biomarkers to the unfiltered ADNIMERGE. `table2_Plasma_Analysis_supp.m` computes its own synthetic baselines on this view.
- **clinical**: rows with `CLIN_VISIT = 1`. Used by `1_basal/`, `3_survival/` and `4_dpm/`. The synthetic baselines and `convertTime_bl` are computed on all the clinical visits, before any filter: computing them after a filter can change the first visit of a subject.

### Columns used by each block

| Block | Columns of `ADNI_visits.csv` |
|---|---|
| `1_basal/` | `RID`, `M`, `CLIN_VISIT`, `DX_bl`, `AGE`, `PTGENDER`, `PTEDUCAT`, `APOE4`, `CDRSB_bl`, `Convert`, `ConvertTime`, `onset`, `ADNI_MEM`, `ADNI_EF`, `ADNI_EF2`, `ADNI_LAN`, `ADNI_VS`, `PTAU_CSF`, `ABETA42`, `pT217_F`, `PLASMAPTAU181`, `AMYLOID_STATUS` |
| `2_classification/` | `RID`, `M`, `DX_bl`, `DX`, `PTAU_CSF`, `ABETA42`, `pT217_F`, `AB42_F`, `PLASMAPTAU181`, `AMYLOID_STATUS` |
| `3_survival/` | `RID`, `M`, `CLIN_VISIT`, `DX_bl`, `Convert`, `onset`, `PTAU_CSF`, `ABETA42`, `pT217_F`, `AB42_F`, `PLASMAPTAU181`, `AMYLOID_STATUS` |
| `4_dpm/` | `RID`, `M`, `CLIN_VISIT`, `DX_bl`, `AGE`, `Convert`, `PTAU_CSF`, `ABETA42`, `pT217_F`, `AB42_F`, `PLASMAPTAU181`, `CENTILOIDS` |

## `dpm_tau_estimates_preAD.csv`, `dpm_tau_estimates_MCI2AD.csv`

One row per subject of the estimate matrix (`age_onset`) of each disease progression model (`preAD`: CU→MCI; `MCI2AD`: MCI→Dementia).

```
RID,tau_hat_boot1,tau_hat_boot2,...,tau_hat_boot10,tau_hat_mean
```

| Column | Type / units | Meaning |
|---|---|---|
| `RID` | integer | ADNI subject identifier. |
| `tau_hat_boot1` … `tau_hat_boot10` | years | Transition age estimated by each of the L = 10 Leaspy models. Empty if a model gives no estimate. |
| `tau_hat_mean` | years | Mean of the available estimates (not read: `4_dpm/` recomputes it). |

`4_dpm/` drops subjects without any estimate and places each visit at `t = AGE + M/12 − mean(tau_hat_boot*)`.

## Building the files

The author built the three files with `prepare/run_prepare.m`, which calls

- `prepare/export_ADNI_csv.m`: joins to ADNIMERGE (`ADNIMERGE_250321.mat`), by `RID` and `M`, the clinical selection of `getDataADNIMERGE_v1_3b`, the UW composites (`uwnpsychsum.xlsx`), the UPenn Roche Elecsys CSF table, the ADNI4 plasma p-tau217 table, the plasma p-tau181 table and the two amyloid PET tables. All joins are left joins on ADNIMERGE. Each source is reduced to one row per visit before the join (`deleteDuplicates_VISCODE` for the plasma tables; first row of each visit for the others, with a warning if any visit has more than one row).
- `prepare/export_dpm_tau_csv.m`: writes the transition-age estimates of the two Leaspy models (`age_onset_leaspy578_preAD.mat`, `age_onset_leaspy_MCI2AD_7_8.mat`).
- `prepare/compare_with_previous.m` (check): compares `ADNI_visits.csv` with the four CSV files read by the previous release of this repository (`ADNI_baseline_characterization.csv`, `ADNI_raw_population_biomarkers.csv`, `ADNI_survival_biomarkers.csv`, `ADNI_dpm_kinematics_biomarkers.csv`), which it replaces.

`prepare/aux_ADNI/` holds unchanged copies of the author's original helper functions (`getDataADNIMERGE_v1_3b`, `convertTime_*`, `convertVISCODE_v1`, `deleteDuplicates_VISCODE`, ...).
