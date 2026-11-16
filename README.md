# ABC-in-disease-time

Companion MATLAB code for the manuscript:

> **ABC-in-disease-time: metrics for the discrete and continuous validation of biomarkers in disease progression, applied to fluid amyloid burden biomarkers versus amyloid PET**
> Carlos Platero, Universidad Politécnica de Madrid (UPM)

This repository reproduces the tables and figures of the article using the ADNI cohort (phases ADNI-1 to ADNI-4), comparing four fluid biomarkers of amyloid pathology (CSF p-tau/Aβ42, plasma p-tau217, plasma p-tau217/Aβ42, plasma p-tau181) against amyloid PET, across the CU→MCI and MCI→Dementia clinical transitions.

## Author

**Carlos Platero** ([carlos.platero@upm.es](mailto:carlos.platero@upm.es)), with the assistance of Claude (Anthropic), used for code organization, documentation, and repository preparation.

## Repository structure

```
.
├── 1_basal/            Table 1-3: baseline characterization and amyloid-status subgroups
├── 2_classification/   ROC / classification analysis of the four biomarkers vs. PET
├── 3_survival/         Kaplan-Meier / KDE survival analysis and the ABC (Area Between Curves) metric
├── 4_dpm/              Disease Progression Model (Leaspy) anchoring and biomarker kinematics
├── utils/              Shared helper functions used across the four blocks above
│   └── load_adni_cohort.m   reads data/ADNI_visits.csv and returns the view each block needs
├── prepare/            Author-side conversion of the original ADNI files to the CSV inputs
└── data/               CSV inputs: ADNI_visits.csv (NOT included) and the DPM estimates (included)
```

Each `.m` file under `1_basal/`, `2_classification/`, `3_survival/`, and `4_dpm/` is a self-contained entry-point script/function (run directly from within its own folder, as it calls `addpath('../utils/')` and reads from `../data/`). Every entry-point file documents its own inputs/outputs and usage examples in its header comment.

All ADNI inputs come from a single visit table, `data/ADNI_visits.csv` (one row per ADNIMERGE visit). `utils/load_adni_cohort.m` returns its *population* view (every visit, used by `2_classification/`) or its *clinical* view (visits of the clinical selection, used by `1_basal/`, `3_survival/` and `4_dpm/`), and derives the biomarker ratios and synthetic baselines.

## Requirements

- MATLAB (developed and tested with a recent R20xx release; please adjust once confirmed).
- **Statistics and Machine Learning Toolbox**, required by: `ecdf`, `ksdensity`, `perfcurve`, `crosstab`, `ranksum`, `normcdf`, `chi2cdf`.
- No third-party MATLAB packages are required. The Disease Progression Model itself is estimated with [Leaspy](https://gitlab.com/icm-institute/aramislab/leaspy) (Python); its outputs are consumed here as pre-computed CSVs (see `data/README.md`) — Leaspy is not required to run the MATLAB scripts in this repository.

## Data availability

This repository does **not** include any ADNI-restricted data, in accordance with the ADNI Data Use Agreement. It does include two CSV files with the author's own Disease Progression Model (DPM) output, which are not ADNI source data.

Researchers with ADNI access can rebuild the missing file:

1. Request access to [ADNI](https://adni.loni.usc.edu/) and download the tables listed in [`data/README.md`](data/README.md).
2. Build `data/ADNI_visits.csv` with the header described in [`data/README.md`](data/README.md). The scripts of `prepare/` show how the author built it from the original files (`prepare/run_prepare.m`).
3. Run the entry-point scripts from their own folders.

## Citation

If you use this code, please cite the associated article (full citation to be added once published/preprinted).

## License

The code in this repository is released under the [MIT License](LICENSE). Note that ADNI data itself remains subject to the ADNI Data Use Agreement regardless of this repository's code license — see [`data/README.md`](data/README.md).
