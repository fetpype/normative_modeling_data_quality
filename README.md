# Data quality biases normative models derived from fetal brain MRI
This is the code repository for our paper investigating how data quality biases noramtive models in fetal brain imaging, published in Imaging Neuroscience.

The repository contains all of the scripts needed to reproduce the results and figures from our paper.

## Data
All the data used in the analysis are hosted on [Zenodo](https://doi.org/10.5281/zenodo.21485414). To run the analysis, download them and put them in the `data` folder at the root of the repository.

## Requirements
The analysis is done using a mix of Python and R. On the python side, we ran the analysis using python 

```
conda create -n norm_mod python=3.13
conda activate norm_mod
python -m pip install numpy pandas matplotlib seaborn scikit-learn scipy neuroHarmonize ipykernel statsmodels nibabel neuroCombat
```

For R, we ran the analysis using R version with the following packages
```
c("ggpubr", "MASS", "gamlss", "gamlss.dist", "mgcv", "dplyr", "tidyr", "ggplot2", "readr", "rlang", "data.table", "ggpubr", "rstatix", "patchwork", "ggnewscale","svglite", "here")
```

## Repository structure

```
notebooks/
└── 1_harmonize_data.ipynb                     # Load raw data, plot demographics, run ComBat harmonization, save harmonized CSVs
scripts/
├── 1_run_main_analysis.r                      # Fit GAMLSS normative models on harmonized data -> outputs_indiv/base_analysis
├── 2_run_fixed_harmonization_ablation.r       # Ablation: normative models under fixed harmonization -> outputs_indiv/base_analysis_fixed_harmo
├── 3_run_bootstrapping_experiment.r           # Bootstrap experiment across QC tiers and sample sizes -> outputs_indiv/bootstrap_qc
├── supp_run_iterative_removal.r               # Supplementary: iterative cohort-removal experiment -> outputs_indiv/iterative_removal
├── supp_harmonize_remove_cohort.py            # Supplementary: build no-dHCP harmonized datasets for the iterative experiment
└── plots_and_analyses/                        # Plotting and statistics scripts, one per main analysis above
    ├── 0_plot_harmonization_effect.r          # Figure S3: effect of harmonization on normative curves
    ├── 1_plot_main.r                          # Figures 6, S5, S7, S8: main analysis centile grid
    ├── 2_plot_fixed_harmonization.r           # Figures 6, S5: fixed-harmonization ablation comparison
    ├── 3_plot_bootstrapping.r                 # Figures 7, S6: bootstrapping experiment results
    ├── 3_statistical_analysis_bootstrapping.r # Table 2, S2: Statistical tests on bootstrapping results
    └── supp_plot_iterative_removal.r          # Figure S4: iterative cohort-removal results
```

