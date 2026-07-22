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
c("ggpubr", "MASS", "gamlss", "gamlss.dist", "mgcv", "dplyr", "tidyr", "ggplot2", "readr", "rlang", "data.table", "ggpubr", "rstatix", "patchwork", "ggnewscale","svglite"))
```

