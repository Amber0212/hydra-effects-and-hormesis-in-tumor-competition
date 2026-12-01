# Reproducibility materials for Figures 1–9

This repository accompanies the manuscript *Hydra effects and hormesis in tumor competition: thresholds for monotherapy and combination therapy*. The `figures/` directory contains the nine manuscript figures in PDF format. The `codes/` directory contains the corresponding MATLAB source files. The `data/` directory contains two records supporting the comparisons with published dose–response data.

## Figure index

| Figure | Manuscript PDF | MATLAB function |  
| --- | --- | --- |
| 1 | [`fig01_phase_portraits.pdf`](figures/fig01_phase_portraits.pdf) | [`fig01_phase_portraits.m`](codes/fig01_phase_portraits/fig01_phase_portraits.m) |
| 2 | [`fig02_equilibria_fixed_ell.pdf`](figures/fig02_equilibria_fixed_ell.pdf) | [`fig02_equilibria_fixed_ell.m`](codes/fig02_equilibria_fixed_ell/fig02_equilibria_fixed_ell.m) |
| 3 | [`fig03_equilibria_fixed_L.pdf`](figures/fig03_equilibria_fixed_L.pdf) | [`fig03_equilibria_fixed_L.m`](codes/fig03_equilibria_fixed_L/fig03_equilibria_fixed_L.m) |
| 4 | [`fig04_symmetric_treatment_path.pdf`](figures/fig04_symmetric_treatment_path.pdf) | [`fig04_symmetric_treatment_path.m`](codes/fig04_symmetric_treatment_path/fig04_symmetric_treatment_path.m) |
| 5 | [`fig05_asymmetric_treatment_path.pdf`](figures/fig05_asymmetric_treatment_path.pdf) | [`fig05_asymmetric_treatment_path.m`](codes/fig05_asymmetric_treatment_path/fig05_asymmetric_treatment_path.m) |
| 6 | [`fig06_hydra_hormesis_regions.pdf`](figures/fig06_hydra_hormesis_regions.pdf) | [`fig06_hydra_hormesis_regions.m`](codes/fig06_hydra_hormesis_regions/fig06_hydra_hormesis_regions.m) |
| 7 | [`fig07_aoishi_paclitaxel_fit.pdf`](figures/fig07_aoishi_paclitaxel_fit.pdf) | [`fig07_aoishi_paclitaxel_fit.m`](codes/fig07_aoishi_paclitaxel_fit/fig07_aoishi_paclitaxel_fit.m) |
| 8 | [`fig08_bao_berberine_fit.pdf`](figures/fig08_bao_berberine_fit.pdf) | [`fig08_bao_berberine_fit.m`](codes/fig08_bao_berberine_fit/fig08_bao_berberine_fit.m) |
| 9 | [`fig09_aoishi_concentration_effect.pdf`](figures/fig09_aoishi_concentration_effect.pdf) | [`fig09_aoishi_concentration_effect.m`](codes/fig09_aoishi_concentration_effect/fig09_aoishi_concentration_effect.m) |

## Experimental observations

[`data/observations_fig07_aoishi_paclitaxel_fit.csv`](data/observations_fig07_aoishi_paclitaxel_fit.csv) and [`data/observations_fig08_bao_berberine_fit.csv`](data/observations_fig08_bao_berberine_fit.csv) contain approximate dose–response observations obtained by digitising experimental markers in published figures. The manuscript appendix describes the digitisation and normalisation procedures and tabulates the values used in the fits.

- **Figure 7.** The paclitaxel comparison uses the seven-day response of an ex vivo breast tumor specimen reported in Figure 2 of Aoishi et al. (2019). Concentrations are in µg/mL. Relative response was calculated by dividing the digitised optical density by the corresponding untreated value and multiplying by 100. Figure 9 uses the concentration–effect mapping estimated from this fit. [Source publication](https://doi.org/10.1177/1559325819896183)
- **Figure 8.** The berberine comparison uses the 72-hour WST-1 response of MDA-MB-468 breast cancer cells reported in Figure 1C of Bao et al. (2015). Concentrations are in µM. Relative response was calculated by subtracting the digitised inhibition percentage from 100. [Source publication](https://doi.org/10.1371/journal.pone.0139298)

##  Reproduce the figures in MATLAB

Open MATLAB R2025a in the repository root. The entry point calls the matching MATLAB function in `codes/` and writes the generated PDFs and numerical exports to `generated/<figure-folder>/`. 
