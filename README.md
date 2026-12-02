# Rainfall and infectious disease analysis code

This release contains the six route-level rainfall–disease models described in the revised manuscript. Each script includes data preparation, within-unit incidence rate ratios, unit-level quasi-Poisson distributed lag non-linear models, cumulative relative risks, and multivariate meta-analysis. The same script can run the alternative lag windows reported in the supplement.

| Transmission route and input label | Primary maximum lag (days) | Sensitivity windows (days) | Standalone script |
| --- | ---: | --- | --- |
| `Water/Food-borne` | 21 | 14, 21, 28 | [water-food.R](analysis/water-food.R) |
| `Water-contact` | 21 | 14, 21, 28 | [water-contact.R](analysis/water-contact.R) |
| `Enteric/Contact` | 14 | 7, 14, 21 | [enteric-contact.R](analysis/enteric-contact.R) |
| `Vector-borne` | 21 | 14, 21, 28 | [vector-borne.R](analysis/vector-borne.R) |
| `Zoonotic` | 21 | 14, 21, 28 | [zoonotic.R](analysis/zoonotic.R) |
| `Airborne/Droplet` | 14 | 7, 14, 21 | [airborne-droplet.R](analysis/airborne-droplet.R) |

## Run the five-unit example

From the repository directory, run:

```sh
Rscript install_packages.R
Rscript run.R demo
```

This fits all six models using fictional units A, B, C, D and E. The bundled inputs in `example/data` are fully synthetic. The demo regenerates them under `work/synthetic/data` and writes results under `work/synthetic/results`.

## Run a standalone script

Put prepared data in `work/data`, or set `RAINFALL_WORK_DIR` to a directory containing a `data` subdirectory. Any of the six scripts can run directly.

```sh
Rscript analysis/airborne-droplet.R
Rscript analysis/airborne-droplet.R --sensitivity
Rscript analysis/water-food.R --lag 14
```

| Input | Structure |
| --- | --- |
| `data_mechanism.RDS` | One row per case. Provide unit identifier `code`, `date` and `mechanism` using the input labels above. Use cases aged 4–24. When a numeric `age` column is supplied, the script applies this restriction. |
| `daily_climate_exposure_GEV.rds` | One row per unit and date, with `code`, `date`, `rainfall` (mm), `tmean` and `RH`. If provided, `is_imputed` flags the weather records excluded from the DLNM. |

The scripts use the 2008–2019 study period and code rainfall below 0.1 mm as zero. Missing days within a unit series preserve their positions on the calendar. The outputs in `work/results` include within-unit IRRs by rainfall category and each cumulative RR curve with 95% confidence intervals. The separate `-selected.csv` file reports RRs at 10, 25, 50 and 100 mm as in Supplementary Table S4, with missing estimates when a requested level is beyond the available rainfall range.

Suggested Code availability wording once a public URL is available:

> The R code for the main transmission-route rainfall–disease models and their lag sensitivity analyses is available at [repository URL]. The repository includes a synthetic example with five fictional study units.
