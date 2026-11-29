# Principal component empirical likelihood for spatial dynamic panel data models

```text
.
├── README.md
├── coverage/                              # Section 4.1 · Joint confidence region coverage
│   ├── PCSDPD-Coverage.Rproj
│   ├── data/cell-*.csv                    # Replication statistics for 90 designs
│   ├── Generate-PCSDPD-Coverage-Data.R
│   ├── Tables-1-3-Coverage.R
│   ├── Figure-1-Coverage-QQ.R
│   ├── model1-coverage*.csv               # Overall and distribution-specific coverage
│   ├── model1-qq.csv                      # Empirical and reference quantiles
│   └── Fig-1-*.eps                        # Six Q–Q sheets
├── rejection/                             # Section 4.2 · Rejection under parameter shifts
│   ├── PCSDPD-Rejection.Rproj
│   ├── data/cell-*.csv                    # Replication statistics for four Gaussian designs
│   ├── Generate-PCSDPD-Rejection-Data.R
│   ├── Tables-4-5-Rejection.R
│   ├── Figures-2-3-Rejection.R
│   ├── model1-rejection-*.csv             # One summary per shifted coefficient
│   ├── Fig-2-model1-rejection-lambda.eps
│   └── Fig-3-model1-rejection-rho.eps
└── empirical/                             # Section 5 · Output growth in 48 US states
    ├── PCSDPD-Empirical.Rproj
    ├── data/
    │   ├── Produc.rda                     # State production panel
    │   └── usaww.rda                      # Spatial weights matrix
    ├── fit-state-panel.R                  # Model fit shared by Figure 6 and Tables 6–7
    ├── Figures-4-5-State-Maps.R
    ├── Figure-6-Fit-and-Slices.R
    ├── Tables-6-7-Estimates-and-Slices.R
    ├── Fig-4-state-weights-map.eps
    ├── Fig-5-state-growth-maps.eps
    └── Fig-6-empirical-slices.eps
```

The EPS files and the summary CSVs outside `data/` in the tree are generated outputs.

## Reproduce the figures and tables

The bundled data are sufficient to reproduce Figures 1–6 and Tables 1–7. Run the commands below from the directory containing this README. For interactive use, open the corresponding `.Rproj` in RStudio and click **Source** on a figure script. The default setting, `save_plot <- FALSE`, previews figures in the RStudio Plots pane. To export EPS files in RStudio or with the commands below, set `save_plot <- TRUE` near the end of the relevant figure script. It saves the files beside the script and prints their paths.

### Coverage and rejection experiments

```sh
Rscript coverage/Tables-1-3-Coverage.R coverage/data output/coverage
Rscript coverage/Figure-1-Coverage-QQ.R
Rscript rejection/Tables-4-5-Rejection.R rejection/data rejection
Rscript rejection/Figures-2-3-Rejection.R
```

Tables 1–3 compare the coverage of standard empirical likelihood (EL) and principal component empirical likelihood (PCEL) under Gaussian, heavy-tailed and skewed innovations. Figure 1 compares empirical and chi-squared quantiles. When EPS export is enabled, the script saves one sheet per innovation distribution and parameter pair. The manuscript uses `coverage/Fig-1-normal-rho0.2-lambda-0.1.eps`.

Tables 4–5 and Figures 2–3 report rejection rates as the candidate spatial coefficient (λ) or temporal coefficient (ρ) moves away from its true value, with the other coefficient held fixed. The plotting script reads the two summary CSVs in `rejection/`. Run the Tables 4–5 command first to create those CSVs from the bundled replications.

The table commands above export summary CSVs to the specified output directory and LaTeX rows to its `tables/` subdirectory. Running either simulation table script **without arguments** updates the marked table rows in the accompanying `PCSDPD.tex` and requires that manuscript to be present.

### US state production panel

```sh
Rscript empirical/Figures-4-5-State-Maps.R
Rscript empirical/Figure-6-Fit-and-Slices.R
Rscript empirical/Tables-6-7-Estimates-and-Slices.R
```

Figures 4–5 use the R packages `sf` and `spData`. Install them once with `install.packages(c("sf", "spData"))`. Figure 4 shows state boundaries and spatial connections. Figure 5 maps growth in output, capital and employment.

The analysis fits annual growth over 1980–1986, using growth in 1979 as the initial observation. Figure 6 shows the accepted combinations of ρ and λ with the other parameters fixed at their fitted values. The table script prints parameter estimates (Table 6) and empirical log likelihood ratios (Table 7) in the console. Sourcing it in RStudio also makes the numeric objects `table6` and `table7` available. Data sources are the [Produc panel from plm](https://github.com/cran/plm/blob/master/data/Produc.rda) and the [usaww weights from splm](https://github.com/cran/splm/blob/master/data/usaww.rda).

To refresh the manuscript figures, copy the six cited EPS files from the three analysis directories to the manuscript’s `figures/` directory. Building the accompanying manuscript with XeLaTeX requires Ghostscript for EPS inclusion.

## Regenerate the simulation data

Each `cell-*.csv` contains the results of 1,000 replications for one design. Both generators use the seed `5126000 + i`, where `i` is the design index used in the filename. To regenerate the data in separate directories, run either command below. The arguments are the number of replications, the number of workers and the destination directory.

```sh
Rscript coverage/Generate-PCSDPD-Coverage-Data.R 1000 1 output/raw-coverage
Rscript rejection/Generate-PCSDPD-Rejection-Data.R 1000 1 output/raw-rejection
```

To summarize a new run, pass its destination directory as the first argument to the corresponding table script. If you changed the replication count, pass the new count as the third argument, after the output directory.
