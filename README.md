# Principal component empirical likelihood for spatial dynamic panel data models

```text
.
├── README.md
├── coverage/                              # Section 4.1 · Tables 1–3 and Figure 1
│   ├── PCSDPD-Coverage.Rproj
│   ├── data/cell-*.csv                    # 90 designs, 1,000 replications each
│   ├── Generate-PCSDPD-Coverage-Data.R
│   ├── Tables-1-3-Coverage.R
│   └── Figure-1-Coverage-QQ.R
├── rejection/                             # Section 4.2 · Tables 4–5 and Figures 2–3
│   ├── PCSDPD-Rejection.Rproj
│   ├── data/cell-*.csv                    # 4 Gaussian designs, 1,000 replications each
│   ├── Generate-PCSDPD-Rejection-Data.R
│   ├── Tables-4-5-Rejection.R
│   └── Figures-2-3-Rejection.R
└── empirical/                             # Section 5 · Tables 6–7 and Figures 4–6
    ├── PCSDPD-Empirical.Rproj
    ├── data/
    │   ├── Produc.rda                     # US state production panel
    │   └── usaww.rda                      # Spatial weights for the 48 contiguous states
    ├── fit-state-panel.R                  # Shared estimating equations and model fits
    ├── Tables-6-7-Estimates-and-Slices.R
    ├── Figures-4-5-State-Maps.R
    ├── Figure-6-Fit-and-Slices.R
    └── Score-Scree.R                      # Optional check of the reported variance shares
```

The repository includes the data needed to reproduce all seven tables and six figures. The manuscript reports computations in R 4.2.0. Figures 4–5 also require the R packages `sf` and `spData`, which can be installed with `install.packages(c("sf", "spData"))`.

Run the commands below from the repository root. To preview a figure, open its section’s RStudio project and source the figure script. To export EPS files, set `save_plot <- TRUE` near the end of that script before running it. With the default figure paths shown below, EPS files are saved beside the script.

## Coverage of confidence regions

```sh
Rscript coverage/Tables-1-3-Coverage.R coverage/data coverage
Rscript coverage/Figure-1-Coverage-QQ.R
```

Tables 1–3 compare standard empirical likelihood (EL) with PCEL at ranks one through four under normal, heavy-tailed and skewed innovations. The table command prints the results, writes the coverage summaries to `coverage/model1-coverage*.csv` and exports LaTeX rows to `coverage/tables/`. The figure script reads the replications directly and writes `coverage/model1-qq.csv`. With EPS export enabled, it produces six Q–Q sheets. Figure 1 in the manuscript uses `Fig-1-normal-rho0.2-lambda-0.1.eps`.

## Rejection under parameter shifts

```sh
Rscript rejection/Tables-4-5-Rejection.R rejection/data rejection
Rscript rejection/Figures-2-3-Rejection.R
```

Table 4 and Figure 2 vary the spatial error coefficient (λ) with the temporal coefficient (ρ) fixed. Table 5 and Figure 3 vary ρ with λ fixed. The zero shift gives each method’s rejection rate at the true parameter vector. Run the table script first. It writes the two `model1-rejection-*.csv` files that the figure script reads from `rejection/`, and exports LaTeX rows to `rejection/tables/`.

The input and output directory arguments in both simulation table commands allow them to run in a standalone clone. Running a simulation table script without arguments instead updates marked rows in the accompanying manuscript and requires its TeX source.

## US state output growth

```sh
Rscript empirical/Tables-6-7-Estimates-and-Slices.R
Rscript empirical/Figures-4-5-State-Maps.R
Rscript empirical/Figure-6-Fit-and-Slices.R
```

The analysis covers annual growth in the 48 contiguous US states over 1980–1986, with 1979 growth as the initial observation. Figure 4 shows state boundaries and the spatial weights network. Figure 5 maps growth in output, private capital and employment. The bundled inputs come from the [Produc panel in plm](https://github.com/cran/plm/blob/master/data/Produc.rda) and the [usaww weights in splm](https://github.com/cran/splm/blob/master/data/usaww.rda).

Table 6 reports the six parameter estimates for EL and for PCEL at ranks one, two and four. Table 7 and Figure 6 use **each method’s own unrounded Table 6 estimates** for the intercept, both regression slopes and innovation variance.

- **Table 7** tests three candidate pairs: (ρ̂, 0), (0, λ̂) and (0, 0). Each hat refers to the estimate for the method in that column. The table script prints both tables in the console.
- **Figure 6** varies ρ and λ together on a grid. Blue cells mark candidate pairs retained at the nominal 5% level. Each black cross marks the estimate for that panel’s method.
- **Variance shares** can be reproduced separately with `Rscript empirical/Score-Scree.R`. At each PCEL fit, the script calculates the ordered eigenvalue shares of the uncentered score second-moment matrix. It prints the individual and cumulative shares, including those reported in the empirical section.

## Regenerate the simulation samples

Each `cell-*.csv` stores one design. Both generators use the seed `5126000 + i`, where `i` is the design index in the filename. The three arguments specify the number of replications, the number of workers and the output directory.

```sh
Rscript coverage/Generate-PCSDPD-Coverage-Data.R 1000 1 output/raw-coverage
Rscript rejection/Generate-PCSDPD-Rejection-Data.R 1000 1 output/raw-rejection
```

To summarize regenerated samples, pass the new input directory to the corresponding table command. If you change the replication count, pass that count as the third argument after the input and output directories.
