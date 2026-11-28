# Principal component empirical likelihood for spatial dynamic panels

Replication code for *Principal component empirical likelihood for spatial dynamic panels with autoregressive disturbances*. The R scripts compare ordinary empirical likelihood (EL) with principal component empirical likelihood (PCEL) and apply both methods to annual output growth in the 48 contiguous US states. Script numbers match the figures and tables in the manuscript.

## Quick start

Run the following commands from the directory containing this README. The repository includes the replication-level simulation statistics, so the published simulation summaries can be rebuilt directly. R and its standard packages are sufficient for these commands.

```sh
Rscript checks/check-scores.R
Rscript coverage/Tables-1-3-Coverage.R coverage/data output/coverage
Rscript coverage/Figure-1-Coverage-QQ.R coverage/data output/coverage
Rscript rejection/Tables-4-5-Rejection.R rejection/data output/rejection
```

The first command checks the analytic score against a numerical derivative. The remaining commands write summary CSVs and LaTeX table rows under `output/coverage/` and `output/rejection/`. Figure 1 is saved as `output/coverage/figures/model1-qq-baseline.eps`. The complete Q–Q collection is saved in the same directory, one EPS per page (`model1-qq-all-01.eps` through `model1-qq-all-06.eps`).

## Manuscript outputs

| Section | Script | Result |
|---|---|---|
| 4.1 Coverage | [Tables 1–3](Tables-1-3-Coverage.R) | Coverage of 95% joint confidence regions under Gaussian, standardized Student and standardized chi-squared innovations |
| 4.1 Coverage | [Figure 1](Figure-1-Coverage-QQ.R) | Q–Q plots of EL and rank-one PCEL against their respective chi-squared reference distributions |
| 4.2 Parameter shifts | [Tables 4–5](Tables-4-5-Rejection.R) | Rejection rates as the spatial or temporal coefficient moves away from its true value |
| 4.2 Parameter shifts | [Figures 2–3](Figures-2-3-Rejection.R) | Rejection-rate curves from the two summary CSVs bundled in `rejection/` |
| 5 State production | [Figures 4–5](Figures-4-5-State-Maps.R) | State boundaries and spatial weights, followed by maps of output, capital and employment growth |
| 5 State production | [Figure 6 and model fit](Figure-6-Fit-and-Slices.R) | Fits the model, saves estimates and diagnostics, and plots acceptance regions on the fitted parameter slice |
| 5 State production | [Tables 6–7](Tables-6-7-Estimates-and-Slices.R) | Reads the fitted results and updates the parameter estimates and empirical likelihood ratios in the manuscript |

Each analysis directory contains an RStudio project. Shared score functions, simulation design and table-writing code are in [common/](common/).

## State production data and figures

The two files in [empirical/data/](empirical/data/) are the [Produc state production panel](https://github.com/cran/plm/blob/master/data/Produc.rda) and the [usaww spatial weights matrix](https://github.com/cran/splm/blob/master/data/usaww.rda). The analysis uses growth in 1979 as the initial observation and fits the model over 1980–1986. The estimates, likelihood slices and residual diagnostics are included in [empirical/results/](empirical/results/).

To draw the rejection curves and refit the state panel, run:

```sh
Rscript rejection/Figures-2-3-Rejection.R
Rscript empirical/Figure-6-Fit-and-Slices.R
```

For the two state maps, install the additional R packages with `install.packages(c("sf", "spData"))`, then run `Rscript empirical/Figures-4-5-State-Maps.R`. All six manuscript figures are vector EPS files. By default the plotting scripts write to the `figures/` directory beside `PCSDPD.tex`, or to `../手稿/figures/` in a code-only checkout. Building the manuscript with XeLaTeX requires Ghostscript for EPS inclusion.

**Updating the manuscript.** With the accompanying `../手稿/PCSDPD.tex` in place, run the table scripts without arguments to refresh their marked rows in the TeX source. For Tables 6–7, use `Rscript empirical/Tables-6-7-Estimates-and-Slices.R`. With a code-only checkout, the underlying empirical values are available in `estimates.csv`, `empirical-el-estimates.csv` and `empirical-slices.csv` in [empirical/results/](empirical/results/).

## Regenerating the simulations

[coverage/data/](coverage/data/) contains 90 designs with 1,000 replications each. [rejection/data/](rejection/data/) contains the four Gaussian designs used for the shift experiment. Within a replication, all methods evaluate the same panel at the true and displaced candidates in that experiment.

To draw the panels again, the generator arguments are the number of replications, the number of workers and the destination directory. These examples write to fresh output locations and use one worker:

```sh
Rscript coverage/Generate-PCSDPD-Coverage-Data.R 1000 1 output/raw-coverage
Rscript rejection/Generate-PCSDPD-Rejection-Data.R 1000 1 output/raw-rejection
```

Pass the new raw directory as the first argument to the corresponding table script. If the replication count differs from 1,000, pass that count as its third argument, after the output directory.
