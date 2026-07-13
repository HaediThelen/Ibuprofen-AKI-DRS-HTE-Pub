# README

This repository contains code to reproduce results reported in the manuscript Heterogeneous treatment effects of ibuprofen associated acute kidney injury in hospitalized patients using disease risk score methods.

------------------------------------------------------------------------
## Repository structure

-   **`scripts/`** – main analysis scripts and plotting scripts.
    Start here if you want to reproduce results. See the [`scripts/README.md`](scripts/README.md) for details.
-   **`functions/`** – helper functions used by the scripts.
-   **`data/`** – file to store and track data.
Data is available here: [doi.org/10.5281/zenodo.19857852](https://doi.org/10.5281/zenodo.19857852)
-   **`results/`** – output directory.

------------------------------------------------------------------------
## Notes

-   This is the **public version** of the code. Development and archived code has been excluded for clarity.
-   Results are generated locally when scripts are run and are not tracked in the repository.

------------------------------------------------------------------------

## Requirements

This project uses an **R environment managed with [`renv`](https://rstudio.github.io/renv/)** to ensure reproducibility.

-   To set up the same environment used for the simulations, run:

\`\`\`r install.packages("renv") renv::restore()