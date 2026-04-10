# shootout-analysis

This repository contains a minimal working example for reproducing the main empirical workflow of the paper on penalty shootouts in football by Deb (2026). The project combines cleaned match-level and kick-level data, Bayesian hierarchical modeling in Stan, grouped PSIS-LOO model comparison, posterior ranking of shooters and goalkeepers, and simulation-based optimization of shooting order.

The code is organized so that a user can move from raw input files to fitted models and downstream analysis in a transparent and reproducible way. For questions regarding the code or data structure, please contact the author through the information provided in the manuscript.

## Repository structure

```text
.
├── README.md
├── data/
│   ├── raw/
│   │   ├── cleaned_data.xlsx
│   │   └── clubs.csv
│   │   ├── competitions.csv
│   │   ├── games.csv
│   │   ├── players.csv
├── stan/
│   ├── shootout_M0.stan
│   ├── shootout_M1.stan
│   ├── shootout_M2.stan
│   ├── shootout_M3.stan
│   └── shootout_M4.stan
├── R/
│   ├── data_prep.R
│   ├── eval_functions.R
│   ├── fit_models.R
│   ├── helpers.R
│   ├── optim_functions.R
│   ├── ranking_functions.R
│   ├── shooter_keeper_analysis.R
│   └── shooting_order_case_study.R
```

## Reference

Deb, S. (2026). Skill or chance? A Bayesian analysis of dependence and heterogeneity in penalty shootouts in football. Journal of Sports Analytics (forthcoming).