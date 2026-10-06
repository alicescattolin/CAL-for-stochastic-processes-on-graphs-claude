# results

Simulation outputs. Everything in this folder except this file is ignored by git.

Layout written by `simulation_scripts/GrOU/cGrOU_main.R`:

```
results/GrOU/W<d>/Tsec<Tsec>/
├── setting_info.RData              # model + graph setting
├── D<1/freq>_sampling_info.rds     # sampling scheme
├── D<1/freq>_rep<B>_ysampled.rds   # sampled series, one matrix per replicate
├── <fit_tag>.rds                   # fit results (one file per fit configuration)
├── <fit_tag>_checkpoint.rds        # run_mc_fits checkpoint
├── <fit_tag>_summary.csv           # summary table
└── plots/<fit_tag>_*.pdf
```

Written by `simulation_scripts/GrOU/cGrOU_compare.R`:

```
results/GrOU/
├── fit_comparison.csv              # one row per fit, across networks, Delta and sample sizes
├── fit_comparison.md               # same table in Markdown, rounded
├── fit_comparison_lambda_rate_<mean|mode>.csv  # one selected lambda and rho_adapt per fit (numbers of the plots)
└── plots/fit_comparison_*.pdf      # selected lambda against n.obs.stima
```
