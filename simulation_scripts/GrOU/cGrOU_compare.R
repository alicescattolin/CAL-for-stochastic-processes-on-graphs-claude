# comparison across multiple fits of constrained GrOU --- Monte Carlo replicates
#
# Reads the fits <fit_tag>.rds written by cGrOU_fit.R (any method, network, Delta and
# sample size) and writes ONE table with one row per fit:
#
#   graph, Delta, fit, n.rep        which fit (folder, sampling interval, fit tag without the
#                                   "D.._rep.._nobs.." prefix, replicates with a valid fit)
#   n.obs.stima                     observations used in the fit
#   min_train, k step, n folds      cross-validation ("cal_cv" only)
#   lambda, rho_adapt               values selected across the replicates, as "value (number of
#                                   replicates)"; "cal_grid": the fixed value of that row
#   bias theta1, theta2 (scaled)    sqrt(n.obs.stima) * mean(thetahat - theta0);
#                                   theta1 = network effect, theta2 = momentum effect
#   prop.true.zeroes                average share of the true zeros of Q estimated as zero
#   prop.true.supp                  average share of the true non-zeros of Q estimated as non-zero
#   n.iter.avg                      average number of iterations (ADMM; Gauss-Newton for "mef")
#   n.time.avg                      average elapsed time per replicate, in seconds
#                                   ("cal_cv": CV + final fit; "cal_grid", "cal_bic": whole grid)
#   parallel                        replicates fitted in parallel, and number of workers
#   total elapsed time              wall-clock time of cGrOU_fit.R, in minutes
#
# `parallel` and `total elapsed time` are saved by cGrOU_fit.R since 2026-10-06: they are NA
# for the fits saved before. The total elapsed time is also NA for a fit that was resumed
# from a checkpoint (only the time of the last call would be known).
#
# The numbers are computed as in cGrOU_plot.R (same functions), on the replicates with a
# valid fit. Output, in `compare_out`:
#   <compare_name>.csv    one column per quantity, numbers not rounded
#   <compare_name>.md     the same table in Markdown, rounded (can be pasted in the notes)
#
# Plots against the sample size, one set for each fit with at least two sample sizes. They are
# saved in the results folder of the fit, in the subfolder "plots_comparative" (next to "plots"),
# and named like the plots of cGrOU_plot.R, <fit tag>_<plot>.pdf, the fit tag without "_nobs<n>":
#
#   results/GrOU/W<d>/Tsec<Tsec>/plots_comparative/D<1/freq>_rep<B>_<fit>_<plot>.pdf
#
# Selected penalty ("cal_cv" and "cal_bic" fits), x axis = n.obs.stima:
#   <fit tag>_sqrt_n_lambda_<mean|mode>.pdf                      y = sqrt(n) * lambda
#   <fit tag>_n_rho_lambda_<mean|mode>.pdf                       y = n^((1 + rho_adapt) / 2) * lambda
# with n = n.obs.stima, and lambda, rho_adapt = one value per fit: the mean over the
# replicates of the selected values, or the most selected value. `rate_stat` below says which
# of the two sets of plots is made (by default both). The scale of lambda is set by
# `lambda_scale`.
#
# Estimation error of theta, one figure for the network effect (theta1) and one for the
# momentum effect (theta2), the sample sizes side by side:
#   <fit tag>_violin_thetahat_error_<network|momentum>.pdf           thetahat - theta0,
#                                                                    violin + boxplot
#   <fit tag>_violin_thetahat_sqrt_n_error_<network|momentum>.pdf    sqrt(n) * (thetahat - theta0),
#                                                                    violin + boxplot
#   <fit tag>_density_thetahat_std_error_<network|momentum>.pdf      kernel density of
#                                          sqrt(n) * (thetahat - theta0) / sd, with the N(0, 1) density
# sd = standard deviation over the replicates of sqrt(n) * thetahat, for each fit and sample
# size.
#
# The numbers behind the plots are saved in `compare_out`, for ALL the fits of the table (not
# only the fits of the plots):
#   <compare_name>_lambda_rate_<mean|mode>.csv    selected lambda and rho_adapt
#   <compare_name>_theta_error.csv                bias and standard deviation of thetahat
#
# The fits shown in the plots are chosen with `plot_graphs` and `plot_pattern`.

library(here)

source(here::here("functions/GrOU_functions_reorganized.R"))  # leave_k_out_future_splits()
source(here::here("functions/GrOU_plots.R"))                   # support_recovery_rates()
source(here::here("functions/GVAR_functions.R"))               # mat_to_par()


# setting -----------------------------------------------------------------

## which fits
compare_paths   <- NULL
#   folders that contain the fits. NULL = every folder results/GrOU/<graph>/Tsec*
#   e.g. here::here("results", "GrOU", "nodes20_s88", "Tsec10000")
#        here::here("results", "GrOU", c("nodes20_s70", "nodes20_s88"), "Tsec10000")

compare_pattern <- NULL
#   regular expression: only the fits whose file name matches it are kept. NULL = all
#   e.g. "CALcv"                 cross-validation fits only
#        "nobs1000_"             one sample size
#        "CALcv.*_stepctrl$"     cross-validation fits with step control

compare_exclude <- NULL
#   regular expression: the fits whose file name matches it are dropped. NULL = none
#   e.g. "_MEF"                  no unpenalised fits

## which fits are shown in the plots (the table always contains all the fits)
plot_graphs  <- "nodes20_s70"
#   networks (names of the folders results/GrOU/<graph>); NULL = all
#   e.g. c("nodes20_s70", "nodes20_s88")
plot_pattern <- "^D10000_rep10_"
#   regular expression on the file name of the fit; NULL = all
#   e.g. "rep50_"            the fits with 50 replicates
#        "rep50_.*CALcv"     their cross-validation fits
#        "^D10000_rep10_"    Delta = 1 (sampling 1/10000), 10 replicates

## plots of the selected lambda against the sample size
rate_stat    <- c("mean", "mode")
#   value of lambda and of rho_adapt used in the plots, for each fit. One set of plots (and one
#   csv) is made for each value given here: "mean", "mode", or both.
#   "mean"  mean over the replicates of the selected values
#   "mode"  the value selected in most replicates (lambda and rho_adapt separately). If
#           several values are selected equally often, their mean is used, and the fits
#           concerned are listed in the console and in the columns *.n.tied of the csv.
lambda_scale <- "summed"
#   scale of lambda in the plots (the table always shows lambda as it was selected):
#   "summed"    penalty on the criterion SUMMED over the transitions (unnormalised).
#               A lambda selected with scale_by_n = TRUE is multiplied by the factor that
#               cal_mef_admm() applies to it:
#                 (n.obs.stima - 1)^2   criterion 0.5 ||G_n||^2 (every fit since 2026-11-30)
#                 (n.obs.stima - 1)     criterion S (least squares): fits ending in "_stepctrl",
#                                       made with step_control = TRUE before 2026-11-30
#   "averaged"  penalty on the AVERAGED criterion. A lambda selected with scale_by_n = FALSE
#               is divided by the same factor.
rate_log_axes <- TRUE
#   TRUE: log10 scale on both axes, so that a power of n is a straight line

## output
compare_out  <- here::here("results", "GrOU")
compare_name <- "fit_comparison"
#   folder and file name of the table and of the csv files
plots_folder <- "plots_comparative"
#   the plots of a fit are saved in this subfolder of the results folder of the fit
#   (results/GrOU/W<d>/Tsec<Tsec>/), next to "plots"

lambda_scale <- match.arg(lambda_scale, c("summed", "averaged"))
rate_stat    <- match.arg(rate_stat,    c("mean", "mode"), several.ok = TRUE)


# files -------------------------------------------------------------------

if (is.null(compare_paths))
  compare_paths <- Sys.glob(here::here("results", "GrOU", "*", "Tsec*"))

# a fit is "D<1/freq>_rep<B>_nobs<n>_<...>.rds"; the other .rds of a results folder (sampled
# series, fine-grid paths, sampling info, checkpoints) are never read
fit_files <- list.files(compare_paths, pattern = "^D[0-9]+_rep[0-9]+_nobs[0-9]+_.*\\.rds$",
                        full.names = TRUE)
fit_files <- fit_files[!grepl("_checkpoint\\.rds$", fit_files)]

fit_names <- sub("\\.rds$", "", basename(fit_files))
keep <- rep(TRUE, length(fit_files))
if (!is.null(compare_pattern)) keep <- keep & grepl(compare_pattern, fit_names)
if (!is.null(compare_exclude)) keep <- keep & !grepl(compare_exclude, fit_names)
fit_files <- fit_files[keep]

if (length(fit_files) == 0)
  stop("No fit found in: ", paste(compare_paths, collapse = ", "),
       if (!is.null(compare_pattern)) paste0(" (compare_pattern = \"", compare_pattern, "\")"))

cat(sprintf("\n %d fit(s) to compare \n", length(fit_files)))


# helpers -----------------------------------------------------------------

format_value <- function(x)
  # 0.0003162278 -> "3.2e-04", 0.003162278 -> "0.0032", 10 -> "10"
  vapply(x, function(v) {
    if (is.na(v)) return(NA_character_)
    if (v != 0 && abs(v) < 1e-3) format(signif(v, 2), scientific = TRUE)
    else format(signif(v, 2), scientific = FALSE, drop0trailing = TRUE)
  }, character(1))

selected_table <- function(x) {
  # table of the values selected across the replicates, in one string:
  # c(1e-4, 1e-4, 1e-3) -> "1e-04 (2); 0.001 (1)"
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  tab <- table(x)
  paste0(format_value(as.numeric(names(tab))), " (", as.integer(tab), ")", collapse = "; ")
}

selected_value <- function(x, stat) {
  # one value for the values selected across the replicates (*stat*: see `rate_stat`):
  #   value  : their mean, or the most selected one (mean of the tied values, if any)
  #   n.tied : "mode" only, number of values selected equally often (1 = no tie)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(c(value = NA_real_, n.tied = NA_real_))
  if (stat == "mean") return(c(value = mean(x), n.tied = NA_real_))
  values <- sort(unique(x))
  counts <- tabulate(match(x, values))
  top    <- values[counts == max(counts)]
  c(value = mean(top), n.tied = length(top))
}

or_na <- function(x, na = NA) if (is.null(x)) na else x

## model setting of a results folder (read once per folder)
settings_cache <- list()
load_setting <- function(path) {
  if (is.null(settings_cache[[path]])) {
    env <- new.env()
    load(file.path(path, "setting_info.RData"), envir = env)   # Q, theta0, d, ...
    settings_cache[[path]] <<- as.list(env)
  }
  settings_cache[[path]]
}


# one fit -----------------------------------------------------------------

compare_one_fit <- function(file) {

  fit_res <- readRDS(file)
  meta    <- fit_res$meta
  set     <- load_setting(dirname(file))
  d       <- set$d
  Q       <- set$Q
  theta0  <- set$theta0

  fit_tag <- sub("\\.rds$", "", basename(file))
  n       <- meta$n.obs.stima
  Bstima  <- meta$Bstima

  ## estimates as arrays [ . x Bstima x G ], G = number of fit configurations
  ## (G > 1 only for "cal_grid": one row of the table per (lambda, rho_adapt))
  kappahat_arr <- fit_res$kappahat
  if (length(dim(kappahat_arr)) == 2) dim(kappahat_arr) <- c(dim(kappahat_arr), 1)
  G <- dim(kappahat_arr)[3]
  niter_mat <- matrix(fit_res$niter, nrow = Bstima)             # Bstima x G

  ## cross-validation
  is_cv <- meta$fit_method == "cal_cv" &&
    length(meta$lambda_grid) * length(meta$rho_adapt_grid) > 1  # one pair only: CV is skipped
  if (is_cv) {
    min_train <- meta$cv_min_train
    k_step    <- meta$cv_k_step
    splits    <- fit_res$fits[[1]]$cv$splits                    # folds actually used
    if (is.null(splits))
      splits <- leave_k_out_future_splits(n, min_train, k_step, window = meta$cv_window)
    n_folds <- length(splits)
  } else {
    min_train <- k_step <- n_folds <- NA_integer_
  }

  ## lambda on the scale of the plots (see `lambda_scale`): factor applied to the selected
  ## lambda. Fits saved before these settings existed: read from the fit tag.
  scale_by_n   <- if (!is.null(meta$scale_by_n)) isTRUE(meta$scale_by_n) else grepl("_nscaled", fit_tag)
  ## "_stepctrl": step control on the least-squares criterion S (code before 2026-11-30), lambda
  ## scaled by n - 1; every other fit (incl. "_ctrlG", step control on 0.5 ||G_n||^2) by (n - 1)^2
  ls_criterion <- grepl("_stepctrl", fit_tag)
  n_factor     <- if (ls_criterion) n - 1 else (n - 1)^2          # as in cal_mef_admm()
  lambda_factor <- switch(lambda_scale,
                          summed   = if (scale_by_n) n_factor else 1,
                          averaged = if (scale_by_n) 1 else 1 / n_factor)

  ## computation (saved by cGrOU_fit.R since 2026-10-06)
  parallel <- or_na(meta$parallel)
  parallel_lab <- if (is.na(parallel)) NA_character_ else
    if (parallel) sprintf("yes (%d workers)", as.integer(or_na(meta$n_workers))) else "no"
  elapsed_min <- if (isTRUE(meta$resumed)) NA_real_ else or_na(meta$elapsed_total, NA_real_) / 60

  graph   <- basename(dirname(dirname(file)))
  fit_lab <- sub("^D[0-9]+_rep[0-9]+_nobs[0-9]+_", "", fit_tag)

  out <- lapply(seq_len(G), function(g) {

    kappahat <- matrix(kappahat_arr[, , g], ncol = Bstima)      # [ d^2 x B ]

    # replicates whose fit failed are stored as NA by cGrOU_fit.R
    ok <- colSums(is.na(kappahat)) == 0
    if (!any(ok)) {
      warning("no valid fit in ", fit_tag, " -- skipped")
      return(NULL)
    }
    kappahat <- kappahat[, ok, drop = FALSE]

    ## (network effect, momentum effect) of each replicate, as in grou_summary()
    thetahat <- vapply(seq_len(ncol(kappahat)), function(i) {
      par_i <- mat_to_par(matrix(kappahat[, i], ncol = d))
      c(par_i$theta1, par_i$theta2)
    }, numeric(2))                                              # [ 2 x B ]

    supp <- support_recovery_rates(c(Q), kappahat)

    ## selected (lambda, rho_adapt): table of the values; for the plots, their mean and the
    ## most selected value
    lambda_mean <- rho_mean <- NA_real_
    lambda_mode <- rho_mode <- c(value = NA_real_, n.tied = NA_real_)
    if (meta$fit_method %in% c("cal_cv", "cal_bic")) {
      lambda_lab  <- selected_table(fit_res$best_lambda[ok])
      rho_lab     <- selected_table(fit_res$best_rho_adapt[ok])
      lambda_mean <- selected_value(fit_res$best_lambda[ok], "mean")[["value"]] * lambda_factor
      rho_mean    <- selected_value(fit_res$best_rho_adapt[ok], "mean")[["value"]]
      lambda_mode <- selected_value(fit_res$best_lambda[ok], "mode")
      lambda_mode["value"] <- lambda_mode["value"] * lambda_factor
      rho_mode    <- selected_value(fit_res$best_rho_adapt[ok], "mode")
    } else if (meta$fit_method == "cal_grid") {
      lambda_lab <- format_value(fit_res$grid$lambda[g])
      rho_lab    <- format_value(fit_res$grid$rho_adapt[g])
    } else {
      lambda_lab <- rho_lab <- NA_character_
    }
    if (identical(meta$adapt_weights, "none")) {                          # plain lasso
      rho_lab  <- NA_character_
      rho_mean <- NA_real_
      rho_mode[] <- NA_real_
    }

    ## name of this fit in the plots: the same fit at several sample sizes is one line / panel.
    ## Fits that differ only in the number of replicates are kept apart.
    series <- paste0(fit_lab,
                     if (meta$fit_method == "cal_grid")
                       paste0(", lambda = ", lambda_lab, if (!is.na(rho_lab)) paste0(", rho_adapt = ", rho_lab)),
                     "  (", Bstima, " replicates)")

    ## folder and file name (without the name of the plot) of the plots of this fit
    plot_dir <- file.path(dirname(file), plots_folder)
    plot_tag <- paste0(sub("_nobs[0-9]+_", "_", fit_tag),
                       if (G > 1) paste0("_lam", format_dec_for_filename(fit_res$grid$lambda[g]),
                                         if (!is.na(rho_lab))
                                           paste0("_rho", format_dec_for_filename(fit_res$grid$rho_adapt[g]))))

    table_row <- data.frame(
      graph              = graph,
      Delta              = meta$sampled_interval,
      fit                = fit_lab,
      n.rep              = sum(ok),
      n.obs.stima        = n,
      min_train          = min_train,
      k.step             = k_step,
      n.folds            = n_folds,
      lambda             = lambda_lab,
      rho_adapt          = rho_lab,
      bias.theta1.scaled = sqrt(n) * mean(thetahat[1, ] - theta0[1]),
      bias.theta2.scaled = sqrt(n) * mean(thetahat[2, ] - theta0[2]),
      prop.true.zeroes   = supp$mean_prop_zero_included,
      prop.true.supp     = supp$mean_prop_support_included,
      n.iter.avg         = mean(niter_mat[ok, g]),
      n.time.avg.sec     = mean(fit_res$times),
      parallel           = parallel_lab,
      total.elapsed.min  = elapsed_min,
      lambda.sel.mean    = lambda_mean,             # from here on: for the plots and the order
      rho_adapt.sel.mean = rho_mean,                # of the rows only, not part of the table;
      lambda.sel.mode    = lambda_mode[["value"]],  # lambda on the scale `lambda_scale`
      rho_adapt.sel.mode = rho_mode[["value"]],
      lambda.n.tied      = lambda_mode[["n.tied"]],
      rho_adapt.n.tied   = rho_mode[["n.tied"]],
      n.rep.fitted       = Bstima,
      fit_file           = fit_tag,
      series             = series,
      plot_dir           = plot_dir,
      plot_tag           = plot_tag,
      stringsAsFactors = FALSE
    )

    ## estimation error of theta in each replicate, for the plots
    theta_rows <- data.frame(
      graph        = graph,
      Delta        = meta$sampled_interval,
      fit_file     = fit_tag,
      series       = series,
      plot_dir     = plot_dir,
      plot_tag     = plot_tag,
      n.obs.stima  = n,
      replicate    = which(ok),
      theta1.error = thetahat[1, ] - theta0[1],     # network effect
      theta2.error = thetahat[2, ] - theta0[2],     # momentum effect
      stringsAsFactors = FALSE
    )

    list(table = table_row, theta = theta_rows)
  })

  list(table = do.call(rbind, lapply(out, `[[`, "table")),
       theta = do.call(rbind, lapply(out, `[[`, "theta")))
}


# comparison table ----------------------------------------------------------

fit_list <- lapply(fit_files, function(f) {
  cat(" ", sub("\\.rds$", "", basename(f)), "\n")
  compare_one_fit(f)
})
compare_tab <- do.call(rbind, lapply(fit_list, `[[`, "table"))
theta_tab   <- do.call(rbind, lapply(fit_list, `[[`, "theta"))   # one row per replicate

compare_tab <- compare_tab[order(compare_tab$graph, compare_tab$Delta, compare_tab$fit,
                                 compare_tab$n.rep.fitted, compare_tab$n.obs.stima), ]
rownames(compare_tab) <- NULL

# fits shown in the plots at the end (TRUE / FALSE for each row)
in_plots <- function(tab) {
  keep <- rep(TRUE, nrow(tab))
  if (!is.null(plot_graphs))  keep <- keep & tab$graph %in% plot_graphs
  if (!is.null(plot_pattern)) keep <- keep & grepl(plot_pattern, tab$fit_file)
  keep
}
if (!any(in_plots(compare_tab)))
  warning("No fit matches plot_graphs / plot_pattern: no plot is made.")

# the single values of the selected (lambda, rho_adapt) are used by the plots, and are not
# part of the table
rate_cols <- c("lambda.sel.mean", "rho_adapt.sel.mean", "lambda.sel.mode", "rho_adapt.sel.mode",
               "lambda.n.tied", "rho_adapt.n.tied")
plot_cols <- c("n.rep.fitted", "fit_file", "series", "plot_dir", "plot_tag")
compare_tab$in.plots <- in_plots(compare_tab)
theta_tab$in.plots   <- in_plots(theta_tab)
rate_all  <- compare_tab[!is.na(compare_tab$lambda.sel.mean),
                         c("graph", "Delta", "fit", "n.rep", "n.obs.stima", rate_cols,
                           "series", "plot_dir", "plot_tag", "in.plots")]
compare_tab[c(rate_cols, plot_cols, "in.plots")] <- NULL

cat("\n\n ---------------- comparison across fits ----------------\n")
print(compare_tab, digits = 3, row.names = FALSE)


# save --------------------------------------------------------------------

dir.create(compare_out, recursive = TRUE, showWarnings = FALSE)

## csv
csv_file <- file.path(compare_out, paste0(compare_name, ".csv"))
write.csv(compare_tab, csv_file, row.names = FALSE)

## markdown
md_tab <- compare_tab
num3 <- function(x)
  # 3 significant digits; no decimals from 100 on (2762.7 -> "2763", 62.81 -> "62.8")
  ifelse(is.na(x), "",
         ifelse(abs(x) >= 100, sprintf("%.0f", x),
                sub("\\.$", "", formatC(signif(x, 3), format = "fg", flag = "#", digits = 3))))
for (nm in c("bias.theta1.scaled", "bias.theta2.scaled", "n.time.avg.sec", "total.elapsed.min"))
  md_tab[[nm]] <- num3(compare_tab[[nm]])
for (nm in c("prop.true.zeroes", "prop.true.supp"))
  md_tab[[nm]] <- ifelse(is.na(compare_tab[[nm]]), "", sprintf("%.3f", compare_tab[[nm]]))
md_tab$n.iter.avg <- ifelse(is.na(compare_tab$n.iter.avg), "", sprintf("%.1f", compare_tab$n.iter.avg))
for (nm in c("lambda", "rho_adapt"))
  md_tab[[nm]] <- gsub("; ", "<br>", md_tab[[nm]])              # one selected value per line
md_tab[] <- lapply(md_tab, function(x) ifelse(is.na(x), "", as.character(x)))

md_header <- c("graph", "Delta", "fit", "n.rep",
               "n.obs.stima", "min_train", "k step", "n folds", "lambda", "rho_adapt",
               "bias theta1<br>(scaled)", "bias theta2<br>(scaled)",
               "prop.true.zeroes", "prop.true.supp", "n.iter.avg", "n.time.avg<br>(sec)",
               "parallel", "total elapsed time<br>(min)")
md_row <- function(x) paste0("| ", paste(x, collapse = " | "), " |")

md_file <- file.path(compare_out, paste0(compare_name, ".md"))
writeLines(c(md_row(md_header),
             md_row(rep("---", length(md_header))),
             apply(md_tab, 1, md_row)),
           md_file)

cat("\n Comparison saved in: ", csv_file, "\n                      ", md_file, "\n")


# plots: one set per fit ------------------------------------------------------
# The plots compare the sample sizes of ONE fit: they are made for each fit with at least two
# sample sizes and saved in <results folder of the fit>/<plots_folder>/<fit tag>_<plot>.pdf

plot_key <- function(tab) paste(tab$plot_dir, tab$plot_tag, sep = "/")

fits_to_plot <- function(tab) {
  # the fits of *tab* with at least two sample sizes, as a list of their rows
  by_fit <- split(tab, plot_key(tab))
  few_n  <- vapply(by_fit, function(x) length(unique(x$n.obs.stima)) < 2, logical(1))
  for (x in by_fit[few_n])
    cat("\n One sample size only, no plot:  ", x$graph[1], ", Delta = ", x$Delta[1], ", ", x$series[1],
        "\n", sep = "")
  by_fit[!few_n]
}

plot_dirs <- character(0)      # folders where plots were saved, listed at the end


# selected lambda against the sample size -------------------------------------
# "cal_cv" and "cal_bic" fits. With n = n.obs.stima and lambda, rho_adapt the mean or the most
# selected of the values selected across the replicates (lambda on the scale `lambda_scale`):
#   plot 1 :  sqrt(n) * lambda
#   plot 2 :  n^((1 + rho_adapt) / 2) * lambda      (not defined for the plain lasso)
# The two plots are made for each value of `rate_stat`.

if (nrow(rate_all) == 0) {

  cat("\n No fit with a selected lambda (\"cal_cv\", \"cal_bic\"): no plot of lambda. \n")

} else {

  for (stat in rate_stat) {      # one set of plots for each value of `rate_stat`

    rate_tab <- rate_all[, c("graph", "Delta", "fit", "n.rep", "n.obs.stima")]
    rate_tab$lambda.sel       <- rate_all[[paste0("lambda.sel.", stat)]]
    rate_tab$rho_adapt.sel    <- rate_all[[paste0("rho_adapt.sel.", stat)]]
    rate_tab$lambda.n.tied    <- rate_all$lambda.n.tied
    rate_tab$rho_adapt.n.tied <- rate_all$rho_adapt.n.tied
    rate_tab$series           <- rate_all$series
    rate_tab$plot_dir         <- rate_all$plot_dir
    rate_tab$plot_tag         <- rate_all$plot_tag
    rate_tab$in.plots         <- rate_all$in.plots

    n_ <- rate_tab$n.obs.stima
    rate_tab$sqrt.n.lambda <- sqrt(n_) * rate_tab$lambda.sel
    rate_tab$n.rho.lambda  <- n_^((1 + rate_tab$rho_adapt.sel) / 2) * rate_tab$lambda.sel
    rate_tab$stat          <- stat
    rate_tab$lambda.scale  <- lambda_scale
    if (stat == "mean") rate_tab$lambda.n.tied <- rate_tab$rho_adapt.n.tied <- NULL
    rownames(rate_tab) <- NULL

    stat_label <- switch(stat,
                         mean = "mean over the replicates of the selected values",
                         mode = "value selected in most replicates")
    tie_note   <- if (stat == "mode") "a tie: mean of the tied values" else NULL

    not_in_csv <- c("series", "plot_dir", "plot_tag", "in.plots")
    cat("\n\n ---------------- selected lambda against n.obs.stima ----------------\n",
        "lambda, rho_adapt:", stat_label, if (!is.null(tie_note)) paste0("(", tie_note, ")"),
        "\n lambda on the", lambda_scale, "scale;  fits of the plots \n\n")
    print(rate_tab[rate_tab$in.plots, !names(rate_tab) %in% c("stat", "lambda.scale", not_in_csv)],
          digits = 4, row.names = FALSE)

    ## "mode": fits of the plots where the most selected value is not unique
    if (stat == "mode") {
      for (i in which(rate_tab$in.plots & (rate_tab$lambda.n.tied > 1 | rate_tab$rho_adapt.n.tied > 1)))
        cat(sprintf("\n TIE  %s, Delta = %s, n.obs.stima = %d, %s: %s \n",
                    rate_tab$graph[i], rate_tab$Delta[i], rate_tab$n.obs.stima[i], rate_tab$fit[i],
                    paste(c(if (rate_tab$lambda.n.tied[i] > 1)
                              sprintf("%d values of lambda", rate_tab$lambda.n.tied[i]),
                            if (isTRUE(rate_tab$rho_adapt.n.tied[i] > 1))
                              sprintf("%d values of rho_adapt", rate_tab$rho_adapt.n.tied[i])),
                          collapse = " and ")),
            "      selected equally often: their mean is used \n")
    }

    ## the numbers of the plots, for all the fits of the table in one file
    rate_file <- file.path(compare_out, paste0(compare_name, "_lambda_rate_", stat, ".csv"))
    write.csv(rate_tab[, !names(rate_tab) %in% not_in_csv], rate_file, row.names = FALSE)

    plot_lambda_rate <- function(tab, y, ylab, title) {
      # the value of *y* across n.obs.stima for one fit
      tab <- tab[!is.na(tab[[y]]), ]
      tab$panel <- paste0(tab$graph, ",  Delta = ", tab$Delta)

      p <- ggplot(tab, aes(x = n.obs.stima, y = .data[[y]], colour = series, group = series)) +
        geom_line(linewidth = 0.8) +
        geom_point(size = 3) +
        scale_colour_manual(values = setNames("#2a78d6", tab$series[1]))

      n_breaks <- sort(unique(tab$n.obs.stima))
      p <- p + if (rate_log_axes) scale_x_log10(breaks = n_breaks) else scale_x_continuous(breaks = n_breaks)
      if (rate_log_axes) p <- p + scale_y_log10(breaks = scales::breaks_log(n = 8))

      p +
        facet_wrap(~ panel) +
        labs(title = title,
             subtitle = paste0("lambda, rho_adapt: ", stat_label, "\n",
                               if (!is.null(tie_note)) paste0(tie_note, ";  "),
                               "lambda on the ", lambda_scale, " scale"),
             x = "n.obs.stima", y = ylab, colour = "fit") +
        theme_bw(base_size = 14) +
        theme(legend.position = "bottom", legend.direction = "vertical",
              axis.title.y = element_text(size = 20),     # readable exponent in plot 2
              panel.grid.minor = element_blank())
    }

    # axis labels: a bar for the mean, a tilde for the most selected value
    ylab_sqrt_n <- if (stat == "mean") expression(sqrt(n) %.% bar(lambda)) else
                                       expression(sqrt(n) %.% tilde(lambda))
    ylab_n_rho  <- if (stat == "mean") expression(n^{(1 + bar(rho)) / 2} %.% bar(lambda)) else
                                       expression(n^{(1 + tilde(rho)) / 2} %.% tilde(lambda))

    for (tab_fit in fits_to_plot(rate_tab[rate_tab$in.plots, ])) {

      plot_dir  <- tab_fit$plot_dir[1]
      plot_tag  <- tab_fit$plot_tag[1]
      plot_dirs <- union(plot_dirs, plot_dir)
      dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

      ## plot 1: sqrt(n) * lambda ------------------------------------------------
      obj_sqrt_n_lambda <- plot_lambda_rate(tab_fit, "sqrt.n.lambda",
                                            ylab  = ylab_sqrt_n,
                                            title = "sqrt(n) * lambda against n.obs.stima")
      # print(obj_sqrt_n_lambda)
      ggsave(file.path(plot_dir, paste0(plot_tag, "_sqrt_n_lambda_", stat, ".pdf")),
             plot = obj_sqrt_n_lambda, width = 8, height = 5.8)

      ## plot 2: n^((1 + rho_adapt) / 2) * lambda ----------------------------------
      if (all(is.na(tab_fit$n.rho.lambda))) next      # plain lasso: no rho_adapt
      obj_n_rho_lambda <- plot_lambda_rate(tab_fit, "n.rho.lambda",
                                           ylab  = ylab_n_rho,
                                           title = "n^((1 + rho_adapt) / 2) * lambda against n.obs.stima")
      # print(obj_n_rho_lambda)
      ggsave(file.path(plot_dir, paste0(plot_tag, "_n_rho_lambda_", stat, ".pdf")),
             plot = obj_n_rho_lambda, width = 8, height = 5.8)
    }

    cat("\n Selected lambda of all the fits: ", rate_file, "\n")
  }
}


# estimation error of theta against the sample size ----------------------------
# One figure for the network effect (theta1) and one for the momentum effect (theta2), the
# sample sizes side by side on the same scale:
#   plot 3 :  thetahat - theta0                        violin + boxplot
#   plot 4 :  sqrt(n) * (thetahat - theta0)            violin + boxplot
#   plot 5 :  sqrt(n) * (thetahat - theta0) / sd       kernel density, with the N(0, 1) density
# n = n.obs.stima. sd = standard deviation over the replicates of sqrt(n) * thetahat, for each
# fit and sample size; sqrt(n) cancels, so plot 5 shows (thetahat - theta0) / sd(thetahat).
# The error is centred on the TRUE value, not on the mean of the estimates: a bias shifts the
# density away from zero.

{

  ## one row per replicate and parameter
  id_cols    <- c("graph", "Delta", "series", "plot_dir", "plot_tag", "in.plots", "n.obs.stima",
                  "replicate")
  theta_long <- rbind(
    data.frame(theta_tab[, id_cols], parameter = "network",  error = theta_tab$theta1.error,
               stringsAsFactors = FALSE),
    data.frame(theta_tab[, id_cols], parameter = "momentum", error = theta_tab$theta2.error,
               stringsAsFactors = FALSE))
  theta_long$sqrt.n.error <- sqrt(theta_long$n.obs.stima) * theta_long$error

  ## standardised error: one sd per fit, sample size and parameter
  cell <- interaction(plot_key(theta_long), theta_long$n.obs.stima, theta_long$parameter, drop = TRUE)
  theta_long$z <- theta_long$sqrt.n.error / ave(theta_long$sqrt.n.error, cell, FUN = sd)

  ## bias and standard deviation behind the plots, for all the fits of the table in one file
  theta_summary <- do.call(rbind, lapply(split(theta_long, cell, drop = TRUE), function(x)
    data.frame(graph = x$graph[1], Delta = x$Delta[1], fit = x$series[1],
               parameter   = x$parameter[1],
               n.obs.stima = x$n.obs.stima[1],
               n.rep       = nrow(x),
               bias        = mean(x$error),            # mean(thetahat) - theta0
               sd          = sd(x$error),              # sd(thetahat)
               sqrt.n.bias = mean(x$sqrt.n.error),
               sqrt.n.sd   = sd(x$sqrt.n.error),       # the sd of plot 5
               bias.over.sd = mean(x$error) / sd(x$error),   # mean of the density of plot 5
               in.plots     = x$in.plots[1],
               stringsAsFactors = FALSE)))
  theta_summary <- theta_summary[order(theta_summary$graph, theta_summary$Delta, theta_summary$fit,
                                       theta_summary$parameter == "momentum",
                                       theta_summary$n.obs.stima), ]
  rownames(theta_summary) <- NULL

  cat("\n\n ---------------- estimation error of theta against n.obs.stima ----------------\n",
      "fits of the plots \n\n")
  print(theta_summary[theta_summary$in.plots, names(theta_summary) != "in.plots"], digits = 3,
        row.names = FALSE)

  theta_file <- file.path(compare_out, paste0(compare_name, "_theta_error.csv"))
  write.csv(theta_summary[, names(theta_summary) != "in.plots"], theta_file, row.names = FALSE)

  ## Style of box_gammahat() (functions/GrOU_plots.R): theme_bw(), boxes "cadetblue4" with
  ## "cadetblue3" fill (alpha 0.2), true value as a "deeppink4" square, mean over the replicates
  ## as a "darkgoldenrod3" circle, legend "Legend", subtitle "Delta = ...     n.rep = ...".

  theta_subtitle <- function(tab) {
    # description of the fit under the title, as in box_gammahat()
    n_rep <- table(tab$n)
    paste0(tab$graph[1], strrep(" ", 5),
           "Delta = ", tab$Delta[1], "s", strrep(" ", 5),
           "n.rep = ", paste(unique(as.integer(n_rep[n_rep > 0])), collapse = ", "), "\n",
           sub("  \\([0-9]+ replicates\\)$", "", tab$series[1]))
  }

  plot_theta_violin <- function(tab, y, ylab, title) {
    # violin and boxplot of the error for each sample size, on one scale. The true value of
    # the error is 0 for every sample size.
    true_df <- data.frame(n = factor(levels(tab$n), levels = levels(tab$n)))
    ggplot(tab, aes(x = n, y = .data[[y]])) +
      geom_violin(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2, linewidth = 0.5,
                  scale = "width", width = 0.85) +
      geom_boxplot(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2, linewidth = 0.5,
                   outlier.size = 3, width = 0.25) +
      geom_point(data = true_df, aes(x = n, y = 0, fill = "True"), shape = 22, size = 5) +
      stat_summary(aes(fill = "Mean"), fun = mean, geom = "point", shape = 21, size = 4,
                   alpha = 0.7) +
      ggtitle(title, sub = theta_subtitle(tab)) +
      labs(x = "n.obs", y = ylab) +
      scale_fill_manual(values = c("True" = "deeppink4", "Mean" = "darkgoldenrod3"),
                        name = "Legend") +
      theme_bw()
  }

  plot_theta_density <- function(tab, xlab, title) {
    # kernel density of the standardised error for each sample size, and the N(0, 1) density

    # a sample size where all the estimates are equal has sd = 0: no standardised error
    no_sd <- setdiff(levels(tab$n), as.character(unique(tab$n[is.finite(tab$z)])))
    if (length(no_sd) > 0)
      cat("\n sd = 0, no density at n.obs = ", paste(no_sd, collapse = ", "), ":  ", title, ",  ",
          tab$graph[1], ", ", tab$series[1], "\n", sep = "")
    tab <- tab[is.finite(tab$z), ]

    # Gaussian kernel, default bandwidth of density() (bw.nrd0), one density per sample size,
    # computed on its own range (3 bandwidths beyond the smallest and largest value)
    dens <- do.call(rbind, lapply(split(tab, tab$n, drop = TRUE), function(x) {
      if (nrow(x) < 2) return(NULL)
      d <- density(x$z)
      data.frame(n = x$n[1], z = d$x, density = d$y)
    }))

    # the sample sizes: shades of cadet blue, light (small n) to dark (large n);
    # N(0, 1), the reference, in the colour of the true value
    n_levels  <- levels(tab$n)
    n_colours <- setNames(grDevices::colorRampPalette(c("#6FB6BE", "cadetblue4", "#243F42"))(length(n_levels)),
                          n_levels)

    x_rng <- range(c(dens$z, -3.5, 3.5))
    ggplot(dens, aes(x = z, y = density)) +
      geom_area(aes(group = n), position = "identity", fill = "cadetblue3", alpha = 0.2) +
      geom_line(aes(color = n), linewidth = 0.8) +
      stat_function(aes(linetype = "N(0, 1)"), fun = dnorm, xlim = x_rng, n = 401,
                    color = "deeppink4", linewidth = 0.8, inherit.aes = FALSE) +
      ggtitle(title, sub = theta_subtitle(tab)) +
      labs(x = xlab, y = "density") +
      scale_color_manual(values = n_colours, name = "n.obs") +
      scale_linetype_manual(values = c("N(0, 1)" = "dashed"), name = "Legend") +
      guides(color = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
      theme_bw()
  }

  for (tab_fit in fits_to_plot(theta_long[theta_long$in.plots, ])) {

    plot_dir  <- tab_fit$plot_dir[1]
    plot_tag  <- tab_fit$plot_tag[1]
    plot_dirs <- union(plot_dirs, plot_dir)
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

    ## the sample sizes of this fit, ordered
    tab_fit$n <- factor(tab_fit$n.obs.stima, levels = sort(unique(tab_fit$n.obs.stima)))

    for (par in c("network", "momentum")) {

      j       <- if (par == "network") 1 else 2          # theta1 = network, theta2 = momentum
      par_lab <- if (par == "network") "Network effect" else "Momentum effect"
      tab_par <- tab_fit[tab_fit$parameter == par, ]

      ## plot 3: thetahat - theta0 -----------------------------------------------
      obj_error <- plot_theta_violin(tab_par, "error",
                                     ylab  = bquote(hat(theta)[.(j)] - theta[.(j)]),
                                     title = paste0(par_lab, ": estimate - true value"))
      # print(obj_error)
      ggsave(file.path(plot_dir, paste0(plot_tag, "_violin_thetahat_error_", par, ".pdf")),
             plot = obj_error, width = 9, height = 6)

      ## plot 4: sqrt(n) * (thetahat - theta0) ---------------------------------------
      obj_sqrt_n_error <- plot_theta_violin(tab_par, "sqrt.n.error",
                                            ylab  = bquote(sqrt(n) %.% (hat(theta)[.(j)] - theta[.(j)])),
                                            title = paste0(par_lab, ": sqrt(n) * (estimate - true value)"))
      # print(obj_sqrt_n_error)
      ggsave(file.path(plot_dir, paste0(plot_tag, "_violin_thetahat_sqrt_n_error_", par, ".pdf")),
             plot = obj_sqrt_n_error, width = 9, height = 6)

      ## plot 5: density of sqrt(n) * (thetahat - theta0) / sd -------------------------
      obj_density <- plot_theta_density(tab_par,
                                        xlab  = bquote(sqrt(n) %.% (hat(theta)[.(j)] - theta[.(j)]) / sd),
                                        title = paste0(par_lab, ": sqrt(n) * (estimate - true value) / sd"))
      # print(obj_density)
      ggsave(file.path(plot_dir, paste0(plot_tag, "_density_thetahat_std_error_", par, ".pdf")),
             plot = obj_density, width = 9, height = 6)
    }
  }

  cat("\n Bias and sd of all the fits: ", theta_file, "\n")
}

if (length(plot_dirs) > 0)
  cat("\n Plots saved in:\n", paste0("   ", plot_dirs, "\n"))
