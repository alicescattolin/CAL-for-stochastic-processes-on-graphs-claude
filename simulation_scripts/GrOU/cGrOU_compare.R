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
# Plots of the selected penalty against the sample size ("cal_cv" and "cal_bic" fits), one
# line per fit, x axis = n.obs.stima:
#   plots/<compare_name>_sqrt_n_lambda_<rate_stat>.pdf     y = sqrt(n) * lambda
#   plots/<compare_name>_n_rho_lambda_<rate_stat>.pdf      y = n^((1 + rho_adapt) / 2) * lambda
#   <compare_name>_lambda_rate_<rate_stat>.csv             the plotted numbers
# with n = n.obs.stima, and lambda, rho_adapt = one value per fit: the mean over the
# replicates of the selected values, or the most selected value (`rate_stat` below). The scale
# of lambda is set by `lambda_scale`, the networks shown by `rate_graphs`.

library(here)

source(here::here("functions/GrOU_functions_reorganized.R"))  # leave_k_out_future_splits()
source(here::here("functions/GrOU_plots.R"))                   # support_recovery_rates()
source(here::here("functions/GVAR_functions.R"))               # mat_to_par()


# setting -----------------------------------------------------------------

## which fits
compare_paths   <- NULL
#   folders that contain the fits. NULL = every folder results/GrOU/W*/Tsec*
#   e.g. here::here("results", "GrOU", "W20_sparse", "Tsec10000")
#        here::here("results", "GrOU", c("W20", "W20_sparse"), "Tsec10000")

compare_pattern <- NULL
#   regular expression: only the fits whose file name matches it are kept. NULL = all
#   e.g. "CALcv"                 cross-validation fits only
#        "nobs1000_"             one sample size
#        "CALcv.*_stepctrl$"     cross-validation fits with step control

compare_exclude <- NULL
#   regular expression: the fits whose file name matches it are dropped. NULL = none
#   e.g. "_MEF"                  no unpenalised fits

## plots of the selected lambda against the sample size
rate_stat    <- "mode"
#   value of lambda and of rho_adapt used in the plots, for each fit:
#   "mean"  mean over the replicates of the selected values
#   "mode"  the value selected in most replicates (lambda and rho_adapt separately). If
#           several values are selected equally often, their mean is used, and the fits
#           concerned are listed in the console and in the columns *.n.tied of the csv.
lambda_scale <- "summed"
#   scale of lambda in the plots (the table always shows lambda as it was selected):
#   "summed"    penalty on the criterion SUMMED over the transitions (unnormalised).
#               A lambda selected with scale_by_n = TRUE is multiplied by the factor that
#               cal_mef_admm() applies to it:
#                 (n.obs.stima - 1)     step_control = TRUE   criterion S (least squares)
#                 (n.obs.stima - 1)^2   step_control = FALSE  criterion 0.5 ||G_n||^2
#   "averaged"  penalty on the AVERAGED criterion. A lambda selected with scale_by_n = FALSE
#               is divided by the same factor.
rate_log_axes <- TRUE
#   TRUE: log10 scale on both axes, so that a power of n is a straight line
rate_graphs  <- "W20_sparse"
#   networks shown in the plots (names of the folders results/GrOU/<graph>); NULL = all the
#   networks of the table. The table is not affected.
#   e.g. c("W20", "W20_sparse")

## output
compare_out  <- here::here("results", "GrOU")
compare_name <- "fit_comparison"

lambda_scale <- match.arg(lambda_scale, c("summed", "averaged"))
rate_stat    <- match.arg(rate_stat,    c("mean", "mode"))


# files -------------------------------------------------------------------

if (is.null(compare_paths))
  compare_paths <- Sys.glob(here::here("results", "GrOU", "W*", "Tsec*"))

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
  # one value for the values selected across the replicates (see `rate_stat`):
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
  step_control <- if (!is.null(meta$step_control)) isTRUE(meta$step_control) else grepl("_stepctrl", fit_tag)
  n_factor     <- if (step_control) n - 1 else (n - 1)^2          # as in cal_mef_admm()
  lambda_factor <- switch(lambda_scale,
                          summed   = if (scale_by_n) n_factor else 1,
                          averaged = if (scale_by_n) 1 else 1 / n_factor)

  ## computation (saved by cGrOU_fit.R since 2026-10-06)
  parallel <- or_na(meta$parallel)
  parallel_lab <- if (is.na(parallel)) NA_character_ else
    if (parallel) sprintf("yes (%d workers)", as.integer(or_na(meta$n_workers))) else "no"
  elapsed_min <- if (isTRUE(meta$resumed)) NA_real_ else or_na(meta$elapsed_total, NA_real_) / 60

  rows <- lapply(seq_len(G), function(g) {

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

    ## selected (lambda, rho_adapt): table of the values, and one value for the plots
    lambda_sel <- rho_sel <- c(value = NA_real_, n.tied = NA_real_)
    if (meta$fit_method %in% c("cal_cv", "cal_bic")) {
      lambda_lab  <- selected_table(fit_res$best_lambda[ok])
      rho_lab     <- selected_table(fit_res$best_rho_adapt[ok])
      lambda_sel  <- selected_value(fit_res$best_lambda[ok], rate_stat)
      lambda_sel["value"] <- lambda_sel["value"] * lambda_factor
      rho_sel     <- selected_value(fit_res$best_rho_adapt[ok], rate_stat)
    } else if (meta$fit_method == "cal_grid") {
      lambda_lab <- format_value(fit_res$grid$lambda[g])
      rho_lab    <- format_value(fit_res$grid$rho_adapt[g])
    } else {
      lambda_lab <- rho_lab <- NA_character_
    }
    if (identical(meta$adapt_weights, "none")) {                          # plain lasso
      rho_lab  <- NA_character_
      rho_sel[] <- NA_real_
    }

    data.frame(
      graph              = basename(dirname(dirname(file))),
      Delta              = meta$sampled_interval,
      fit                = sub("^D[0-9]+_rep[0-9]+_nobs[0-9]+_", "", fit_tag),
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
      lambda.sel         = lambda_sel[["value"]],   # these four: for the plots only;
      rho_adapt.sel      = rho_sel[["value"]],      # lambda on the scale `lambda_scale`
      lambda.n.tied      = lambda_sel[["n.tied"]],
      rho_adapt.n.tied   = rho_sel[["n.tied"]],
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}


# comparison table ----------------------------------------------------------

compare_tab <- do.call(rbind, lapply(fit_files, function(f) {
  cat(" ", sub("\\.rds$", "", basename(f)), "\n")
  compare_one_fit(f)
}))

compare_tab <- compare_tab[order(compare_tab$graph, compare_tab$Delta, compare_tab$fit,
                                 compare_tab$n.obs.stima), ]
rownames(compare_tab) <- NULL

# the single values of the selected (lambda, rho_adapt) are used by the plots at the end, and
# are not part of the table
rate_cols <- c("lambda.sel", "rho_adapt.sel", "lambda.n.tied", "rho_adapt.n.tied")
rate_tab  <- compare_tab[!is.na(compare_tab$lambda.sel),
                         c("graph", "Delta", "fit", "n.rep", "n.obs.stima", rate_cols)]
compare_tab[rate_cols] <- NULL

if (!is.null(rate_graphs)) {
  if (length(setdiff(rate_graphs, compare_tab$graph)) > 0)
    warning("rate_graphs: no fit for ", paste(setdiff(rate_graphs, compare_tab$graph), collapse = ", "))
  rate_tab <- rate_tab[rate_tab$graph %in% rate_graphs, ]
}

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


# selected lambda against the sample size -------------------------------------
# "cal_cv" and "cal_bic" fits. With n = n.obs.stima and lambda, rho_adapt the mean or the most
# selected of the values selected across the replicates (`rate_stat`; lambda on the scale
# `lambda_scale`):
#   plot 1 :  sqrt(n) * lambda
#   plot 2 :  n^((1 + rho_adapt) / 2) * lambda      (not defined for the plain lasso)

if (nrow(rate_tab) == 0) {

  cat("\n No fit with a selected lambda (\"cal_cv\", \"cal_bic\")",
      if (!is.null(rate_graphs)) paste0(" in ", paste(rate_graphs, collapse = ", ")), ": no plot. \n", sep = "")

} else {

  n_ <- rate_tab$n.obs.stima
  rate_tab$sqrt.n.lambda <- sqrt(n_) * rate_tab$lambda.sel
  rate_tab$n.rho.lambda  <- n_^((1 + rate_tab$rho_adapt.sel) / 2) * rate_tab$lambda.sel
  rate_tab$stat          <- rate_stat
  rate_tab$lambda.scale  <- lambda_scale
  if (rate_stat == "mean") rate_tab$lambda.n.tied <- rate_tab$rho_adapt.n.tied <- NULL
  rownames(rate_tab) <- NULL

  stat_label <- switch(rate_stat,
                       mean = "mean over the replicates of the selected values",
                       mode = "value selected in most replicates")
  tie_note   <- if (rate_stat == "mode") "a tie: mean of the tied values" else NULL

  cat("\n\n ---------------- selected lambda against n.obs.stima ----------------\n",
      "lambda, rho_adapt:", stat_label, if (!is.null(tie_note)) paste0("(", tie_note, ")"),
      "\n lambda on the", lambda_scale, "scale \n\n")
  print(rate_tab[, !names(rate_tab) %in% c("stat", "lambda.scale")], digits = 4, row.names = FALSE)

  ## "mode": fits where the most selected value is not unique
  if (rate_stat == "mode") {
    for (i in which(rate_tab$lambda.n.tied > 1 | rate_tab$rho_adapt.n.tied > 1))
      cat(sprintf("\n TIE  %s, Delta = %s, n.obs.stima = %d, %s: %s \n",
                  rate_tab$graph[i], rate_tab$Delta[i], rate_tab$n.obs.stima[i], rate_tab$fit[i],
                  paste(c(if (rate_tab$lambda.n.tied[i] > 1)
                            sprintf("%d values of lambda", rate_tab$lambda.n.tied[i]),
                          if (isTRUE(rate_tab$rho_adapt.n.tied[i] > 1))
                            sprintf("%d values of rho_adapt", rate_tab$rho_adapt.n.tied[i])),
                        collapse = " and ")),
          "      selected equally often: their mean is used \n")
  }

  rate_file <- file.path(compare_out, paste0(compare_name, "_lambda_rate_", rate_stat, ".csv"))
  write.csv(rate_tab, rate_file, row.names = FALSE)

  plot_lambda_rate <- function(tab, y, ylab, title) {
    # one line per fit across n.obs.stima, one panel per (network, Delta)
    tab <- tab[!is.na(tab[[y]]), ]
    tab$panel  <- paste0(tab$graph, ",  Delta = ", tab$Delta)
    tab$series <- interaction(tab$panel, tab$fit, drop = TRUE)
    fits <- sort(unique(tab$fit))

    # a fit with one sample size only is a single point: no line to draw
    tab_lines <- tab[ave(seq_along(tab$series), tab$series, FUN = length) > 1, ]

    p <- ggplot(tab, aes(x = n.obs.stima, y = .data[[y]], colour = fit, group = series)) +
      geom_line(data = tab_lines, linewidth = 0.8)

    if (length(fits) <= 8) {
      # one colour AND one point shape per fit, in a fixed order
      p <- p + geom_point(aes(shape = fit), size = 3) +
        scale_colour_manual(values = setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
                                                "#008300", "#4a3aa7", "#e34948")[seq_along(fits)], fits)) +
        scale_shape_manual(values = setNames(c(16, 17, 15, 18, 8, 4, 3, 1)[seq_along(fits)], fits))
    } else {
      p <- p + geom_point(size = 3)      # too many fits for the palette: default colours
    }

    n_breaks <- sort(unique(tab$n.obs.stima))
    p <- p + if (rate_log_axes) scale_x_log10(breaks = n_breaks) else scale_x_continuous(breaks = n_breaks)
    if (rate_log_axes) p <- p + scale_y_log10(breaks = scales::breaks_log(n = 8))

    p +
      facet_wrap(~ panel, scales = "free_y", nrow = 1) +
      labs(title = title,
           subtitle = paste0("lambda, rho_adapt: ", stat_label, "\n",
                             if (!is.null(tie_note)) paste0(tie_note, ";  "),
                             "lambda on the ", lambda_scale, " scale"),
           x = "n.obs.stima", y = ylab, colour = "fit", shape = "fit") +
      theme_bw(base_size = 14) +
      theme(legend.position = "bottom", legend.direction = "vertical",
            axis.title.y = element_text(size = 20),     # readable exponent in plot 2
            panel.grid.minor = element_blank())
  }

  compare_plots <- file.path(compare_out, "plots")
  dir.create(compare_plots, recursive = TRUE, showWarnings = FALSE)
  n_panels <- nrow(unique(rate_tab[, c("graph", "Delta")]))
  n_fits   <- length(unique(rate_tab$fit))
  plot_w   <- max(8, 4.5 * n_panels)
  plot_h   <- 5.5 + 0.3 * n_fits                    # room for the legend below the panels

  # axis labels: a bar for the mean, a tilde for the most selected value
  ylab_sqrt_n <- if (rate_stat == "mean") expression(sqrt(n) %.% bar(lambda)) else
                                          expression(sqrt(n) %.% tilde(lambda))
  ylab_n_rho  <- if (rate_stat == "mean") expression(n^{(1 + bar(rho)) / 2} %.% bar(lambda)) else
                                          expression(n^{(1 + tilde(rho)) / 2} %.% tilde(lambda))

  ## plot 1: sqrt(n) * lambda --------------------------------------------------
  obj_sqrt_n_lambda <- plot_lambda_rate(rate_tab, "sqrt.n.lambda",
                                        ylab  = ylab_sqrt_n,
                                        title = "sqrt(n) * lambda against n.obs.stima")
  # print(obj_sqrt_n_lambda)
  ggsave(file.path(compare_plots, paste0(compare_name, "_sqrt_n_lambda_", rate_stat, ".pdf")),
         plot = obj_sqrt_n_lambda, width = plot_w, height = plot_h)

  ## plot 2: n^((1 + rho_adapt) / 2) * lambda ------------------------------------
  if (all(is.na(rate_tab$n.rho.lambda))) {
    cat("\n No fit with a selected rho_adapt: plot 2 skipped. \n")
  } else {
    obj_n_rho_lambda <- plot_lambda_rate(rate_tab, "n.rho.lambda",
                                         ylab  = ylab_n_rho,
                                         title = "n^((1 + rho_adapt) / 2) * lambda against n.obs.stima")
    # print(obj_n_rho_lambda)
    ggsave(file.path(compare_plots, paste0(compare_name, "_n_rho_lambda_", rate_stat, ".pdf")),
           plot = obj_n_rho_lambda, width = plot_w, height = plot_h)
  }

  cat("\n Plots saved in: ", compare_plots, "\n Plotted numbers: ", rate_file, "\n")
}
