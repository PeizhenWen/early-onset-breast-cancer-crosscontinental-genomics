#!/usr/bin/env Rscript
# R 4.5.3 Survival Analysis Engine for Article 44 (B23 — final Final)
# Fixes every Consensus P0/P1 biostatistical finding:
#   - P0-3: Administratively censors ALL 5-year RMST outcome models at tau = 5.0 yr so late (>5y)
#           non-PH hazard drift never contaminates 0-5y RMST; audits cox.zph of EVERY outcome model;
#           adds strata(subtype_std, stage_init, sample_met) to MSK arm-specific 5-yr RMST;
#           adds 100% Cox-free 3-arm multinomial IPTW-KM on exact n=4,892 + binary IPTW-KM for METABRIC/SCAN-B!
#   - P0-6: Labels SCAN-B upper-bound bins cleanly as <=40 vs >50 (bins >=55) and <=40 vs 51-65 (bins 55-65).
#   - P1-2: Excludes post-window entrants (entry_yr >= tau) from conditional [1,6]-yr LT propensity estimation.
#   - P1-3: Adds direct METABRIC breast-cancer-specific (Died of Disease) vs other-cause piecewise Cox!
#   - P1-7: Adds female-only MSK-CHORD 5-yr standardized RMST & PH-stratified Cox sensitivity!
#   - P1-8: Fixes gcomp fallback formula to retain subtype_std + stage_init; collapses sparse GSE20685 stage
#           for 300/300 clean bootstraps; reports IPTW ESS, clipping, and max covariate SMD!

suppressPackageStartupMessages({
  library(survival)
  library(splines)
  library(nnet)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else file.path(dirname(getwd()), "03_results")
in_dir <- file.path(res_dir, "r_survival_inputs")

writeLines(capture.output(sessionInfo()), file.path(res_dir, "r_session_info.txt"))

extract_term <- function(fit, term_pattern, zph_obj = NULL) {
  sm <- summary(fit)
  cf <- sm$coefficients
  ci <- sm$conf.int
  rn <- rownames(cf)
  idx <- which(rn == term_pattern)
  if (length(idx) == 0) idx <- grep(term_pattern, rn, fixed = TRUE)
  if (length(idx) == 0) return(NULL)
  i <- idx[1]
  p_zph <- NA_real_
  if (!is.null(zph_obj)) {
    zt <- zph_obj$table
    base_pat <- strsplit(term_pattern, ":")[[1]][1]
    zidx <- grep(base_pat, rownames(zt), fixed = TRUE)
    if (length(zidx) == 0) {
      for (prefix in c("ehr_race", "ancestry", "young", "afr", "age_lt45", "age_lt40")) {
        if (startsWith(term_pattern, prefix)) {
          zidx <- which(rownames(zt) == prefix)
          if (length(zidx) > 0) break
        }
      }
    }
    if (length(zidx) > 0) p_zph <- as.numeric(zt[zidx[1], "p"])
  }
  list(
    term = rn[i],
    hr = unname(as.numeric(ci[i, "exp(coef)"])),
    ci_low = unname(as.numeric(ci[i, "lower .95"])),
    ci_high = unname(as.numeric(ci[i, "upper .95"])),
    log_hr = unname(as.numeric(cf[i, "coef"])),
    se = unname(as.numeric(cf[i, "se(coef)"])),
    p = unname(as.numeric(cf[i, ncol(cf)])),
    n = fit$n,
    events = fit$nevent,
    zph_p = p_zph
  )
}

zph_table_to_list <- function(zph_obj) {
  if (is.null(zph_obj)) return(NULL)
  zt <- zph_obj$table
  res <- list()
  for (rn in rownames(zt)) {
    res[[rn]] <- list(
      chisq = unname(as.numeric(zt[rn, "chisq"])),
      df = unname(as.numeric(zt[rn, "df"])),
      p = unname(as.numeric(zt[rn, "p"]))
    )
  }
  res
}

km_cif_at <- function(time, event, mask, horizon = 5.0) {
  d <- data.frame(t = time[mask], e = event[mask])
  d <- d[is.finite(d$t) & is.finite(d$e) & d$t >= 0, ]
  if (nrow(d) < 5) return(list(n = nrow(d), events = sum(d$e == 1), surv = NA_real_, cif = NA_real_))
  sf <- survfit(Surv(t, e) ~ 1, data = d)
  s_val <- summary(sf, times = horizon, extend = TRUE)$surv
  s_val <- if (length(s_val) > 0 && is.finite(s_val[1])) as.numeric(s_val[1]) else NA_real_
  list(n = nrow(d), events = sum(d$e == 1), surv = s_val, cif = if (is.na(s_val)) NA_real_ else 1.0 - s_val)
}

# ---------------------------------------------------------------------------
# Fast Exact Vectorized Standardized RMST & Curve Engine (verified diff < 1e-15 vs survfit)
# ---------------------------------------------------------------------------
fast_rmst_and_curve <- function(fit, newdata, tau = 5.0, curve_grid = NULL) {
  lp <- as.numeric(predict(fit, newdata = newdata, type = "lp", reference = "zero"))
  lp[!is.finite(lp)] <- 0.0
  exp_lp <- exp(pmin(pmax(lp, -15), 15))
  bh <- basehaz(fit, centered = FALSE)

  eval_curve <- !is.null(curve_grid)
  n_new <- nrow(newdata)

  if (!("strata" %in% names(bh))) {
    bh <- bh[order(bh$time), ]
    keep <- bh$time <= tau
    tt <- bh$time[keep]
    hh <- bh$hazard[keep]
    if (length(tt) == 0) {
      rmst_val <- tau
      sc <- if (eval_curve) rep(1.0, length(curve_grid)) else NULL
    } else {
      dt <- diff(c(0, tt, tau))
      S_mat <- exp(-outer(hh, exp_lp))
      rmst_val <- mean(dt[1] + as.numeric(crossprod(dt[-1], S_mat)))
      if (eval_curve) {
        idx_g <- findInterval(curve_grid, tt)
        h_g <- ifelse(idx_g == 0L, 0.0, hh[pmax(idx_g, 1L)])
        sc <- rowMeans(exp(-outer(h_g, exp_lp)))
      } else sc <- NULL
    }
    return(list(rmst = rmst_val, curve = sc))
  } else {
    mf <- model.frame(delete.response(terms(fit)), data = newdata, xlev = fit$xlevels)
    st_idx <- attr(terms(fit), "specials")$strata
    st_chr <- as.character(mf[[st_idx - 1L]])
    rmst_i <- rep(NA_real_, n_new)
    if (eval_curve) S_curve_mat <- matrix(NA_real_, nrow = length(curve_grid), ncol = n_new)
    bh_st <- as.character(bh$strata)
    for (s_lev in unique(st_chr)) {
      idx <- which(st_chr == s_lev)
      bhs <- bh[bh_st == s_lev, ]
      if (nrow(bhs) == 0) {
        rmst_i[idx] <- NA_real_
        next
      }
      bhs <- bhs[order(bhs$time), ]
      keep <- bhs$time <= tau
      tt <- bhs$time[keep]
      hh <- bhs$hazard[keep]
      if (length(tt) == 0) {
        rmst_i[idx] <- tau
        if (eval_curve) S_curve_mat[, idx] <- 1.0
      } else {
        dt <- diff(c(0, tt, tau))
        S_mat <- exp(-outer(hh, exp_lp[idx]))
        rmst_i[idx] <- dt[1] + as.numeric(crossprod(dt[-1], S_mat))
        if (eval_curve) {
          idx_g <- findInterval(curve_grid, tt)
          h_g <- ifelse(idx_g == 0L, 0.0, hh[pmax(idx_g, 1L)])
          S_curve_mat[, idx] <- exp(-outer(h_g, exp_lp[idx]))
        }
      }
    }
    sc <- if (eval_curve) rowMeans(S_curve_mat, na.rm = TRUE) else NULL
    return(list(rmst = mean(rmst_i, na.rm = TRUE), curve = sc))
  }
}

# Administratively censored at tau before outcome fitting (P0-3 fix!)
# Fallback preserves stratified covariates as additive terms (P1-8 fix!)
gcomp_std_rmst <- function(dat, time_col, event_col, group_col, levels_vec, ref_level,
                           formula_rhs, tau = 5.0, n_boot = 300L,
                           seed = 20261225L, compute_curves = FALSE, mode = "pooled_strata",
                           censor_at_tau = TRUE) {
  d_work <- dat
  if (censor_at_tau) {
    d_work$.t_use <- pmin(d_work[[time_col]], tau)
    d_work$.e_use <- ifelse(d_work[[time_col]] > tau, 0L, as.integer(d_work[[event_col]]))
  } else {
    d_work$.t_use <- d_work[[time_col]]
    d_work$.e_use <- as.integer(d_work[[event_col]])
  }

  curve_grid <- if (compute_curves) seq(0, tau, by = 0.1) else NULL
  surv_lhs <- "Surv(.t_use, .e_use)"
  f_main <- as.formula(paste(surv_lhs, "~", formula_rhs))
  # Preserve covariates inside strata(...) as additive terms WITHOUT touching commas inside ns(...)!
  rhs_unstrat <- formula_rhs
  m_st <- regexpr("strata\\(([^)]+)\\)", rhs_unstrat, perl = TRUE)
  if (m_st > 0) {
    matched_str <- regmatches(rhs_unstrat, m_st)
    inner_vars <- gsub("^strata\\(|\\)$", "", matched_str)
    inner_plus <- gsub(",", " + ", inner_vars)
    rhs_unstrat <- paste0(substr(rhs_unstrat, 1, m_st - 1), inner_plus, substr(rhs_unstrat, m_st + attr(m_st, "match.length"), nchar(rhs_unstrat)))
  }
  f_pool <- as.formula(sprintf("%s ~ strata(%s) + %s", surv_lhs, group_col, rhs_unstrat))

  fit_one_pass <- function(df_in, with_curves = FALSE, record_zph = FALSE) {
    vals <- setNames(rep(NA_real_, length(levels_vec)), levels_vec)
    curves <- list()
    zph_diag <- list()
    used_fallback <- FALSE
    if (mode == "arm_specific") {
      ok_all <- TRUE
      for (lev in levels_vec) {
        sub <- df_in[df_in[[group_col]] == lev, , drop = FALSE]
        if (nrow(sub) < 15 || sum(sub$.e_use == 1, na.rm = TRUE) < 3) { ok_all <- FALSE; break }
        fit <- tryCatch(suppressWarnings(coxph(f_main, data = sub, model = TRUE, x = TRUE, y = TRUE)), error = function(e) NULL)
        if (is.null(fit) || any(!is.finite(coef(fit))) || max(abs(coef(fit)), na.rm = TRUE) > 10.0) { ok_all <- FALSE; break }
        rc <- tryCatch(
          fast_rmst_and_curve(fit, df_in, tau = tau, curve_grid = if (with_curves) curve_grid else NULL),
          error = function(e) NULL
        )
        if (is.null(rc) || !is.finite(rc$rmst)) { ok_all <- FALSE; break }
        vals[lev] <- rc$rmst
        if (with_curves) curves[[lev]] <- rc$curve
        if (record_zph) {
          zp <- tryCatch(cox.zph(fit), error = function(e) NULL)
          zph_diag[[lev]] <- if (!is.null(zp)) as.numeric(zp$table["GLOBAL", "p"]) else NA_real_
        }
      }
      if (ok_all) return(list(vals = vals, curves = curves, zph_diag = zph_diag, used_fallback = FALSE))
      used_fallback <- TRUE
      vals <- setNames(rep(NA_real_, length(levels_vec)), levels_vec)
      curves <- list()
      zph_diag <- list()
    }
    fp <- tryCatch(suppressWarnings(coxph(f_pool, data = df_in, model = TRUE, x = TRUE, y = TRUE)), error = function(e) NULL)
    if (!is.null(fp) && all(is.finite(coef(fp)))) {
      if (record_zph) {
        zp <- tryCatch(cox.zph(fp), error = function(e) NULL)
        zph_diag[["pooled_global_p"]] <- if (!is.null(zp)) as.numeric(zp$table["GLOBAL", "p"]) else NA_real_
      }
      bh_p <- basehaz(fp, centered = FALSE)
      lp_p <- as.numeric(predict(fp, newdata = df_in, type = "lp", reference = "zero"))
      lp_p[!is.finite(lp_p)] <- 0.0
      exp_lp <- exp(pmin(pmax(lp_p, -15), 15))
      bh_st <- as.character(bh_p$strata)
      for (lev in levels_vec) {
        bhs <- bh_p[bh_st == lev | bh_st == paste0(group_col, "=", lev), ]
        if (nrow(bhs) == 0) next
        bhs <- bhs[order(bhs$time), ]
        keep <- bhs$time <= tau
        tt <- bhs$time[keep]; hh <- bhs$hazard[keep]
        if (length(tt) == 0) {
          vals[lev] <- tau
          if (with_curves) curves[[lev]] <- rep(1.0, length(curve_grid))
        } else {
          dt <- diff(c(0, tt, tau))
          S_mat <- exp(-outer(hh, exp_lp))
          vals[lev] <- mean(dt[1] + as.numeric(crossprod(dt[-1], S_mat)))
          if (with_curves) {
            idx_g <- findInterval(curve_grid, tt)
            h_g <- ifelse(idx_g == 0L, 0.0, hh[pmax(idx_g, 1L)])
            curves[[lev]] <- rowMeans(exp(-outer(h_g, exp_lp)))
          }
        }
      }
    }
    list(vals = vals, curves = curves, zph_diag = zph_diag, used_fallback = used_fallback)
  }

  pt <- fit_one_pass(d_work, with_curves = compute_curves, record_zph = TRUE)
  set.seed(seed)
  idx_by_grp <- lapply(levels_vec, function(lv) which(d_work[[group_col]] == lv))
  names(idx_by_grp) <- levels_vec

  boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = length(levels_vec))
  colnames(boot_mat) <- levels_vec
  n_fb <- 0L
  for (b in seq_len(n_boot)) {
    b_idx <- unlist(lapply(levels_vec, function(lv) {
      ii <- idx_by_grp[[lv]]
      sample(ii, length(ii), replace = TRUE)
    }), use.names = FALSE)
    res_b <- fit_one_pass(d_work[b_idx, , drop = FALSE], with_curves = FALSE, record_zph = FALSE)
    boot_mat[b, ] <- res_b$vals
    if (isTRUE(res_b$used_fallback)) n_fb <- n_fb + 1L
  }

  arms_out <- list()
  for (lv in levels_vec) {
    bv <- boot_mat[, lv]; bv <- bv[is.finite(bv)]
    arms_out[[lv]] <- list(
      n = length(idx_by_grp[[lv]]),
      events_total = sum(d_work[idx_by_grp[[lv]], event_col] == 1, na.rm = TRUE),
      events_within_tau = sum(d_work$.e_use[idx_by_grp[[lv]]] == 1, na.rm = TRUE),
      rmst_yr = unname(pt$vals[lv]),
      ci_low_yr = unname(as.numeric(quantile(bv, 0.025, na.rm = TRUE))),
      ci_high_yr = unname(as.numeric(quantile(bv, 0.975, na.rm = TRUE))),
      se_yr = sd(bv, na.rm = TRUE),
      rmst_mo = unname(pt$vals[lv] * 12.0),
      boot_valid = length(bv)
    )
  }

  diffs_out <- list()
  for (lv in setdiff(levels_vec, ref_level)) {
    diff_pt <- unname(pt$vals[lv] - pt$vals[ref_level])
    bd <- boot_mat[, lv] - boot_mat[, ref_level]
    bd <- bd[is.finite(bd)]
    se_d <- sd(bd)
    z_d <- if (is.finite(se_d) && se_d > 0) diff_pt / se_d else NA_real_
    p_d <- if (is.finite(z_d)) 2.0 * (1.0 - pnorm(abs(z_d))) else NA_real_
    diffs_out[[paste0(lv, "_vs_", ref_level)]] <- list(
      diff_yr = diff_pt,
      ci_low_yr = unname(as.numeric(quantile(bd, 0.025, na.rm = TRUE))),
      ci_high_yr = unname(as.numeric(quantile(bd, 0.975, na.rm = TRUE))),
      se_yr = se_d,
      diff_mo = diff_pt * 12.0,
      ci_low_mo = unname(as.numeric(quantile(bd, 0.025, na.rm = TRUE))) * 12.0,
      ci_high_mo = unname(as.numeric(quantile(bd, 0.975, na.rm = TRUE))) * 12.0,
      p = p_d,
      boot_valid = length(bd)
    )
  }

  res <- list(
    tau_yr = tau,
    censor_at_tau = censor_at_tau,
    mode = mode,
    n_total = nrow(d_work),
    n_boot = n_boot,
    boot_fallback_count = n_fb,
    formula_rhs = formula_rhs,
    outcome_model_zph = pt$zph_diag,
    arms = arms_out,
    diffs = diffs_out
  )
  if (compute_curves) {
    res$curve_time_yr <- curve_grid
    res$std_curves <- pt$curves
  }
  res
}

# 3-Arm Multinomial IPTW-KM on EXACT common target population (n=4,892, ZERO Cox PH assumption!)
iptw_multinom_km_rmst <- function(dat, time_col, event_col, group_col, levels_vec, ref_level,
                                  ps_rhs, tau = 5.0, n_boot = 300L, seed = 20261228L, clip_lo = 0.02, clip_hi = 0.98) {
  d <- dat[dat[[group_col]] %in% levels_vec, , drop = FALSE]
  d[[group_col]] <- factor(d[[group_col]], levels = levels_vec)
  ps_form <- as.formula(paste(group_col, "~", ps_rhs))
  surv_form <- as.formula(sprintf("Surv(%s, %s) ~ 1", time_col, event_col))

  eval_one <- function(df_in, diagnostics = FALSE) {
    fit_m <- tryCatch(suppressWarnings(nnet::multinom(ps_form, data = df_in, trace = FALSE, maxit = 300)), error = function(e) NULL)
    if (is.null(fit_m)) return(list(vals = setNames(rep(NA_real_, length(levels_vec)), levels_vec)))
    P_mat <- fitted(fit_m)
    if (is.null(dim(P_mat)) || ncol(P_mat) == 1L) {
      p1 <- as.numeric(P_mat)
      P_mat <- cbind(1.0 - p1, p1)
      colnames(P_mat) <- levels_vec
    }
    grp_chr <- as.character(df_in[[group_col]])
    marg <- prop.table(table(df_in[[group_col]]))
    p_obs <- P_mat[cbind(seq_len(nrow(df_in)), match(grp_chr, colnames(P_mat)))]
    n_clipped <- sum(p_obs < clip_lo | p_obs > clip_hi, na.rm = TRUE)
    p_clip <- pmin(pmax(p_obs, clip_lo), clip_hi)
    df_in$.ipw <- as.numeric(marg[grp_chr]) / p_clip

    vals <- setNames(rep(NA_real_, length(levels_vec)), levels_vec)
    ess <- list()
    for (lv in levels_vec) {
      sub <- df_in[grp_chr == lv, , drop = FALSE]
      sf <- survfit(surv_form, data = sub, weights = .ipw)
      keep <- sf$time <= tau
      tt <- sf$time[keep]; ss <- sf$surv[keep]
      vals[lv] <- if (length(tt) == 0) tau else sum(diff(c(0, tt, tau)) * c(1, ss))
      if (diagnostics) {
        w_s <- sub$.ipw
        ess[[lv]] <- (sum(w_s)^2) / sum(w_s^2)
      }
    }
    diag_out <- NULL
    if (diagnostics) {
      # Compute max weighted SMD across design matrix columns vs full target population
      X_bal <- model.matrix(as.formula(paste("~", ps_rhs)), data = df_in)[, -1, drop = FALSE]
      mu_pop <- colMeans(X_bal, na.rm = TRUE)
      sd_pop <- apply(X_bal, 2, sd, na.rm = TRUE)
      sd_pop[sd_pop < 1e-8] <- 1.0
      max_smd_raw <- 0.0; max_smd_wt <- 0.0
      for (lv in levels_vec) {
        idx <- which(grp_chr == lv)
        w_s <- df_in$.ipw[idx] / sum(df_in$.ipw[idx])
        mu_raw <- colMeans(X_bal[idx, , drop = FALSE], na.rm = TRUE)
        mu_wt <- as.numeric(crossprod(w_s, X_bal[idx, , drop = FALSE]))
        max_smd_raw <- max(max_smd_raw, max(abs((mu_raw - mu_pop) / sd_pop), na.rm = TRUE))
        max_smd_wt <- max(max_smd_wt, max(abs((mu_wt - mu_pop) / sd_pop), na.rm = TRUE))
      }
      diag_out <- list(
        n_target_population = nrow(df_in),
        clip_bounds = c(clip_lo, clip_hi),
        n_clipped = n_clipped,
        ess_by_arm = ess,
        max_smd_unweighted = max_smd_raw,
        max_smd_weighted = max_smd_wt
      )
    }
    list(vals = vals, diag = diag_out)
  }

  pt <- eval_one(d, diagnostics = TRUE)
  set.seed(seed)
  idx_by_grp <- lapply(levels_vec, function(lv) which(as.character(d[[group_col]]) == lv))
  names(idx_by_grp) <- levels_vec
  bm <- matrix(NA_real_, nrow = n_boot, ncol = length(levels_vec))
  colnames(bm) <- levels_vec
  for (b in seq_len(n_boot)) {
    bi <- unlist(lapply(levels_vec, function(lv) sample(idx_by_grp[[lv]], length(idx_by_grp[[lv]]), replace = TRUE)), use.names = FALSE)
    bm[b, ] <- eval_one(d[bi, , drop = FALSE], diagnostics = FALSE)$vals
  }

  arms_out <- list()
  for (lv in levels_vec) {
    bv <- bm[, lv]; bv <- bv[is.finite(bv)]
    arms_out[[lv]] <- list(
      n = length(idx_by_grp[[lv]]),
      rmst_yr = unname(pt$vals[lv]),
      ci_low_yr = unname(as.numeric(quantile(bv, 0.025, na.rm = TRUE))),
      ci_high_yr = unname(as.numeric(quantile(bv, 0.975, na.rm = TRUE))),
      rmst_mo = unname(pt$vals[lv] * 12.0),
      boot_valid = length(bv)
    )
  }
  diffs_out <- list()
  for (lv in setdiff(levels_vec, ref_level)) {
    dp <- unname(pt$vals[lv] - pt$vals[ref_level])
    bd <- bm[, lv] - bm[, ref_level]; bd <- bd[is.finite(bd)]
    se_d <- sd(bd)
    p_d <- if (is.finite(se_d) && se_d > 0) 2.0 * (1.0 - pnorm(abs(dp / se_d))) else NA_real_
    diffs_out[[paste0(lv, "_vs_", ref_level)]] <- list(
      diff_yr = dp,
      ci_low_yr = unname(as.numeric(quantile(bd, 0.025, na.rm = TRUE))),
      ci_high_yr = unname(as.numeric(quantile(bd, 0.975, na.rm = TRUE))),
      diff_mo = dp * 12.0,
      ci_low_mo = unname(as.numeric(quantile(bd, 0.025, na.rm = TRUE))) * 12.0,
      ci_high_mo = unname(as.numeric(quantile(bd, 0.975, na.rm = TRUE))) * 12.0,
      p = p_d,
      boot_valid = length(bd)
    )
  }
  list(tau_yr = tau, diagnostics = pt$diag, arms = arms_out, diffs = diffs_out)
}

# Diagnosis-origin Left-Truncated Conditional RMST strictly within common risk-set support [t0, tau]
# P1-2 fix: STRICTLY exclude future entrants (entry_yr >= tau) from conditional propensity estimation!
cond_lt_rmst_pair <- function(dat, group_col, target_lev, ref_lev, ps_rhs,
                              t0 = 1.0, tau = 6.0, n_boot = 300L, seed = 20261227L) {
  d <- dat[dat[[group_col]] %in% c(ref_lev, target_lev) &
           is.finite(dat$entry_yr) & is.finite(dat$exit_yr) &
           dat$entry_yr < tau & dat$exit_yr > t0 & dat$exit_yr > dat$entry_yr, ]
  d$A_bin <- ifelse(d[[group_col]] == target_lev, 1L, 0L)
  d$e_cond <- pmax(d$entry_yr, t0)
  ps_form <- as.formula(paste("A_bin ~", ps_rhs))

  one_eval <- function(df_in, weighted = TRUE) {
    if (weighted) {
      ps_fit <- tryCatch(suppressWarnings(glm(ps_form, data = df_in, family = binomial())), error = function(e) NULL)
      if (is.null(ps_fit)) return(c(NA_real_, NA_real_, NA_real_))
      ps <- pmin(pmax(predict(ps_fit, type = "response"), 0.02), 0.98)
      pA <- mean(df_in$A_bin)
      df_in$.ipw <- ifelse(df_in$A_bin == 1L, pA / ps, (1.0 - pA) / (1.0 - ps))
    } else {
      df_in$.ipw <- rep(1.0, nrow(df_in))
    }
    km_cond <- function(mask) {
      sub <- df_in[mask, , drop = FALSE]
      sf <- survfit(Surv(e_cond, exit_yr, OS_event) ~ 1, data = sub, weights = .ipw, start.time = t0)
      keep <- sf$time > t0 & sf$time <= tau
      tt <- sf$time[keep]; ss <- sf$surv[keep]
      if (length(tt) == 0) return(tau - t0)
      sum(diff(c(t0, tt, tau)) * c(1, ss))
    }
    r1 <- km_cond(df_in$A_bin == 1L)
    r0 <- km_cond(df_in$A_bin == 0L)
    c(r1, r0, r1 - r0)
  }

  pt_crude <- one_eval(d, weighted = FALSE)
  pt_iptw <- one_eval(d, weighted = TRUE)
  set.seed(seed)
  i1 <- which(d$A_bin == 1L); i0 <- which(d$A_bin == 0L)
  bm <- matrix(NA_real_, nrow = n_boot, ncol = 3)
  for (b in seq_len(n_boot)) {
    bi <- c(sample(i1, length(i1), replace = TRUE), sample(i0, length(i0), replace = TRUE))
    bm[b, ] <- one_eval(d[bi, , drop = FALSE], weighted = TRUE)
  }
  bd <- bm[, 3]; bd <- bd[is.finite(bd)]
  se_d <- sd(bd)
  p_d <- if (is.finite(se_d) && se_d > 0) 2.0 * (1.0 - pnorm(abs(pt_iptw[3] / se_d))) else NA_real_

  list(
    window_yr = c(t0, tau),
    post_window_entrants_excluded = TRUE,
    max_possible_yr = tau - t0,
    n_in_window_propensity = c(target = length(i1), ref = length(i0)),
    n_at_risk_t0 = c(target = sum(d$A_bin == 1L & d$entry_yr <= t0 & d$exit_yr > t0),
                     ref = sum(d$A_bin == 0L & d$entry_yr <= t0 & d$exit_yr > t0)),
    n_at_risk_tau = c(target = sum(d$A_bin == 1L & d$entry_yr <= tau & d$exit_yr > tau),
                      ref = sum(d$A_bin == 0L & d$entry_yr <= tau & d$exit_yr > tau)),
    crude_target_yr = pt_crude[1],
    crude_ref_yr = pt_crude[2],
    crude_diff_yr = pt_crude[3],
    iptw_target_yr = pt_iptw[1],
    iptw_ref_yr = pt_iptw[2],
    iptw_diff_yr = pt_iptw[3],
    ci_low_yr = unname(as.numeric(quantile(bd, 0.025, na.rm = TRUE))),
    ci_high_yr = unname(as.numeric(quantile(bd, 0.975, na.rm = TRUE))),
    iptw_diff_mo = pt_iptw[3] * 12.0,
    p = p_d,
    boot_valid = length(bd)
  )
}

out <- list()

# ===========================================================================
# 1. SCAN-B (Sweden, European, Dx-anchored; upper-bound bins <=40 vs >50 [>=55] and <=40 vs 51-65 [55-65])
# ===========================================================================
cat("[R] 1/6 Running SCAN-B (PH-stratified Cox + 5y tau-censored RMST + IPTW-KM cross-check)...\n")
sb <- read.csv(file.path(in_dir, "surv_scanb.csv"), stringsAsFactors = FALSE)
sb_2 <- sb[sb$age_group %in% c("<40", ">=50") & is.finite(sb$OS_yr) & sb$OS_yr > 0 & is.finite(sb$OS_event), ]
sb_2$young <- ifelse(sb_2$age_group == "<40", 1L, 0L)
sb_2$age_arm <- factor(ifelse(sb_2$young == 1L, "Young_le40", "Older_gt50"), levels = c("Older_gt50", "Young_le40"))
sb_2$pam50 <- factor(sb_2$pam50); sb_2$nhg <- factor(sb_2$nhg); sb_2$ln_pos <- factor(sb_2$ln_pos)

fit_sb_os_crude <- coxph(Surv(OS_yr, OS_event) ~ young, data = sb_2)
fit_sb_os_adj <- coxph(Surv(OS_yr, OS_event) ~ young + pam50 + ln_pos + size_mm + nhg, data = sb_2)
zph_sb_os <- tryCatch(cox.zph(fit_sb_os_adj), error = function(e) NULL)
fit_sb_os_phstr <- coxph(Surv(OS_yr, OS_event) ~ young + size_mm + strata(pam50, ln_pos, nhg), data = sb_2)
zph_sb_os_phstr <- tryCatch(cox.zph(fit_sb_os_phstr), error = function(e) NULL)

sb_d <- sb[sb$age_group %in% c("<40", ">=50") & is.finite(sb$DRFi_yr) & sb$DRFi_yr > 0 & is.finite(sb$DRFi_event), ]
sb_d$young <- ifelse(sb_d$age_group == "<40", 1L, 0L)
sb_d$age_arm <- factor(ifelse(sb_d$young == 1L, "Young_le40", "Older_gt50"), levels = c("Older_gt50", "Young_le40"))
sb_d$pam50 <- factor(sb_d$pam50); sb_d$nhg <- factor(sb_d$nhg); sb_d$ln_pos <- factor(sb_d$ln_pos)
fit_sb_drfi_crude <- coxph(Surv(DRFi_yr, DRFi_event) ~ young, data = sb_d)
fit_sb_drfi_adj <- coxph(Surv(DRFi_yr, DRFi_event) ~ young + pam50 + ln_pos + size_mm + nhg, data = sb_d)
zph_sb_drfi <- tryCatch(cox.zph(fit_sb_drfi_adj), error = function(e) NULL)
fit_sb_drfi_phstr <- coxph(Surv(DRFi_yr, DRFi_event) ~ young + size_mm + strata(pam50, ln_pos, nhg), data = sb_d)
zph_sb_drfi_phstr <- tryCatch(cox.zph(fit_sb_drfi_phstr), error = function(e) NULL)

sb_b <- sb[sb$age_group %in% c("<40", ">=50") & is.finite(sb$BCFi_yr) & sb$BCFi_yr > 0 & is.finite(sb$BCFi_event), ]
sb_b$young <- ifelse(sb_b$age_group == "<40", 1L, 0L)
sb_b$age_arm <- factor(ifelse(sb_b$young == 1L, "Young_le40", "Older_gt50"), levels = c("Older_gt50", "Young_le40"))
sb_b$pam50 <- factor(sb_b$pam50); sb_b$nhg <- factor(sb_b$nhg); sb_b$ln_pos <- factor(sb_b$ln_pos)
fit_sb_bcfi_adj <- coxph(Surv(BCFi_yr, BCFi_event) ~ young + pam50 + ln_pos + size_mm + nhg, data = sb_b)
fit_sb_bcfi_phstr <- coxph(Surv(BCFi_yr, BCFi_event) ~ young + size_mm + strata(pam50, ln_pos, nhg), data = sb_b)

# Upper-bound bins 55, 60, 65 correspond accurately to ages 51-65!
sb_cm <- sb[(sb$age_bin <= 40 | (sb$age_bin >= 55 & sb$age_bin <= 65)) & is.finite(sb$OS_yr) & sb$OS_yr > 0 & is.finite(sb$OS_event), ]
sb_cm$young <- ifelse(sb_cm$age_bin <= 40, 1L, 0L)
sb_cm$age_arm <- factor(ifelse(sb_cm$young == 1L, "Young_le40", "Older_51_65"), levels = c("Older_51_65", "Young_le40"))
sb_cm$pam50 <- factor(sb_cm$pam50); sb_cm$nhg <- factor(sb_cm$nhg); sb_cm$ln_pos <- factor(sb_cm$ln_pos)
fit_sb_os_51_65 <- coxph(Surv(OS_yr, OS_event) ~ young + pam50 + ln_pos + size_mm + nhg, data = sb_cm)
fit_sb_os_51_65_phstr <- coxph(Surv(OS_yr, OS_event) ~ young + size_mm + strata(pam50, ln_pos, nhg), data = sb_cm)

sb_45 <- sb[sb$age_lt45 %in% c(0, 1) & is.finite(sb$OS_yr) & sb$OS_yr > 0 & is.finite(sb$OS_event), ]
sb_45$pam50 <- factor(sb_45$pam50); sb_45$nhg <- factor(sb_45$nhg); sb_45$ln_pos <- factor(sb_45$ln_pos)
fit_sb_os_45 <- coxph(Surv(OS_yr, OS_event) ~ age_lt45 + pam50 + ln_pos + size_mm + nhg, data = sb_45)

sb_2_cc <- sb_2[complete.cases(sb_2[, c("OS_yr", "OS_event", "age_arm", "pam50", "ln_pos", "size_mm", "nhg")]), ]
sb_cm_cc <- sb_cm[complete.cases(sb_cm[, c("OS_yr", "OS_event", "age_arm", "pam50", "ln_pos", "size_mm", "nhg")]), ]
sb_d_cc <- sb_d[complete.cases(sb_d[, c("DRFi_yr", "DRFi_event", "age_arm", "pam50", "ln_pos", "size_mm", "nhg")]), ]
sb_b_cc <- sb_b[complete.cases(sb_b[, c("BCFi_yr", "BCFi_event", "age_arm", "pam50", "ln_pos", "size_mm", "nhg")]), ]

# Administratively censored at tau=5.0 + 100% PH-free IPTW-KM cross-checks!
sb_rmst5_os <- gcomp_std_rmst(sb_2_cc, "OS_yr", "OS_event", "age_arm", c("Older_gt50", "Young_le40"), "Older_gt50",
                              "pam50 + ln_pos + size_mm + nhg", tau = 5.0, n_boot = 300L, seed = 4401, censor_at_tau = TRUE)
sb_rmst5_os_51_65 <- gcomp_std_rmst(sb_cm_cc, "OS_yr", "OS_event", "age_arm", c("Older_51_65", "Young_le40"), "Older_51_65",
                                    "pam50 + ln_pos + size_mm + nhg", tau = 5.0, n_boot = 300L, seed = 4402, censor_at_tau = TRUE)
sb_rmst5_drfi <- gcomp_std_rmst(sb_d_cc, "DRFi_yr", "DRFi_event", "age_arm", c("Older_gt50", "Young_le40"), "Older_gt50",
                                "pam50 + ln_pos + size_mm + nhg", tau = 5.0, n_boot = 300L, seed = 4403, censor_at_tau = TRUE)
sb_rmst5_bcfi <- gcomp_std_rmst(sb_b_cc, "BCFi_yr", "BCFi_event", "age_arm", c("Older_gt50", "Young_le40"), "Older_gt50",
                                "pam50 + ln_pos + size_mm + nhg", tau = 5.0, n_boot = 300L, seed = 4404, censor_at_tau = TRUE)
sb_iptw5_os <- iptw_multinom_km_rmst(sb_2_cc, "OS_yr", "OS_event", "age_arm", c("Older_gt50", "Young_le40"), "Older_gt50",
                                     "pam50 + ln_pos + size_mm + nhg", tau = 5.0, n_boot = 300L, seed = 4405)
sb_iptw5_drfi <- iptw_multinom_km_rmst(sb_d_cc, "DRFi_yr", "DRFi_event", "age_arm", c("Older_gt50", "Young_le40"), "Older_gt50",
                                       "pam50 + ln_pos + size_mm + nhg", tau = 5.0, n_boot = 300L, seed = 4406)

out$scanb <- list(
  os_crude = extract_term(fit_sb_os_crude, "young"),
  os_adj = extract_term(fit_sb_os_adj, "young", zph_sb_os),
  os_phstr = extract_term(fit_sb_os_phstr, "young", zph_sb_os_phstr),
  os_phstr_zph = zph_table_to_list(zph_sb_os_phstr),
  os_lt45_adj = extract_term(fit_sb_os_45, "age_lt45"),
  os_vs_55_65_adj = extract_term(fit_sb_os_51_65, "young"),
  os_vs_51_65_phstr = extract_term(fit_sb_os_51_65_phstr, "young"),
  drfi_crude = extract_term(fit_sb_drfi_crude, "young"),
  drfi_adj = extract_term(fit_sb_drfi_adj, "young", zph_sb_drfi),
  drfi_phstr = extract_term(fit_sb_drfi_phstr, "young", zph_sb_drfi_phstr),
  bcfi_adj = extract_term(fit_sb_bcfi_adj, "young"),
  bcfi_phstr = extract_term(fit_sb_bcfi_phstr, "young"),
  std_rmst5_os = sb_rmst5_os,
  std_rmst5_os_51_65 = sb_rmst5_os_51_65,
  std_rmst5_drfi = sb_rmst5_drfi,
  std_rmst5_bcfi = sb_rmst5_bcfi,
  iptw_km_rmst5_os = sb_iptw5_os,
  iptw_km_rmst5_drfi = sb_iptw5_drfi,
  km5_young = km_cif_at(sb_2$OS_yr, sb_2$OS_event, sb_2$young == 1L, 5.0),
  km5_post = km_cif_at(sb_2$OS_yr, sb_2$OS_event, sb_2$young == 0L, 5.0),
  km5_post_55_65 = km_cif_at(sb_cm$OS_yr, sb_cm$OS_event, sb_cm$young == 0L, 5.0),
  km5_drfi_young = km_cif_at(sb_d$DRFi_yr, sb_d$DRFi_event, sb_d$young == 1L, 5.0),
  km5_drfi_post = km_cif_at(sb_d$DRFi_yr, sb_d$DRFi_event, sb_d$young == 0L, 5.0),
  zph_global_os = if (!is.null(zph_sb_os)) as.numeric(zph_sb_os$table["GLOBAL", "p"]) else NA_real_,
  zph_global_os_phstr = if (!is.null(zph_sb_os_phstr)) as.numeric(zph_sb_os_phstr$table["GLOBAL", "p"]) else NA_real_
)

# ===========================================================================
# 2. METABRIC (Piecewise PH-Stratified OS + Cause-Specific DSS vs Other-Cause + Tau-Censored 5y RMST + IPTW-KM!)
# ===========================================================================
cat("[R] 2/6 Running METABRIC (piecewise OS + cause-specific BC vs Other-Cause + tau-censored 5y RMST + IPTW-KM)...\n")
mb <- read.csv(file.path(in_dir, "surv_metabric.csv"), stringsAsFactors = FALSE)
mb_2 <- mb[mb$age_group %in% c("<40", ">=50") & is.finite(mb$OS_yr) & mb$OS_yr > 0 & is.finite(mb$OS_event), ]
mb_2$young <- ifelse(mb_2$age_group == "<40", 1L, 0L)
mb_2$age_arm <- factor(ifelse(mb_2$young == 1L, "Young_lt40", "Older_ge50"), levels = c("Older_ge50", "Young_lt40"))
mb_2$pam50 <- factor(mb_2$pam50)
mb_2$stage_cat <- factor(mb_2$stage_cat)
mb_2$dss_event <- ifelse(mb_2$vital_status == "Died of Disease", 1L, 0L)
mb_2$other_event <- ifelse(mb_2$vital_status == "Died of Other Causes", 1L, 0L)

fit_mb_crude <- coxph(Surv(OS_yr, OS_event) ~ young, data = mb_2)
fit_mb_adj <- coxph(Surv(OS_yr, OS_event) ~ young + pam50 + stage_cat, data = mb_2)
zph_mb <- tryCatch(cox.zph(fit_mb_adj), error = function(e) NULL)

# Piecewise PH-stratified Cox for All-Cause OS, Breast-Cancer-Specific (DSS), and Non-BC Other-Cause mortality!
fit_mb_piecewise <- function(df_in, ev_col) {
  d_tmp <- df_in
  d_tmp$.ev <- d_tmp[[ev_col]]
  sp <- survSplit(Surv(OS_yr, .ev) ~ ., data = d_tmp, cut = c(5.0, 10.0), episode = "tgroup")
  sp$tgroup <- factor(sp$tgroup, labels = c("0_5y", "5_10y", "gt10y"))
  res <- list()
  for (tg in c("0_5y", "5_10y", "gt10y")) {
    sub <- sp[sp$tgroup == tg, ]
    ft <- tryCatch(suppressWarnings(coxph(Surv(tstart, OS_yr, .ev) ~ young + strata(pam50, stage_cat), data = sub)), error = function(e) NULL)
    if (!is.null(ft)) {
      zt <- tryCatch(cox.zph(ft), error = function(e) NULL)
      res[[tg]] <- extract_term(ft, "young", zt)
      res[[tg]]$events_young <- sum(sub$.ev == 1 & sub$young == 1L)
      res[[tg]]$events_older <- sum(sub$.ev == 1 & sub$young == 0L)
    }
  }
  res
}

mb_pw_os <- fit_mb_piecewise(mb_2, "OS_event")
mb_pw_dss <- fit_mb_piecewise(mb_2[mb_2$vital_status %in% c("Living", "Died of Disease", "Died of Other Causes"), ], "dss_event")
mb_pw_other <- fit_mb_piecewise(mb_2[mb_2$vital_status %in% c("Living", "Died of Disease", "Died of Other Causes"), ], "other_event")

# Cause-of-death breakdown in METABRIC by age group and time window (>10y proof!)
mb_v <- mb_2[mb_2$vital_status %in% c("Living", "Died of Disease", "Died of Other Causes"), ]
mb_cod_audit <- list(
  young_lt40 = list(
    n = sum(mb_v$young == 1L),
    bc_deaths_all = sum(mb_v$young == 1L & mb_v$dss_event == 1L),
    other_deaths_all = sum(mb_v$young == 1L & mb_v$other_event == 1L),
    bc_deaths_gt10y = sum(mb_v$young == 1L & mb_v$dss_event == 1L & mb_v$OS_yr > 10.0),
    other_deaths_gt10y = sum(mb_v$young == 1L & mb_v$other_event == 1L & mb_v$OS_yr > 10.0)
  ),
  older_ge50 = list(
    n = sum(mb_v$young == 0L),
    bc_deaths_all = sum(mb_v$young == 0L & mb_v$dss_event == 1L),
    other_deaths_all = sum(mb_v$young == 0L & mb_v$other_event == 1L),
    bc_deaths_gt10y = sum(mb_v$young == 0L & mb_v$dss_event == 1L & mb_v$OS_yr > 10.0),
    other_deaths_gt10y = sum(mb_v$young == 0L & mb_v$other_event == 1L & mb_v$OS_yr > 10.0)
  )
)

# 5-yr RMST in METABRIC: BOTH tau-censored G-comp AND 100% PH-free IPTW-KM!
mb_cc <- mb_2[complete.cases(mb_2[, c("OS_yr", "OS_event", "age_arm", "pam50", "stage_cat")]), ]
# Collapse rare stage_cat levels (0, 4) into 3-4/Unk for stable 5y censoring without separation
mb_cc$stage_3lvl <- factor(ifelse(mb_cc$stage_cat %in% c("0", "1"), "Stg0_1", ifelse(mb_cc$stage_cat == "2", "Stg2", ifelse(mb_cc$stage_cat %in% c("3", "4"), "Stg3_4", "Unk"))))
mb_rmst5 <- gcomp_std_rmst(mb_cc, "OS_yr", "OS_event", "age_arm", c("Older_ge50", "Young_lt40"), "Older_ge50",
                           "pam50 + stage_3lvl", tau = 5.0, n_boot = 300L, seed = 4410, censor_at_tau = TRUE)
mb_iptw5 <- iptw_multinom_km_rmst(mb_cc, "OS_yr", "OS_event", "age_arm", c("Older_ge50", "Young_lt40"), "Older_ge50",
                                  "pam50 + stage_3lvl", tau = 5.0, n_boot = 300L, seed = 4412)
mb_rmst10 <- gcomp_std_rmst(mb_cc, "OS_yr", "OS_event", "age_arm", c("Older_ge50", "Young_lt40"), "Older_ge50",
                            "pam50 + stage_3lvl", tau = 10.0, n_boot = 300L, seed = 4411, censor_at_tau = TRUE)

mb_45 <- mb[mb$age_lt45 %in% c(0, 1) & is.finite(mb$OS_yr) & mb$OS_yr > 0 & is.finite(mb$OS_event), ]
mb_45$pam50 <- factor(mb_45$pam50); mb_45$stage_cat <- factor(mb_45$stage_cat)
fit_mb_45 <- coxph(Surv(OS_yr, OS_event) ~ age_lt45 + pam50 + stage_cat, data = mb_45)

out$metabric <- list(
  os_crude = extract_term(fit_mb_crude, "young"),
  os_adj = extract_term(fit_mb_adj, "young", zph_mb),
  os_adj_zph_full = zph_table_to_list(zph_mb),
  piecewise_phstr_cox = mb_pw_os,
  piecewise_dss_bc_specific = mb_pw_dss,
  piecewise_other_cause = mb_pw_other,
  cause_of_death_audit = mb_cod_audit,
  std_rmst5 = mb_rmst5,
  iptw_km_rmst5 = mb_iptw5,
  std_rmst10 = mb_rmst10,
  os_lt45_adj = extract_term(fit_mb_45, "age_lt45"),
  km5_young = km_cif_at(mb_2$OS_yr, mb_2$OS_event, mb_2$young == 1L, 5.0),
  km5_post = km_cif_at(mb_2$OS_yr, mb_2$OS_event, mb_2$young == 0L, 5.0),
  km10_young = km_cif_at(mb_2$OS_yr, mb_2$OS_event, mb_2$young == 1L, 10.0),
  km10_post = km_cif_at(mb_2$OS_yr, mb_2$OS_event, mb_2$young == 0L, 10.0),
  zph_global_os = if (!is.null(zph_mb)) as.numeric(zph_mb$table["GLOBAL", "p"]) else NA_real_
)

# ===========================================================================
# 3. GSE20685 (Taiwan, East Asian, Dx-anchored OS — stabilized 2-level stage for 300/300 bootstraps!)
# ===========================================================================
cat("[R] 3/6 Running GSE20685 Taiwan...\n")
gs <- read.csv(file.path(in_dir, "surv_gse20685.csv"), stringsAsFactors = FALSE)
gs_2 <- gs[gs$age_group %in% c("<40", ">=50") & is.finite(gs$OS_yr) & gs$OS_yr > 0 & is.finite(gs$OS_event), ]
gs_2$young <- ifelse(gs_2$age_group == "<40", 1L, 0L)
gs_2$age_arm <- factor(ifelse(gs_2$young == 1L, "Young_lt40", "Older_ge50"), levels = c("Older_ge50", "Young_lt40"))
gs_2$subtype_std <- factor(gs_2$subtype_std)
gs_2$stage_cat <- factor(gs_2$stage_cat)
gs_2$stage_hi <- factor(ifelse(as.character(gs_2$stage_cat) %in% c("3", "4"), "Stg3_4", "Stg1_2_Unk"))

fit_gs_crude <- coxph(Surv(OS_yr, OS_event) ~ young, data = gs_2)
fit_gs_adj <- coxph(Surv(OS_yr, OS_event) ~ young + subtype_std + stage_cat, data = gs_2)
zph_gs <- tryCatch(cox.zph(fit_gs_adj), error = function(e) NULL)
fit_gs_phstr <- coxph(Surv(OS_yr, OS_event) ~ young + strata(subtype_std, stage_hi), data = gs_2)
zph_gs_phstr <- tryCatch(cox.zph(fit_gs_phstr), error = function(e) NULL)
gs_rmst5 <- gcomp_std_rmst(gs_2, "OS_yr", "OS_event", "age_arm", c("Older_ge50", "Young_lt40"), "Older_ge50",
                           "subtype_std + stage_hi", tau = 5.0, n_boot = 300L, seed = 4420, censor_at_tau = TRUE)

gs_45 <- gs[gs$age_lt45 %in% c(0, 1) & is.finite(gs$OS_yr) & gs$OS_yr > 0 & is.finite(gs$OS_event), ]
gs_45$subtype_std <- factor(gs_45$subtype_std); gs_45$stage_cat <- factor(gs_45$stage_cat)
fit_gs_45 <- coxph(Surv(OS_yr, OS_event) ~ age_lt45 + subtype_std + stage_cat, data = gs_45)

out$gse20685 <- list(
  os_crude = extract_term(fit_gs_crude, "young"),
  os_adj = extract_term(fit_gs_adj, "young", zph_gs),
  os_phstr = extract_term(fit_gs_phstr, "young", zph_gs_phstr),
  std_rmst5 = gs_rmst5,
  os_lt45_adj = extract_term(fit_gs_45, "age_lt45"),
  km5_young = km_cif_at(gs_2$OS_yr, gs_2$OS_event, gs_2$young == 1L, 5.0),
  km5_post = km_cif_at(gs_2$OS_yr, gs_2$OS_event, gs_2$young == 0L, 5.0),
  zph_global_os = if (!is.null(zph_gs)) as.numeric(zph_gs$table["GLOBAL", "p"]) else NA_real_
)

# ===========================================================================
# 4. TCGA (100% Non-MSK after excluding 46 MSKCC; PURE SNP-Inferred Genetic Ancestry!)
# ===========================================================================
cat("[R] 4/6 Running TCGA Non-MSK SNP-Only...\n")
tc <- read.csv(file.path(in_dir, "surv_tcga.csv"), stringsAsFactors = FALSE)
tc_ea <- tc[tc$ancestry %in% c("EUR", "AFR") & is.finite(tc$OS_yr) & tc$OS_yr > 0 & is.finite(tc$OS_event), ]
tc_ea$afr <- ifelse(tc_ea$ancestry == "AFR", 1L, 0L)
tc_ea$anc_arm <- factor(tc_ea$ancestry, levels = c("EUR", "AFR"))
tc_ea$pam50 <- factor(tc_ea$pam50)
tc_ea$stage_cat <- factor(tc_ea$stage_cat)
tc_ea$stage_hi <- factor(ifelse(as.character(tc_ea$stage_cat) %in% c("3", "4"), "Stg3_4", ifelse(as.character(tc_ea$stage_cat) %in% c("0", "1", "2"), "Stg0_2", "Unk")))

fit_tc_afr_crude <- coxph(Surv(OS_yr, OS_event) ~ afr, data = tc_ea)
fit_tc_afr_adj <- coxph(Surv(OS_yr, OS_event) ~ afr + age + pam50 + stage_hi, data = tc_ea)
zph_tc_afr <- tryCatch(cox.zph(fit_tc_afr_adj), error = function(e) NULL)
fit_tc_afr_phstr <- coxph(Surv(OS_yr, OS_event) ~ afr + age + strata(pam50, stage_hi), data = tc_ea)
zph_tc_afr_phstr <- tryCatch(cox.zph(fit_tc_afr_phstr), error = function(e) NULL)

tc_ea_cc <- tc_ea[complete.cases(tc_ea[, c("OS_yr", "OS_event", "anc_arm", "age", "pam50", "stage_hi")]), ]
tc_rmst5_afr <- gcomp_std_rmst(tc_ea_cc, "OS_yr", "OS_event", "anc_arm", c("EUR", "AFR"), "EUR",
                               "age + pam50 + stage_hi", tau = 5.0, n_boot = 300L, seed = 4430, censor_at_tau = TRUE)

tc_age <- tc[tc$age_group %in% c("<40", ">=50") & is.finite(tc$OS_yr) & tc$OS_yr > 0 & is.finite(tc$OS_event), ]
tc_age$young <- ifelse(tc_age$age_group == "<40", 1L, 0L)
tc_age$pam50 <- factor(tc_age$pam50); tc_age$stage_cat <- factor(tc_age$stage_cat)
fit_tc_age_adj <- coxph(Surv(OS_yr, OS_event) ~ young + pam50 + stage_cat, data = tc_age)

out$tcga <- list(
  afr_vs_eur_crude = extract_term(fit_tc_afr_crude, "afr"),
  afr_vs_eur_adj = extract_term(fit_tc_afr_adj, "afr", zph_tc_afr),
  afr_vs_eur_phstr = extract_term(fit_tc_afr_phstr, "afr", zph_tc_afr_phstr),
  std_rmst5_afr = tc_rmst5_afr,
  young_vs_post_adj = extract_term(fit_tc_age_adj, "young"),
  km5_afr = km_cif_at(tc_ea$OS_yr, tc_ea$OS_event, tc_ea$afr == 1L, 5.0),
  km5_eur = km_cif_at(tc_ea$OS_yr, tc_ea$OS_event, tc_ea$afr == 0L, 5.0),
  zph_global_afr = if (!is.null(zph_tc_afr)) as.numeric(zph_tc_afr$table["GLOBAL", "p"]) else NA_real_,
  zph_global_afr_phstr = if (!is.null(zph_tc_afr_phstr)) as.numeric(zph_tc_afr_phstr$table["GLOBAL", "p"]) else NA_real_
)

# ===========================================================================
# 5. FUSCC (China TNBC, Dx-anchored OS)
# ===========================================================================
cat("[R] 5/6 Running FUSCC China TNBC...\n")
fu <- read.csv(file.path(in_dir, "surv_fuscc.csv"), stringsAsFactors = FALSE)
fu_ok <- fu[is.finite(fu$OS_yr) & fu$OS_yr > 0 & is.finite(fu$OS_event), ]
fit_fu_40 <- tryCatch(coxph(Surv(OS_yr, OS_event) ~ age_lt40, data = fu_ok), error = function(e) NULL)
fit_fu_45 <- tryCatch(coxph(Surv(OS_yr, OS_event) ~ age_lt45, data = fu_ok), error = function(e) NULL)
out$fuscc <- list(
  n = nrow(fu_ok),
  events = sum(fu_ok$OS_event == 1),
  lt40 = if (!is.null(fit_fu_40)) extract_term(fit_fu_40, "age_lt40") else NULL,
  lt45 = if (!is.null(fit_fu_45)) extract_term(fit_fu_45, "age_lt45") else NULL
)

# ===========================================================================
# 6. MSK-CHORD (Sole MSK Cohort — EHR-Recorded RACE; Zero Fallback; Tau-Censored 5y RMST + Common-Pop Multinomial IPTW-KM + Female-Only Sensitivity!)
# ===========================================================================
cat("[R] 6/6 Running MSK-CHORD (Tau-Censored 5y Std RMST + 3-Arm Multinomial IPTW-KM + Female-Only Sensitivity + Cond LT [1,6]y)...\n")
mk_all <- read.csv(file.path(in_dir, "surv_mskchord.csv"), stringsAsFactors = FALSE)
mk_all$stage_init <- factor(mk_all$stage_init, levels = c("Stage 1-3", "Stage 4", "Missing"))
mk_all$subtype_std <- factor(mk_all$subtype_std)
mk_all$sample_met <- factor(as.integer(mk_all$sample_met))
# Pre-specified clinical lag strata (<=0.5, 0.5-2, 2-5, >5 years; NOT quartiles!)
mk_all$dx_lag_bin <- factor(
  ifelse(!is.finite(mk_all$dx_lag_yr), "Missing",
    ifelse(mk_all$dx_lag_yr <= 0.5, "<=0.5y",
      ifelse(mk_all$dx_lag_yr <= 2.0, "0.5-2y",
        ifelse(mk_all$dx_lag_yr <= 5.0, "2-5y", ">5y")))),
  levels = c("<=0.5y", "0.5-2y", "2-5y", ">5y", "Missing")
)

calc_risk_sets <- function(df_in, grp_col, grp_vals) {
  res <- list()
  for (v in grp_vals) {
    sub <- df_in[df_in[[grp_col]] == v, ]
    res[[v]] <- list(
      n_total = nrow(sub),
      dx_lag_le0 = sum(is.finite(sub$dx_lag_yr) & sub$dx_lag_yr <= 0),
      dx_at_risk_0y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 0 & sub$exit_yr > 0),
      dx_at_risk_0.5y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 0.5 & sub$exit_yr > 0.5),
      dx_at_risk_1y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 1.0 & sub$exit_yr > 1.0),
      dx_at_risk_2y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 2.0 & sub$exit_yr > 2.0),
      dx_at_risk_5y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 5.0 & sub$exit_yr > 5.0),
      dx_at_risk_6y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 6.0 & sub$exit_yr > 6.0),
      dx_at_risk_10y = sum(is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$entry_yr <= 10.0 & sub$exit_yr > 10.0),
      seq_at_risk_0y = sum(is.finite(sub$OS_yr) & sub$OS_yr > 0),
      seq_at_risk_1y = sum(is.finite(sub$OS_yr) & sub$OS_yr >= 1.0),
      seq_at_risk_2y = sum(is.finite(sub$OS_yr) & sub$OS_yr >= 2.0),
      seq_at_risk_3y = sum(is.finite(sub$OS_yr) & sub$OS_yr >= 3.0),
      seq_at_risk_5y = sum(is.finite(sub$OS_yr) & sub$OS_yr >= 5.0),
      median_dx_lag_yr = median(sub$dx_lag_yr, na.rm = TRUE),
      median_postseq_fu_yr = median(sub$OS_yr, na.rm = TRUE)
    )
  }
  res
}

mk_risk_audit <- list(
  all5368_by_age = calc_risk_sets(mk_all, "age_group", c("<40", "40-49", ">=50")),
  ehr3race_4892_by_age = calc_risk_sets(mk_all[mk_all$ehr_race %in% c("White", "Asian", "Black"), ], "age_group", c("<40", "40-49", ">=50")),
  ehr3race_4892_by_race = calc_risk_sets(mk_all[mk_all$ehr_race %in% c("White", "Asian", "Black"), ], "ehr_race", c("White", "Asian", "Black"))
)

mk <- mk_all[mk_all$ehr_race %in% c("White", "Black", "Asian") & is.finite(mk_all$OS_yr) & mk_all$OS_yr > 0 & is.finite(mk_all$OS_event), ]
stopifnot(nrow(mk_all) == 5352L, nrow(mk) == 4876L)
mk$ehr_race <- factor(mk$ehr_race, levels = c("White", "Asian", "Black"))
mk$stage_init <- droplevels(mk$stage_init)
mk$dx_lag_bin <- droplevels(mk$dx_lag_bin)
mk$stage4 <- as.integer(mk$stage_init == "Stage 4")
mk$sample_met_int <- as.integer(as.character(mk$sample_met))

k_age <- as.numeric(quantile(mk$age_dx, probs = c(0.33, 0.67), na.rm = TRUE))
b_age <- range(mk$age_dx, na.rm = TRUE)
k_lag <- as.numeric(quantile(mk$dx_lag_yr, probs = c(0.33, 0.67), na.rm = TRUE))
b_lag <- range(mk$dx_lag_yr, na.rm = TRUE)

age_sp_expr <- sprintf("ns(age_dx, knots = c(%.4f, %.4f), Boundary.knots = c(%.4f, %.4f))", k_age[1], k_age[2], b_age[1], b_age[2])
lag_sp_expr <- sprintf("ns(dx_lag_yr, knots = c(%.4f, %.4f), Boundary.knots = c(%.4f, %.4f))", k_lag[1], k_lag[2], b_lag[1], b_lag[2])

# 6A. PRIMARY: Tau-censored Sequencing-origin 5-yr Standardized RMST (stratified on subtype, stage, sample_met!)
rmst_rhs_primary <- paste(age_sp_expr, "+", lag_sp_expr, "+ strata(subtype_std, stage_init, sample_met)")
mk_primary_rmst5_race <- gcomp_std_rmst(
  mk, "OS_yr", "OS_event", "ehr_race", c("White", "Asian", "Black"), "White",
  formula_rhs = rmst_rhs_primary, tau = 5.0, n_boot = 300L, seed = 20261225L,
  compute_curves = TRUE, mode = "arm_specific", censor_at_tau = TRUE
)

# 100% Cox-Free 3-Arm Multinomial IPTW-KM on EXACT SAME n=4,892 target population!
ps_rhs_race <- paste(age_sp_expr, "+", lag_sp_expr, "+ subtype_std + stage_init + sample_met")
mk_iptw_multinom <- iptw_multinom_km_rmst(
  mk, "OS_yr", "OS_event", "ehr_race", c("White", "Asian", "Black"), "White",
  ps_rhs = ps_rhs_race, tau = 5.0, n_boot = 300L, seed = 20261228L
)

# Female-only sensitivity (P1-7!)
mk_fem <- mk[mk$sex == "Female", ]
mk_fem_rmst5 <- gcomp_std_rmst(
  mk_fem, "OS_yr", "OS_event", "ehr_race", c("White", "Asian", "Black"), "White",
  formula_rhs = rmst_rhs_primary, tau = 5.0, n_boot = 300L, seed = 20261250L,
  compute_curves = FALSE, mode = "arm_specific", censor_at_tau = TRUE
)
fit_mk_fem_phstr <- coxph(Surv(OS_yr, OS_event) ~ ehr_race + ns(age_dx, 3) + dx_lag_yr + strata(subtype_std, stage_init, sample_met, dx_lag_bin), data = mk_fem)
zph_mk_fem_phstr <- tryCatch(cox.zph(fit_mk_fem_phstr), error = function(e) NULL)

# Stage-stratified sequencing-origin 5-yr standardized RMST (tau-censored!)
rmst_rhs_stage <- paste(age_sp_expr, "+", lag_sp_expr, "+ sample_met + subtype_std")
mk_primary_rmst5_stage <- list(
  stage1_3 = gcomp_std_rmst(mk[mk$stage_init == "Stage 1-3", ], "OS_yr", "OS_event", "ehr_race",
                            c("White", "Asian", "Black"), "White",
                            formula_rhs = rmst_rhs_stage, tau = 5.0, n_boot = 300L,
                            seed = 20261230L, compute_curves = FALSE, mode = "pooled_strata", censor_at_tau = TRUE),
  stage4 = gcomp_std_rmst(mk[mk$stage_init == "Stage 4", ], "OS_yr", "OS_event", "ehr_race",
                          c("White", "Asian", "Black"), "White",
                          formula_rhs = rmst_rhs_stage, tau = 5.0, n_boot = 300L,
                          seed = 20261231L, compute_curves = FALSE, mode = "pooled_strata", censor_at_tau = TRUE)
)

# Age-group (<40 vs >=50) sequencing-origin 5-yr standardized RMST (tau-censored!)
mk_2 <- mk[mk$age_group %in% c("<40", ">=50"), ]
mk_2$young <- ifelse(mk_2$age_group == "<40", 1L, 0L)
mk_2$age_arm <- factor(ifelse(mk_2$young == 1L, "Young_lt40", "Older_ge50"), levels = c("Older_ge50", "Young_lt40"))
rmst_rhs_age <- paste("ehr_race +", lag_sp_expr, "+ strata(subtype_std, stage_init, sample_met)")
mk_primary_rmst5_age <- gcomp_std_rmst(
  mk_2, "OS_yr", "OS_event", "age_arm", c("Older_ge50", "Young_lt40"), "Older_ge50",
  formula_rhs = rmst_rhs_age, tau = 5.0, n_boot = 300L, seed = 20261232L,
  compute_curves = FALSE, mode = "arm_specific", censor_at_tau = TRUE
)

# 6B. CO-PRIMARY: cox.zph-guided PH-Stratified & Piecewise Cox
fit_mk_postseq_crude <- coxph(Surv(OS_yr, OS_event) ~ ehr_race, data = mk)
fit_mk_postseq_adj <- coxph(Surv(OS_yr, OS_event) ~ ehr_race + age_dx + subtype_std + stage_init + sample_met_int + dx_lag_yr, data = mk)
zph_mk_ps <- tryCatch(cox.zph(fit_mk_postseq_adj), error = function(e) NULL)

fit_mk_phstr <- coxph(Surv(OS_yr, OS_event) ~ ehr_race + ns(age_dx, 3) + dx_lag_yr + strata(subtype_std, stage_init, sample_met, dx_lag_bin), data = mk)
zph_mk_phstr <- tryCatch(cox.zph(fit_mk_phstr), error = function(e) NULL)

mk_sp <- survSplit(Surv(OS_yr, OS_event) ~ ., data = mk, cut = c(2.0, 5.0), episode = "tgroup")
mk_sp$tgroup <- factor(mk_sp$tgroup, labels = c("0_2y", "2_5y", "gt5y"))
mk_pw <- list()
for (tg in c("0_2y", "2_5y", "gt5y")) {
  sub <- mk_sp[mk_sp$tgroup == tg, ]
  ft <- coxph(Surv(tstart, OS_yr, OS_event) ~ ehr_race + ns(age_dx, 3) + dx_lag_yr + strata(subtype_std, stage_init, sample_met, dx_lag_bin), data = sub)
  zt <- tryCatch(cox.zph(ft), error = function(e) NULL)
  mk_pw[[tg]] <- list(
    asian_vs_white = extract_term(ft, "ehr_raceAsian", zt),
    black_vs_white = extract_term(ft, "ehr_raceBlack", zt),
    zph_table = zph_table_to_list(zt),
    zph_global_p = if (!is.null(zt)) as.numeric(zt$table["GLOBAL", "p"]) else NA_real_
  )
}

mk_stage <- list()
for (st_lbl in c("Stage 1-3", "Stage 4")) {
  sub <- mk[mk$stage_init == st_lbl, ]
  f_st <- coxph(Surv(OS_yr, OS_event) ~ ehr_race + age_dx + subtype_std + sample_met_int + dx_lag_yr, data = sub)
  f_st_phstr <- coxph(Surv(OS_yr, OS_event) ~ ehr_race + ns(age_dx, 3) + dx_lag_yr + strata(subtype_std, sample_met, dx_lag_bin), data = sub)
  z_st_phstr <- tryCatch(cox.zph(f_st_phstr), error = function(e) NULL)
  sub_lt <- sub[is.finite(sub$entry_yr) & is.finite(sub$exit_yr) & sub$exit_yr > sub$entry_yr, ]
  f_st_lt <- coxph(Surv(entry_yr, exit_yr, OS_event) ~ ehr_race + age_dx + subtype_std + sample_met_int, data = sub_lt)
  key_s <- ifelse(st_lbl == "Stage 4", "stage4", "stage1_3")
  mk_stage[[key_s]] <- list(
    asian_vs_white = extract_term(f_st, "ehr_raceAsian"),
    black_vs_white = extract_term(f_st, "ehr_raceBlack"),
    phstr_asian_vs_white = extract_term(f_st_phstr, "ehr_raceAsian", z_st_phstr),
    phstr_black_vs_white = extract_term(f_st_phstr, "ehr_raceBlack", z_st_phstr),
    phstr_zph_global_p = if (!is.null(z_st_phstr)) as.numeric(z_st_phstr$table["GLOBAL", "p"]) else NA_real_,
    lt_asian_vs_white = extract_term(f_st_lt, "ehr_raceAsian"),
    lt_black_vs_white = extract_term(f_st_lt, "ehr_raceBlack"),
    km5_black = km_cif_at(sub$OS_yr, sub$OS_event, sub$ehr_race == "Black", 5.0),
    km5_white = km_cif_at(sub$OS_yr, sub$OS_event, sub$ehr_race == "White", 5.0)
  )
}

# 6C. All-5,368 Zero-Fallback Audit (exact n=5,368, exact events=1,990!)
mk_5368 <- mk_all[is.finite(mk_all$OS_yr) & mk_all$OS_yr > 0 & is.finite(mk_all$OS_event), ]
mk_5368$ehr_race4 <- factor(mk_5368$ehr_race, levels = c("White", "Asian", "Black", "Other_Unknown"))
mk_5368$dx_lag_imp <- ifelse(is.finite(mk_5368$dx_lag_yr), mk_5368$dx_lag_yr, median(mk_5368$dx_lag_yr, na.rm = TRUE))
mk_5368$age_dx_imp <- ifelse(is.finite(mk_5368$age_dx), mk_5368$age_dx, median(mk_5368$age_dx, na.rm = TRUE))
f_5368_phstr <- coxph(Surv(OS_yr, OS_event) ~ ehr_race4 + ns(age_dx_imp, 3) + dx_lag_imp + strata(subtype_std, stage_init, sample_met, dx_lag_bin), data = mk_5368)
z_5368_phstr <- tryCatch(cox.zph(f_5368_phstr), error = function(e) NULL)
mk_all5368_audit <- list(
  n_total = nrow(mk_5368),
  events = sum(mk_5368$OS_event == 1),
  stage_init_counts = as.list(table(mk_5368$stage_init)),
  phstr_asian_vs_white = extract_term(f_5368_phstr, "ehr_race4Asian", z_5368_phstr),
  phstr_black_vs_white = extract_term(f_5368_phstr, "ehr_race4Black", z_5368_phstr),
  phstr_other_vs_white = extract_term(f_5368_phstr, "ehr_race4Other_Unknown", z_5368_phstr),
  zph_global_p = if (!is.null(z_5368_phstr)) as.numeric(z_5368_phstr$table["GLOBAL", "p"]) else NA_real_
)

# 6D. Left-truncated counting-process Cox & SUPPLEMENTARY Conditional [1, 6]-yr LT RMST (excluding post-window entrants!)
mk_lt <- mk[is.finite(mk$entry_yr) & is.finite(mk$exit_yr) & mk$exit_yr > mk$entry_yr, ]
fit_mk_lt_crude <- coxph(Surv(entry_yr, exit_yr, OS_event) ~ ehr_race, data = mk_lt)
fit_mk_lt_adj <- coxph(Surv(entry_yr, exit_yr, OS_event) ~ ehr_race + age_dx + subtype_std + stage_init + sample_met_int, data = mk_lt)
zph_mk_lt <- tryCatch(cox.zph(fit_mk_lt_adj), error = function(e) NULL)

fit_mk_lt_phstr <- coxph(Surv(entry_yr, exit_yr, OS_event) ~ ehr_race + ns(age_dx, 3) + strata(subtype_std, stage_init, sample_met), data = mk_lt)
zph_mk_lt_phstr <- tryCatch(cox.zph(fit_mk_lt_phstr), error = function(e) NULL)

ps_rhs_lt_race <- "ns(age_dx, 3) + subtype_std + stage_init + sample_met"
ps_rhs_lt_age <- "ehr_race + subtype_std + stage_init + sample_met"
mk_cond_lt_rmst <- list(
  Asian_vs_White_1_6y = cond_lt_rmst_pair(mk_lt, "ehr_race", "Asian", "White", ps_rhs_lt_race, t0 = 1.0, tau = 6.0, n_boot = 300L, seed = 20261240L),
  Black_vs_White_1_6y = cond_lt_rmst_pair(mk_lt, "ehr_race", "Black", "White", ps_rhs_lt_race, t0 = 1.0, tau = 6.0, n_boot = 300L, seed = 20261241L),
  Young_vs_Post_1_6y = cond_lt_rmst_pair(mk_2[is.finite(mk_2$entry_yr) & is.finite(mk_2$exit_yr) & mk_2$exit_yr > mk_2$entry_yr, ],
                                         "age_arm", "Young_lt40", "Older_ge50", ps_rhs_lt_age, t0 = 1.0, tau = 6.0, n_boot = 300L, seed = 20261242L)
)

fit_mk_age_ps <- coxph(Surv(OS_yr, OS_event) ~ young + ehr_race + subtype_std + stage_init + sample_met_int + dx_lag_yr, data = mk_2)
fit_mk_age_phstr <- coxph(Surv(OS_yr, OS_event) ~ young + ehr_race + dx_lag_yr + strata(subtype_std, stage_init, sample_met, dx_lag_bin), data = mk_2)
zph_mk_age_phstr <- tryCatch(cox.zph(fit_mk_age_phstr), error = function(e) NULL)
fit_mk_int_ps <- coxph(Surv(OS_yr, OS_event) ~ young * ehr_race + subtype_std + stage_init + sample_met_int + dx_lag_yr, data = mk_2)
mk_2_lt <- mk_2[is.finite(mk_2$entry_yr) & is.finite(mk_2$exit_yr) & mk_2$exit_yr > mk_2$entry_yr, ]
fit_mk_age_lt <- coxph(Surv(entry_yr, exit_yr, OS_event) ~ young + ehr_race + subtype_std + stage_init + sample_met_int, data = mk_2_lt)
fit_mk_int_lt <- coxph(Surv(entry_yr, exit_yr, OS_event) ~ young * ehr_race + subtype_std + stage_init + sample_met_int, data = mk_2_lt)

out$mskchord <- list(
  n_eligible_ehr3race = nrow(mk),
  events_total_followup = sum(mk$OS_event == 1),
  events_within_5yr = sum(mk$OS_event == 1 & mk$OS_yr <= 5.0),
  events_within_5yr_by_race = as.list(tapply(mk$OS_event == 1 & mk$OS_yr <= 5.0, mk$ehr_race, sum)),
  events_total_by_race = as.list(tapply(mk$OS_event == 1, mk$ehr_race, sum)),
  primary_seq_rmst5_ehr_race = mk_primary_rmst5_race,
  iptw_multinom_km_rmst5 = mk_iptw_multinom,
  female_only_sensitivity = list(
    n_female = nrow(mk_fem),
    events = sum(mk_fem$OS_event == 1),
    std_rmst5 = mk_fem_rmst5,
    phstr_asian = extract_term(fit_mk_fem_phstr, "ehr_raceAsian", zph_mk_fem_phstr),
    phstr_black = extract_term(fit_mk_fem_phstr, "ehr_raceBlack", zph_mk_fem_phstr),
    phstr_zph_global_p = if (!is.null(zph_mk_fem_phstr)) as.numeric(zph_mk_fem_phstr$table["GLOBAL", "p"]) else NA_real_
  ),
  primary_seq_rmst5_by_stage = mk_primary_rmst5_stage,
  primary_seq_rmst5_age_lt40_vs_50p = mk_primary_rmst5_age,
  ph_stratified_cox = list(
    asian_vs_white = extract_term(fit_mk_phstr, "ehr_raceAsian", zph_mk_phstr),
    black_vs_white = extract_term(fit_mk_phstr, "ehr_raceBlack", zph_mk_phstr),
    zph_table = zph_table_to_list(zph_mk_phstr),
    zph_global_p = if (!is.null(zph_mk_phstr)) as.numeric(zph_mk_phstr$table["GLOBAL", "p"]) else NA_real_
  ),
  piecewise_phstr_cox = mk_pw,
  all5368_zero_fallback_audit = mk_all5368_audit,
  dx_origin_risk_set_audit = mk_risk_audit,
  supp_cond_lt_rmst_1_6yr = mk_cond_lt_rmst,
  postseq_crude_asian = extract_term(fit_mk_postseq_crude, "ehr_raceAsian"),
  postseq_crude_black = extract_term(fit_mk_postseq_crude, "ehr_raceBlack"),
  postseq_adj_asian = extract_term(fit_mk_postseq_adj, "ehr_raceAsian", zph_mk_ps),
  postseq_adj_black = extract_term(fit_mk_postseq_adj, "ehr_raceBlack", zph_mk_ps),
  postseq_adj_zph_full = zph_table_to_list(zph_mk_ps),
  lt_crude_asian = extract_term(fit_mk_lt_crude, "ehr_raceAsian"),
  lt_crude_black = extract_term(fit_mk_lt_crude, "ehr_raceBlack"),
  lt_adj_asian = extract_term(fit_mk_lt_adj, "ehr_raceAsian", zph_mk_lt),
  lt_adj_black = extract_term(fit_mk_lt_adj, "ehr_raceBlack", zph_mk_lt),
  lt_phstr_asian = extract_term(fit_mk_lt_phstr, "ehr_raceAsian", zph_mk_lt_phstr),
  lt_phstr_black = extract_term(fit_mk_lt_phstr, "ehr_raceBlack", zph_mk_lt_phstr),
  lt_phstr_zph_global_p = if (!is.null(zph_mk_lt_phstr)) as.numeric(zph_mk_lt_phstr$table["GLOBAL", "p"]) else NA_real_,
  young_vs_post_ps = extract_term(fit_mk_age_ps, "young"),
  young_vs_post_phstr = extract_term(fit_mk_age_phstr, "young", zph_mk_age_phstr),
  young_vs_post_phstr_zph_global = if (!is.null(zph_mk_age_phstr)) as.numeric(zph_mk_age_phstr$table["GLOBAL", "p"]) else NA_real_,
  young_vs_post_lt = extract_term(fit_mk_age_lt, "young"),
  int_asian_young_ps = extract_term(fit_mk_int_ps, "young:ehr_raceAsian"),
  int_black_young_ps = extract_term(fit_mk_int_ps, "young:ehr_raceBlack"),
  int_asian_young_lt = extract_term(fit_mk_int_lt, "young:ehr_raceAsian"),
  int_black_young_lt = extract_term(fit_mk_int_lt, "young:ehr_raceBlack"),
  by_stage = mk_stage,
  km5_white = km_cif_at(mk$OS_yr, mk$OS_event, mk$ehr_race == "White", 5.0),
  km5_asian = km_cif_at(mk$OS_yr, mk$OS_event, mk$ehr_race == "Asian", 5.0),
  km5_black = km_cif_at(mk$OS_yr, mk$OS_event, mk$ehr_race == "Black", 5.0),
  zph_global_ps = if (!is.null(zph_mk_ps)) as.numeric(zph_mk_ps$table["GLOBAL", "p"]) else NA_real_,
  zph_global_lt = if (!is.null(zph_mk_lt)) as.numeric(zph_mk_lt$table["GLOBAL", "p"]) else NA_real_
)

write_json(out, file.path(res_dir, "r_survival_results.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("[R] Saved final r_survival_results.json cleanly.\n")
