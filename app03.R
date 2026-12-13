library(shiny)
library(bslib)
library(plotly)
library(MASS)

alpha <- 0.05
huber_k <- 1.345

col_ols <- "rgba(220, 38, 38, 0.88)"
col_huber <- "rgba(13, 148, 136, 0.92)"
col_prior <- "rgba(217, 119, 6, 0.92)"
col_de_clean <- "rgba(37, 99, 235, 0.82)"
col_de_out <- "rgba(124, 58, 237, 0.90)"
col_fp <- "rgba(220, 38, 38, 0.88)"
col_null <- "rgba(148, 163, 184, 0.34)"
col_sel_fill <- "rgba(245, 158, 11, 0.98)"
col_sel_line <- "rgba(15, 23, 42, 1)"

fmt_num <- function(x, digits = 2) {
  formatC(x, format = "f", digits = digits, decimal.mark = ",")
}

fmt_p <- function(p) {
  ifelse(
    p < 0.001,
    gsub("\\.", ",", formatC(p, format = "e", digits = 1)),
    formatC(p, format = "f", digits = 3, decimal.mark = ",")
  )
}

ref_table <- function(header, rows) {
  tags$table(
    class = "table table-sm align-middle w-auto",
    tags$thead(tags$tr(lapply(header, tags$th))),
    tags$tbody(lapply(rows, \(r) tags$tr(lapply(r, tags$td))))
  )
}

archetype_meta <- list(
  P0001 = list(
    title = "P0001 — Variância residual minúscula por acaso (falso alarme sem eBayes)",
    story = paste(
      "Esta proteína não tem mudança biológica real (Δ real = 0), mas suas réplicas",
      "caíram muito próximas por coincidência amostral. No teste t comum, o denominador",
      "minúsculo infla |t| e cria um falso positivo; no eBayes padrão do limma, a variância",
      "é puxada em direção ao prior s₀² e o alarme falso desaparece."
    )
  ),
  P0002 = list(
    title = "P0002 — Mudança real moderada resgatada pelo Empirical Bayes",
    story = paste(
      "Proteína autenticamente diferencial e sem outliers, mas avaliada com poucas réplicas.",
      "Isoladamente (teste t comum), os poucos graus de liberdade residuais não bastam para",
      "vencer o ajuste FDR < 0,05. Com o eBayes, o empréstimo de informação soma d₀ graus de",
      "liberdade efetivos e estabiliza a variância, revelando o efeito verdadeiro."
    )
  ),
  P0003 = list(
    title = "P0003 — Mudança real forte mascarada por 1 réplica outlier (resgatada por M-Huber)",
    story = paste(
      "A proteína aumenta cerca de 3,6× no grupo Tratado (log₂FC real ≈ +1,85), mas uma única",
      "corrida do Controle sofreu interferência espectral (pico espúrio alto). Nos mínimos",
      "quadrados (OLS, padrão), esse ponto puxa a média do Controle para cima e explode s_g²,",
      "ocultando a descoberta até após o eBayes. Com M-Huber (method = 'robust'), a réplica",
      "aberrante recebe peso w < 0,10 e o sinal biológico é integralmente recuperado."
    )
  ),
  P0004 = list(
    title = "P0004 — Fold change artificial causado por 1 pico espúrio (neutralizado por M-Huber)",
    story = paste(
      "Proteína sem efeito biológico (Δ real = 0), porém com um único artefato extremo no",
      "grupo Tratado. O ajuste por mínimos quadrados (OLS) inclina fortemente a reta na direção",
      "do outlier, fabricando um log₂FC aparente enganoso. O estimador robusto M-Huber reduz",
      "automaticamente o peso dessa observação discrepante e mantém log₂FC próximo de zero."
    )
  )
)

# Exact Newton solver for trigamma(y) = x, matching limma::trigammaInverse
trigamma_inverse <- function(x) {
  if (length(x) == 0L) return(numeric(0))
  out <- numeric(length(x))
  hi <- x > 1e7
  lo <- x < 1e-6
  mid <- !(hi | lo)
  out[hi] <- 1 / sqrt(x[hi])
  out[lo] <- 1 / x[lo]
  if (any(mid)) {
    xm <- x[mid]
    y <- 0.5 + 1 / xm
    for (iter in seq_len(15L)) {
      tri <- trigamma(y)
      dif <- tri * (1 - tri / xm) / psigamma(y, deriv = 2L)
      y <- y + dif
      if (max(abs(dif) / y) < 1e-10) break
    }
    out[mid] <- y
  }
  out
}

# Moment estimation of scaled F distribution parameters (s0^2, d0) as in Smyth (2004) / limma::fitFDist
fit_f_dist <- function(s2, df1) {
  s2_safe <- pmax(s2, 1e-12)
  z <- log(s2_safe) - digamma(df1 / 2) + log(df1 / 2)
  e <- mean(z)
  v <- stats::var(z) - mean(trigamma(df1 / 2))
  if (is.na(v) || v <= 1e-10) {
    return(list(scale = mean(s2_safe), df2 = Inf))
  }
  df2 <- 2 * trigamma_inverse(v)
  scale <- exp(e + digamma(df2 / 2) - log(df2 / 2))
  list(scale = scale, df2 = df2)
}

# Empirical Bayes log-odds (B-statistic) with limma default proportion = 0.01 and stdev.coef.lim = c(0.1, 4)
calc_b_stat <- function(
  tstat,
  stdev_unscaled,
  df_total,
  proportion = 0.01,
  stdev_coef_lim = c(0.1, 4)
) {
  g_n <- length(tstat)
  v <- stdev_unscaled^2
  v0_lim <- stdev_coef_lim^2
  ntop <- max(1L, ceiling(proportion * g_n))
  ord <- order(abs(tstat), decreasing = TRUE)[seq_len(ntop)]
  t_abs <- abs(tstat[ord])
  v_top <- v[ord]

  p_obs <- (seq_len(ntop) - 0.5) / g_n
  p_null <- 2 * stats::pt(-t_abs, df = df_total[ord])
  p1 <- pmax((p_obs - (1 - proportion) * p_null) / proportion, 1e-12)
  p1 <- pmin(p1, 1 - 1e-12)
  t0 <- stats::qt(1 - p1 / 2, df = df_total[ord])
  v0_est <- v_top * pmax((t_abs / pmax(t0, 1e-8))^2 - 1, 0)
  v0 <- stats::median(pmin(pmax(v0_est, v0_lim[1]), v0_lim[2]))

  r <- 1 + v0 / v
  log_prior_odds <- log(proportion / (1 - proportion))
  log_prior_odds - 0.5 * log(r) + 0.5 * (df_total + 1) * (
    log(1 + tstat^2 / df_total) - log(1 + tstat^2 / (df_total * r))
  )
}

# Exact OLS fit matching limma::lmFit(..., method = "ls")
fit_ols_matrix <- function(Y, X) {
  g_n <- nrow(Y)
  n_s <- ncol(Y)
  p <- ncol(X)
  xtx_inv <- solve(crossprod(X))
  beta <- Y %*% X %*% xtx_inv
  resid <- Y - tcrossprod(beta, X)
  df_res <- rep(n_s - p, g_n)
  sigma <- sqrt(rowSums(resid^2) / df_res)
  su <- matrix(sqrt(diag(xtx_inv)), nrow = g_n, ncol = p, byrow = TRUE)
  list(
    coefficients = beta,
    sigma = sigma,
    stdev.unscaled = su,
    weights = matrix(1, nrow = g_n, ncol = n_s),
    residuals = resid,
    df.residual = df_res
  )
}

# Vectorised IRLS M-Huber matching limma::lmFit(..., method = "robust") / MASS::rlm(k = 1.345)
fit_huber_matrix <- function(Y, X, k = huber_k, maxit = 20L, acc = 1e-4) {
  g_n <- nrow(Y)
  n_s <- ncol(Y)
  p <- ncol(X)
  xtx_inv <- solve(crossprod(X))
  beta <- Y %*% X %*% xtx_inv
  resid <- Y - tcrossprod(beta, X)
  active <- rep(TRUE, g_n)
  scale <- numeric(g_n)
  weights <- matrix(1, nrow = g_n, ncol = n_s)

  g0 <- X[, 2] == 0
  g1 <- X[, 2] == 1

  for (iter in seq_len(maxit)) {
    idx <- which(active)
    if (!length(idx)) break
    r_sub <- resid[idx, , drop = FALSE]
    s_sub <- apply(abs(r_sub), 1L, stats::median) / 0.6745
    zero_s <- s_sub < 1e-12
    if (any(zero_s)) {
      scale[idx[zero_s]] <- 1e-12
      active[idx[zero_s]] <- FALSE
      idx <- idx[!zero_s]
      if (!length(idx)) break
      r_sub <- r_sub[!zero_s, , drop = FALSE]
      s_sub <- s_sub[!zero_s]
    }
    scale[idx] <- s_sub
    u_sub <- abs(r_sub) / s_sub
    w_sub <- pmin(1, k / pmax(u_sub, 1e-30))
    dim(w_sub) <- dim(r_sub)
    weights[idx, ] <- w_sub

    w0 <- rowSums(w_sub[, g0, drop = FALSE])
    w1 <- rowSums(w_sub[, g1, drop = FALSE])
    m0 <- rowSums(w_sub[, g0, drop = FALSE] * Y[idx, g0, drop = FALSE]) / w0
    m1 <- rowSums(w_sub[, g1, drop = FALSE] * Y[idx, g1, drop = FALSE]) / w1
    b_sub <- cbind(m0, m1 - m0)

    r_new <- Y[idx, , drop = FALSE] - tcrossprod(b_sub, X)
    beta[idx, ] <- b_sub
    resid[idx, ] <- r_new
    delta <- sqrt(rowSums((r_new - r_sub)^2) / pmax(1e-20, rowSums(r_sub^2)))
    active[idx[delta <= acc]] <- FALSE
  }

  w0_all <- rowSums(weights[, g0, drop = FALSE])
  w1_all <- rowSums(weights[, g1, drop = FALSE])
  su <- cbind(sqrt(1 / w0_all), sqrt(1 / w0_all + 1 / w1_all))

  list(
    coefficients = beta,
    sigma = scale,
    stdev.unscaled = su,
    weights = weights,
    residuals = resid,
    df.residual = rep(n_s - p, g_n)
  )
}

# Applies Smyth (2004) Empirical Bayes moderation + ordinary unmoderated t comparison
moderate_fit <- function(fit, Y, proportion = 0.01) {
  s2 <- fit$sigma^2
  df_res <- fit$df.residual
  prior <- fit_f_dist(s2, df_res)
  d0 <- prior$df2
  s02 <- prior$scale

  if (is.infinite(d0)) {
    s2_post <- rep(s02, length(s2))
    df_total <- rep(1e6, length(s2))
  } else {
    s2_post <- (d0 * s02 + df_res * s2) / (d0 + df_res)
    df_total <- df_res + d0
  }

  ave_expr <- rowMeans(Y)
  intercept <- fit$coefficients[, 1]
  logfc <- fit$coefficients[, 2]
  su <- fit$stdev.unscaled[, 2]
  s_safe <- pmax(fit$sigma, 1e-8)

  t_ord <- logfc / (s_safe * su)
  p_ord <- 2 * stats::pt(-abs(t_ord), df = df_res)
  fdr_ord <- stats::p.adjust(p_ord, method = "BH")
  b_ord <- calc_b_stat(t_ord, su, df_res, proportion = proportion)

  t_mod <- logfc / (sqrt(s2_post) * su)
  p_mod <- 2 * stats::pt(-abs(t_mod), df = df_total)
  fdr_mod <- stats::p.adjust(p_mod, method = "BH")
  b_mod <- calc_b_stat(t_mod, su, df_total, proportion = proportion)

  list(
    ave_expr = ave_expr,
    intercept = intercept,
    logfc = logfc,
    su = su,
    s = fit$sigma,
    s2 = s2,
    df_res = df_res,
    d0 = d0,
    s02 = s02,
    s0 = sqrt(s02),
    s2_post = s2_post,
    s_post = sqrt(s2_post),
    df_total = df_total,
    t_ord = t_ord,
    p_ord = p_ord,
    fdr_ord = fdr_ord,
    b_ord = b_ord,
    t_mod = t_mod,
    p_mod = p_mod,
    fdr_mod = fdr_mod,
    b_mod = b_mod,
    weights = fit$weights,
    residuals = fit$residuals
  )
}

simulate_proteomics <- function(n_prot, reps, prop_de, prop_out, out_mag) {
  n_samples <- 2L * reps
  group <- factor(
    rep(c("Controle", "Tratado"), each = reps),
    levels = c("Controle", "Tratado")
  )
  sample_ids <- c(
    sprintf("Ctrl_%d", seq_len(reps)),
    sprintf("Trat_%d", seq_len(reps))
  )
  design <- stats::model.matrix(~ group)
  colnames(design) <- c("(Intercept)", "grupoTratado")

  d0_true <- 6
  s0_true <- 0.32
  sigma_true <- sqrt((d0_true * s0_true^2) / stats::rchisq(n_prot, df = d0_true))

  n_de_bg <- max(0L, round((n_prot - 4L) * prop_de))
  de_idx_bg <- if (n_de_bg > 0L) sample(5:n_prot, n_de_bg) else integer(0)
  is_de <- seq_len(n_prot) %in% de_idx_bg

  true_fc <- ifelse(
    is_de,
    sample(c(-1, 1), n_prot, replace = TRUE) * stats::runif(n_prot, 1.0, 2.2),
    0
  )
  ave_base <- stats::rnorm(n_prot, mean = 20, sd = 1.8)

  Y <- matrix(
    stats::rnorm(n_prot * n_samples, mean = 0, sd = rep(sigma_true, n_samples)),
    nrow = n_prot,
    ncol = n_samples
  ) + ave_base
  Y[, (reps + 1L):n_samples] <- Y[, (reps + 1L):n_samples] + true_fc

  n_out_bg <- max(0L, round((n_prot - 4L) * prop_out))
  out_idx_bg <- if (n_out_bg > 0L) sample(5:n_prot, n_out_bg) else integer(0)
  has_outlier <- seq_len(n_prot) %in% out_idx_bg
  outlier_sample <- rep(NA_integer_, n_prot)

  if (length(out_idx_bg) > 0L && out_mag > 0) {
    cols_out <- sample.int(n_samples, length(out_idx_bg), replace = TRUE)
    signs_out <- sample(c(-1, 1), length(out_idx_bg), replace = TRUE)
    for (k in seq_along(out_idx_bg)) {
      g <- out_idx_bg[k]
      outlier_sample[g] <- cols_out[k]
      Y[g, cols_out[k]] <- Y[g, cols_out[k]] + signs_out[k] * out_mag
    }
  }

  # Deterministic zero-mean, unit-SD templates for the 4 educational archetypes
  raw_z <- seq(-1, 1, length.out = reps)
  if (reps >= 3L) raw_z[1] <- raw_z[1] * 1.08
  z0 <- as.numeric(scale(raw_z))
  z1 <- rev(z0)
  se_factor <- sqrt(2 / reps)
  df_res <- n_samples - 2L
  spike <- if (out_mag > 0) max(out_mag, 3.6) else 4.0

  # P0001: tiny sample variance by chance -> false positive under ordinary t, silenced by eBayes
  is_de[1] <- FALSE
  has_outlier[1] <- FALSE
  outlier_sample[1] <- NA_integer_
  true_fc[1] <- 0
  eff1 <- 1.55 * 0.25 * se_factor
  s1 <- eff1 / (9.5 * se_factor)
  Y[1, seq_len(reps)] <- 19.80 + s1 * z0
  Y[1, (reps + 1L):n_samples] <- 19.80 + eff1 + s1 * z1

  # P0002: moderate real effect rescued by Empirical Bayes degrees-of-freedom gain
  is_de[2] <- TRUE
  has_outlier[2] <- FALSE
  outlier_sample[2] <- NA_integer_
  t_target <- stats::qt(1 - 0.0042 / 2, df = df_res)
  s2_val <- 0.41
  eff2 <- t_target * s2_val * se_factor
  true_fc[2] <- eff2
  Y[2, seq_len(reps)] <- 20.40 + s2_val * z0
  Y[2, (reps + 1L):n_samples] <- 20.40 + eff2 + s2_val * z1

  # P0003: strong real effect (+1.85) masked by 1 outlier in Control_1
  is_de[3] <- TRUE
  has_outlier[3] <- TRUE
  outlier_sample[3] <- 1L
  true_fc[3] <- 1.85
  Y[3, seq_len(reps)] <- 18.50 + 0.15 * z0
  Y[3, (reps + 1L):n_samples] <- 18.50 + 1.85 + 0.15 * z1
  Y[3, 1L] <- Y[3, 1L] + spike

  # P0004: null protein (0) with 1 spurious spike in last Treated sample inflating OLS logFC
  is_de[4] <- FALSE
  has_outlier[4] <- TRUE
  outlier_sample[4] <- n_samples
  true_fc[4] <- 0
  Y[4, seq_len(reps)] <- 21.00 + 0.15 * z0
  Y[4, (reps + 1L):n_samples] <- 21.00 + 0.15 * z1
  Y[4, n_samples] <- Y[4, n_samples] + spike

  proteins <- sprintf("P%04d", seq_len(n_prot))
  rownames(Y) <- proteins
  colnames(Y) <- sample_ids

  ols_res <- moderate_fit(fit_ols_matrix(Y, design), Y)
  rob_res <- moderate_fit(fit_huber_matrix(Y, design), Y)

  list(
    Y = Y,
    design = design,
    group = group,
    sample_ids = sample_ids,
    reps = reps,
    proteins = proteins,
    is_de = is_de,
    has_outlier = has_outlier,
    outlier_sample = outlier_sample,
    true_fc = true_fc,
    ols = ols_res,
    rob = rob_res
  )
}

extract_mode <- function(sim, use_huber, use_ebayes) {
  base <- if (use_huber) sim$rob else sim$ols
  if (use_ebayes) {
    list(
      ave_expr = base$ave_expr,
      intercept = base$intercept,
      logfc = base$logfc,
      s_raw = base$s,
      s_used = base$s_post,
      s2_raw = base$s2,
      s2_used = base$s2_post,
      su = base$su,
      df_res = base$df_res,
      d0 = base$d0,
      s0 = base$s0,
      s02 = base$s02,
      df_used = base$df_total,
      t_stat = base$t_mod,
      p_val = base$p_mod,
      adj_p = base$fdr_mod,
      b_stat = base$b_mod,
      weights = base$weights
    )
  } else {
    list(
      ave_expr = base$ave_expr,
      intercept = base$intercept,
      logfc = base$logfc,
      s_raw = base$s,
      s_used = base$s,
      s2_raw = base$s2,
      s2_used = base$s2,
      su = base$su,
      df_res = base$df_res,
      d0 = base$d0,
      s0 = base$s0,
      s02 = base$s02,
      df_used = base$df_res,
      t_stat = base$t_ord,
      p_val = base$p_ord,
      adj_p = base$fdr_ord,
      b_stat = base$b_ord,
      weights = base$weights
    )
  }
}

# Single-protein refit (for interactive manual outlier perturbation in Tab 2)
fit_single_protein <- function(y, design, ols_prior, rob_prior) {
  n_s <- length(y)
  p <- ncol(design)
  df_res <- n_s - p

  # OLS fit
  fit_lm <- stats::lm.fit(design, y)
  b_ols <- unname(fit_lm$coefficients)
  r_ols <- fit_lm$residuals
  s_ols <- sqrt(sum(r_ols^2) / df_res)
  su_ols <- sqrt(diag(solve(crossprod(design))))[2]
  s2_post_ols <- if (is.infinite(ols_prior$d0)) {
    ols_prior$s02
  } else {
    (ols_prior$d0 * ols_prior$s02 + df_res * s_ols^2) / (ols_prior$d0 + df_res)
  }
  df_tot_ols <- if (is.infinite(ols_prior$d0)) 1e6 else df_res + ols_prior$d0
  t_ord_ols <- b_ols[2] / (max(s_ols, 1e-8) * su_ols)
  p_ord_ols <- 2 * stats::pt(-abs(t_ord_ols), df = df_res)
  t_mod_ols <- b_ols[2] / (sqrt(s2_post_ols) * su_ols)
  p_mod_ols <- 2 * stats::pt(-abs(t_mod_ols), df = df_tot_ols)

  # Robust M-Huber fit via MASS::rlm (default psi = psi.huber, k = 1.345)
  fit_rlm <- suppressWarnings(MASS::rlm(x = design, y = y, k = huber_k, maxit = 20L))
  b_rob <- unname(stats::coef(fit_rlm))
  r_rob <- as.numeric(y - design %*% b_rob)
  s_rob <- max(fit_rlm$s, 1e-8)
  w_rob <- as.numeric(fit_rlm$w)
  cov_rob <- chol2inv(qr.R(qr(design * sqrt(w_rob))))
  su_rob <- sqrt(diag(cov_rob))[2]

  s2_post_rob <- if (is.infinite(rob_prior$d0)) {
    rob_prior$s02
  } else {
    (rob_prior$d0 * rob_prior$s02 + df_res * s_rob^2) / (rob_prior$d0 + df_res)
  }
  df_tot_rob <- if (is.infinite(rob_prior$d0)) 1e6 else df_res + rob_prior$d0
  t_ord_rob <- b_rob[2] / (s_rob * su_rob)
  p_ord_rob <- 2 * stats::pt(-abs(t_ord_rob), df = df_res)
  t_mod_rob <- b_rob[2] / (sqrt(s2_post_rob) * su_rob)
  p_mod_rob <- 2 * stats::pt(-abs(t_mod_rob), df = df_tot_rob)

  list(
    y = y,
    df_res = df_res,
    ols = list(
      b0 = b_ols[1],
      b1 = b_ols[2],
      resid = r_ols,
      u = r_ols / max(s_ols, 1e-8),
      weights = rep(1, n_s),
      s = s_ols,
      s_post = sqrt(s2_post_ols),
      su = su_ols,
      df_tot = df_tot_ols,
      t_ord = t_ord_ols,
      p_ord = p_ord_ols,
      t_mod = t_mod_ols,
      p_mod = p_mod_ols
    ),
    rob = list(
      b0 = b_rob[1],
      b1 = b_rob[2],
      resid = r_rob,
      u = r_rob / s_rob,
      weights = w_rob,
      s = s_rob,
      s_post = sqrt(s2_post_rob),
      su = su_rob,
      df_tot = df_tot_rob,
      t_ord = t_ord_rob,
      p_ord = p_ord_rob,
      t_mod = t_mod_rob,
      p_mod = p_mod_rob
    )
  )
}

guide_md <- list(
  why_lm_proteomics = "
Em proteômica quantitativa baseada em espectrometria de massas (LFQ, DIA ou TMT), os
dados brutos de intensidade de íons são assimétricos e apresentam variância proporcional
à abundância média. Após **transformação em log<sub>2</sub>** e normalização, os erros
tornam-se aproximadamente aditivos e simétricos, permitindo modelar cada proteína *g*
(*g* = 1, …, *G*) por uma **regressão linear**:

> **y**<sub>*g*</sub> = **X** **β**<sub>*g*</sub> + **ε**<sub>*g*</sub>, &nbsp;&nbsp; onde E(**ε**<sub>*g*</sub>) = **0** e Var(**ε**<sub>*g*</sub>) = **W**<sub>*g*</sub><sup>−1</sup> σ<sub>*g*</sub><sup>2</sup>

À primeira vista, comparar dois grupos (`Controle` vs. `Tratado`) parece exigir apenas um
teste *t* de Student. Na verdade, **o teste *t* com variâncias combinadas é exatamente uma
regressão linear simples com uma variável indicadora** *x*<sub>*i*</sub> ∈ {0, 1}. A grande
vantagem de formular o problema matricialmente no `limma` é tripla:

1. **Velocidade e unificação algébrica:** como a matriz de delineamento **X** é a mesma para
   todas as milhares de proteínas (quando não há dados faltantes), a fatoração QR de **X** é
   calculada **uma única vez** e aplicada a todo o proteoma em milissegundos.
2. **Flexibilidade experimental:** a mesma estrutura `lmFit(Y, design)` acomoda 3 ou mais
   condições, séries temporais/doses contínuas, amostras pareadas do mesmo paciente e
   **correção de efeito de batelada** (*batch*, digestão, plex TMT) bastando adicionar colunas
   a **X** (por exemplo, `~ grupo + batelada`), compartilhando todos os graus de liberdade
   residuais do experimento.
3. **Ponte para o Empirical Bayes e pesos por observação:** o modelo linear entrega
   coeficientes **β̂**<sub>*g*</sub>, desvios não escalonados `stdev.unscaled` e variâncias
   residuais *s*<sub>*g*</sub><sup>2</sup> padronizados para a moderação hierárquica de
   `eBayes()`, além de aceitar pesos **W**<sub>*g*</sub> (como os pesos automáticos de
   **M-Huber** em `method = \"robust\"`).
",
  design_parametrizations = "
No R e no `limma`, existem duas formas equivalentes de escrever a matriz `design` para o
mesmo experimento:

- **1. Parametrização com intercepto (`design <- model.matrix(~ grupo)`):** é a forma mais
  direta para duas condições. A primeira coluna vale `1` para todas as amostras e estima a
  média log<sub>2</sub> do grupo de referência (`Controle`, β<sub>*g*0</sub>). A segunda coluna
  vale `0` no Controle e `1` no Tratado: logo, a **inclinação da reta** β<sub>*g*1</sub> já é
  diretamente a diferença `Tratado − Controle` = **log<sub>2</sub>(Fold Change)**, sem precisar
  de `contrasts.fit()`.
- **2. Parametrização por médias de grupo (`design <- model.matrix(~ 0 + grupo)`):** remove o
  intercepto para que cada coluna estime a média log<sub>2</sub> de um grupo isolado. Em
  seguida, `makeContrasts(Tratado - Controle, levels = design)` e `contrasts.fit(fit, contr)`
  extraem qualquer comparação desejada. Os valores finais de `logFC`, `t`, `P.Value` e
  `adj.P.Val` são **matematicamente idênticos** aos da parametrização com intercepto.
",
  ebayes_defaults = "
Na chamada padrão `eBayes(fit)`, os argumentos assumem:

- `proportion = 0.01`: proporção esperada *a priori* (1%) de proteínas diferencialmente
  abundantes. **Importante:** esse parâmetro afeta **apenas a estatística `B`** (log-odds); ele
  **não altera** *s̃*<sub>*g*</sub><sup>2</sup>, `t`, `P.Value` nem `adj.P.Val`!
- `trend = FALSE`: assume um único prior escalar *s*<sub>0</sub><sup>2</sup> para todas as
  faixas de intensidade. *(Dica prática para proteômica: quando proteínas pouco abundantes
  têm ruído instrumental visivelmente maior que proteínas abundantes no gráfico `plotSA(fit)`,
  ativar `eBayes(fit, trend = TRUE)` — conhecido como **limma-trend** — modela
  *s*<sub>0</sub><sup>2</sup> como função suave de `AveExpr`.)*
- `robust = FALSE`: estima *d*<sub>0</sub> e *s*<sub>0</sub><sup>2</sup> assumindo que todas as
  proteínas seguem a mesma distribuição F escalonada. **Não confunda os dois argumentos
  chamados `robust` no `limma`:**
  - `lmFit(Y, design, method = \"robust\")` usa **regressão M de Huber** *dentro de cada
    proteína* para proteger o `logFC` e *s*<sub>*g*</sub> contra **amostras/réplicas outliers**.
  - `eBayes(fit, robust = TRUE)` (Phipson et al., 2016) protege a estimação dos priors globais
    (*d*<sub>0</sub>, *s*<sub>0</sub><sup>2</sup>) contra **proteínas inteiras hipervariáveis**,
    atribuindo *d*<sub>0,*g*</sub> menor a elas, mas **não corrige** o viés no `logFC` causado
    por uma réplica aberrante se o `lmFit` tiver sido ajustado por mínimos quadrados!
",
  ols_vs_huber_deep = "
Em espectrometria de massas, outliers isolados em uma única corrida LC-MS/MS são comuns:
co-eluição/co-isolamento de íons interferentes, integração falha de pico cromatográfico,
*carry-over* na coluna, perda na digestão tríptica ou imputação imperfeita de um valor
ausente (*missing value*).

- **Por que Mínimos Quadrados (`method = \"ls\"`, padrão) sofre tanto?** O OLS minimiza
  ∑ *r*<sub>*i*</sub><sup>2</sup>. Elevar o resíduo ao quadrado faz com que uma observação 4×
  mais distante contribua **16× mais** para a função custo. Sua função de influência
  ψ(*u*) = *u* é ilimitada: **um único ponto extremo arrasta a reta inteira** (enviesando
  `logFC`) e multiplica a variância residual *s*<sub>*g*</sub><sup>2</sup>, mascarando mudanças
  biológicas genuínas.
- **Como o Estimador M de Huber (`method = \"robust\"`, *k* = 1,345) resolve?** Proposto por
  Peter J. Huber (1964) e implementado via `MASS::rlm`, ele define uma perda híbrida sobre o
  resíduo padronizado *u*<sub>*i*</sub> = *r*<sub>*i*</sub> / σ̂<sub>MAD</sub>
  (onde σ̂<sub>MAD</sub> = mediana(|*r*|) / 0,6745):
  - **No centro (|*u*<sub>*i*</sub>| ≤ 1,345):** a perda é **quadrática**
    (½ *u*<sub>*i*</sub><sup>2</sup>) e o peso da amostra é ***w*<sub>*i*</sub> = 1,00**. A
    constante padrão *k* = 1,345 foi escolhida matematicamente para garantir **95% de
    eficiência assintótica** em relação ao OLS caso os dados sejam perfeitamente normais e
    sem outliers!
  - **Nas caudas (|*u*<sub>*i*</sub>| > 1,345):** a perda passa a crescer apenas **linearmente**
    (*k*|*u*<sub>*i*</sub>| − ½ *k*<sup>2</sup>), travando a influência máxima em ±1,345 e
    atribuindo à amostra suspeita o peso decrescente ***w*<sub>*i*</sub> = 1,345 / |*u*<sub>*i*</sub>|**
    no algoritmo IRLS (*Iteratively Reweighted Least Squares*).
- **Por que `method = \"ls\"` ainda é o padrão do `limma`? (O compromisso em amostras minúsculas):**
  com apenas *n* = 3 réplicas por grupo (*N* = 6), estimar a escala por MAD sem correção para
  graus de liberdade torna `MASS::rlm` ligeiramente otimista (subestimando *s*<sub>*g*</sub> em
  cerca de 10–15% e elevando um pouco a taxa real de falsos positivos), além de não resistir se
  2 de 3 réplicas do mesmo grupo forem discrepantes. A partir de ***n* ≥ 4–5 réplicas por
  grupo**, `lmFit(..., method = \"robust\")` recupera proteínas contaminadas por artefatos de MS
  com ganho expressivo de sensibilidade. *(Experimente variar \"Réplicas por grupo\" na barra
  lateral entre 3 e 8 para observar esse comportamento na tabela de desempenho!)*
",
  references = "
- Smyth GK. Linear models and empirical Bayes methods for assessing differential expression
  in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*.
  2004;3(1):Article 3. doi:10.2202/1544-6115.1027.
- Ritchie ME, Phipson B, Wu D, et al. `limma` powers differential expression analyses for
  RNA-sequencing and microarray studies. *Nucleic Acids Research*. 2015;43(7):e47.
  doi:10.1093/nar/gkv007.
- Huber PJ. Robust estimation of a location parameter. *The Annals of Mathematical Statistics*.
  1964;35(1):73-101. doi:10.1214/aoms/1177703732.
- Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK. Robust hyperparameter estimation
  protects against hypervariable genes and improves power to detect differential expression.
  *The Annals of Applied Statistics*. 2016;10(2):946-963. doi:10.1214/16-AOAS920.
- Kammers K, Cole RN, Tiengwe C, Ruczinski I. Detecting significant changes in protein
  abundance. *EuPA Open Proteomics*. 2015;7:11-19. doi:10.1016/j.euprot.2015.02.002.
- Sticker A, Goeminne L, Martens L, Clement L. Robust summarization and inference in
  proteome-wide label-free quantification. *Molecular & Cellular Proteomics*.
  2020;19(7):1209-1219. doi:10.1074/mcp.RA119.001624.
"
)

ui <- page_sidebar(
  title = "Regressão linear em proteômica com limma: Empirical Bayes e OLS vs. M-Huber",
  theme = bs_theme(version = 5),
  fillable = FALSE,
  sidebar = sidebar(
    width = 345,
    div(
      class = "p-3 rounded border border-primary-subtle bg-primary-subtle fw-semibold",
      input_switch(
        "use_ebayes",
        "1. Moderar variâncias (eBayes)",
        value = TRUE
      )
    ),
    p(
      class = "small text-muted mb-2",
      "Ligado (padrão do limma): encolhe cada s_g² rumo ao prior global s₀² e soma d₀ graus de liberdade.",
      "Desligado: teste t isolado por proteína."
    ),
    div(
      class = "p-3 rounded border border-success-subtle bg-success-subtle fw-semibold",
      input_switch(
        "use_huber",
        "2. Estimador robusto M-Huber",
        value = FALSE
      )
    ),
    p(
      class = "small text-muted mb-2",
      "Desligado (padrão: method = 'ls'): mínimos quadrados ordinários (pesos w = 1).",
      "Ligado (method = 'robust'): regressão M de Huber (k = 1,345), reduzindo o peso de réplicas outliers."
    ),
    uiOutput("active_pipeline_badge"),
    hr(class = "my-2"),
    selectInput(
      "sel_prot",
      "Proteína em foco (ou clique no gráfico)",
      choices = c(
        "P0003: Mudança real + outlier (OLS vs. Huber)" = "P0003",
        "P0001: Variância minúscula (efeito do eBayes)" = "P0001",
        "P0002: Mudança moderada (ganho de gl do eBayes)" = "P0002",
        "P0004: Sem mudança + pico espúrio (viés OLS)" = "P0004"
      ),
      selected = "P0003"
    ),
    accordion(
      open = FALSE,
      accordion_panel(
        "Configurar experimento proteômico",
        sliderInput(
          "n_prot",
          "Proteínas quantificadas (G)",
          min = 500,
          max = 2500,
          value = 1500,
          step = 250
        ),
        sliderInput(
          "reps",
          "Réplicas biológicas por grupo (n)",
          min = 3,
          max = 8,
          value = 4,
          step = 1
        ),
        sliderInput(
          "prop_de",
          "% com mudança biológica real",
          min = 2,
          max = 20,
          value = 8,
          step = 2
        ),
        sliderInput(
          "prop_out",
          "% com 1 réplica outlier (artefato de MS)",
          min = 0,
          max = 25,
          value = 12,
          step = 1
        ),
        sliderInput(
          "out_mag",
          "Magnitude do outlier (unidades de log₂)",
          min = 2.0,
          max = 6.0,
          value = 4.2,
          step = 0.2
        )
      )
    ),
    actionButton("resample", "Nova simulação", class = "btn-outline-secondary"),
    p(
      class = "small text-muted",
      "Dica: clique em qualquer proteína do Volcano Plot para levá-la imediatamente ao laboratório individual da 2ª aba."
    )
  ),
  navset_underline(
    id = "tab",
    nav_panel(
      "Proteoma e Empirical Bayes",
      class = "pt-3",
      layout_column_wrap(
        width = 1 / 3,
        fill = FALSE,
        value_box(
          title = "Verdadeiros positivos (FDR < 0,05)",
          value = textOutput("vb_tp"),
          p(textOutput("vb_tp_sub", inline = TRUE)),
          theme = "primary"
        ),
        value_box(
          title = "Falsos positivos (FDR < 0,05)",
          value = textOutput("vb_fp"),
          p(textOutput("vb_fp_sub", inline = TRUE)),
          theme = "danger"
        ),
        value_box(
          title = "Graus de liberdade e prior (eBayes)",
          value = textOutput("vb_eb"),
          p(textOutput("vb_eb_sub", inline = TRUE)),
          theme = "warning"
        )
      ),
      card(
        full_screen = TRUE,
        height = "590px",
        card_header(textOutput("volcano_title")),
        plotlyOutput("volcano_plot"),
        card_footer(class = "small", textOutput("volcano_footer"))
      ),
      card(
        full_screen = TRUE,
        height = "540px",
        card_header(textOutput("shrink_title")),
        plotlyOutput("shrink_plot"),
        card_footer(
          class = "small",
          "Esquerda: desvio-padrão residual antes (círculos abertos, s_g) e depois da moderação Empirical Bayes (pontos cheios, s̃_g) convergindo para o prior global s₀ (linha tracejada âmbar). Direita: como essa estabilização + ganho de d₀ graus de liberdade transforma os p-valores."
        )
      ),
      card(
        card_header("Comparação das 4 abordagens nos mesmos dados simulados"),
        uiOutput("four_way_summary")
      )
    ),
    nav_panel(
      "OLS vs. M-Huber (Por Proteína)",
      class = "pt-3",
      card(
        class = "bg-light border",
        layout_columns(
          col_widths = c(5, 4, 3),
          div(
            strong(textOutput("prot_banner_title")),
            p(class = "small text-muted mb-0 mt-1", textOutput("prot_banner_story"))
          ),
          div(
            sliderInput(
              "manual_delta",
              "Perturbar manualmente a última réplica do Tratado (Δ log₂)",
              min = -5.5,
              max = 5.5,
              value = 0,
              step = 0.25,
              width = "100%"
            )
          ),
          div(
            class = "d-flex flex-column justify-content-center gap-2 pt-2",
            radioButtons(
              "curve_type",
              "Curva matemática (painel direito)",
              choices = c(
                "Pesos w(u)" = "weight",
                "Perda ρ(u)" = "loss",
                "Influência ψ(u)" = "psi"
              ),
              selected = "weight",
              inline = TRUE
            ),
            actionButton(
              "reset_delta",
              "Zerar perturbação manual",
              class = "btn-sm btn-outline-secondary"
            )
          )
        )
      ),
      layout_column_wrap(
        width = 1 / 2,
        fill = FALSE,
        card(
          full_screen = TRUE,
          height = "520px",
          card_header("Regressão linear na proteína selecionada: OLS (method = 'ls') vs. M-Huber (method = 'robust')"),
          plotlyOutput("single_reg_plot"),
          card_footer(
            class = "small",
            "Eixo X codificado pela matriz de delineamento: x = 0 (Controle) e x = 1 (Tratado). A inclinação β̂₁ de cada reta é exatamente o log₂FC estimado. O número ao lado de cada ponto indica o peso final w_i atribuído por M-Huber."
          )
        ),
        card(
          full_screen = TRUE,
          height = "520px",
          card_header(textOutput("huber_curve_title")),
          plotlyOutput("huber_curve_plot"),
          card_footer(
            class = "small",
            "As linhas tracejadas verticais marcam ±k = ±1,345 desvios-padrão robustos (σ̂_MAD). Os marcadores mostram onde caem os resíduos padronizados u_i = r_i / σ̂_MAD das amostras desta proteína."
          )
        )
      ),
      card(
        card_header("Raio-X numérico da proteína selecionada: Mínimos Quadrados vs. M-Huber (com e sem eBayes)"),
        uiOutput("single_protein_tables")
      )
    ),
    nav_panel(
      "Estrutura do limma e Interpretação",
      class = "pt-3",
      card(
        card_header("1. Como o modelo linear do limma é estruturado em proteômica"),
        markdown(guide_md$why_lm_proteomics),
        uiOutput("design_matrix_demo"),
        markdown(guide_md$design_parametrizations)
      ),
      card(
        card_header("2. Como o Empirical Bayes shrinkage (eBayes) funciona — passo a passo"),
        uiOutput("ebayes_math_explainer"),
        markdown(guide_md$ebayes_defaults)
      ),
      card(
        card_header("3. Interpretando o resultado do limma: anatomia da topTable()"),
        uiOutput("toptable_live_demo")
      ),
      card(
        card_header("4. Resumo essencial: Mínimos Quadrados (OLS) vs. Estimador Robusto M-Huber"),
        markdown(guide_md$ols_vs_huber_deep),
        ref_table(
          c(
            "Aspecto",
            "Mínimos Quadrados — OLS (method = 'ls', padrão)",
            "Estimador M de Huber (method = 'robust')"
          ),
          list(
            c(
              "Critério de ajuste",
              "Minimiza ∑ r_i² (soma dos quadrados dos resíduos)",
              "Minimiza ∑ ρ_H(r_i / σ̂_MAD) via IRLS (MASS::rlm, k = 1,345)"
            ),
            c(
              "Pesos das amostras (w_i)",
              "Fixos e iguais: w_i = 1 para todas as réplicas",
              "w_i = 1 se |u_i| ≤ 1,345; decai como w_i = 1,345 / |u_i| nas caudas"
            ),
            c(
              "Função de influência ψ(u)",
              "Linear e ilimitada (ψ(u) = u): 1 ponto extremo desloca a reta arbitrariamente",
              "Limitada em [−1,345; +1,345]: trava o puxão máximo de qualquer outlier"
            ),
            c(
              "Eficiência em dados normais limpos",
              "100% (estimador não viesado de variância mínima — Gauss-Markov)",
              "95% de eficiência assintótica (perda quase nula quando não há outliers)"
            ),
            c(
              "Efeito de 1 pico espúrio de MS",
              "Enviesa logFC e infla s_g², mascarando proteínas diferenciais reais",
              "Reduz o peso da corrida anômala sem excluí-la manualmente, preservando logFC e s_g"
            ),
            c(
              "Cuidado com poucas réplicas",
              "Mantém controle rigoroso do FDR mesmo com n = 3 por grupo",
              "Com n = 3 (N = 6), a escala via MAD pode subestimar σ; brilha com n ≥ 4–5 por grupo"
            )
          )
        )
      ),
      card(
        card_header("Referências"),
        markdown(guide_md$references)
      )
    )
  )
)

server <- function(input, output, session) {
  sim_data <- reactive({
    input$resample
    simulate_proteomics(
      n_prot = input$n_prot,
      reps = input$reps,
      prop_de = input$prop_de / 100,
      prop_out = input$prop_out / 100,
      out_mag = input$out_mag
    )
  })

  # Keep protein selector synced with archetypes + any clicked protein
  observeEvent(sim_data(), {
    sim <- sim_data()
    cur <- isolate(input$sel_prot)
    base_choices <- c(
      "P0003: Mudança real + outlier (OLS vs. Huber)" = "P0003",
      "P0001: Variância minúscula (efeito do eBayes)" = "P0001",
      "P0002: Mudança moderada (ganho de gl do eBayes)" = "P0002",
      "P0004: Sem mudança + pico espúrio (viés OLS)" = "P0004"
    )
    if (!is.null(cur) && cur %in% sim$proteins && !cur %in% base_choices) {
      idx <- match(cur, sim$proteins)
      tag_de <- if (sim$is_de[idx]) "mudança real" else "sem efeito real"
      tag_out <- if (sim$has_outlier[idx]) ", com outlier" else ""
      extra <- stats::setNames(cur, sprintf("%s (%s%s)", cur, tag_de, tag_out))
      base_choices <- c(base_choices, extra)
    } else if (is.null(cur) || !cur %in% sim$proteins) {
      cur <- "P0003"
    }
    updateSelectInput(session, "sel_prot", choices = base_choices, selected = cur)
  })

  observeEvent(event_data("plotly_click", source = "volcano_src"), {
    clk <- event_data("plotly_click", source = "volcano_src")
    req(!is.null(clk$customdata))
    pid <- as.character(clk$customdata[[1]])
    sim <- sim_data()
    req(pid %in% sim$proteins)

    base_choices <- c(
      "P0003: Mudança real + outlier (OLS vs. Huber)" = "P0003",
      "P0001: Variância minúscula (efeito do eBayes)" = "P0001",
      "P0002: Mudança moderada (ganho de gl do eBayes)" = "P0002",
      "P0004: Sem mudança + pico espúrio (viés OLS)" = "P0004"
    )
    if (!pid %in% base_choices) {
      idx <- match(pid, sim$proteins)
      tag_de <- if (sim$is_de[idx]) "mudança real" else "sem efeito real"
      tag_out <- if (sim$has_outlier[idx]) ", com outlier" else ""
      extra <- stats::setNames(pid, sprintf("%s (%s%s)", pid, tag_de, tag_out))
      base_choices <- c(base_choices, extra)
    }
    updateSelectInput(session, "sel_prot", choices = base_choices, selected = pid)
  })

  observeEvent(input$reset_delta, {
    updateSliderInput(session, "manual_delta", value = 0)
  })

  active_prot_idx <- reactive({
    sim <- sim_data()
    idx <- match(input$sel_prot, sim$proteins)
    if (is.na(idx)) 3L else idx
  })

  active_res <- reactive({
    extract_mode(sim_data(), input$use_huber, input$use_ebayes)
  })

  output$active_pipeline_badge <- renderUI({
    eb <- input$use_ebayes
    hb <- input$use_huber
    if (eb && !hb) {
      cls <- "p-2 rounded bg-primary text-white small"
      lbl <- "Configuração padrão do limma"
      code_txt <- "lmFit(Y, design) |> eBayes()"
    } else if (eb && hb) {
      cls <- "p-2 rounded bg-success text-white small"
      lbl <- "limma com regressão robusta M-Huber"
      code_txt <- "lmFit(Y, design, method = 'robust') |> eBayes()"
    } else if (!eb && !hb) {
      cls <- "p-2 rounded bg-secondary text-white small"
      lbl <- "Regressão OLS / Teste t comum (sem limma)"
      code_txt <- "lm(y ~ grupo) isolado por proteína"
    } else {
      cls <- "p-2 rounded bg-dark text-white small"
      lbl <- "M-Huber isolado (sem moderação eBayes)"
      code_txt <- "MASS::rlm(y ~ grupo) por proteína"
    }
    div(
      class = cls,
      div(class = "fw-semibold", lbl),
      tags$code(class = "text-white", code_txt)
    )
  })

  output$vb_tp <- renderText({
    sim <- sim_data()
    res <- active_res()
    sig <- res$adj_p < alpha
    tp <- sum(sig & sim$is_de)
    tot_de <- sum(sim$is_de)
    sprintf("%d de %d (%s%%)", tp, tot_de, fmt_num(100 * tp / max(1L, tot_de), 1))
  })

  output$vb_tp_sub <- renderText({
    sim <- sim_data()
    res <- active_res()
    sig <- res$adj_p < alpha
    de_out <- sim$is_de & sim$has_outlier
    tp_out <- sum(sig & de_out)
    tot_out <- sum(de_out)
    sprintf(
      "Resgatou %d de %d proteínas reais com outlier",
      tp_out,
      tot_out
    )
  })

  output$vb_fp <- renderText({
    sim <- sim_data()
    res <- active_res()
    sig <- res$adj_p < alpha
    fp <- sum(sig & !sim$is_de)
    sprintf("%d", fp)
  })

  output$vb_fp_sub <- renderText({
    sim <- sim_data()
    res <- active_res()
    sig <- res$adj_p < alpha
    n_sig <- sum(sig)
    fp <- sum(sig & !sim$is_de)
    if (n_sig == 0L) {
      "Nenhuma proteína com FDR < 0,05"
    } else {
      sprintf(
        "FDR real observado: %s%% de %d descobertas (alvo ≤ 5%%)",
        fmt_num(100 * fp / n_sig, 1),
        n_sig
      )
    }
  })

  output$vb_eb <- renderText({
    res <- active_res()
    df_r <- res$df_res[1]
    if (input$use_ebayes) {
      if (is.infinite(res$d0)) {
        sprintf("df = ∞ (d₀ = ∞)")
      } else {
        sprintf(
          "df = %s (%d + %s)",
          fmt_num(df_r + res$d0, 1),
          df_r,
          fmt_num(res$d0, 1)
        )
      }
    } else {
      sprintf("df = %d (sem prior d₀)", df_r)
    }
  })

  output$vb_eb_sub <- renderText({
    res <- active_res()
    if (input$use_ebayes) {
      sprintf(
        "Prior global estimado: s₀ = %s (s₀² = %s)",
        fmt_num(res$s0, 3),
        fmt_num(res$s02, 3)
      )
    } else {
      sprintf(
        "Cada proteína usa apenas s_g isolado (s₀ seria %s)",
        fmt_num(res$s0, 3)
      )
    }
  })

  output$volcano_title <- renderText({
    method_lbl <- if (input$use_huber) "M-Huber (method = 'robust')" else "Mínimos Quadrados (method = 'ls')"
    eb_lbl <- if (input$use_ebayes) "com Empirical Bayes (eBayes)" else "sem Empirical Bayes (t comum)"
    sprintf("Volcano plot do proteoma — %s %s", method_lbl, eb_lbl)
  })

  output$volcano_footer <- renderText({
    sim <- sim_data()
    idx <- active_prot_idx()
    pid <- sim$proteins[idx]
    res <- active_res()
    sprintf(
      "Em destaque dourado: %s (log₂FC = %s | p ajustado = %s). Losangos roxos indicam proteínas verdadeiramente diferenciais que sofreram 1 réplica outlier: alterne o interruptor M-Huber para vê-las subir acima da linha de FDR < 0,05.",
      pid,
      fmt_num(res$logfc[idx], 2),
      fmt_p(res$adj_p[idx])
    )
  })

  output$volcano_plot <- renderPlotly({
    sim <- sim_data()
    res <- active_res()
    sel_idx <- active_prot_idx()

    y_val <- -log10(pmax(res$adj_p, 1e-300))
    sig <- res$adj_p < alpha
    cut_y <- -log10(alpha)
    x_max <- max(abs(res$logfc), 2.5) * 1.08
    y_max <- max(y_val, 3.2) * 1.08

    is_null_ok <- !sim$is_de & !sig
    is_fp <- !sim$is_de & sig
    is_de_clean <- sim$is_de & !sim$has_outlier
    is_de_out <- sim$is_de & sim$has_outlier

    hover_txt <- sprintf(
      paste0(
        "<b>%s</b> (%s%s)<br>",
        "log₂FC estimado = %s (real = %s)<br>",
        "s_g = %s → s_usado = %s | t = %s<br>",
        "P.Value = %s | adj.P.Val (FDR) = %s | B = %s<br>",
        "<i>Clique para inspecionar esta proteína</i>"
      ),
      sim$proteins,
      ifelse(sim$is_de, "Mudança biológica real", "Sem mudança real"),
      ifelse(sim$has_outlier, " + 1 réplica outlier", ""),
      fmt_num(res$logfc, 2),
      fmt_num(sim$true_fc, 2),
      fmt_num(res$s_raw, 3),
      fmt_num(res$s_used, 3),
      fmt_num(res$t_stat, 2),
      fmt_p(res$p_val),
      fmt_p(res$adj_p),
      fmt_num(res$b_stat, 2)
    )

    add_group <- function(p, mask, name, color, symbol = "circle", size = 6.5) {
      idx <- which(mask)
      if (!length(idx)) return(p)
      add_trace(
        p,
        x = res$logfc[idx],
        y = y_val[idx],
        customdata = sim$proteins[idx],
        type = "scatter",
        mode = "markers",
        name = name,
        text = hover_txt[idx],
        hoverinfo = "text",
        marker = list(size = size, color = color, symbol = symbol)
      )
    }

    plot_ly(source = "volcano_src") |>
      add_group(is_null_ok, "Sem efeito real (FDR ≥ 0,05)", col_null, "circle", 5.5) |>
      add_group(is_de_clean, "Mudança real (sem outlier)", col_de_clean, "circle", 7) |>
      add_group(is_de_out, "Mudança real + 1 réplica outlier", col_de_out, "diamond", 8.5) |>
      add_group(is_fp, "Falso positivo (sem efeito, FDR < 0,05)", col_fp, "x", 8) |>
      add_trace(
        x = res$logfc[sel_idx],
        y = y_val[sel_idx],
        customdata = sim$proteins[sel_idx],
        type = "scatter",
        mode = "markers",
        name = sprintf("Em foco (%s)", sim$proteins[sel_idx]),
        text = hover_txt[sel_idx],
        hoverinfo = "text",
        marker = list(
          size = 13,
          symbol = "star",
          color = col_sel_fill,
          line = list(color = col_sel_line, width = 1.6)
        )
      ) |>
      layout(
        xaxis = list(
          title = "log₂(Fold Change) = β̂₁ (Tratado − Controle)",
          range = c(-x_max, x_max),
          zeroline = TRUE,
          zerolinecolor = "#cbd5e1"
        ),
        yaxis = list(
          title = "−log₁₀(adj.P.Val — FDR Benjamini-Hochberg)",
          range = c(-0.08, y_max),
          zeroline = FALSE
        ),
        legend = list(orientation = "h", y = 1.09),
        shapes = list(list(
          type = "line",
          xref = "paper",
          x0 = 0,
          x1 = 1,
          y0 = cut_y,
          y1 = cut_y,
          line = list(dash = "dash", width = 1.5, color = "#334155")
        )),
        annotations = list(list(
          xref = "paper",
          x = 0.99,
          xanchor = "right",
          y = cut_y,
          yanchor = "bottom",
          text = "corte: adj.P.Val (FDR) = 0,05",
          showarrow = FALSE,
          font = list(size = 12, color = "#334155")
        ))
      ) |>
      config(displayModeBar = FALSE)
  })

  output$shrink_title <- renderText({
    res <- active_res()
    if (input$use_ebayes) {
      sprintf(
        "Empirical Bayes shrinkage em ação: variâncias individuais puxadas rumo a s₀ = %s (d₀ = %s)",
        fmt_num(res$s0, 3),
        if (is.infinite(res$d0)) "∞" else fmt_num(res$d0, 1)
      )
    } else {
      "Moderação desligada: cada proteína depende exclusivamente de sua variância bruta s_g"
    }
  })

  output$shrink_plot <- renderPlotly({
    sim <- sim_data()
    base <- if (input$use_huber) sim$rob else sim$ols
    sel_idx <- active_prot_idx()

    # Representative quantile subsample of 85 proteins + the 4 archetypes + selected protein
    ord_s <- order(base$s)
    pick_pos <- unique(round(seq(1, length(ord_s), length.out = 85L)))
    sub_idx <- unique(c(ord_s[pick_pos], 1:4, sel_idx))
    sub_idx <- sub_idx[order(base$s[sub_idx])]
    ranks <- seq_along(sub_idx)

    s_before <- base$s[sub_idx]
    s_after <- if (input$use_ebayes) base$s_post[sub_idx] else base$s[sub_idx]
    s0_val <- base$s0

    seg_x <- as.vector(rbind(ranks, ranks, NA_real_))
    seg_y <- as.vector(rbind(s_before, s_after, NA_real_))
    sel_pos <- match(sel_idx, sub_idx)
    y_top_s <- min(
      max(s_before, s0_val * 2.2) * 1.06,
      max(stats::quantile(base$s, 0.995) * 1.15, s_before[sel_pos] * 1.1)
    )

    p_left <- plot_ly() |>
      add_trace(
        x = seg_x,
        y = seg_y,
        type = "scatter",
        mode = "lines",
        hoverinfo = "skip",
        showlegend = FALSE,
        line = list(color = "rgba(100, 116, 139, 0.45)", width = 1.3)
      ) |>
      add_trace(
        x = ranks,
        y = s_before,
        type = "scatter",
        mode = "markers",
        name = "s_g amostral (antes)",
        hoverinfo = "text",
        text = sprintf(
          "<b>%s</b><br>s_g amostral = %s<br>s̃_g moderado = %s (prior s₀ = %s)",
          sim$proteins[sub_idx],
          fmt_num(s_before, 3),
          fmt_num(base$s_post[sub_idx], 3),
          fmt_num(s0_val, 3)
        ),
        marker = list(
          size = 6.5,
          color = "rgba(255, 255, 255, 0.9)",
          line = list(color = "rgba(71, 85, 105, 0.85)", width = 1.4)
        )
      ) |>
      add_trace(
        x = ranks,
        y = s_after,
        type = "scatter",
        mode = "markers",
        name = if (input$use_ebayes) "s̃_g moderado (eBayes)" else "s_g em uso (sem eBayes)",
        hoverinfo = "text",
        text = sprintf(
          "<b>%s</b><br>Desvio-padrão usado no teste t = %s",
          sim$proteins[sub_idx],
          fmt_num(s_after, 3)
        ),
        marker = list(size = 6.5, color = "rgba(37, 99, 235, 0.88)")
      ) |>
      add_trace(
        x = sel_pos,
        y = s_after[sel_pos],
        type = "scatter",
        mode = "markers",
        showlegend = FALSE,
        hoverinfo = "text",
        text = sprintf(
          "<b>%s (em foco)</b><br>s_g = %s → usado = %s",
          sim$proteins[sel_idx],
          fmt_num(s_before[sel_pos], 3),
          fmt_num(s_after[sel_pos], 3)
        ),
        marker = list(
          size = 12,
          symbol = "star",
          color = col_sel_fill,
          line = list(color = col_sel_line, width = 1.4)
        )
      ) |>
      layout(
        xaxis = list(
          title = "Proteínas ordenadas por s_g amostral (amostra representativa)",
          zeroline = FALSE
        ),
        yaxis = list(
          title = "Desvio-padrão residual (escala log₂)",
          range = c(0, y_top_s),
          zeroline = FALSE
        ),
        shapes = list(list(
          type = "line",
          x0 = 0,
          x1 = max(ranks) + 1,
          y0 = s0_val,
          y1 = s0_val,
          line = list(color = col_prior, width = 2, dash = "dash")
        )),
        annotations = list(list(
          x = 2,
          y = s0_val,
          xanchor = "left",
          yanchor = "bottom",
          text = sprintf("<b>prior s₀ = %s</b>", fmt_num(s0_val, 3)),
          showarrow = FALSE,
          font = list(size = 11, color = "rgb(180, 83, 9)")
        ))
      )

    # Right panel: -log10(P.Value) ordinary t vs moderated eBayes t
    x_p <- -log10(pmax(base$p_ord, 1e-300))
    y_p <- -log10(pmax(base$p_mod, 1e-300))
    lim_p <- min(max(x_p, y_p, 4) * 1.05, 16)

    pt_col_r <- ifelse(
      sim$is_de,
      col_de_clean,
      ifelse(base$s < base$s0 * 0.45, col_fp, col_null)
    )

    p_right <- plot_ly() |>
      add_trace(
        x = c(0, lim_p),
        y = c(0, lim_p),
        type = "scatter",
        mode = "lines",
        showlegend = FALSE,
        hoverinfo = "skip",
        line = list(color = "#94a3b8", dash = "dot", width = 1.5)
      ) |>
      add_trace(
        x = pmin(x_p, lim_p),
        y = pmin(y_p, lim_p),
        type = "scatter",
        mode = "markers",
        showlegend = FALSE,
        hoverinfo = "text",
        text = sprintf(
          "<b>%s</b> (%s)<br>−log₁₀(p) t comum = %s | −log₁₀(p) eBayes = %s<br>s_g = %s → s̃_g = %s",
          sim$proteins,
          ifelse(sim$is_de, "Mudança real", "Sem mudança real"),
          fmt_num(x_p, 2),
          fmt_num(y_p, 2),
          fmt_num(base$s, 3),
          fmt_num(base$s_post, 3)
        ),
        marker = list(size = 5.5, color = pt_col_r)
      ) |>
      add_trace(
        x = min(x_p[sel_idx], lim_p),
        y = min(y_p[sel_idx], lim_p),
        type = "scatter",
        mode = "markers",
        showlegend = FALSE,
        hoverinfo = "text",
        text = sprintf(
          "<b>%s (em foco)</b><br>t comum: p = %s<br>eBayes: p = %s",
          sim$proteins[sel_idx],
          fmt_p(base$p_ord[sel_idx]),
          fmt_p(base$p_mod[sel_idx])
        ),
        marker = list(
          size = 12,
          symbol = "star",
          color = col_sel_fill,
          line = list(color = col_sel_line, width = 1.4)
        )
      ) |>
      layout(
        xaxis = list(
          title = "−log₁₀(P.Value) — Teste t comum (sem eBayes)",
          range = c(-0.1, lim_p),
          zeroline = FALSE
        ),
        yaxis = list(
          title = "−log₁₀(P.Value) — Teste t moderado (eBayes)",
          range = c(-0.1, lim_p),
          zeroline = FALSE
        ),
        annotations = list(
          list(
            x = lim_p * 0.30,
            y = lim_p * 0.88,
            text = "<b>Acima da diagonal:</b><br>ganham evidência (gl + d₀)",
            showarrow = FALSE,
            font = list(size = 11, color = "rgb(29, 78, 216)"),
            bgcolor = "rgba(255,255,255,0.82)"
          ),
          list(
            x = lim_p * 0.72,
            y = lim_p * 0.16,
            text = "<b>Abaixo da diagonal:</b><br>s_g minúsculo penalizado",
            showarrow = FALSE,
            font = list(size = 11, color = "rgb(185, 28, 28)"),
            bgcolor = "rgba(255,255,255,0.82)"
          )
        )
      )

    subplot(p_left, p_right, nrows = 1, margin = 0.06, titleX = TRUE, titleY = TRUE) |>
      layout(legend = list(orientation = "h", y = 1.11)) |>
      config(displayModeBar = FALSE)
  })

  output$four_way_summary <- renderUI({
    sim <- sim_data()
    tot_de <- sum(sim$is_de)
    tot_de_out <- sum(sim$is_de & sim$has_outlier)

    combos <- list(
      list(
        id = "ols_ord",
        active = !input$use_huber && !input$use_ebayes,
        label = "1. OLS + teste t comum (sem eBayes)",
        fdr = sim$ols$fdr_ord,
        d0_txt = "–",
        s0_txt = "–"
      ),
      list(
        id = "ols_eb",
        active = !input$use_huber && input$use_ebayes,
        label = "2. OLS + eBayes (configuração padrão do limma)",
        fdr = sim$ols$fdr_mod,
        d0_txt = if (is.infinite(sim$ols$d0)) "∞" else fmt_num(sim$ols$d0, 1),
        s0_txt = fmt_num(sim$ols$s0, 3)
      ),
      list(
        id = "rob_ord",
        active = input$use_huber && !input$use_ebayes,
        label = "3. M-Huber + teste t comum (sem eBayes)",
        fdr = sim$rob$fdr_ord,
        d0_txt = "–",
        s0_txt = "–"
      ),
      list(
        id = "rob_eb",
        active = input$use_huber && input$use_ebayes,
        label = "4. M-Huber + eBayes (lmFit method = 'robust')",
        fdr = sim$rob$fdr_mod,
        d0_txt = if (is.infinite(sim$rob$d0)) "∞" else fmt_num(sim$rob$d0, 1),
        s0_txt = fmt_num(sim$rob$s0, 3)
      )
    )

    tbl <- tags$table(
      class = "table table-sm align-middle w-auto",
      tags$thead(tags$tr(
        tags$th("Abordagem de modelagem"),
        tags$th(class = "text-end", "Prior s₀"),
        tags$th(class = "text-end", "Prior d₀"),
        tags$th(class = "text-end", "Descobertas (FDR < 0,05)"),
        tags$th(class = "text-end", sprintf("Verdadeiros positivos (de %d)", tot_de)),
        tags$th(class = "text-end", sprintf("Reais c/ outlier resgatados (de %d)", tot_de_out)),
        tags$th(class = "text-end", "Falsos positivos"),
        tags$th(class = "text-end", "FDR observado")
      )),
      tags$tbody(lapply(combos, function(item) {
        sig <- item$fdr < alpha
        n_sig <- sum(sig)
        tp <- sum(sig & sim$is_de)
        tp_out <- sum(sig & sim$is_de & sim$has_outlier)
        fp <- sum(sig & !sim$is_de)
        fdr_obs <- if (n_sig == 0L) "–" else sprintf("%s%%", fmt_num(100 * fp / n_sig, 1))
        sens <- sprintf("%d (%s%%)", tp, fmt_num(100 * tp / max(1L, tot_de), 1))

        tags$tr(
          class = if (item$active) "table-primary fw-semibold" else NULL,
          tags$td(if (item$active) paste0("▸ ", item$label) else item$label),
          tags$td(class = "text-end", item$s0_txt),
          tags$td(class = "text-end", item$d0_txt),
          tags$td(class = "text-end", n_sig),
          tags$td(class = "text-end", sens),
          tags$td(class = "text-end", tp_out),
          tags$td(class = "text-end", fp),
          tags$td(class = "text-end", fdr_obs)
        )
      }))
    )

    note <- sprintf(
      "
**O que observar nesta tabela (com *n* = %d réplicas por grupo e %.0f%% de proteínas com outlier):**

- **Passar da linha 1 para a linha 2 (efeito do `eBayes` no `limma` padrão):** a moderação das
  variâncias aumenta a detecção de proteínas verdadeiramente diferenciais enquanto mantém o FDR
  rigorosamente controlado em torno de 5%%. Contudo, repare na coluna *Reais c/ outlier
  resgatados*: o OLS quase não recupera proteínas que sofreram 1 réplica espúria de MS.
- **Passar da linha 2 para a linha 4 (`method = \"robust\"` com M-Huber):** ao reduzir o peso da
  réplica discrepante, duas coisas melhoram ao mesmo tempo — as proteínas reais contaminadas por
  outlier são resgatadas e o próprio prior global *s*<sub>0</sub> deixa de ser inflado por
  variâncias explodidas. *(Se *n* = 3 réplicas por grupo, observe também o leve aumento no FDR
  observado do M-Huber devido à estimação de escala por MAD em amostras muito pequenas.)*
",
      sim$reps,
      input$prop_out
    )

    tagList(tbl, markdown(note))
  })

  # Single-protein detailed fit (Tab 2)
  single_fit <- reactive({
    sim <- sim_data()
    idx <- active_prot_idx()
    y_vec <- as.numeric(sim$Y[idx, ])
    y_vec[length(y_vec)] <- y_vec[length(y_vec)] + input$manual_delta

    fit_single_protein(
      y = y_vec,
      design = sim$design,
      ols_prior = list(d0 = sim$ols$d0, s02 = sim$ols$s02),
      rob_prior = list(d0 = sim$rob$d0, s02 = sim$rob$s02)
    )
  })

  output$prot_banner_title <- renderText({
    sim <- sim_data()
    idx <- active_prot_idx()
    pid <- sim$proteins[idx]
    if (pid %in% names(archetype_meta)) {
      archetype_meta[[pid]]$title
    } else {
      sprintf(
        "%s — %s%s (log₂FC verdadeiro na simulação = %s)",
        pid,
        if (sim$is_de[idx]) "Mudança biológica real" else "Sem mudança biológica real",
        if (sim$has_outlier[idx]) ", com 1 réplica outlier" else ", sem outlier",
        fmt_num(sim$true_fc[idx], 2)
      )
    }
  })

  output$prot_banner_story <- renderText({
    sim <- sim_data()
    idx <- active_prot_idx()
    pid <- sim$proteins[idx]
    base_txt <- if (pid %in% names(archetype_meta)) {
      archetype_meta[[pid]]$story
    } else {
      paste(
        "Use o controle deslizante ao lado para perturbar a última réplica do grupo Tratado",
        "e comparar como a reta de Mínimos Quadrados (vermelha) e a reta M-Huber (verde-azulada) reagem."
      )
    }
    if (abs(input$manual_delta) > 1e-6) {
      sprintf(
        "%s [Perturbação manual ativa na amostra %s: %s%s unidades de log₂.]",
        base_txt,
        sim$sample_ids[length(sim$sample_ids)],
        if (input$manual_delta > 0) "+" else "",
        fmt_num(input$manual_delta, 2)
      )
    } else {
      base_txt
    }
  })

  output$single_reg_plot <- renderPlotly({
    sim <- sim_data()
    sf <- single_fit()
    n_s <- length(sf$y)
    x_num <- sim$design[, 2]
    # Deterministic small horizontal offset so replicates don't overlap
    jit <- stats::ave(x_num, x_num, FUN = function(v) {
      if (length(v) <= 1L) 0 else seq(-0.075, 0.075, length.out = length(v))
    })
    x_jit <- x_num + jit

    w_h <- sf$rob$weights
    is_down <- w_h < 0.85

    x_line <- c(-0.16, 1.16)
    y_ols_line <- sf$ols$b0 + sf$ols$b1 * x_line
    y_rob_line <- sf$rob$b0 + sf$rob$b1 * x_line

    hover_pts <- sprintf(
      paste0(
        "<b>Amostra %s (%s, x = %d)</b><br>",
        "log₂(Intensidade) = %s<br>",
        "Resíduo OLS = %s (peso OLS = 1,00)<br>",
        "Resíduo M-Huber = %s (u = %s | <b>peso Huber w = %s</b>)"
      ),
      sim$sample_ids,
      as.character(sim$group),
      as.integer(x_num),
      fmt_num(sf$y, 2),
      fmt_num(sf$ols$resid, 2),
      fmt_num(sf$rob$resid, 2),
      fmt_num(sf$rob$u, 2),
      fmt_num(w_h, 2)
    )

    y_pad <- max(0.6, 0.14 * diff(range(c(sf$y, y_ols_line, y_rob_line))))
    yr <- c(
      min(sf$y, y_ols_line, y_rob_line) - y_pad,
      max(sf$y, y_ols_line, y_rob_line) + y_pad
    )

    plot_ly() |>
      add_trace(
        x = x_line,
        y = y_ols_line,
        type = "scatter",
        mode = "lines",
        name = sprintf("OLS (log₂FC = %s)", fmt_num(sf$ols$b1, 2)),
        line = list(color = col_ols, width = 2.6, dash = "dash"),
        hoverinfo = "text",
        text = sprintf(
          "<b>Mínimos Quadrados (OLS)</b><br>ŷ = %s %s %s·x<br>s_g = %s | s̃_g (eBayes) = %s",
          fmt_num(sf$ols$b0, 2),
          if (sf$ols$b1 >= 0) "+" else "−",
          fmt_num(abs(sf$ols$b1), 2),
          fmt_num(sf$ols$s, 3),
          fmt_num(sf$ols$s_post, 3)
        )
      ) |>
      add_trace(
        x = x_line,
        y = y_rob_line,
        type = "scatter",
        mode = "lines",
        name = sprintf("M-Huber (log₂FC = %s)", fmt_num(sf$rob$b1, 2)),
        line = list(color = col_huber, width = 3),
        hoverinfo = "text",
        text = sprintf(
          "<b>Estimador Robusto M-Huber</b><br>ŷ = %s %s %s·x<br>s_g = %s | s̃_g (eBayes) = %s",
          fmt_num(sf$rob$b0, 2),
          if (sf$rob$b1 >= 0) "+" else "−",
          fmt_num(abs(sf$rob$b1), 2),
          fmt_num(sf$rob$s, 3),
          fmt_num(sf$rob$s_post, 3)
        )
      ) |>
      add_trace(
        x = c(0, 1),
        y = c(sf$ols$b0, sf$ols$b0 + sf$ols$b1),
        type = "scatter",
        mode = "markers",
        showlegend = FALSE,
        hoverinfo = "skip",
        marker = list(size = 10, symbol = "diamond-open", color = col_ols, line = list(width = 2))
      ) |>
      add_trace(
        x = c(0, 1),
        y = c(sf$rob$b0, sf$rob$b0 + sf$rob$b1),
        type = "scatter",
        mode = "markers",
        showlegend = FALSE,
        hoverinfo = "skip",
        marker = list(size = 10, symbol = "diamond", color = col_huber)
      ) |>
      add_trace(
        x = x_jit,
        y = sf$y,
        type = "scatter",
        mode = "markers+text",
        name = "Réplicas (rótulo = peso w_i)",
        text = sprintf("w=%s", fmt_num(w_h, 2)),
        textposition = "top center",
        textfont = list(size = 10, color = "#334155"),
        hovertext = hover_pts,
        hovertemplate = "%{hovertext}<extra></extra>",
        marker = list(
          size = 7 + 6 * w_h,
          color = ifelse(is_down, "rgba(245, 158, 11, 0.92)", "rgba(37, 99, 235, 0.88)"),
          line = list(
            color = ifelse(is_down, "rgba(180, 83, 9, 1)", "rgba(30, 64, 175, 1)"),
            width = 1.6
          )
        )
      ) |>
      layout(
        xaxis = list(
          title = "Variável indicadora na matriz design (x)",
          tickvals = c(0, 1),
          ticktext = c("0: Controle (β₀)", "1: Tratado (β₀ + β₁)"),
          range = c(-0.26, 1.26),
          zeroline = FALSE
        ),
        yaxis = list(
          title = "Abundância da proteína — log₂(Intensidade)",
          range = yr,
          zeroline = FALSE
        ),
        legend = list(orientation = "h", y = 1.11)
      ) |>
      config(displayModeBar = FALSE)
  })

  output$huber_curve_title <- renderText({
    switch(
      input$curve_type,
      weight = "Função peso w(u): por que M-Huber reduz automaticamente o peso de outliers",
      loss = "Função de perda ρ(u): quadrática no OLS vs. quadrática-linear em M-Huber",
      psi = "Função de influência ψ(u) = ρ'(u): ilimitada no OLS vs. travada em ±1,345"
    )
  })

  output$huber_curve_plot <- renderPlotly({
    sim <- sim_data()
    sf <- single_fit()
    u_pts <- sf$rob$u
    u_lim <- max(4.5, min(max(abs(u_pts)) * 1.12, 18))
    u_grid <- seq(-u_lim, u_lim, length.out = 401L)

    if (identical(input$curve_type, "weight")) {
      y_ols <- rep(1, length(u_grid))
      y_hub <- pmin(1, huber_k / pmax(abs(u_grid), 1e-12))
      pts_y_hub <- sf$rob$weights
      y_title <- "Peso atribuído à observação — w(u)"
      yr <- c(-0.04, 1.15)
    } else if (identical(input$curve_type, "loss")) {
      y_ols <- 0.5 * u_grid^2
      y_hub <- ifelse(
        abs(u_grid) <= huber_k,
        0.5 * u_grid^2,
        huber_k * abs(u_grid) - 0.5 * huber_k^2
      )
      pts_y_hub <- ifelse(
        abs(u_pts) <= huber_k,
        0.5 * u_pts^2,
        huber_k * abs(u_pts) - 0.5 * huber_k^2
      )
      y_title <- "Custo / Perda — ρ(u)"
      yr <- c(-0.3, max(y_hub) * 1.35)
    } else {
      y_ols <- u_grid
      y_hub <- pmax(-huber_k, pmin(huber_k, u_grid))
      pts_y_hub <- pmax(-huber_k, pmin(huber_k, u_pts))
      y_title <- "Influência sobre a estimativa — ψ(u)"
      yr <- c(-min(u_lim, 5.5), min(u_lim, 5.5))
    }

    is_out_u <- abs(u_pts) > huber_k

    plot_ly() |>
      add_trace(
        x = u_grid,
        y = y_ols,
        type = "scatter",
        mode = "lines",
        name = "OLS (Mínimos Quadrados)",
        line = list(color = col_ols, width = 2.3, dash = "dash")
      ) |>
      add_trace(
        x = u_grid,
        y = y_hub,
        type = "scatter",
        mode = "lines",
        name = "M-Huber (k = 1,345)",
        line = list(color = col_huber, width = 3)
      ) |>
      add_trace(
        x = u_pts,
        y = pts_y_hub,
        type = "scatter",
        mode = "markers",
        name = "Amostras desta proteína",
        hoverinfo = "text",
        text = sprintf(
          "<b>%s (%s)</b><br>Resíduo padronizado u = %s<br>Peso de Huber w = %s (%s)",
          sim$sample_ids,
          as.character(sim$group),
          fmt_num(u_pts, 2),
          fmt_num(sf$rob$weights, 2),
          ifelse(is_out_u, "cauda linear: peso reduzido", "região central: peso total 1,00")
        ),
        marker = list(
          size = 10,
          color = ifelse(is_out_u, "rgba(245, 158, 11, 0.95)", "rgba(37, 99, 235, 0.90)"),
          line = list(color = "#0f172a", width = 1.2)
        )
      ) |>
      layout(
        xaxis = list(
          title = "Resíduo padronizado u_i = r_i / σ̂_MAD",
          range = c(-u_lim, u_lim),
          zeroline = TRUE,
          zerolinecolor = "#cbd5e1"
        ),
        yaxis = list(
          title = y_title,
          range = yr,
          zeroline = TRUE,
          zerolinecolor = "#cbd5e1"
        ),
        legend = list(orientation = "h", y = 1.11),
        shapes = list(
          list(
            type = "line",
            yref = "paper",
            x0 = -huber_k,
            x1 = -huber_k,
            y0 = 0,
            y1 = 1,
            line = list(dash = "dot", width = 1.5, color = "#64748b")
          ),
          list(
            type = "line",
            yref = "paper",
            x0 = huber_k,
            x1 = huber_k,
            y0 = 0,
            y1 = 1,
            line = list(dash = "dot", width = 1.5, color = "#64748b")
          )
        ),
        annotations = list(
          list(
            x = 0,
            yref = "paper",
            y = 0.98,
            yanchor = "top",
            text = "<b>|u| ≤ 1,345</b><br>perda quadrática (w = 1)",
            showarrow = FALSE,
            font = list(size = 10.5, color = "#334155"),
            bgcolor = "rgba(255,255,255,0.82)"
          )
        )
      ) |>
      config(displayModeBar = FALSE)
  })

  output$single_protein_tables <- renderUI({
    sim <- sim_data()
    idx <- active_prot_idx()
    sf <- single_fit()

    comp_tbl <- tags$table(
      class = "table table-sm align-middle w-auto",
      tags$thead(tags$tr(
        tags$th("Estimador linear"),
        tags$th(class = "text-end", "β̂₀ (Controle)"),
        tags$th(class = "text-end", "β̂₁ = log₂FC"),
        tags$th(class = "text-end", "Fold Change (2^β̂₁)"),
        tags$th(class = "text-end", "s_g (bruto)"),
        tags$th(class = "text-end", "s̃_g (pós-eBayes)"),
        tags$th(class = "text-end border-start ps-3", "t comum (p nominal)"),
        tags$th(class = "text-end", "t moderado eBayes (P.Value)")
      )),
      tags$tbody(
        tags$tr(
          class = if (!input$use_huber) "table-danger fw-semibold" else NULL,
          tags$td("Mínimos Quadrados — OLS (method = 'ls')"),
          tags$td(class = "text-end", fmt_num(sf$ols$b0, 2)),
          tags$td(class = "text-end", fmt_num(sf$ols$b1, 2)),
          tags$td(class = "text-end", paste0(fmt_num(2^sf$ols$b1, 2), "×")),
          tags$td(class = "text-end", fmt_num(sf$ols$s, 3)),
          tags$td(class = "text-end", fmt_num(sf$ols$s_post, 3)),
          tags$td(
            class = "text-end border-start ps-3",
            sprintf("%s (p = %s)", fmt_num(sf$ols$t_ord, 2), fmt_p(sf$ols$p_ord))
          ),
          tags$td(
            class = "text-end",
            sprintf("%s (p = %s)", fmt_num(sf$ols$t_mod, 2), fmt_p(sf$ols$p_mod))
          )
        ),
        tags$tr(
          class = if (input$use_huber) "table-success fw-semibold" else NULL,
          tags$td("Estimador Robusto M-Huber (method = 'robust')"),
          tags$td(class = "text-end", fmt_num(sf$rob$b0, 2)),
          tags$td(class = "text-end", fmt_num(sf$rob$b1, 2)),
          tags$td(class = "text-end", paste0(fmt_num(2^sf$rob$b1, 2), "×")),
          tags$td(class = "text-end", fmt_num(sf$rob$s, 3)),
          tags$td(class = "text-end", fmt_num(sf$rob$s_post, 3)),
          tags$td(
            class = "text-end border-start ps-3",
            sprintf("%s (p = %s)", fmt_num(sf$rob$t_ord, 2), fmt_p(sf$rob$p_ord))
          ),
          tags$td(
            class = "text-end",
            sprintf("%s (p = %s)", fmt_num(sf$rob$t_mod, 2), fmt_p(sf$rob$p_mod))
          )
        )
      )
    )

    weights_tbl <- tags$table(
      class = "table table-sm align-middle w-auto mt-2",
      tags$thead(tags$tr(
        c(
          list(tags$th("Métrica por amostra")),
          lapply(sim$sample_ids, \(s) tags$th(class = "text-end", s))
        )
      )),
      tags$tbody(
        tags$tr(c(
          list(tags$td("log₂(Intensidade)")),
          lapply(sf$y, \(v) tags$td(class = "text-end", fmt_num(v, 2)))
        )),
        tags$tr(c(
          list(tags$td("Resíduo padronizado M-Huber (u_i)")),
          lapply(sf$rob$u, \(u) tags$td(class = "text-end", fmt_num(u, 2)))
        )),
        tags$tr(c(
          list(tags$td(tags$strong("Peso final M-Huber (w_i)"))),
          lapply(sf$rob$weights, function(w) {
            tags$td(
              class = if (w < 0.85) "text-end text-warning-emphasis fw-bold bg-warning-subtle" else "text-end",
              fmt_num(w, 2)
            )
          })
        ))
      )
    )

    tagList(
      p(
        class = "small text-muted mb-2",
        sprintf(
          "Valor biológico real simulado para %s: log₂FC verdadeiro = %s (razão real = %s×). Amostras com |u_i| > 1,345 recebem destaque em amarelo na tabela de pesos.",
          sim$proteins[idx],
          fmt_num(sim$true_fc[idx], 2),
          fmt_num(2^sim$true_fc[idx], 2)
        )
      ),
      comp_tbl,
      weights_tbl
    )
  })

  # Tab 3 dynamic educational blocks
  output$design_matrix_demo <- renderUI({
    sim <- sim_data()
    idx <- active_prot_idx()
    pid <- sim$proteins[idx]
    y_vec <- sim$Y[idx, ]

    design_rows <- lapply(seq_along(sim$sample_ids), function(i) {
      tags$tr(
        tags$td(tags$code(sim$sample_ids[i])),
        tags$td(as.character(sim$group[i])),
        tags$td(class = "text-end font-monospace", sim$design[i, 1]),
        tags$td(class = "text-end font-monospace", sim$design[i, 2]),
        tags$td(class = "text-end font-monospace", fmt_num(y_vec[i], 2))
      )
    })

    code_pipeline <- paste(
      "# 1. Matriz Y: proteínas nas linhas (G) x amostras nas colunas (N), em escala log2",
      "grupo <- factor(rep(c('Controle', 'Tratado'), each = n_replicas),",
      "                levels = c('Controle', 'Tratado'))",
      "design <- model.matrix(~ grupo)",
      "",
      "# 2. Ajuste linear por proteína:",
      "#    Configuração padrão (Mínimos Quadrados - OLS):",
      "fit_ols <- lmFit(Y, design)                     # method = 'ls' (padrão)",
      "#    Alternativa robusta contra réplicas outliers (M-Huber, k = 1.345):",
      "fit_rob <- lmFit(Y, design, method = 'robust')  # via MASS::rlm",
      "",
      "# 3. Moderação Empirical Bayes das variâncias (configurações padrão):",
      "fit_ols <- eBayes(fit_ols)  # proportion = 0.01, trend = FALSE, robust = FALSE",
      "",
      "# 4. Tabela final ordenada para o coeficiente 'grupoTratado' (coluna 2):",
      "resultados <- topTable(fit_ols, coef = 'grupoTratado', number = Inf, adjust.method = 'BH')",
      sep = "\n"
    )

    layout_columns(
      col_widths = c(5, 7),
      div(
        p(
          class = "small fw-semibold mb-1",
          sprintf("Matriz design (X) e vetor y da proteína %s nesta simulação:", pid)
        ),
        tags$table(
          class = "table table-sm align-middle w-auto",
          tags$thead(tags$tr(
            tags$th("Amostra"),
            tags$th("Grupo"),
            tags$th(class = "text-end", "(Intercept)"),
            tags$th(class = "text-end", "grupoTratado"),
            tags$th(class = "text-end", sprintf("y (%s)", pid))
          )),
          tags$tbody(design_rows)
        )
      ),
      div(
        p(class = "small fw-semibold mb-1", "Código R equivalente no pacote limma:"),
        tags$pre(
          class = "p-3 rounded bg-dark text-light small mb-0",
          tags$code(code_pipeline)
        )
      )
    )
  })

  output$ebayes_math_explainer <- renderUI({
    sim <- sim_data()
    idx <- active_prot_idx()
    pid <- sim$proteins[idx]
    base <- if (input$use_huber) sim$rob else sim$ols
    df_r <- base$df_res[idx]
    d0_val <- base$d0
    s02_val <- base$s02
    s2_g <- base$s2[idx]
    s2_p <- base$s2_post[idx]
    w_prior <- if (is.infinite(d0_val)) 1 else d0_val / (d0_val + df_r)
    w_sample <- 1 - w_prior

    intro_txt <- sprintf(
      "
Em proteômica, raramente dispomos de dezenas de réplicas: com ***n* = %d** amostras por grupo,
cada proteína isolada possui apenas ***d*<sub>*g*</sub> = *N* − *p* = %d** graus de liberdade
residuais. Com tão pouca informação por proteína, *s*<sub>*g*</sub><sup>2</sup> oscila muito
por puro acaso — fabricando falsos positivos onde *s*<sub>*g*</sub><sup>2</sup> calhou de ser
minúsculo (como em `P0001`) e tirando poder estatístico onde *s*<sub>*g*</sub><sup>2</sup> foi
superestimado (como em `P0002`).

O modelo hierárquico de **Gordon Smyth (2004)** resolve esse impasse **emprestando informação
entre todas as %d proteínas do experimento**. Assume-se que as variâncias reais
σ<sub>*g*</sub><sup>2</sup> vêm de uma distribuição *a priori* qui-quadrado inversa escalonada
com variância típica ***s*<sub>0</sub><sup>2</sup>** e ***d*<sub>0</sub>** graus de liberdade
*a priori* — estimados diretamente dos dados (`fitFDist`) a partir da média e da dispersão de
log(*s*<sub>*g*</sub><sup>2</sup>):
",
      sim$reps,
      df_r,
      length(sim$proteins)
    )

    eq_box <- div(
      class = "p-3 my-2 rounded border bg-light",
      div(
        class = "fw-semibold mb-2",
        "Equações centrais do eBayes() no limma:"
      ),
      tags$ul(
        class = "mb-2",
        tags$li(
          HTML(
            "<b>Variância posterior moderada:</b> &nbsp; <i>s̃</i><sub><i>g</i></sub><sup>2</sup> = (<i>d</i><sub>0</sub> · <i>s</i><sub>0</sub><sup>2</sup> + <i>d<sub>g</sub></i> · <i>s<sub>g</sub></i><sup>2</sup>) / (<i>d</i><sub>0</sub> + <i>d<sub>g</sub></i>)"
          )
        ),
        tags$li(
          HTML(
            "<b>Estatística <i>t</i> moderada:</b> &nbsp; <i>t̃<sub>g</sub></i> = β̂<sub><i>g</i>1</sub> / (<i>s̃<sub>g</sub></i> · √<i>v</i><sub><i>g</i>1</sub>), &nbsp; avaliada na distribuição <i>t</i> com <b><i>d<sub>g</sub></i> + <i>d</i><sub>0</sub></b> graus de liberdade!"
          )
        )
      ),
      div(
        class = "small text-muted",
        HTML(sprintf(
          "<b>Exemplo ao vivo na proteína %s (%s):</b> o prior global vale <i>s</i><sub>0</sub><sup>2</sup> = <b>%s</b> (com <i>d</i><sub>0</sub> = <b>%s</b>) e a variância individual vale <i>s<sub>g</sub></i><sup>2</sup> = <b>%s</b> (com <i>d<sub>g</sub></i> = <b>%d</b>). Logo, <i>s̃<sub>g</sub></i><sup>2</sup> combina <b>%s%%</b> do prior global com <b>%s%%</b> da proteína individual, resultando em <i>s̃<sub>g</sub></i><sup>2</sup> = <b>%s</b> (<i>s̃<sub>g</sub></i> = <b>%s</b>) e elevando os graus de liberdade do teste <i>t</i> de <b>%d</b> para <b>%s</b>.",
          pid,
          if (input$use_huber) "M-Huber" else "OLS",
          fmt_num(s02_val, 4),
          if (is.infinite(d0_val)) "∞" else fmt_num(d0_val, 2),
          fmt_num(s2_g, 4),
          df_r,
          fmt_num(100 * w_prior, 1),
          fmt_num(100 * w_sample, 1),
          fmt_num(s2_p, 4),
          fmt_num(sqrt(s2_p), 3),
          df_r,
          if (is.infinite(d0_val)) "∞" else fmt_num(df_r + d0_val, 1)
        ))
      )
    )

    tagList(markdown(intro_txt), eq_box)
  })

  output$toptable_live_demo <- renderUI({
    sim <- sim_data()
    res <- active_res()
    ord <- order(res$p_val, -abs(res$t_stat))[seq_len(min(8L, length(sim$proteins)))]

    live_tbl <- tags$table(
      class = "table table-sm align-middle w-auto",
      tags$thead(tags$tr(
        tags$th("ID"),
        tags$th(class = "text-end", "logFC"),
        tags$th(class = "text-end", "AveExpr"),
        tags$th(class = "text-end", "t"),
        tags$th(class = "text-end", "P.Value"),
        tags$th(class = "text-end", "adj.P.Val"),
        tags$th(class = "text-end", "B"),
        tags$th(class = "border-start ps-3", "Verdade na simulação")
      )),
      tags$tbody(lapply(ord, function(i) {
        truth_lbl <- paste0(
          if (sim$is_de[i]) sprintf("Mudança real (%s)", fmt_num(sim$true_fc[i], 2)) else "Sem efeito real (falso positivo)",
          if (sim$has_outlier[i]) " • c/ outlier" else ""
        )
        tags$tr(
          class = if (!sim$is_de[i]) "table-danger" else NULL,
          tags$td(tags$code(sim$proteins[i])),
          tags$td(class = "text-end font-monospace", fmt_num(res$logfc[i], 2)),
          tags$td(class = "text-end font-monospace", fmt_num(res$ave_expr[i], 2)),
          tags$td(class = "text-end font-monospace", fmt_num(res$t_stat[i], 2)),
          tags$td(class = "text-end font-monospace", fmt_p(res$p_val[i])),
          tags$td(class = "text-end font-monospace fw-semibold", fmt_p(res$adj_p[i])),
          tags$td(class = "text-end font-monospace", fmt_num(res$b_stat[i], 2)),
          tags$td(class = "border-start ps-3 small", truth_lbl)
        )
      }))
    )

    col_guide <- ref_table(
      c("Coluna da topTable()", "Como é calculada", "Como interpretar na prática"),
      list(
        c(
          "logFC",
          "Coeficiente β̂₁ do contraste em escala log₂ (Tratado − Controle)",
          "Tamanho e direção do efeito: +1 = dobro (2×), −1 = metade (0,5×), 0 = sem alteração"
        ),
        c(
          "AveExpr",
          "Média de log₂(Intensidade) da proteína em todas as N amostras",
          "Indica a faixa de abundância do sinal no espectrômetro de massas (útil para checar viés de intensidade)"
        ),
        c(
          "t",
          "Estatística t moderada: logFC / (s̃_g · stdev.unscaled)",
          "Razão sinal-ruído estabilizada pelo Empirical Bayes (não é o t de Student isolado)"
        ),
        c(
          "P.Value",
          "p-valor bilateral na distribuição t com d_g + d₀ graus de liberdade",
          "Evidência individual antes de corrigir pelos milhares de proteínas testadas — não usar sozinho como corte!"
        ),
        c(
          "adj.P.Val",
          "P.Value ajustado por Benjamini-Hochberg (padrão adjust.method = 'BH')",
          "Taxa de falsas descobertas (FDR) esperada: adj.P.Val < 0,05 controla em ≤ 5% a fração esperada de falsos positivos na lista"
        ),
        c(
          "B",
          "Log-odds posterior ln[P(DE | dados) / P(não DE | dados)] assumindo proportion = 0,01",
          "B = 0 equivale a 50% de chance posterior SE 1% do proteoma mudar; serve para ordenar candidatos, mas prefira decidir por adj.P.Val e |logFC|"
        )
      )
    )

    tagList(
      p(
        class = "small text-muted mb-2",
        "Amostra ao vivo das 8 proteínas no topo da topTable() para a combinação atual dos interruptores da barra lateral:"
      ),
      live_tbl,
      h6(class = "mt-3", "Guia rápido de cada coluna retornada por topTable()"),
      col_guide
    )
  })
}

shinyApp(ui, server)
