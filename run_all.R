# =============================================================================
# run_all.R — reproduces every result in
#   Benmammar A, Benghalem A, "Electricity consumption and economic growth in the
#   Arab world: spatial panel evidence, 1990-2024", SN Business & Economics.
#
# Usage, from the repository folder:   Rscript run_all.R
# Input:  data/  (raw downloads, see README.md)
# Output: data/clean/, weights/, output/tables/, output/figures/
# Requires R >= 4.3 with MASS, numDeriv, jsonlite, readxl, plm, ggplot2, sf.
# Runs in about 75 minutes on two cores (bootstrap and Monte Carlo steps).
# =============================================================================
a <- commandArgs(FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
root <- if (length(f)) normalizePath(dirname(f)) else getwd()
suppressPackageStartupMessages({ library(MASS); library(numDeriv); library(jsonlite); library(readxl); library(plm); library(ggplot2); library(sf) })
for (d in c("data/clean", "weights", "output/tables", "output/figures")) dir.create(file.path(root, d), showWarnings = FALSE, recursive = TRUE)
section <- function(title, expr) { cat("\n>>>", title, "\n"); invisible(expr) }


# ============================== 1. Functions ==============================
# =============================================================================
# 00_functions.R — maximum-likelihood spatial panel estimators and tests
# Article 1 (Arab-18 and North Africa-5): electricity consumption and output
#
# Model (balanced panel, N units, T years, data stacked t-outer / i-inner):
#   y_t = rho*W y_t + X_t b + W X_t theta + mu + tau_t + u_t ,  u_t = lambda*W u_t + e_t
#   e_t ~ N(0, s2 I_N)
# SAR: lambda=0, theta=0 | SEM: rho=0, theta=0 | SAC: theta=0 | SDM: lambda=0
#
# Fixed effects (FE): within transformation of y, Wy, X, WX (Elhorst 2010,
#   2014; same likelihood as Stata xsmle `fe`), optional Lee-Yu (2010) correction.
# Random effects (RE): mu_i ~ N(0, s2mu), remainder spatially filtered
#   (Baltagi-Song-Koh 2003 form; xsmle `re`). Exact Gaussian likelihood via the
#   spectral decomposition Omega = Jbar⊗(T s2mu I + s2 C) + E⊗(s2 C), C=(B'B)^-1.
# Standard errors: inverse of the numerical Hessian of the full log-likelihood.
# All code written for this project; cross-checked against R::splm in 02_*.R.
# =============================================================================
suppressPackageStartupMessages({ library(MASS); library(numDeriv) })

row_std <- function(B) { rs <- rowSums(B); W <- B; W[rs > 0, ] <- B[rs > 0, ] / rs[rs > 0]; W }

# ---- panel helpers ----------------------------------------------------------
# d must contain id, year; returned sorted year-outer / id-inner in `ids` order
panel_sort <- function(d, ids) {
  d <- d[d$id %in% ids, ]
  d$id <- factor(d$id, levels = ids)
  d <- d[order(d$year, d$id), ]; d$id <- as.character(d$id); rownames(d) <- NULL
  yrs <- sort(unique(d$year))
  stopifnot(nrow(d) == length(ids) * length(yrs))       # balanced panel required
  d
}
splag <- function(v, W, N) { Tt <- length(v) / N; as.vector(W %*% matrix(v, N, Tt)) }
demean <- function(v, N, effect) {
  Tt <- length(v) / N; M <- matrix(v, N, Tt)               # rows = units, cols = years
  if (effect == "individual") M <- M - rowMeans(M)
  if (effect == "time")       M <- sweep(M, 2, colMeans(M))
  if (effect == "twoways")    M <- M - rowMeans(M) - rep(colMeans(M), each = N) + mean(M)
  as.vector(M)
}

# ---- core likelihood --------------------------------------------------------
# p: list(beta, rho, lambda, ls2, ls2mu)
make_design <- function(d, W, xvars, durbin, N) {
  X <- as.matrix(d[, xvars, drop = FALSE])
  if (durbin) { WX <- apply(X, 2, splag, W = W, N = N); colnames(WX) <- paste0("W_", xvars); X <- cbind(X, WX) }
  X
}

ll_fe <- function(beta, rho, lambda, s2, y, Wy, X, W, N, ev, LeeYu = FALSE, Teff = NULL) {
  Tt <- length(y) / N; if (is.null(Teff)) Teff <- Tt
  r  <- y - rho * Wy - as.vector(X %*% beta)
  if (lambda != 0) r <- r - lambda * splag(r, W, N)
  n_eff <- N * Teff
  -n_eff / 2 * log(2 * pi * s2) + Teff * sum(log(1 - rho * ev)) + Teff * sum(log(1 - lambda * ev)) -
    sum(r^2) / (2 * s2)
}

re_parts <- function(lambda, s2, s2mu, W, N, Tt) {
  B <- diag(N) - lambda * W
  C <- solve(crossprod(B))                                # (B'B)^-1
  M2 <- s2 * C; M1 <- Tt * s2mu * diag(N) + M2
  e1 <- eigen((M1 + t(M1)) / 2, symmetric = TRUE); e2 <- eigen((M2 + t(M2)) / 2, symmetric = TRUE)
  list(ldM1 = sum(log(e1$values)), ldM2 = sum(log(e2$values)),
       iS1 = e1$vectors %*% diag(1 / sqrt(e1$values), N) %*% t(e1$vectors),
       iS2 = e2$vectors %*% diag(1 / sqrt(e2$values), N) %*% t(e2$vectors))
}
re_transform <- function(Z, parts, N, Tt) {      # Omega^{-1/2} Z (Z: NT x k)
  Z <- as.matrix(Z); out <- matrix(0, nrow(Z), ncol(Z))
  for (k in seq_len(ncol(Z))) {
    M <- matrix(Z[, k], N, Tt); mb <- rowMeans(M)
    out[, k] <- as.vector(sweep(parts$iS2 %*% (M - mb), 1, as.vector(parts$iS1 %*% mb), "+"))
  }
  out
}
ll_re <- function(beta, rho, lambda, s2, s2mu, y, Wy, X, W, N, ev) {
  Tt <- length(y) / N
  e <- y - rho * Wy - as.vector(X %*% beta)
  P <- re_parts(lambda, s2, s2mu, W, N, Tt)
  et <- re_transform(e, P, N, Tt)
  -N * Tt / 2 * log(2 * pi) - 0.5 * (P$ldM1 + (Tt - 1) * P$ldM2) +
    Tt * sum(log(1 - rho * ev)) - 0.5 * sum(et^2)
}

# ---- estimator --------------------------------------------------------------
# model: "OLS","FE","RE","SAR","SEM","SAC","SDM","SDEM"; re: TRUE for random effects
sp_fit <- function(d, W, ids, model = "SAR", re = FALSE, effect = "individual",
                   yvar = "ly", xvars = c("lk", "ll", "lelc"), LeeYu = FALSE) {
  d <- panel_sort(d, ids); N <- length(ids); Tt <- nrow(d) / N; n <- nrow(d)
  ev <- Re(eigen(W, only.values = TRUE)$values)
  lo <- 1 / min(ev) + 1e-4; hi <- 1 - 1e-4
  has_rho <- model %in% c("SAR", "SAC", "SDM"); has_lam <- model %in% c("SEM", "SAC", "SDEM")
  durbin  <- model %in% c("SDM", "SDEM")
  y  <- d[[yvar]]; Wy <- splag(y, W, N)
  X  <- make_design(d, W, xvars, durbin, N)

  if (model == "OLS") {                               # pooled OLS with intercept
    m <- lm(y ~ X); b <- coef(m); names(b) <- c("(Intercept)", colnames(X))
    s2 <- sum(residuals(m)^2) / n
    return(structure(list(model = "OLS", re = FALSE, effect = "none", coef = b, vcov = vcov(m),
           logLik = as.numeric(logLik(m)), k = length(b) + 1, n = n, N = N, T = Tt,
           R2 = summary(m)$r.squared, resid = residuals(m), s2 = s2, data = d, W = W, ids = ids), class = "spfit"))
  }

  if (!re) {
    # ---------------- fixed effects (within) ----------------
    yt <- demean(y, N, effect); Wyt <- demean(Wy, N, effect)
    Xt <- apply(X, 2, demean, N = N, effect = effect); colnames(Xt) <- colnames(X)
    Teff <- if (LeeYu && effect == "individual") Tt - 1 else Tt
    conc <- function(th) {                              # concentrated LL in (rho, lambda)
      rho <- if (has_rho) th[1] else 0; lam <- if (has_lam) th[length(th)] else 0
      ys <- yt - rho * Wyt; Xs <- Xt
      if (lam != 0) { ys <- ys - lam * splag(ys, W, N); Xs <- Xs - lam * apply(Xs, 2, splag, W = W, N = N) }
      b <- qr.coef(qr(Xs), ys); r <- ys - Xs %*% b; s2 <- sum(r^2) / (N * Teff)
      list(ll = ll_fe(b, rho, lam, s2, yt, Wyt, Xt, W, N, ev, Teff = Teff), b = b, s2 = s2)
    }
    np <- has_rho + has_lam
    if (np == 0) th <- numeric(0)
    else if (np == 1) th <- optimize(function(t) -conc(t)$ll, c(lo, hi))$minimum
    else {
      best <- NULL
      for (s in list(c(0, 0), c(0.3, -0.3), c(-0.3, 0.3), c(0.5, 0.5), c(-0.5, -0.5))) {
        o <- optim(s, function(t) -conc(t)$ll, method = "L-BFGS-B", lower = c(lo, lo), upper = c(hi, hi))
        if (is.null(best) || o$value < best$value) best <- o
      }
      th <- best$par
    }
    cc <- conc(th); rho <- if (has_rho) th[1] else 0; lam <- if (has_lam) th[length(th)] else 0
    beta <- as.vector(cc$b); names(beta) <- colnames(X)
    full <- function(p) {
      kb <- length(beta); b <- p[1:kb]; i <- kb
      r_ <- if (has_rho) { i <- i + 1; p[i] } else 0
      l_ <- if (has_lam) { i <- i + 1; p[i] } else 0
      ll_fe(b, r_, l_, exp(p[i + 1]), yt, Wyt, Xt, W, N, ev, Teff = Teff)
    }
    p0 <- c(beta, if (has_rho) rho, if (has_lam) lam, log(cc$s2))
    pn <- c(names(beta), if (has_rho) "rho", if (has_lam) "lambda", "log_s2")
    H  <- numDeriv::hessian(full, p0); V <- tryCatch(solve(-H), error = function(e) MASS::ginv(-H))
    dimnames(V) <- list(pn, pn); names(p0) <- pn
    keep <- pn != "log_s2"
    fitted <- as.vector(yt - (yt - rho * Wyt - Xt %*% beta))
    r_ <- yt - rho * Wyt - as.vector(Xt %*% beta)
    R2w <- 1 - sum((r_ - lam * splag(r_, W, N))^2) / sum((yt - mean(yt))^2)
    k <- length(beta) + has_rho + has_lam + 1
    return(structure(list(model = model, re = FALSE, effect = effect, coef = p0[keep], vcov = V[keep, keep],
      logLik = cc$ll, k = k, n = n, N = N, T = Tt, R2 = R2w, s2 = cc$s2, resid = r_,
      data = d, W = W, ids = ids, LeeYu = LeeYu), class = "spfit"))
  }

  # ---------------- random effects ----------------
  X1 <- cbind("(Intercept)" = 1, X)
  conc <- function(th) {                               # th = (rho?, lambda?, log s2, log s2mu)
    i <- 0; rho <- if (has_rho) { i <- i + 1; th[i] } else 0
    lam <- if (has_lam) { i <- i + 1; th[i] } else 0
    s2 <- exp(th[i + 1]); s2mu <- exp(th[i + 2])
    P <- re_parts(lam, s2, s2mu, W, N, Tt)
    ys <- re_transform(y - rho * Wy, P, N, Tt); Xs <- re_transform(X1, P, N, Tt)
    b <- qr.coef(qr(Xs), ys)
    list(ll = ll_re(b, rho, lam, s2, s2mu, y, Wy, X1, W, N, ev), b = b)
  }
  ols <- lm(y ~ X); s20 <- log(var(residuals(ols)) / 2)
  lo_v <- c(if (has_rho) lo, if (has_lam) lo, -30, -30); hi_v <- c(if (has_rho) hi, if (has_lam) hi, 5, 5)
  best <- NULL
  starts <- list(c(if (has_rho) 0, if (has_lam) 0, s20, s20),
                 c(if (has_rho) 0.3, if (has_lam) -0.3, s20, s20 - 2),
                 c(if (has_rho) -0.3, if (has_lam) 0.3, s20 - 1, s20 + 1))
  for (s in starts) {
    o <- tryCatch(optim(s, function(t) { v <- -conc(t)$ll; if (!is.finite(v)) 1e10 else v },
                        method = "L-BFGS-B", lower = lo_v, upper = hi_v), error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  th <- best$par; cc <- conc(th)
  i <- 0; rho <- if (has_rho) { i <- i + 1; th[i] } else 0; lam <- if (has_lam) { i <- i + 1; th[i] } else 0
  beta <- as.vector(cc$b); names(beta) <- colnames(X1)
  full <- function(p) {
    kb <- length(beta); b <- p[1:kb]; j <- kb
    r_ <- if (has_rho) { j <- j + 1; p[j] } else 0
    l_ <- if (has_lam) { j <- j + 1; p[j] } else 0
    ll_re(b, r_, l_, exp(p[j + 1]), exp(p[j + 2]), y, Wy, X1, W, N, ev)
  }
  p0 <- c(beta, if (has_rho) rho, if (has_lam) lam, th[i + 1], th[i + 2])
  pn <- c(names(beta), if (has_rho) "rho", if (has_lam) "lambda", "log_s2", "log_s2mu")
  H <- numDeriv::hessian(full, p0); V <- tryCatch(solve(-H), error = function(e) MASS::ginv(-H))
  dimnames(V) <- list(pn, pn); names(p0) <- pn
  keep <- !pn %in% c("log_s2", "log_s2mu")
  r_ <- y - rho * Wy - as.vector(X1 %*% beta)
  yhat <- y - r_
  k <- length(beta) + has_rho + has_lam + 2
  structure(list(model = model, re = TRUE, effect = "individual", coef = p0[keep], vcov = V[keep, keep],
    logLik = cc$ll, k = k, n = n, N = N, T = Tt, R2 = cor(y, yhat)^2,
    s2 = exp(th[i + 1]), s2mu = exp(th[i + 2]), resid = r_, data = d, W = W, ids = ids), class = "spfit")
}

coef_table <- function(m) {
  se <- sqrt(pmax(diag(m$vcov), 0)); z <- m$coef / se
  data.frame(term = names(m$coef), est = m$coef, se = se, z = z, p = 2 * pnorm(-abs(z)), row.names = NULL)
}
fit_stats <- function(m) c(logLik = m$logLik, AIC = -2 * m$logLik + 2 * m$k,
                           BIC = -2 * m$logLik + log(m$n) * m$k, R2 = m$R2, k = m$k, n = m$n)

# ---- tests --------------------------------------------------------------
sdm_wald <- function(m, xvars = c("lk", "ll", "lelc")) {
  b <- m$coef; V <- m$vcov; nm <- names(b); th <- paste0("W_", xvars)
  R <- matrix(0, length(xvars), length(b), dimnames = list(NULL, nm)); for (i in seq_along(th)) R[i, th[i]] <- 1
  g <- R %*% b; w1 <- as.numeric(t(g) %*% solve(R %*% V %*% t(R)) %*% g)
  h <- b[th] + b["rho"] * b[xvars]
  J <- matrix(0, length(xvars), length(b), dimnames = list(NULL, nm))
  for (i in seq_along(xvars)) { J[i, th[i]] <- 1; J[i, xvars[i]] <- b["rho"]; J[i, "rho"] <- b[xvars[i]] }
  w2 <- as.numeric(t(h) %*% solve(J %*% V %*% t(J)) %*% h)
  q <- length(xvars)
  c(Wald_SAR = w1, p_SAR = 1 - pchisq(w1, q), Wald_SEM = w2, p_SEM = 1 - pchisq(w2, q))
}
lr_test <- function(m_big, m_small, df) { s <- 2 * (m_big$logLik - m_small$logLik); c(LR = s, df = df, p = 1 - pchisq(s, df)) }

hausman_sp <- function(fe, re) {
  cm <- intersect(names(fe$coef), names(re$coef)); cm <- setdiff(cm, "(Intercept)")
  dlt <- fe$coef[cm] - re$coef[cm]; Vd <- fe$vcov[cm, cm] - re$vcov[cm, cm]
  ev <- eigen((Vd + t(Vd)) / 2, symmetric = TRUE, only.values = TRUE)$values
  pd <- all(ev > 1e-12)
  H <- as.numeric(t(dlt) %*% MASS::ginv(Vd) %*% dlt); dfh <- if (pd) length(cm) else sum(ev > 1e-12)
  c(H = H, df = dfh, p = 1 - pchisq(H, dfh), Vdiff_posdef = as.numeric(pd))
}
# Mundlak (1978) variable-addition test: RE model + country means of regressors;
# H0: means jointly zero (RE consistent). Always computable (no V_FE - V_RE).
mundlak_test <- function(d, W, ids, model, xvars = c("lk", "ll", "lelc"), yvar = "ly") {
  d <- panel_sort(d, ids); N <- length(ids)
  durbin <- model == "SDM"
  vv <- xvars
  if (durbin) for (v in xvars) { d[[paste0("W_", v, "_raw")]] <- splag(d[[v]], W, N) }
  mv <- c(xvars, if (durbin) paste0("W_", xvars, "_raw"))
  for (v in mv) d[[paste0("mbar_", v)]] <- ave(d[[v]], d$id)
  xm <- c(xvars, paste0("mbar_", mv))
  if (durbin) xm <- c(xvars, paste0("W_", xvars, "_raw"), paste0("mbar_", mv))
  # SDM = SAR with [X, WX]; WX enters as pre-computed columns so means are not lagged twice
  m <- sp_fit(d, W, ids, model = if (durbin) "SAR" else model, re = TRUE, xvars = xm, yvar = yvar)
  b <- m$coef; V <- m$vcov; tm <- intersect(paste0("mbar_", mv), names(b))
  w <- as.numeric(t(b[tm]) %*% solve(V[tm, tm]) %*% b[tm])
  c(Mundlak = w, df = length(tm), p = 1 - pchisq(w, length(tm)))
}

# LM tests on non-spatial FE (Anselin et al. 2008; Elhorst 2010 eqs.)
lm_tests <- function(d, W, ids, effect = "individual", yvar = "ly", xvars = c("lk", "ll", "lelc")) {
  d <- panel_sort(d, ids); N <- length(ids); Tt <- nrow(d) / N
  y <- demean(d[[yvar]], N, effect); X <- apply(as.matrix(d[, xvars]), 2, demean, N = N, effect = effect)
  if (effect == "none") { y <- d[[yvar]]; X <- cbind(1, as.matrix(d[, xvars])) }
  b <- qr.coef(qr(X), y); e <- as.vector(y - X %*% b); s2 <- sum(e^2) / length(y)
  We <- splag(e, W, N); Wy <- splag(y, W, N); WXb <- splag(as.vector(X %*% b), W, N)
  TW <- sum(diag(t(W) %*% W + W %*% W))
  Mx <- WXb - X %*% qr.coef(qr(X), WXb)
  J <- (sum(Mx^2) + Tt * TW * s2) / s2
  a <- sum(e * Wy) / s2; g <- sum(e * We) / s2
  LMlag <- a^2 / J; LMerr <- g^2 / (Tt * TW)
  rLMlag <- (a - g)^2 / (J - Tt * TW); rLMerr <- (g - Tt * TW / J * a)^2 / (Tt * TW * (1 - Tt * TW / J))
  s <- c(LM_lag = LMlag, LM_err = LMerr, rLM_lag = rLMlag, rLM_err = rLMerr)
  rbind(stat = s, p = 1 - pchisq(s, 1))
}

pesaran_cd <- function(e, N) {
  M <- matrix(e, N, length(e) / N); Tt <- ncol(M); s <- 0
  for (i in 1:(N - 1)) for (j in (i + 1):N) s <- s + cor(M[i, ], M[j, ])
  CD <- sqrt(2 * Tt / (N * (N - 1))) * s; c(CD = CD, p = 2 * pnorm(-abs(CD)))
}
moran_mean <- function(e, W, N) {
  M <- matrix(e, N, length(e) / N)
  mean(apply(M, 2, function(v) { v <- v - mean(v); as.numeric(N / sum(W) * (t(v) %*% W %*% v) / sum(v^2)) }))
}

# ---- direct / indirect / total effects (LeSage & Pace 2009) ---------------
sp_impacts <- function(m, R = 5000, seed = 2026, xvars = c("lk", "ll", "lelc")) {
  if (!m$model %in% c("SAR", "SAC", "SDM")) return(NULL)
  set.seed(seed); W <- m$W; N <- nrow(W); I <- diag(N); b <- m$coef; V <- m$vcov
  one <- function(bb) {
    S <- solve(I - bb["rho"] * W)
    as.vector(sapply(xvars, function(v) {
      th <- if (m$model == "SDM") bb[paste0("W_", v)] else 0
      Sk <- S %*% (bb[v] * I + th * W); dir <- mean(diag(Sk)); tot <- sum(Sk) / N
      c(dir, tot - dir, tot)
    }))
  }
  pt <- one(b)
  sims <- apply(MASS::mvrnorm(R, b, V), 1, function(r) { names(r) <- names(b); one(r) })
  se <- apply(sims, 1, sd)
  out <- data.frame(var = rep(xvars, each = 3), effect = rep(c("direct", "indirect", "total"), length(xvars)),
                    est = pt, se = se)
  out$z <- out$est / out$se; out$p <- 2 * pnorm(-abs(out$z)); out
}

stars <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", ""))))

# ---- run the complete original-method pipeline -------------------------------
# Returns all models, the original selection steps, and the corrected selection.
run_pipeline <- function(d, B, ids, label = "", effect = "individual", xvars = c("lk", "ll", "lelc"),
                         impacts = TRUE, LeeYu = FALSE, re = TRUE) {
  W <- row_std(B[ids, ids])
  M <- list()
  M$OLS <- sp_fit(d, W, ids, "OLS", xvars = xvars)
  M$FE  <- sp_fit(d, W, ids, "FE", effect = effect, xvars = xvars)
  for (mm in c("SAR", "SEM", "SAC", "SDM")) {
    M[[paste0(mm, "_FE")]] <- sp_fit(d, W, ids, mm, re = FALSE, effect = effect, xvars = xvars, LeeYu = LeeYu)
    if (effect == "individual" && re)
      M[[paste0(mm, "_RE")]] <- tryCatch(sp_fit(d, W, ids, mm, re = TRUE, xvars = xvars), error = function(e) NULL)
  }
  coefs <- do.call(rbind, lapply(names(M), function(k) if (!is.null(M[[k]])) cbind(model = k, coef_table(M[[k]]))))
  fits  <- do.call(rbind, lapply(names(M), function(k) if (!is.null(M[[k]])) c(model = k, round(fit_stats(M[[k]]), 4))))
  tests <- list()
  tests$LM <- lm_tests(d, W, ids, effect = effect, xvars = xvars)
  tests$CD_FE <- pesaran_cd(M$FE$resid, length(ids))
  tests$Moran_FE <- moran_mean(M$FE$resid, W, length(ids))
  tests$Wald_SDM_FE <- sdm_wald(M$SDM_FE, xvars)
  q <- length(xvars)
  tests$LR_SDM_SAR_FE <- lr_test(M$SDM_FE, M$SAR_FE, q)
  tests$LR_SDM_SEM_FE <- lr_test(M$SDM_FE, M$SEM_FE, q)
  if (effect == "individual" && re) {
    if (!is.null(M$SDM_RE)) tests$Wald_SDM_RE <- sdm_wald(M$SDM_RE, xvars)
    tests$Hausman <- t(sapply(c("SAR", "SEM", "SAC", "SDM"), function(mm)
      if (!is.null(M[[paste0(mm, "_RE")]])) hausman_sp(M[[paste0(mm, "_FE")]], M[[paste0(mm, "_RE")]]) else rep(NA, 4)))
    tests$Mundlak <- t(sapply(c("SAR", "SEM", "SAC", "SDM"), function(mm)
      tryCatch(mundlak_test(d, W, ids, mm, xvars = xvars), error = function(e) rep(NA, 3))))
  }
  # ---- corrected selection (Elhorst 2010/2014 decision rule) ----
  wd <- tests$Wald_SDM_FE; lrs <- tests$LR_SDM_SAR_FE["p"]; lre <- tests$LR_SDM_SEM_FE["p"]
  rejSAR <- wd["p_SAR"] < .05 & lrs < .05; rejSEM <- wd["p_SEM"] < .05 & lre < .05
  accSAR <- wd["p_SAR"] >= .05 & lrs >= .05; accSEM <- wd["p_SEM"] >= .05 & lre >= .05
  choice <- if (rejSAR && rejSEM) "SDM" else if (accSAR && !accSEM) "SAR" else if (accSEM && !accSAR) "SEM" else
            if (accSAR && accSEM) "SAR/SEM (both restrictions accepted; compare LL)" else "SDM (tests disagree; most general retained)"
  imp <- NULL
  if (impacts) imp <- lapply(M[intersect(c("SAR_FE", "SAC_FE", "SDM_FE", "SAR_RE", "SDM_RE"), names(M))],
                             function(m) if (!is.null(m)) sp_impacts(m, xvars = xvars, R = 2000))
  list(label = label, ids = ids, W = W, B = B[ids, ids], models = M, coefs = coefs, fits = fits,
       tests = tests, choice = choice, impacts = imp, n = nrow(panel_sort(d, ids)), T = M$OLS$T)
}
# =============================================================================
# rev_functions.R — growth panel, robust inference, bootstrap, unit-root and cointegration helpers
# Requires 00_functions.R and plm.
# =============================================================================

# growth-rate panel: ly := dy (dependent variable slot used by the pipeline), 1991-2024
growth_panel <- function(raw, ids, from = 1991, to = 2024) {
  g <- raw[raw$year >= from & raw$year <= to & raw$id %in% ids, ]
  g$ly <- g$dy
  panel_sort(g, ids)
}

# spatial-lag design at a fixed rho, estimated by plm within; robust covariances
sdm_plm <- function(d, W, ids, rho, xvars, effect = "individual") {
  d <- panel_sort(d, ids); N <- length(ids)
  d$ystar <- d$ly - rho * splag(d$ly, W, N)
  for (v in xvars) d[[paste0("W_", v)]] <- splag(d[[v]], W, N)
  fml <- as.formula(paste("ystar ~", paste(c(xvars, paste0("W_", xvars)), collapse = " + ")))
  plm(fml, data = pdata.frame(d, index = c("id", "year")), model = "within", effect = effect)
}

robust_se <- function(d, W, ids, m, xvars, effect = "individual") {
  fm <- sdm_plm(d, W, ids, m$coef["rho"], xvars, effect)
  nm <- names(coef(fm))
  tab <- cbind(beta = coef(fm), se_ML = sqrt(diag(m$vcov))[nm],
               se_DK = sqrt(diag(vcovSCC(fm, type = "HC1", maxlag = 3))),
               se_cluster = sqrt(diag(vcovHC(fm, cluster = "group", type = "HC1"))))
  wt <- tryCatch(pwartest(fm), error = function(e) NULL)
  bg <- tryCatch(pbgtest(fm, order = 1), error = function(e) NULL)
  U <- matrix(m$resid, length(ids)); ar <- coef(lm(as.vector(U[, -1]) ~ as.vector(U[, -ncol(U)]) - 1))
  serial <- data.frame(test = c("Wooldridge (2002) FE serial correlation", "Breusch-Godfrey/Wooldridge AR(1)", "AR(1) coefficient of SDM residuals"),
                       stat = c(if (!is.null(wt)) unname(wt$statistic) else NA, if (!is.null(bg)) unname(bg$statistic) else NA, ar),
                       p = c(if (!is.null(wt)) wt$p.value else NA, if (!is.null(bg)) bg$p.value else NA, NA))
  list(table = tab, serial = serial)
}

# light SDM-FE fit (concentrated ML in rho; no Hessian) for bootstrap draws
sdm_light <- function(yt, Xt, Wyt, W, N, ev) {
  lo <- 1 / min(ev) + 1e-4; hi <- 1 - 1e-4; Tt <- length(yt) / N
  conc <- function(rho) { ys <- yt - rho * Wyt; b <- qr.coef(qr(Xt), ys); r <- ys - Xt %*% b
    s2 <- sum(r^2) / length(yt); -length(yt) / 2 * log(s2) + Tt * sum(log(1 - rho * ev)) }
  rho <- optimize(conc, c(lo, hi), maximum = TRUE)$maximum
  b <- qr.coef(qr(Xt), yt - rho * Wyt); list(rho = rho, b = b)
}
effects_of <- function(rho, b, W, v) {
  N <- nrow(W); S <- solve(diag(N) - rho * W) %*% (b[v] * diag(N) + b[paste0("W_", v)] * W)
  dir <- mean(diag(S)); tot <- sum(S) / N; c(direct = dir, indirect = tot - dir, total = tot)
}

# wild-cluster bootstrap (Rademacher weights by country), rho re-estimated in every draw
wild_boot <- function(d, W, ids, xvars, B = 999, seed = 2027, v = "de", effect = "individual") {
  set.seed(seed); d <- panel_sort(d, ids); N <- length(ids); Tt <- nrow(d) / N
  ev <- Re(eigen(W, only.values = TRUE)$values)
  X <- make_design(d, W, xvars, TRUE, N); Xt <- apply(X, 2, demean, N = N, effect = effect); colnames(Xt) <- colnames(X)
  yt <- demean(d$ly, N, effect); Wyt <- demean(splag(d$ly, W, N), N, effect)
  f0 <- sdm_light(yt, Xt, Wyt, W, N, ev); names(f0$b) <- colnames(Xt)
  e0 <- effects_of(f0$rho, f0$b, W, v)
  u <- matrix(yt - f0$rho * Wyt - Xt %*% f0$b, N); fit <- matrix(Xt %*% f0$b, N)
  Sinv <- solve(diag(N) - f0$rho * W)
  draws <- t(replicate(B, {
    s <- sample(c(-1, 1), N, TRUE)
    ys <- as.vector(Sinv %*% (fit + u * s))
    ys <- demean(ys, N, effect)
    fb <- sdm_light(ys, Xt, demean(splag(ys, W, N), N, effect), W, N, ev); names(fb$b) <- colnames(Xt)
    c(effects_of(fb$rho, fb$b, W, v), rho = fb$rho, theta = unname(fb$b[paste0("W_", v)]))
  }))
  pt <- c(e0, rho = f0$rho, theta = unname(f0$b[paste0("W_", v)]))
  summ <- data.frame(term = names(pt), est = pt, boot_se = apply(draws, 2, sd),
                     ci_lo = apply(draws, 2, quantile, .025), ci_hi = apply(draws, 2, quantile, .975),
                     p_sym = sapply(seq_along(pt), function(j) mean(abs(draws[, j] - pt[j]) >= abs(pt[j]))), row.names = NULL)
  list(summary = summ, draws = draws)
}

unit_roots <- function(raw, vars, lags = 1) {
  pd <- pdata.frame(raw[raw$year >= 1990 & raw$year <= 2024, ], index = c("id", "year"))
  do.call(rbind, lapply(vars, function(v) {
    lv <- function(ty) tryCatch(cipstest(pd[[v]], lags = lags, type = ty, model = "cmg"), error = function(e) NULL)
    dv <- tryCatch(cipstest(diff(pd[[v]]), lags = lags, type = "drift", model = "cmg"), error = function(e) NULL)
    a <- lv("drift"); b <- lv("trend")
    data.frame(variable = v, CIPS_drift = unname(a$statistic), p_drift = a$p.value,
               CIPS_trend = unname(b$statistic), p_trend = b$p.value,
               CIPS_diff = unname(dv$statistic), p_diff = dv$p.value)
  }))
}

coint_checks <- function(raw, lv, msdm) {
  r1 <- data.frame(id = lv$id, year = lv$year, u = msdm$resid)
  c1 <- cipstest(pdata.frame(r1, index = c("id", "year"))$u, lags = 1, type = "none", model = "cmg")
  pd <- pdata.frame(raw[raw$year >= 1990 & raw$year <= 2024, ], index = c("id", "year"))
  cc <- pcce(y ~ k + l + e, data = pd, model = "mg")
  r2 <- data.frame(id = index(cc)[[1]], year = index(cc)[[2]], u = as.numeric(residuals(cc)))
  c2 <- cipstest(pdata.frame(r2, index = c("id", "year"))$u, lags = 1, type = "none", model = "cmg")
  data.frame(test = c("CIPS on SDM-FE levels residuals", "CIPS on CCE-MG levels residuals (Holly et al. 2010)"),
             stat = c(unname(c1$statistic), unname(c2$statistic)), p = c(c1$p.value, c2$p.value))
}

# ============================== 2. UN national accounts extraction ==============================
section("2. UN national accounts extraction", local({
# UN National Accounts Main Aggregates (constant 2020 US$): GFCF and GDP for the 18 countries
m49 <- c("12" = "DZA", "504" = "MAR", "478" = "MRT", "788" = "TUN", "434" = "LBY", "818" = "EGY", "729" = "SDN", "736" = "SDN",
         "760" = "SYR", "400" = "JOR", "368" = "IRQ", "422" = "LBN", "887" = "YEM", "512" = "OMN", "634" = "QAT", "784" = "ARE",
         "414" = "KWT", "682" = "SAU", "48" = "BHR")
keep <- c("Gross fixed capital formation (including Acquisitions less disposals of valuables)" = "GFCF_UN2020", "Gross Domestic Product (GDP)" = "GDP_UN2020")
x <- as.data.frame(read_excel(file.path(root, "data/UN_AMA_constant2020USD_countries_20261016.xlsx"), skip = 2))
x <- x[as.character(x$CountryID) %in% names(m49) & x$IndicatorName %in% names(keep), ]
yc <- grep("^[0-9]{4}$", names(x), value = TRUE)
L <- do.call(rbind, lapply(yc, function(y) data.frame(iso3 = unname(m49[as.character(x$CountryID)]), Country = x$Country, CountryID = x$CountryID,
                                                     indicator = unname(keep[x$IndicatorName]), year = as.integer(y), value = suppressWarnings(as.numeric(x[[y]])))))
L <- L[!is.na(L$value), ]; L$value <- sprintf("%.17g", L$value)   # full precision
write.csv(L, file.path(root, "data/clean/un_ama_gfcf_long.csv"), row.names = FALSE)
}))

# ============================== 3. Spatial weight matrices ==============================
section("3. Spatial weight matrices", local({
# =============================================================================
# 02_weights.R — spatial weight matrices for Arab-18 and North Africa-5
# Baseline (original method): binary shared-LAND-border contiguity, row-standardised.
# Alternatives for robustness:
#   W_inv_dist  : inverse great-circle distance between capitals, row-standardised
#   W_knn3      : 3 nearest neighbours (capital distance), row-standardised
#   W_contig_MRT: contiguity with Morocco–Mauritania coded 1 (Western Sahara border)
#   W_contig_BHR: contiguity with Bahrain–Saudi Arabia coded 1 (King Fahd Causeway)
# Writes CSV files to weights/ (binary and row-standardised versions).
# =============================================================================

ids18 <- c("DZA","MAR","MRT","TUN","LBY","EGY","SDN","SYR","JOR","IRQ","LBN","YEM","OMN","QAT","ARE","KWT","SAU","BHR")
ids5  <- c("DZA","MAR","TUN","EGY","LBY")
borders <- list(c("DZA","MAR"), c("DZA","MRT"), c("DZA","TUN"), c("DZA","LBY"), c("TUN","LBY"),
                c("LBY","EGY"), c("LBY","SDN"), c("EGY","SDN"), c("SYR","JOR"), c("SYR","IRQ"),
                c("SYR","LBN"), c("JOR","IRQ"), c("JOR","SAU"), c("IRQ","KWT"), c("IRQ","SAU"),
                c("YEM","OMN"), c("YEM","SAU"), c("OMN","ARE"), c("OMN","SAU"), c("QAT","SAU"),
                c("ARE","SAU"), c("KWT","SAU"))
mk_bin <- function(ids, extra = list()) {
  B <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
  for (p in c(borders, extra)) if (all(p %in% ids)) B[p[1], p[2]] <- B[p[2], p[1]] <- 1
  B
}
# capital coordinates (lat, lon), decimal degrees
cap <- rbind(DZA = c(36.75, 3.06), MAR = c(34.02, -6.83), MRT = c(18.08, -15.98), TUN = c(36.81, 10.18),
             LBY = c(32.89, 13.19), EGY = c(30.04, 31.24), SDN = c(15.50, 32.56), SYR = c(33.51, 36.29),
             JOR = c(31.95, 35.93), IRQ = c(33.31, 44.36), LBN = c(33.89, 35.50), YEM = c(15.37, 44.19),
             OMN = c(23.59, 58.41), QAT = c(25.29, 51.53), ARE = c(24.45, 54.38), KWT = c(29.38, 47.99),
             SAU = c(24.71, 46.68), BHR = c(26.23, 50.59))
gc <- function(a, b) { r <- pi / 180; la1 <- a[1]*r; la2 <- b[1]*r; dl <- (b[2]-a[2])*r
  6371 * acos(pmin(1, sin(la1)*sin(la2) + cos(la1)*cos(la2)*cos(dl))) }
dist_mat <- function(ids) { D <- outer(seq_along(ids), seq_along(ids), Vectorize(function(i, j) gc(cap[ids[i], ], cap[ids[j], ])))
  dimnames(D) <- list(ids, ids); D }
inv_dist <- function(ids) { D <- dist_mat(ids); B <- ifelse(D > 0, 1 / D, 0); B }
knn <- function(ids, k) { D <- dist_mat(ids); B <- D * 0
  for (i in seq_along(ids)) { o <- order(D[i, ]); o <- o[o != i][1:min(k, length(ids) - 1)]; B[i, o] <- 1 }; B }
rs <- function(B) { s <- rowSums(B); B[s > 0, ] <- B[s > 0, ] / s[s > 0]; B }

W <- list()
for (s in c("A18", "NA5")) {
  ids <- if (s == "A18") ids18 else ids5
  W[[s]] <- list(contig = mk_bin(ids), inv_dist = inv_dist(ids), knn3 = knn(ids, min(3, length(ids) - 1)))
  # Algeria-Morocco land border closed since 1994: drop the link (Morocco has no other neighbour in the sample)
  Bx <- W[[s]]$contig; Bx["DZA", "MAR"] <- Bx["MAR", "DZA"] <- 0; W[[s]]$contig_noDZAMAR <- Bx
  if (s == "A18") {
    W[[s]]$contig_MRT <- mk_bin(ids, list(c("MAR","MRT")))
    W[[s]]$contig_BHR <- mk_bin(ids, list(c("BHR","SAU")))
  } else W[[s]]$knn2 <- knn(ids, 2)
}
dir.create(file.path(root, "weights"), showWarnings = FALSE)
for (s in names(W)) for (w in names(W[[s]])) {
  write.csv(W[[s]][[w]], file.path(root, "weights", sprintf("%s_%s_raw.csv", s, w)))
  write.csv(round(rs(W[[s]][[w]]), 6), file.path(root, "weights", sprintf("%s_%s_rowstd.csv", s, w)))
}
saveRDS(W, file.path(root, "weights/weights.rds"))
for (s in names(W)) { B <- W[[s]]$contig
  cat(s, ": N =", nrow(B), "| non-zero links =", sum(B), "| mean neighbours =", round(mean(rowSums(B)), 3),
      "| min =", min(rowSums(B)), "| max =", max(rowSums(B)), "| islands:", paste(rownames(B)[rowSums(B) == 0], collapse = ","), "\n") }
}))

# ============================== 4. Panel construction ==============================
section("4. Panel construction", local({
# =============================================================================
# 03_build_data.R — rebuild historical (1990–2017) and extended panels
#
# Raw inputs (data/):
#   wdi_raw_long.csv  World Bank WDI (source 2), API, last updated 2026-10-08,
#                     downloaded 2026-10-16
#   un_ama_gfcf_long.csv  UN National Accounts Main Aggregates (constant 2020 US$),
#                     extracted by 03a_extract_un_ama.py from the 2026-10-16 download
#   eia_intl_elec_consumption_bkwh_20261016.json  EIA international electricity
#                     net consumption (billion kWh), API v2, downloaded 2026-10-16
#
# Baseline definitions (original variables; log10 as in the original paper):
#   ly   log10 real GDP per capita, constant 2015 US$          WDI NY.GDP.PCAP.KD
#   lk   log10 real gross fixed capital formation, const. 2020 US$  UN AMA
#   ll   log10 labour force, persons                            WDI SL.TLF.TOTL.IN
#   lelc log10 electric power consumption, kWh per capita        WDI EG.USE.ELEC.KH.PC
# Documented fills (each flagged in the output):
#   F1 interior gaps <= 2 years: log-linear interpolation
#   F2 Mauritania electricity (absent from WDI): EIA net consumption / WDI population
#   F3 Sudan GFCF: UN AMA "Sudan" (2008+) back-cast with "Sudan (Former)" growth rates
#   F4 GDP per capita after the last WDI year (Yemen 2019+, Syria 2023+):
#      last WDI value x UN AMA real-GDP growth / WDI population growth
#   F5 labour force after the last WDI year (Sudan 2023-24, Lebanon 2024; ILOSTAT
#      Nov-2025 modelled estimates end at the same years): constant participation,
#      last value x WDI working-age population growth
# Alternative vintages (robustness): WDI GFCF (KD, or share x real GDP), EIA
# electricity for every country, original author file (NA-5).
# =============================================================================


ids18 <- c("DZA","MAR","MRT","TUN","LBY","EGY","SDN","SYR","JOR","IRQ","LBN","YEM","OMN","QAT","ARE","KWT","SAU","BHR")
ids5  <- c("DZA","MAR","TUN","EGY","LBY")
yrs   <- 1990:2025

# ---- WDI ----
wdi <- read.csv(file.path(root, "data/wdi_raw_long.csv"))
g <- function(ind) { s <- wdi[wdi$indicator == ind, ]; setNames(s$value, paste(s$iso3, s$year)) }
grid <- expand.grid(year = yrs, iso3 = ids18, stringsAsFactors = FALSE)[, c("iso3", "year")]
key <- paste(grid$iso3, grid$year)
for (ind in unique(wdi$indicator)) grid[[ind]] <- unname(g(ind)[key])

# ---- UN AMA ----
un <- read.csv(file.path(root, "data/clean/un_ama_gfcf_long.csv"))
unv <- function(ind, cid = NULL) { s <- un[un$indicator == ind & (is.null(cid) | un$CountryID %in% cid), ]
  setNames(s$value, paste(s$iso3, s$year)) }
grid$GFCF_UN <- unname(unv("GFCF_UN2020", setdiff(unique(un$CountryID), 736))[key])
grid$GDP_UN  <- unname(unv("GDP_UN2020",  setdiff(unique(un$CountryID), 736))[key])
grid$K_flag <- ifelse(is.na(grid$GFCF_UN), NA, "UN AMA")
# F3 Sudan back-cast with Sudan (Former) growth rates
sf <- un[un$CountryID == 736, ]; sfK <- setNames(sf$value[sf$indicator == "GFCF_UN2020"], sf$year[sf$indicator == "GFCF_UN2020"])
sfY <- setNames(sf$value[sf$indicator == "GDP_UN2020"], sf$year[sf$indicator == "GDP_UN2020"])
s <- which(grid$iso3 == "SDN")
for (y in 2007:1990) {
  i <- s[grid$year[s] == y]; j <- s[grid$year[s] == y + 1]
  grid$GFCF_UN[i] <- grid$GFCF_UN[j] * sfK[as.character(y)] / sfK[as.character(y + 1)]
  grid$GDP_UN[i]  <- grid$GDP_UN[j]  * sfY[as.character(y)] / sfY[as.character(y + 1)]
  grid$K_flag[i] <- "F3 Sudan back-cast"
}

# ---- EIA electricity ----
eia <- fromJSON(file.path(root, "data/eia_intl_elec_consumption_bkwh_20261016.json"))$response$data
eia$value <- as.numeric(eia$value)
grid$EIA_bkwh <- unname(setNames(eia$value, paste(eia$countryRegionId, eia$period))[key])
grid$ELC_EIA_pc <- grid$EIA_bkwh * 1e9 / grid$SP.POP.TOTL

# ---- baseline variables ----
grid$Y <- grid$NY.GDP.PCAP.KD; grid$Y_flag <- ifelse(is.na(grid$Y), NA, "WDI")
grid$K <- grid$GFCF_UN
grid$L <- grid$SL.TLF.TOTL.IN; grid$L_flag <- ifelse(is.na(grid$L), NA, "WDI")
grid$E <- grid$EG.USE.ELEC.KH.PC; grid$E_flag <- ifelse(is.na(grid$E), NA, "WDI")
m <- grid$iso3 == "MRT" & is.na(grid$E) & !is.na(grid$ELC_EIA_pc)
grid$E[m] <- grid$ELC_EIA_pc[m]; grid$E_flag[m] <- "F2 EIA/pop"
# F4 GDP per capita extension with UN real GDP growth
for (c in ids18) {
  s <- which(grid$iso3 == c); last <- max(grid$year[s][!is.na(grid$Y[s])])
  if (last < 2024) for (y in (last + 1):2024) {
    i <- s[grid$year[s] == y]; j <- s[grid$year[s] == y - 1]
    if (length(i) && !is.na(grid$GDP_UN[i]) && !is.na(grid$SP.POP.TOTL[i])) {
      grid$Y[i] <- grid$Y[j] * (grid$GDP_UN[i] / grid$GDP_UN[j]) / (grid$SP.POP.TOTL[i] / grid$SP.POP.TOTL[j])
      grid$Y_flag[i] <- "F4 UN growth"
    }
  }
}
# F5 labour force after the last WDI/ILO year (Sudan 2023+, Lebanon 2024): constant
#    participation, i.e. last value x growth of WDI working-age population (15-64)
for (c in ids18) {
  s <- which(grid$iso3 == c); last <- max(grid$year[s][!is.na(grid$L[s])])
  if (last < 2024) for (y in (last + 1):2024) {
    i <- s[grid$year[s] == y]; j <- s[grid$year[s] == y - 1]
    if (!is.na(grid$SP.POP.1564.TO[i]) && !is.na(grid$SP.POP.1564.TO[j])) {
      grid$L[i] <- grid$L[j] * grid$SP.POP.1564.TO[i] / grid$SP.POP.1564.TO[j]; grid$L_flag[i] <- "F5 WAP growth" }
  }
}
# F1 short interior gaps
interp <- function(v, maxgap = 2) { ok <- which(!is.na(v) & v > 0); fl <- rep(FALSE, length(v))
  if (length(ok) > 1) for (k in seq_len(length(ok) - 1)) { gp <- ok[k + 1] - ok[k] - 1
    if (gp >= 1 && gp <= maxgap) { idx <- (ok[k] + 1):(ok[k + 1] - 1)
      v[idx] <- exp(approx(c(ok[k], ok[k + 1]), log(v[c(ok[k], ok[k + 1])]), xout = idx)$y); fl[idx] <- TRUE } }
  list(v = v, f = fl) }
for (nm in c("Y", "K", "L", "E")) for (c in ids18) { s <- grid$iso3 == c; r <- interp(grid[[nm]][s])
  fl <- paste0(nm, "_flag"); if (!fl %in% names(grid)) grid[[fl]] <- NA
  grid[[nm]][s] <- r$v; grid[[fl]][s][r$f] <- "F1 interpolated" }

# ---- alternative vintages ----
grid$K_WDI <- grid$NE.GDI.FTOT.KD
mm <- is.na(grid$K_WDI) & !is.na(grid$NE.GDI.FTOT.ZS) & !is.na(grid$NY.GDP.MKTP.KD)
grid$K_WDI[mm] <- grid$NE.GDI.FTOT.ZS[mm] / 100 * grid$NY.GDP.MKTP.KD[mm]
grid$E_EIA <- grid$ELC_EIA_pc

# ---- logs and outputs ----
grid$ly <- log10(grid$Y); grid$lk <- log10(grid$K); grid$ll <- log10(grid$L); grid$lelc <- log10(grid$E)
grid$lk_wdi <- log10(grid$K_WDI); grid$lelc_eia <- log10(grid$E_EIA)
grid$complete <- complete.cases(grid[, c("ly", "lk", "ll", "lelc")])
dir.create(file.path(root, "data/clean"), showWarnings = FALSE)
write.csv(grid, file.path(root, "data/clean/panel_all_variables_wide.csv"), row.names = FALSE)

tmax <- function(ids) { for (T in 2025:2000) { s <- grid[grid$iso3 %in% ids & grid$year %in% 1990:T, ]
  if (all(s$complete)) return(T) }; NA }
cfg <- list(ids = list(A18 = ids18, NA5 = ids5), tmax = list(A18 = tmax(ids18), NA5 = tmax(ids5)))
# strict WDI-only Y (no F4) end year for A18
strict <- grid; strict$complete <- strict$complete & strict$Y_flag != "F4 UN growth" & strict$L_flag != "F5 WAP growth"
cfg$tmax_A18_strictY <- { T0 <- NA; for (T in 2025:2000) { s <- strict[strict$year %in% 1990:T, ]; if (all(s$complete, na.rm = FALSE)) { T0 <- T; break } }; T0 }
cfg$tmax_A18_noF5 <- { T0 <- NA; g2 <- grid; g2$complete <- g2$complete & g2$L_flag != "F5 WAP growth"
  for (T in 2025:2000) { s <- g2[g2$year %in% 1990:T, ]; if (all(s$complete)) { T0 <- T; break } }; T0 }
write_json(cfg, file.path(root, "data/clean/sample_config.json"), auto_unbox = TRUE, pretty = TRUE)

keep <- c("iso3", "year", "Y", "K", "L", "E", "ly", "lk", "ll", "lelc", "lk_wdi", "lelc_eia",
          "SP.POP.TOTL", "Y_flag", "K_flag", "L_flag", "E_flag")
for (s in c("A18", "NA5")) {
  ids <- cfg$ids[[s]]; out <- grid[grid$iso3 %in% ids & grid$year <= cfg$tmax[[s]], keep]
  names(out)[1] <- "id"; names(out)[names(out) == "SP.POP.TOTL"] <- "pop"
  write.csv(out, file.path(root, "data/clean", sprintf("panel_%s.csv", s)), row.names = FALSE)
}
# flag summary for the data appendix
fl <- do.call(rbind, lapply(c("Y_flag", "K_flag", "L_flag", "E_flag"), function(v) {
  t <- table(grid$iso3[grid$year <= cfg$tmax$A18], grid[[v]][grid$year <= cfg$tmax$A18], useNA = "no")
  d <- as.data.frame(t); names(d) <- c("iso3", "source", "n"); d$variable <- sub("_flag", "", v); d[d$n > 0, ] }))
write.csv(fl, file.path(root, "data/clean/source_flags_by_country.csv"), row.names = FALSE)
cat("T* A18 =", cfg$tmax$A18, "| T* NA5 =", cfg$tmax$NA5, "| A18 strict WDI-Y =", cfg$tmax_A18_strictY, "\n")
print(fl[fl$source != "WDI" & fl$source != "UN AMA", ])
cat("Missing in 1990-2017 window:\n"); print(with(grid[grid$year <= 2017 & !grid$complete, ], table(iso3)))
}))

# ============================== 5. Variables, descriptive statistics and correlations (Table 2) ==============================
section("5. Variables, descriptive statistics and correlations (Table 2)", local({
# =============================================================================
# 12_revision_data.R — dataset 
#   * natural logs (growth rates read as approximate percentages); elasticities
#     are unchanged by the log base
#   * per-capita regressors: GFCF per capita and labour force per capita
#     (participation ratio), as both reviewers asked
#   * first differences (growth rates), 1991-2024
#   * log descriptives and correlation matrices (levels and growth rates)
# Input: data/clean/panel_A18.csv and panel_NA5.csv (built by 03_build_data.R)
# =============================================================================
dir.create(file.path(root, "output/tables"), showWarnings = FALSE, recursive = TRUE)

build <- function(s) {
  d <- read.csv(file.path(root, "data/clean", sprintf("panel_%s.csv", s)))
  d <- d[d$year >= 1990 & d$year <= 2024, ]
  d$y    <- log(d$Y)                     # real GDP per capita, constant 2015 US$
  d$k    <- log(d$K / d$pop)             # real GFCF per capita, constant 2020 US$
  d$l    <- log(d$L / d$pop)             # labour force per person
  d$e    <- log(d$E)                     # electricity consumption, kWh per capita
  d$kagg <- log(d$K); d$lagg <- log(d$L) # aggregate K and L (submitted specification)
  d$e_eia <- log(10^d$lelc_eia)
  d$imputed <- with(d, (Y_flag != "WDI") | (L_flag != "WDI") | (E_flag != "WDI") | grepl("^F", K_flag))
  d <- d[order(d$id, d$year), ]
  for (v in c("y", "k", "l", "e", "kagg", "lagg", "e_eia"))
    d[[paste0("d", v)]] <- ave(d[[v]], d$id, FUN = function(z) c(NA, diff(z)))
  d
}
for (s in c("A18", "NA5")) write.csv(build(s), file.path(root, "data/clean", sprintf("panel_%s_rev.csv", s)), row.names = FALSE)

d <- build("A18")
desc <- function(v, lab) data.frame(variable = lab, mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE),
                                    min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE), n = sum(!is.na(v)))
tab <- rbind(
  desc(d$Y, "GDP per capita (2015 US$)"), desc(d$K / d$pop, "GFCF per capita (2020 US$)"),
  desc(d$L / d$pop, "Labour force per person"), desc(d$E, "Electricity (kWh per capita)"),
  desc(d$y, "ln GDP per capita"), desc(d$k, "ln GFCF per capita"), desc(d$l, "ln labour force per person"), desc(d$e, "ln electricity per capita"),
  desc(100 * d$dy, "Growth of GDP per capita (%)"), desc(100 * d$dk, "Growth of GFCF per capita (%)"),
  desc(100 * d$dl, "Growth of labour force per person (%)"), desc(100 * d$de, "Growth of electricity per capita (%)"))
write.csv(tab, file.path(root, "output/tables/R_T1_descriptives.csv"), row.names = FALSE)
cl <- round(cor(d[, c("y", "k", "l", "e")]), 3); cg <- round(cor(d[!is.na(d$dy), c("dy", "dk", "dl", "de")]), 3)
write.csv(cl, file.path(root, "output/tables/R_T1b_correlation_levels.csv"))
write.csv(cg, file.path(root, "output/tables/R_T1c_correlation_growth.csv"))
print(tab, digits = 3); print(cl); print(cg)
cat("Imputed or filled country-years:", sum(d$imputed), "\n"); print(table(d$id[d$imputed]))
}))

# ============================== 6. Model comparison, effects, robust inference, levels models, unit roots (Tables 3-6, S5) ==============================
section("6. Model comparison, effects, robust inference, levels models, unit roots (Tables 3-6, S5)", local({
# =============================================================================
# 13_revision_main.R — revised baseline 
#   Baseline: growth-rate (first-difference) model, per-capita regressors,
#   Arab-18, 1991-2024, row-standardised land-border contiguity.
#   Same procedure as the submitted paper: OLS, SAR, SEM, SAC, SDM (FE and RE),
#   Wald and LR tests, Hausman (flagged when undefined) and Mundlak, LM, CD.
#   Added: Driscoll-Kraay and country-cluster SEs, serial-correlation tests,
#   wild-cluster bootstrap of the SDM effects (rho re-estimated in every draw),
#   and the levels model with unit-root and cointegration diagnostics.
# =============================================================================

Wl <- readRDS(file.path(root, "weights/weights.rds")); od <- file.path(root, "output/tables")
cfg <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json")); ids <- cfg$ids$A18
raw <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
B  <- Wl$A18$contig[ids, ids]; W <- row_std(B); N <- length(ids)
gx <- c("dk", "dl", "de"); lx <- c("k", "l", "e")

g <- growth_panel(raw, ids)                       # ly := dy, 1991-2024
res <- list()

# ---- 1. growth-rate model comparison -------------------------------------
P <- run_pipeline(g, B, ids, label = "growth", xvars = gx)
res$growth <- P
write.csv(P$coefs, file.path(od, "R_T3_growth_all_models.csv"), row.names = FALSE)
write.csv(P$fits,  file.path(od, "R_T3b_growth_fit.csv"), row.names = FALSE)
tests <- with(P$tests, list(Wald = Wald_SDM_FE, LR_SAR = LR_SDM_SAR_FE, LR_SEM = LR_SDM_SEM_FE, LM = LM, CD = CD_FE,
                            Hausman = Hausman, Mundlak = Mundlak))
print(tests); cat("Choice:", P$choice, "\n")
saveRDS(tests, file.path(od, "R_T2_growth_tests.rds"))
imp <- do.call(rbind, lapply(names(P$impacts), function(m) cbind(model = m, P$impacts[[m]])))
write.csv(imp, file.path(od, "R_T4_growth_impacts.csv"), row.names = FALSE)
print(imp[imp$model == "SDM_FE", ])

# ---- 2. inference for the SDM-FE baseline ---------------------------------
m0 <- P$models$SDM_FE
inf <- robust_se(g, W, ids, m0, gx)
print(round(inf$table, 4)); cat("Serial correlation:\n"); print(inf$serial)
wb <- wild_boot(g, W, ids, gx, B = 999, seed = 2027)
print(wb$summary)
res$inference <- inf; res$wildboot <- wb
write.csv(inf$table, file.path(od, "R_T4b_growth_robust_se.csv"))
write.csv(wb$summary, file.path(od, "R_T4c_growth_wildboot.csv"), row.names = FALSE)

# ---- 3. levels model with diagnostics --------------------------------------
lv <- raw; lv$ly <- lv$y; lv <- panel_sort(lv, ids)
PL <- run_pipeline(lv, B, ids, label = "levels", xvars = lx)
res$levels <- PL
write.csv(PL$coefs, file.path(od, "R_T5_levels_all_models.csv"), row.names = FALSE)
impl <- PL$impacts$SDM_FE; print(impl)
write.csv(impl, file.path(od, "R_T5b_levels_impacts.csv"), row.names = FALSE)
infl <- robust_se(lv, W, ids, PL$models$SDM_FE, lx); print(round(infl$table, 4)); print(infl$serial)
write.csv(infl$table, file.path(od, "R_T5c_levels_robust_se.csv"))
ur <- unit_roots(raw, c("y", "k", "l", "e")); print(ur)
write.csv(ur, file.path(od, "R_T6_cips.csv"), row.names = FALSE)
ci <- coint_checks(raw, lv, PL$models$SDM_FE); print(ci)
write.csv(ci, file.path(od, "R_T6b_cointegration.csv"), row.names = FALSE)
res$levels_inf <- infl; res$cips <- ur; res$coint <- ci
# test table (Table 4) and levels fit statistics (Table S5)
t <- P$tests; H <- t$Hausman; M <- t$Mundlak
tt <- data.frame(
  test = c("Wald_SAR", "Wald_SEM", "LR_SAR", "LR_SEM", "LM_lag", "LM_err", "rLM_lag", "rLM_err", "CD", paste0("H_", rownames(H)), paste0("Mk_", rownames(M)),
           "Wooldridge_FE", "BG_AR1", "AR1_resid"),
  stat = c(t$Wald_SDM_FE[c("Wald_SAR", "Wald_SEM")], t$LR_SDM_SAR_FE["LR"], t$LR_SDM_SEM_FE["LR"], t$LM["stat", ], t$CD_FE["CD"], H[, "H"], M[, "Mundlak"], inf$serial$stat),
  df = c(3, 3, 3, 3, 1, 1, 1, 1, NA, H[, "df"], M[, "df"], NA, 1, NA),
  p = c(t$Wald_SDM_FE[c("p_SAR", "p_SEM")], t$LR_SDM_SAR_FE["p"], t$LR_SDM_SEM_FE["p"], t$LM["p", ], t$CD_FE["p"], H[, "p"], M[, "p"], inf$serial$p),
  posdef = c(rep(NA, 9), H[, "Vdiff_posdef"], rep(NA, nrow(M)), NA, NA, NA))
write.csv(tt, file.path(od, "R_T2_growth_tests.csv"), row.names = FALSE)
write.csv(PL$fits, file.path(od, "R_T5d_levels_fit.csv"), row.names = FALSE)
saveRDS(res, file.path(od, "revision_main.rds"))
}))

# ============================== 7. Robustness, break test, sub-periods, heterogeneity, North Africa-5 (Tables 7-8, S6-S8) ==============================
section("7. Robustness, break test, sub-periods, heterogeneity, North Africa-5 (Tables 7-8, S6-S8)", local({
# =============================================================================
# 14_revision_robustness.R — robustness, breaks, heterogeneity 
#   Baseline: growth-rate SDM-FE, per-capita regressors, Arab-18, 1991-2024.
#   A. Robustness table (one change at a time)
#   B. Break analysis: sup-LR scan for electricity terms with wild-bootstrap
#      p-value; rho and theta by window under alternative W and without Sudan
#   C. Rolling 15-year windows (figure data)
#   D. Heterogeneity: slope homogeneity, leave-one-out, CCE-MG, country slopes
#   E. North Africa-5 subsample
# Interconnection W: physical cross-border links between sample countries
# documented in World Bank (2013), Integration of Electricity Networks in the
# Arab World, Tables 2.5, 2.8 and 2.10 and Section 2 (status around 2012).
# =============================================================================

Wl <- readRDS(file.path(root, "weights/weights.rds")); od <- file.path(root, "output/tables")
cfg <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json")); ids <- cfg$ids$A18
raw <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
gx <- c("dk", "dl", "de"); g <- growth_panel(raw, ids)
Bc <- Wl$A18$contig[ids, ids]

# ---- interconnection matrix ------------------------------------------------
links <- rbind(c("MAR", "DZA"), c("DZA", "TUN"), c("TUN", "LBY"), c("LBY", "EGY"), c("EGY", "JOR"),
               c("JOR", "SYR"), c("SYR", "LBN"), c("KWT", "SAU"), c("SAU", "BHR"), c("SAU", "QAT"),
               c("SAU", "ARE"), c("ARE", "OMN"))
Bi <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
for (k in seq_len(nrow(links))) { Bi[links[k, 1], links[k, 2]] <- 1; Bi[links[k, 2], links[k, 1]] <- 1 }
write.csv(Bi, file.path(root, "weights/A18_interconnection_raw.csv"))
write.csv(row_std(Bi), file.path(root, "weights/A18_interconnection_rowstd.csv"))
Wset <- list(contig = Bc, noDZAMAR = Wl$A18$contig_noDZAMAR[ids, ids], invdist = Wl$A18$inv_dist[ids, ids],
             knn3 = Wl$A18$knn3[ids, ids], MRT = Wl$A18$contig_MRT[ids, ids], BHR = Wl$A18$contig_BHR[ids, ids],
             interconnection = Bi)

one <- function(d, B, idv = ids, xv = gx, v = "de", effect = "individual", lab = "") {
  W <- row_std(B[idv, idv])
  m <- sp_fit(d, W, idv, "SDM", effect = effect, xvars = xv)
  s <- sp_fit(d, W, idv, "SEM", effect = effect, xvars = xv)
  im <- sp_impacts(m, xvars = xv, R = 2000); im <- im[im$var == v, ]
  se_s <- sqrt(diag(s$vcov))
  data.frame(variant = lab, N = length(idv), T = m$T, rho = m$coef["rho"], theta = m$coef[paste0("W_", v)],
             direct = im$est[1], se_dir = im$se[1], p_dir = im$p[1], indirect = im$est[2], se_ind = im$se[2], p_ind = im$p[2],
             total = im$est[3], se_tot = im$se[3], p_tot = im$p[3],
             SEM_beta = s$coef[v], SEM_p = 2 * pnorm(-abs(s$coef[v] / se_s[v])), lambda = s$coef["lambda"], row.names = NULL)
}
sub_ids <- function(drop) setdiff(ids, drop)
gsub_ <- function(drop) g[!g$id %in% drop, ]

# ---- A. robustness ----------------------------------------------------------
R <- list()
R[[1]] <- one(g, Bc, lab = "Baseline: contiguity, country FE")
for (w in setdiff(names(Wset), "contig")) R[[length(R) + 1]] <- one(g, Wset[[w]], lab = paste("W:", w))
R[[length(R) + 1]] <- one(g, Bc, effect = "twoways", lab = "Two-way FE (country and year)")
ge <- g; ge$de <- ge$de_eia; R[[length(R) + 1]] <- one(ge, Bc, lab = "Electricity from EIA")
ga <- g; ga$dk <- ga$dkagg; ga$dl <- ga$dlagg; R[[length(R) + 1]] <- one(ga, Bc, lab = "Aggregate K and L (submitted specification)")
for (dr in list("MRT", "BHR", c("SYR", "YEM", "LBY", "IRQ", "SDN"), c("SDN", "LBN")))
  R[[length(R) + 1]] <- one(gsub_(dr), Bc, idv = sub_ids(dr), lab = paste("Excluding", paste(dr, collapse = ", ")))
for (te in c(2018, 2022)) R[[length(R) + 1]] <- one(g[g$year <= te, ], Bc, lab = paste("End year", te, "(no extrapolated data)"))
gw <- g; for (v in c("ly", gx)) { q <- quantile(gw[[v]], c(.025, .975)); gw[[v]] <- pmin(pmax(gw[[v]], q[1]), q[2]) }
R[[length(R) + 1]] <- one(gw, Bc, lab = "Growth rates winsorised at 2.5/97.5%")
gq <- g[!g$year %in% c(1991, 2011, 2020), ]; R[[length(R) + 1]] <- one(gq, Bc, lab = "Excluding 1991, 2011 and 2020")
rob <- do.call(rbind, R); rownames(rob) <- NULL
write.csv(rob, file.path(od, "R_T7_robustness.csv"), row.names = FALSE)
print(cbind(rob[, 1:3], round(rob[, -(1:3)], 3)))

# ---- B. breaks ----------------------------------------------------------------
N <- length(ids); W <- row_std(Bc); ev <- Re(eigen(W, only.values = TRUE)$values)
sdm_ll <- function(yt, Xt, Wyt) { lo <- 1 / min(ev) + 1e-4; hi <- 1 - 1e-4; n <- length(yt); Tt <- n / N
  conc <- function(rho) { ys <- yt - rho * Wyt; b <- qr.coef(qr(Xt), ys); r <- ys - Xt %*% b
    -n / 2 * log(2 * pi * sum(r^2) / n) - n / 2 + Tt * sum(log(1 - rho * ev)) }
  optimize(conc, c(lo, hi), maximum = TRUE)$objective }
X0 <- make_design(g, W, gx, TRUE, N); Xt0 <- apply(X0, 2, demean, N = N, effect = "individual")
yrs <- sort(unique(g$year)); cand <- 1996:2019            # 15% trimming of 1991-2024
post_cols <- function(y0) { p <- as.numeric(g$year >= y0); X <- cbind(g$de * p, splag(g$de * p, W, N))
  apply(X, 2, demean, N = N, effect = "individual") }
PC <- lapply(cand, post_cols)
scan <- function(yt) { Wyt <- demean(splag(yt, W, N), N, "individual"); l0 <- sdm_ll(yt, Xt0, Wyt)
  sapply(PC, function(pc) 2 * (sdm_ll(yt, cbind(Xt0, pc), Wyt) - l0)) }
yt0 <- demean(g$ly, N, "individual"); lr <- scan(yt0)
f0 <- sdm_light(yt0, Xt0, demean(splag(yt0, W, N), N, "individual"), W, N, ev)
u <- matrix(yt0 - f0$rho * demean(splag(yt0, W, N), N, "individual") - Xt0 %*% f0$b, N)
fit <- matrix(Xt0 %*% f0$b, N); Sinv <- solve(diag(N) - f0$rho * W); set.seed(11)
supb <- replicate(499, { s <- sample(c(-1, 1), N, TRUE); ys <- demean(as.vector(Sinv %*% (fit + u * s)), N, "individual"); max(scan(ys)) })
brk <- data.frame(year = cand, LR = lr)
cat(sprintf("sup-LR = %.2f at %d; wild-bootstrap p = %.3f; LR at 2011 = %.2f (chi2(2) p = %.3f)\n",
            max(lr), cand[which.max(lr)], mean(supb >= max(lr)), lr[cand == 2011], 1 - pchisq(lr[cand == 2011], 2)))
write.csv(brk, file.path(od, "R_T8_break_scan.csv"), row.names = FALSE)
write.csv(data.frame(supLR = max(lr), year = cand[which.max(lr)], p_boot = mean(supb >= max(lr)), LR2011 = lr[cand == 2011],
                     p2011_chi2 = 1 - pchisq(lr[cand == 2011], 2), B = length(supb)), file.path(od, "R_T8b_supLR.csv"), row.names = FALSE)

win <- list()
for (w in c("contig", "invdist", "knn3", "interconnection")) for (sp in list(c(1991, 2010), c(2011, 2024))) {
  dw <- g[g$year >= sp[1] & g$year <= sp[2], ]
  win[[length(win) + 1]] <- cbind(window = paste(sp, collapse = "-"), one(dw, Wset[[w]], lab = paste("W:", w)))
}
for (sp in list(c(1991, 2010), c(2011, 2024))) {
  dw <- g[g$year >= sp[1] & g$year <= sp[2] & g$id != "SDN", ]
  win[[length(win) + 1]] <- cbind(window = paste(sp, collapse = "-"), one(dw, Bc, idv = sub_ids("SDN"), lab = "Excluding Sudan"))
}
for (cut in 2007:2010) for (half in 1:2) {
  dw <- if (half == 1) g[g$year < cut, ] else g[g$year >= cut, ]
  win[[length(win) + 1]] <- cbind(window = if (half == 1) paste0("1991-", cut - 1) else paste0(cut, "-2024"), one(dw, Bc, lab = paste("Split at", cut)))
}
wt <- do.call(rbind, win); rownames(wt) <- NULL
write.csv(wt, file.path(od, "R_T9_windows.csv"), row.names = FALSE)
print(cbind(wt[, 1:2], round(wt[, c("rho", "theta", "direct", "indirect", "p_ind", "total", "p_tot")], 3)))

# ---- C. rolling windows ---------------------------------------------------------
roll <- do.call(rbind, lapply(2005:2024, function(e) cbind(end = e, one(g[g$year >= e - 14 & g$year <= e, ], Bc, lab = "rolling"))))
write.csv(roll, file.path(od, "R_T10_rolling.csv"), row.names = FALSE)

# ---- D. heterogeneity ---------------------------------------------------------------
loo <- do.call(rbind, lapply(ids, function(dr) cbind(dropped = dr, one(gsub_(dr), Bc, idv = sub_ids(dr), lab = "LOO"))))
write.csv(loo, file.path(od, "R_T11_leave_one_out.csv"), row.names = FALSE)
cat("LOO total range:", round(range(loo$total), 3), "| max p:", round(max(loo$p_tot), 4), "| indirect p<0.05 in", sum(loo$p_ind < .05), "of 18\n")
py <- function(d, xv, yv) {
  k <- length(xv); dm <- lapply(split(d, d$id), function(z) list(y = z[[yv]] - mean(z[[yv]]), X = scale(as.matrix(z[, xv]), scale = FALSE)))
  s2 <- sapply(dm, function(z) { b <- qr.coef(qr(z$X), z$y); sum((z$y - z$X %*% b)^2) / (length(z$y) - k - 1) })
  XX <- Reduce(`+`, Map(function(z, s) crossprod(z$X) / s, dm, s2)); Xy <- Reduce(`+`, Map(function(z, s) crossprod(z$X, z$y) / s, dm, s2))
  bw <- solve(XX, Xy); S <- sum(mapply(function(z, s) { b <- qr.coef(qr(z$X), z$y); t(b - bw) %*% crossprod(z$X) %*% (b - bw) / s }, dm, s2))
  Tt <- length(dm[[1]]$y); Nn <- length(dm); dl <- sqrt(Nn) * (S / Nn - k) / sqrt(2 * k); da <- sqrt(Nn) * (S / Nn - k) / sqrt(2 * k * (Tt - k - 1) / (Tt + 1))
  c(delta = dl, p = 2 * pnorm(-abs(dl)), delta_adj = da, p_adj = 2 * pnorm(-abs(da)))
}
het <- rbind(growth = py(g, gx, "ly"), levels = py(panel_sort(transform(raw, ly = y), ids), c("k", "l", "e"), "ly"))
print(round(het, 3)); write.csv(het, file.path(od, "R_T12_slope_homogeneity.csv"))
pdg <- pdata.frame(g, index = c("id", "year")); pdl <- pdata.frame(raw[raw$year <= 2024, ], index = c("id", "year"))
ccs <- list(CCE_MG_growth = pcce(ly ~ dk + dl + de, data = pdg, model = "mg"),
            CCE_P_growth  = pcce(ly ~ dk + dl + de, data = pdg, model = "p"),
            MG_growth     = pmg(ly ~ dk + dl + de, data = pdg, model = "mg"),
            CCE_MG_levels = pcce(y ~ k + l + e, data = pdl, model = "mg"),
            CCE_P_levels  = pcce(y ~ k + l + e, data = pdl, model = "p"))
cce <- do.call(rbind, lapply(names(ccs), function(k) { ct <- summary(ccs[[k]])$CoefTable; r <- grep("^d?e$", rownames(ct))
  cd <- tryCatch(pcdtest(ccs[[k]], test = "cd"), error = function(e) NULL)
  data.frame(model = k, est = ct[r, 1], se = ct[r, 2], p = ct[r, 4], CD = if (!is.null(cd)) unname(cd$statistic) else NA,
             p_CD = if (!is.null(cd)) cd$p.value else NA) }))
print(cce, digits = 3); write.csv(cce, file.path(od, "R_T13_cce_mg.csv"), row.names = FALSE)
cs <- do.call(rbind, lapply(split(g, g$id), function(z) { m <- lm(ly ~ dk + dl + de, z); ct <- summary(m)$coefficients
  data.frame(id = z$id[1], b_e = ct["de", 1], se = ct["de", 2]) }))
write.csv(cs, file.path(od, "R_T13b_country_slopes_growth.csv"), row.names = FALSE); print(cs[order(cs$b_e), ], digits = 3)

# ---- E. North Africa-5 -----------------------------------------------------------
raw5 <- read.csv(file.path(root, "data/clean/panel_NA5_rev.csv")); ids5 <- cfg$ids$NA5
g5 <- growth_panel(raw5, ids5)
P5 <- run_pipeline(g5, Wl$NA5$contig[ids5, ids5], ids5, label = "NA5 growth", xvars = gx)
saveRDS(P5, file.path(od, "R_NA5_growth.rds"))
write.csv(P5$coefs, file.path(od, "R_S8_NA5_growth_all_models.csv"), row.names = FALSE); write.csv(P5$fits, file.path(od, "R_S8b_NA5_fit.csv"), row.names = FALSE)
c5 <- P5$coefs; print(c5[c5$term %in% c("de", "W_de", "rho", "lambda"), ], digits = 3)
print(P5$impacts$SDM_FE[P5$impacts$SDM_FE$var == "de", ], digits = 3); cat("NA5 choice:", P5$choice, "| CD:", round(P5$tests$CD_FE, 3), "\n")
print(P5$tests$Wald_SDM_FE)
}))

# ============================== 8. Figures 1-4 ==============================
section("8. Figures 1-4", local({
# =============================================================================
# 15_revision_figures.R — figures for the revised manuscript (Dec 2026)
#   Fig 1  Map: electricity per capita 2024, land-border contiguity and
#          documented electricity interconnections
#   Fig 2  GDP and electricity per capita, index 2000 = 100 (1990 was a war
#          year for Kuwait and Iraq)
#   Fig 3  Rolling 15-year windows, growth-rate SDM-FE electricity effects, 2011 marked
#   Fig 4  Robustness: direct and total electricity effects across specifications
# =============================================================================

od <- file.path(root, "output/tables"); fd <- file.path(root, "output/figures"); dir.create(fd, showWarnings = FALSE)
W <- readRDS(file.path(root, "weights/weights.rds"))
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e4e3df"; GREEN <- "#1f8a5b"
FAM <- "Liberation Serif"
th <- theme_minimal(base_size = 9, base_family = FAM) + theme(
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
  axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2), plot.title = element_blank(),
  strip.text = element_text(colour = INK, face = "bold"), legend.position = "top", legend.title = element_blank(),
  legend.text = element_text(colour = INK), plot.background = element_rect(fill = "white", colour = NA))
d <- read.csv(file.path(root, "data/clean/panel_A18.csv"))
names18 <- c(DZA = "Algeria", MAR = "Morocco", MRT = "Mauritania", TUN = "Tunisia", LBY = "Libya", EGY = "Egypt", SDN = "Sudan",
  SYR = "Syria", JOR = "Jordan", IRQ = "Iraq", LBN = "Lebanon", YEM = "Yemen", OMN = "Oman", QAT = "Qatar", ARE = "UAE",
  KWT = "Kuwait", SAU = "Saudi Arabia", BHR = "Bahrain")
se_from_p <- function(est, p) abs(est) / qnorm(1 - pmax(p, 1e-300) / 2)

# ---- Fig 1 ----------------------------------------------------------------------
w <- st_read(file.path(root, "data/ne_50m_admin_0_countries.geojson"), quiet = TRUE)
w$iso <- ifelse(w$ISO_A3 == "-99", w$ADM0_A3, w$ISO_A3); sf_use_s2(FALSE)
mar_all <- st_union(st_union(st_geometry(w[w$iso == "MAR", ])), st_union(st_geometry(w[w$ADM0_A3 == "SAH", ])))
north <- st_as_sfc(st_bbox(c(xmin = -20, ymin = 27 + 40/60, xmax = 0, ymax = 37), crs = st_crs(w)))
mar_geom <- suppressWarnings(st_intersection(mar_all, north)); esh_geom <- suppressWarnings(st_difference(mar_all, north))
w <- w[w$ADM0_A3 != "SAH", ]; w$geometry[w$iso == "MAR"] <- mar_geom
esh <- st_sf(name = "Western Sahara", geometry = esh_geom)
e24 <- d[d$year == 2024, c("id", "E")]; w$E <- e24$E[match(w$iso, e24$id)]
cap <- rbind(DZA = c(36.75, 3.06), MAR = c(34.02, -6.83), MRT = c(18.08, -15.98), TUN = c(36.81, 10.18), LBY = c(32.89, 13.19),
  EGY = c(30.04, 31.24), SDN = c(15.50, 32.56), SYR = c(33.51, 36.29), JOR = c(31.95, 35.93), IRQ = c(33.31, 44.36),
  LBN = c(33.89, 35.50), YEM = c(15.37, 44.19), OMN = c(23.59, 58.41), QAT = c(25.29, 51.53), ARE = c(24.45, 54.38),
  KWT = c(29.38, 47.99), SAU = c(24.71, 46.68), BHR = c(26.23, 50.59))
mkseg <- function(B, type) { lk <- which(upper.tri(B) & B == 1, arr.ind = TRUE)
  data.frame(x = cap[rownames(B)[lk[, 1]], 2], y = cap[rownames(B)[lk[, 1]], 1], xend = cap[colnames(B)[lk[, 2]], 2],
             yend = cap[colnames(B)[lk[, 2]], 1], type = type) }
Bi <- as.matrix(read.csv(file.path(root, "weights/A18_interconnection_raw.csv"), row.names = 1))
seg <- rbind(mkseg(W$A18$contig, "Shared land border"), mkseg(Bi, "Electricity interconnection (World Bank 2013)"))
pts <- data.frame(x = cap[, 2], y = cap[, 1])
ramp <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
off <- ifelse(seg$type == "Shared land border", 0, 0.45)
p1 <- ggplot() + geom_sf(data = w, fill = "#f1f0ec", colour = "white", linewidth = 0.15) +
  geom_sf(data = w[!is.na(w$E), ], aes(fill = E), colour = "white", linewidth = 0.25) +
  geom_sf(data = esh, fill = "#f1f0ec", colour = INK2, linewidth = 0.35) +
  scale_fill_gradientn(colours = ramp, trans = "log10", breaks = c(300, 1000, 3000, 10000, 20000),
                       labels = c("300", "1,000", "3,000", "10,000", "20,000"), name = "kWh per capita, 2024") +
  geom_segment(data = transform(seg, y = y + off, yend = yend + off), aes(x = x, y = y, xend = xend, yend = yend, colour = type, linetype = type), linewidth = 0.5) +
  scale_colour_manual(values = c(GREEN, ORANGE), name = NULL) + scale_linetype_manual(values = c("22", "solid"), name = NULL) +
  geom_point(data = pts, aes(x, y), colour = INK, fill = "white", shape = 21, size = 1.3, stroke = 0.4) +
  coord_sf(xlim = c(-18, 60), ylim = c(10, 39), expand = FALSE) + theme_void(base_family = FAM, base_size = 9) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.title = element_text(colour = INK2, size = 8), legend.text = element_text(colour = INK2, size = 7),
        legend.key.width = unit(1.2, "cm"), legend.key.height = unit(0.25, "cm"), plot.background = element_rect(fill = "white", colour = NA)) +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5, order = 1))
ggsave(file.path(fd, "Fig1_map.png"), p1, width = 7, height = 4.0, dpi = 300)

# ---- Fig 2 ----------------------------------------------------------------------------
ix <- do.call(rbind, lapply(split(d, d$id), function(s) { s <- s[order(s$year), ]; b <- which(s$year == 2000)
  rbind(data.frame(id = s$id, year = s$year, v = 100 * s$Y / s$Y[b], series = "Real GDP per capita"),
        data.frame(id = s$id, year = s$year, v = 100 * s$E / s$E[b], series = "Electricity consumption per capita")) }))
ix$name <- factor(names18[ix$id], levels = sort(names18))
ix$series <- factor(ix$series, levels = c("Electricity consumption per capita", "Real GDP per capita"))
p2 <- ggplot(ix, aes(year, v, colour = series)) + geom_hline(yintercept = 100, colour = INK2, linewidth = 0.3) +
  geom_line(linewidth = 0.55) + facet_wrap(~name, ncol = 6) + scale_colour_manual(values = c(BLUE, ORANGE)) +
  scale_y_log10(breaks = c(25, 50, 100, 200, 400)) + scale_x_continuous(breaks = c(1990, 2005, 2020)) +
  labs(x = NULL, y = "Index, 2000 = 100 (log scale)") + th + theme(panel.spacing = unit(0.5, "lines"))
ggsave(file.path(fd, "Fig2_index.png"), p2, width = 7, height = 4.6, dpi = 300)

# ---- Fig 3 ------------------------------------------------------------------------------
r <- read.csv(file.path(od, "R_T10_rolling.csv"))
rl <- rbind(data.frame(end = r$end, est = r$direct, se = r$se_dir, effect = "Direct"),
            data.frame(end = r$end, est = r$indirect, se = r$se_ind, effect = "Indirect"),
            data.frame(end = r$end, est = r$total, se = r$se_tot, effect = "Total"))
rl$effect <- factor(rl$effect, levels = c("Direct", "Indirect", "Total"))
p3 <- ggplot(rl, aes(end, est)) + geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) +
  annotate("rect", xmin = 2010.5, xmax = 2024.5, ymin = -Inf, ymax = Inf, fill = "#f1f0ec") +
  geom_vline(xintercept = 2011, colour = ORANGE, linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), fill = BLUE, alpha = 0.18) +
  geom_line(colour = BLUE, linewidth = 0.6) + geom_point(colour = BLUE, size = 1.1) + facet_wrap(~effect, ncol = 3) +
  scale_x_continuous(breaks = c(2005, 2011, 2017, 2023)) +
  labs(x = "Last year of the 15-year window (shaded: windows that include 2011 or later)", y = "Electricity growth elasticity (95% CI)") + th
ggsave(file.path(fd, "Fig3_rolling.png"), p3, width = 7, height = 2.7, dpi = 300)

# ---- Fig 4 ---------------------------------------------------------------------------------
R <- read.csv(file.path(od, "R_T7_robustness.csv"))
lab <- c("W: noDZAMAR" = "W: without the Algeria-Morocco border", "W: invdist" = "W: inverse distance between capitals",
         "W: knn3" = "W: three nearest neighbours", "W: MRT" = "W: adding Morocco-Mauritania", "W: BHR" = "W: adding Bahrain-Saudi Arabia",
         "W: interconnection" = "W: electricity interconnections", "Excluding MRT" = "Excluding Mauritania", "Excluding BHR" = "Excluding Bahrain",
         "Excluding SYR, YEM, LBY, IRQ, SDN" = "Excluding Syria, Yemen, Libya, Iraq, Sudan", "Excluding SDN, LBN" = "Excluding Sudan and Lebanon")
R$lab <- ifelse(R$variant %in% names(lab), lab[R$variant], R$variant)
rr <- rbind(data.frame(lab = R$lab, est = R$direct, se = R$se_dir, effect = "Direct"),
            data.frame(lab = R$lab, est = R$total, se = R$se_tot, effect = "Total"))
rr$lab <- factor(rr$lab, levels = rev(R$lab)); rr$base <- rr$lab == R$lab[1]
p4 <- ggplot(rr, aes(est, lab)) + geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), height = 0, colour = BLUE, linewidth = 0.5) +
  geom_point(aes(shape = base), colour = BLUE, fill = "white", size = 1.8, stroke = 0.6, show.legend = FALSE) +
  scale_shape_manual(values = c(16, 21)) + facet_wrap(~effect, ncol = 2) +
  labs(x = "Electricity growth elasticity, SDM with country fixed effects (95% CI)", y = NULL) + th
ggsave(file.path(fd, "Fig4_robustness.png"), p4, width = 7, height = 4.4, dpi = 300)
cat("figures written to", fd, "\n")
}))

# ============================== 9. Common-denominator check ==============================
section("9. Common-denominator check", local({
# =============================================================================
# 16_revision_denominator.R — common-denominator check 
#   GDP and electricity per capita share population as denominator; errors in
#   population could induce a spurious correlation between their growth rates.
#   Check: total GDP growth on total electricity growth, aggregate investment and
#   labour growth and population growth (SDM-FE, contiguity, 1991-2024).
# =============================================================================

d <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv")); d <- d[order(d$id, d$year), ]
d$Ytot <- log(d$Y * d$pop); d$Etot <- log(d$E * d$pop); d$lp <- log(d$pop)
for (v in c("Ytot", "Etot", "lp")) d[[paste0("d", v)]] <- ave(d[[v]], d$id, FUN = function(z) c(NA, diff(z)))
ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
W <- readRDS(file.path(root, "weights/weights.rds")); B <- W$A18$contig[ids, ids]
g <- d[d$year >= 1991, ]; g$ly <- g$dYtot; g <- panel_sort(g, ids)
xv <- c("dkagg", "dlagg", "dEtot", "dlp")
m <- sp_fit(g, row_std(B), ids, "SDM", xvars = xv); im <- sp_impacts(m, xvars = xv, R = 2000)
out <- im[im$var == "dEtot", ]; print(out)
write.csv(out, file.path(root, "output/tables/R_T7b_denominator_check.csv"), row.names = FALSE)
}))

# ============================== 10. Simulated critical values for residual-based cointegration tests (Table 3) ==============================
section("10. Simulated critical values for residual-based cointegration tests (Table 3)", local({
# =============================================================================
# 17_revision_coint_mc.R — simulated critical values for residual-based CIPS
#   The standard CIPS tables (Pesaran 2007) are for observed series. Applied to
#   estimated residuals, the statistic has a different null distribution, so
#   we simulate it under H0 (no cointegration), keeping the observed data's
#   drift and cross-sectional dependence:
#     - draw one permutation of the years for Δy and an independent one for
#       (Δk, Δl, Δe); whole years are moved, so the cross-country correlation
#       within a year is kept, but any link between y and x is broken;
#     - cumulate from the observed 1990 levels;
#     - fit the levels SDM-FE and the CCE mean-group regression and compute
#       CIPS (one lag, no deterministic terms) on their residuals.
#   p-value = share of simulated statistics at or below the observed one.
# =============================================================================

ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
W <- row_std(readRDS(file.path(root, "weights/weights.rds"))$A18$contig[ids, ids])
d <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
d <- panel_sort(d[d$year >= 1990 & d$year <= 2024, ], ids); N <- length(ids); yrs <- 1990:2024; Tt <- length(yrs)
xv <- c("k", "l", "e")
mat <- function(v) matrix(d[[v]], N, Tt)                         # rows: countries, cols: years (panel_sort order)
L <- lapply(c(y = "y", k = "k", l = "l", e = "e"), mat); D <- lapply(L, function(m) m[, -1] - m[, -Tt])
stats <- function(dd) {
  dd$ly <- dd$y
  m <- sp_fit(dd, W, ids, "SDM", xvars = xv)
  c1 <- cipstest(pdata.frame(data.frame(id = dd$id, year = dd$year, u = m$resid), index = c("id", "year"))$u, lags = 1, type = "none", model = "cmg")
  cc <- pcce(y ~ k + l + e, data = pdata.frame(dd, index = c("id", "year")), model = "mg")
  r2 <- data.frame(id = index(cc)[[1]], year = index(cc)[[2]], u = as.numeric(residuals(cc)))
  c2 <- cipstest(pdata.frame(r2, index = c("id", "year"))$u, lags = 1, type = "none", model = "cmg")
  c(SDM_FE = unname(c1$statistic), CCE_MG = unname(c2$statistic))
}
obs <- suppressWarnings(stats(d)); print(obs)
rebuild <- function(py, px) {
  s <- d
  cum <- function(v, p) as.vector(cbind(L[[v]][, 1], L[[v]][, 1] + t(apply(D[[v]][, p, drop = FALSE], 1, cumsum))))
  s$y <- cum("y", py); for (v in xv) s[[v]] <- cum(v, px); s
}
set.seed(20261218); R <- 999
sim <- t(replicate(R, { py <- sample(Tt - 1); px <- sample(Tt - 1)
  tryCatch(suppressWarnings(stats(rebuild(py, px))), error = function(e) c(SDM_FE = NA, CCE_MG = NA)) }))
sim <- sim[complete.cases(sim), ]
res <- data.frame(test = c("CIPS on SDM-FE levels residuals", "CIPS on CCE-MG levels residuals"), stat = obs,
                  cv10 = apply(sim, 2, quantile, .10), cv05 = apply(sim, 2, quantile, .05), cv01 = apply(sim, 2, quantile, .01),
                  p_mc = sapply(1:2, function(j) mean(sim[, j] <= obs[j])), reps = nrow(sim), row.names = NULL)
print(res)
write.csv(res, file.path(root, "output/tables/R_T6c_cointegration_mc.csv"), row.names = FALSE)
}))

# ============================== 11. Wild-cluster bootstrap for robustness specifications (Table 7) ==============================
section("11. Wild-cluster bootstrap for robustness specifications (Table 7)", local({
# =============================================================================
# 18_revision_boot_robustness.R — wild-cluster bootstrap for the main robustness
#   specifications (same procedure as the baseline: Rademacher weights by
#   country, 999 replications, rho and all coefficients re-estimated per draw)
# =============================================================================

Wl <- readRDS(file.path(root, "weights/weights.rds"))
ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
raw <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv")); gx <- c("dk", "dl", "de"); g <- growth_panel(raw, ids)
Bi <- as.matrix(read.csv(file.path(root, "weights/A18_interconnection_raw.csv"), row.names = 1))
Bc <- Wl$A18$contig[ids, ids]
Wset <- list("Baseline: contiguity, country FE" = Bc, "W: noDZAMAR" = Wl$A18$contig_noDZAMAR[ids, ids], "W: invdist" = Wl$A18$inv_dist[ids, ids],
             "W: knn3" = Wl$A18$knn3[ids, ids], "W: MRT" = Wl$A18$contig_MRT[ids, ids], "W: BHR" = Wl$A18$contig_BHR[ids, ids], "W: interconnection" = Bi[ids, ids])
gw <- g; for (v in c("ly", gx)) { q <- quantile(gw[[v]], c(.025, .975)); gw[[v]] <- pmin(pmax(gw[[v]], q[1]), q[2]) }
conf <- c("SYR", "YEM", "LBY", "IRQ", "SDN")
specs <- c(lapply(names(Wset), function(n) list(lab = n, d = g, B = Wset[[n]], idv = ids, eff = "individual")),
  list(list(lab = "Two-way FE (country and year)", d = g, B = Bc, idv = ids, eff = "twoways"),
       list(lab = "Excluding MRT", d = g[g$id != "MRT", ], B = Bc, idv = setdiff(ids, "MRT"), eff = "individual"),
       list(lab = "Excluding SYR, YEM, LBY, IRQ, SDN", d = g[!g$id %in% conf, ], B = Bc, idv = setdiff(ids, conf), eff = "individual"),
       list(lab = "Growth rates winsorised at 2.5/97.5%", d = gw, B = Bc, idv = ids, eff = "individual")))
out <- do.call(rbind, lapply(specs, function(s) {
  wb <- wild_boot(s$d, row_std(s$B[s$idv, s$idv]), s$idv, gx, B = 999, seed = 2027, effect = s$eff)$summary
  r <- function(k) wb[wb$term == k, ]
  data.frame(variant = s$lab, direct = r("direct")$est, dir_lo = r("direct")$ci_lo, dir_hi = r("direct")$ci_hi, p_dir = r("direct")$p_sym,
             indirect = r("indirect")$est, ind_lo = r("indirect")$ci_lo, ind_hi = r("indirect")$ci_hi, p_ind = r("indirect")$p_sym,
             total = r("total")$est, tot_lo = r("total")$ci_lo, tot_hi = r("total")$ci_hi, p_tot = r("total")$p_sym)
}))
print(cbind(out[1], round(out[-1], 3)))
write.csv(out, file.path(root, "output/tables/R_T7c_robustness_wildboot.csv"), row.names = FALSE)
}))

# ============================== 12. Westerlund error-correction tests and block Monte Carlo (Table 3) ==============================
section("12. Westerlund error-correction tests and block Monte Carlo (Table 3)", local({
# =============================================================================
# 19_revision_coint_extra.R — further cointegration checks (revision, Dec 2026)
#   A. Westerlund (2007) error-correction tests, group-mean statistics Gt and
#      Ga, with the sieve bootstrap that Westerlund (2007, Sect. 4) proposes
#      for cross-sectionally dependent panels: the null model (no error
#      correction) is fitted unit by unit, its residuals and the regressors'
#      differences are resampled by whole years, so the cross-country
#      correlation within a year is kept, and Δy is rebuilt recursively.
#   B. The residual-CIPS Monte Carlo of script 17 with moving blocks of years
#      (lengths 3 and 5) in place of single years, so that short-run serial
#      dependence in Δy and Δx is kept under the null.
# =============================================================================
ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
W <- row_std(readRDS(file.path(root, "weights/weights.rds"))$A18$contig[ids, ids])
d <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
d <- panel_sort(d[d$year >= 1990 & d$year <= 2024, ], ids); N <- length(ids); yrs <- 1990:2024; Tt <- length(yrs)
xv <- c("k", "l", "e")
mat <- function(v) matrix(d[[v]], N, Tt)
L <- lapply(c(y = "y", k = "k", l = "l", e = "e"), mat); D <- lapply(L, function(m) m[, -1] - m[, -Tt])
od <- file.path(root, "output/tables")

# ---- A. Westerlund (2007) Gt and Ga with sieve bootstrap ----------------------
lag_m <- function(m, j) if (j == 0) m else cbind(matrix(NA, nrow(m), j), m[, 1:(ncol(m) - j), drop = FALSE])
lead_m <- function(m, j) if (j == 0) m else cbind(m[, (j + 1):ncol(m), drop = FALSE], matrix(NA, nrow(m), j))
shift <- function(m, j) if (j >= 0) lag_m(m, j) else lead_m(m, -j)
lrv <- function(u, M) { u <- u - mean(u); n <- length(u); g0 <- sum(u^2) / n
  g0 + 2 * sum(sapply(seq_len(M), function(j) (1 - j / (M + 1)) * sum(u[-(1:j)] * u[1:(n - j)]) / n)) }
# design for unit i; sp = c(p, q, ld): p lags of Δy, Δx lags 0..q and leads 1..ld; ecm = include y_{t-1}, x_{t-1}
unit_design <- function(i, Y, Xs, sp, ecm = TRUE) {
  dY <- Y - lag_m(Y, 1); dX <- lapply(Xs, function(m) m - lag_m(m, 1))
  Z <- cbind(1, if (ecm) cbind(lag_m(Y, 1)[i, ], sapply(Xs, function(m) lag_m(m, 1)[i, ])),
             if (sp[1] > 0) sapply(seq_len(sp[1]), function(j) lag_m(dY, j)[i, ]),
             do.call(cbind, lapply(dX, function(m) sapply(c(0:sp[2], -seq_len(sp[3])), function(j) shift(m, j)[i, ]))))
  list(y = dY[i, ], Z = Z)
}
west_stats <- function(Y, Xs, spec) {
  M <- floor(4 * (ncol(Y) / 100)^(2 / 9))
  res <- t(sapply(seq_len(nrow(Y)), function(i) {
    u <- unit_design(i, Y, Xs, spec[i, ]); ok <- complete.cases(cbind(u$y, u$Z)); y <- u$y[ok]; Z <- u$Z[ok, ]
    fit <- lm.fit(Z, y); e <- fit$residuals; s2 <- sum(e^2) / (length(y) - ncol(Z))
    V <- s2 * chol2inv(qr.R(fit$qr)); a <- fit$coefficients[2]
    a1 <- sqrt(lrv(e, M)) / sqrt(lrv(y, M))                     # alpha_i(1) = omega_u / omega_y
    c(Gt = a / sqrt(V[2, 2]), Ga = length(y) * a / a1)
  }))
  colMeans(res)
}
# lag/lead choice by AIC for each unit (common sample), p, q, ld in {0, 1}
aic_spec <- function(Y, Xs) {
  grid <- expand.grid(p = 0:1, q = 0:1, ld = 0:1)
  t(sapply(seq_len(nrow(Y)), function(i) {
    keep <- 4:(ncol(Y) - 1)
    aic <- apply(grid, 1, function(sp) { u <- unit_design(i, Y, Xs, sp); y <- u$y[keep]; Z <- u$Z[keep, ]
      e <- lm.fit(Z, y)$residuals; length(y) * log(sum(e^2) / length(y)) + 2 * ncol(Z) })
    unlist(grid[which.min(aic), ]) }))
}
west_boot <- function(spec, label, B = 999, seed = 2028) {
  Xs <- L[xv]; obs <- west_stats(L$y, Xs, spec)
  dX <- lapply(Xs, function(m) m - lag_m(m, 1))
  fits <- lapply(seq_len(N), function(i) {                     # null model: no error-correction terms
    u <- unit_design(i, L$y, Xs, spec[i, ], ecm = FALSE); ok <- complete.cases(cbind(u$y, u$Z))
    f <- lm.fit(u$Z[ok, , drop = FALSE], u$y[ok]); e <- rep(NA, Tt); e[ok] <- f$residuals; list(b = f$coefficients, e = e) })
  E <- t(sapply(fits, `[[`, "e")); tt <- which(colSums(is.na(E)) == 0)
  E <- E - rowMeans(E[, tt]); set.seed(seed)
  sim <- t(replicate(B, {
    s <- sample(tt, Tt - 1, replace = TRUE)                    # whole years, jointly for e and Δx
    dXs <- lapply(dX, function(m) cbind(NA, m[, s])); Es <- cbind(NA, E[, s])
    Xb <- lapply(seq_along(Xs), function(k) cbind(Xs[[k]][, 1], Xs[[k]][, 1] + t(apply(dXs[[k]][, -1], 1, cumsum))))
    dYb <- matrix(0, N, Tt)
    for (t in 2:Tt) for (i in 1:N) {
      sp <- spec[i, ]; z <- 1
      for (j in seq_len(sp[1])) z <- c(z, if (t - j >= 2) dYb[i, t - j] else 0)
      for (k in seq_along(Xs)) for (j in c(0:sp[2], -seq_len(sp[3]))) { tj <- t - j
        z <- c(z, if (tj >= 2 && tj <= Tt) dXs[[k]][i, tj] else 0) }
      dYb[i, t] <- sum(fits[[i]]$b * z) + Es[i, t]
    }
    Yb <- L$y[, 1] + t(apply(dYb, 1, cumsum)); Yb[, 1] <- L$y[, 1]
    west_stats(Yb, Xb, spec)
  }))
  data.frame(spec = label, stat = names(obs), value = obs,
             cv10 = apply(sim, 2, quantile, .10), cv05 = apply(sim, 2, quantile, .05),
             p_boot = sapply(1:2, function(j) mean(sim[, j] <= obs[j])), B = B, row.names = NULL)
}
fixed <- function(p, q, ld) matrix(c(p, q, ld), N, 3, byrow = TRUE)
sa <- aic_spec(L$y, L[xv]); print(table(apply(sa, 1, paste, collapse = "")))
wt <- rbind(west_boot(sa, "AIC by country (lags, leads 0-1)"),
            west_boot(fixed(1, 1, 0), "p=1, dx lags 0-1, no leads"), west_boot(fixed(1, 1, 1), "p=1, dx lags 0-1, 1 lead"),
            west_boot(fixed(1, 0, 0), "p=1, dx lag 0, no leads"), west_boot(fixed(0, 0, 0), "p=0, dx lag 0, no leads"))
print(wt); write.csv(wt, file.path(od, "R_T6d_westerlund.csv"), row.names = FALSE)

# ---- B. residual-CIPS Monte Carlo with moving blocks of years ------------------
stats <- function(dd) {
  dd$ly <- dd$y                                                  # sp_fit's dependent variable is ly
  m <- sp_fit(dd, W, ids, "SDM", xvars = xv)
  c1 <- cipstest(pdata.frame(data.frame(id = dd$id, year = dd$year, u = m$resid), index = c("id", "year"))$u, lags = 1, type = "none", model = "cmg")
  cc <- pcce(y ~ k + l + e, data = pdata.frame(dd, index = c("id", "year")), model = "mg")
  r2 <- data.frame(id = index(cc)[[1]], year = index(cc)[[2]], u = as.numeric(residuals(cc)))
  c2 <- cipstest(pdata.frame(r2, index = c("id", "year"))$u, lags = 1, type = "none", model = "cmg")
  c(SDM_FE = unname(c1$statistic), CCE_MG = unname(c2$statistic))
}
obs <- suppressWarnings(stats(d))
rebuild <- function(py, px) {
  s <- d
  cum <- function(v, p) as.vector(cbind(L[[v]][, 1], L[[v]][, 1] + t(apply(D[[v]][, p, drop = FALSE], 1, cumsum))))
  s$y <- cum("y", py); for (v in xv) s[[v]] <- cum(v, px); s
}
blocks <- function(n, b) { st <- sample(n, ceiling(n / b), TRUE)       # circular moving blocks
  unlist(lapply(st, function(s0) ((s0 - 1 + 0:(b - 1)) %% n) + 1))[1:n] }
R <- 499; mc <- list()
for (b in c(3, 5)) {
  set.seed(20261219 + b)
  sim <- t(replicate(R, tryCatch(suppressWarnings(stats(rebuild(blocks(Tt - 1, b), blocks(Tt - 1, b)))),
                                 error = function(e) c(SDM_FE = NA, CCE_MG = NA))))
  sim <- sim[complete.cases(sim), ]
  mc[[length(mc) + 1]] <- data.frame(test = c("CIPS on SDM-FE levels residuals", "CIPS on CCE-MG levels residuals"),
    block = b, stat = obs, cv10 = apply(sim, 2, quantile, .10), cv05 = apply(sim, 2, quantile, .05),
    p_mc = sapply(1:2, function(j) mean(sim[, j] <= obs[j])), reps = nrow(sim), row.names = NULL)
}
mc <- do.call(rbind, mc); print(mc)
write.csv(mc, file.path(od, "R_T6e_cointegration_mc_blocks.csv"), row.names = FALSE)
}))

# ============================== 13. Break-test checks: bootstrap critical values, clustered sup-Wald ==============================
section("13. Break-test checks: bootstrap critical values, clustered sup-Wald", local({
# =============================================================================
# 20_revision_break_check.R — checks on the sup-LR break test (revision, Dec 2026)
#   1. Re-runs the scan and the fixed-regressor wild bootstrap of script 14
#      (Hansen 2000): data are generated under the no-break SDM with
#      Rademacher weights by country, and every draw repeats the full search
#      over 1996-2019 (15% trimming of 1991-2024). Saves bootstrap critical
#      values.
#   2. Country-clustered sup-Wald test of the same two break terms, with the
#      same bootstrap, as a heteroskedasticity-robust counterpart: the Gaussian
#      LR assumes one error variance for all countries and years.
#   3. Residual dispersion by year under the no-break model.
# =============================================================================
Wl <- readRDS(file.path(root, "weights/weights.rds")); od <- file.path(root, "output/tables")
ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
raw <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
gx <- c("dk", "dl", "de"); g <- growth_panel(raw, ids); Bc <- Wl$A18$contig[ids, ids]

N <- length(ids); W <- row_std(Bc); ev <- Re(eigen(W, only.values = TRUE)$values)
sdm_ll <- function(yt, Xt, Wyt) { lo <- 1 / min(ev) + 1e-4; hi <- 1 - 1e-4; n <- length(yt); Tt <- n / N
  conc <- function(rho) { ys <- yt - rho * Wyt; b <- qr.coef(qr(Xt), ys); r <- ys - Xt %*% b
    -n / 2 * log(2 * pi * sum(r^2) / n) - n / 2 + Tt * sum(log(1 - rho * ev)) }
  optimize(conc, c(lo, hi), maximum = TRUE)$objective }
X0 <- make_design(g, W, gx, TRUE, N); Xt0 <- apply(X0, 2, demean, N = N, effect = "individual")
cand <- 1996:2019
post_cols <- function(y0) { p <- as.numeric(g$year >= y0); X <- cbind(g$de * p, splag(g$de * p, W, N))
  apply(X, 2, demean, N = N, effect = "individual") }
PC <- lapply(cand, post_cols)
cl <- match(g$id, ids)                                        # country of each row
scan_lr <- function(yt) { Wyt <- demean(splag(yt, W, N), N, "individual"); l0 <- sdm_ll(yt, Xt0, Wyt)
  sapply(PC, function(pc) 2 * (sdm_ll(yt, cbind(Xt0, pc), Wyt) - l0)) }
scan_wald <- function(yt) {                                   # rho from the no-break fit, cluster-robust Wald
  Wyt <- demean(splag(yt, W, N), N, "individual"); rho <- sdm_light(yt, Xt0, Wyt, W, N, ev)$rho; ys <- yt - rho * Wyt
  sapply(PC, function(pc) { X <- cbind(Xt0, pc); XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, ys)
    u <- as.vector(ys - X %*% b); S <- rowsum(X * u, cl); V <- XtXi %*% crossprod(S) %*% XtXi * N / (N - 1)
    j <- ncol(X) - 1:0; as.numeric(t(b[j]) %*% solve(V[j, j], b[j])) }) }

yt0 <- demean(g$ly, N, "individual"); lr <- scan_lr(yt0); wd <- scan_wald(yt0)
f0 <- sdm_light(yt0, Xt0, demean(splag(yt0, W, N), N, "individual"), W, N, ev)
u <- matrix(yt0 - f0$rho * demean(splag(yt0, W, N), N, "individual") - Xt0 %*% f0$b, N)
fit <- matrix(Xt0 %*% f0$b, N); Sinv <- solve(diag(N) - f0$rho * W)
set.seed(11)                                                  # same draws as script 14
bt <- t(replicate(499, { s <- sample(c(-1, 1), N, TRUE); ys <- demean(as.vector(Sinv %*% (fit + u * s)), N, "individual")
  c(LR = max(scan_lr(ys)), Wald = max(scan_wald(ys))) }))
out <- data.frame(test = c("sup-LR (Gaussian likelihood)", "sup-Wald (country-clustered)"),
                  stat = c(max(lr), max(wd)), year = cand[c(which.max(lr), which.max(wd))],
                  cv90 = apply(bt, 2, quantile, .90), cv95 = apply(bt, 2, quantile, .95), cv99 = apply(bt, 2, quantile, .99),
                  p_boot = c(mean(bt[, 1] >= max(lr)), mean(bt[, 2] >= max(wd))), B = nrow(bt), row.names = NULL)
print(out); write.csv(out, file.path(od, "R_T8c_break_check.csv"), row.names = FALSE)
write.csv(data.frame(year = cand, LR = lr, Wald_cluster = wd), file.path(od, "R_T8d_break_scan_both.csv"), row.names = FALSE)
yrs <- sort(unique(g$year))
disp <- data.frame(year = yrs, resid_sd = apply(u, 2, sd), max_abs = apply(abs(u), 2, max),
                   country_max = ids[apply(abs(u), 2, which.max)])
print(disp); write.csv(disp, file.path(od, "R_T8e_resid_by_year.csv"), row.names = FALSE)
}))

# ============================== 14. Growth-rate SDM with error-correction terms (Table S9) ==============================
section("14. Growth-rate SDM with error-correction terms (Table S9)", local({
# =============================================================================
# 21_revision_ecm_check.R — growth-rate SDM with error-correction terms
#   The Westerlund (2007) tests (script 19) reject no cointegration for some
#   lag choices. If some countries are cointegrated, the growth-rate model
#   omits an error-correction term. This script adds one and re-estimates
#   the electricity effects:
#     (a) lagged residual of country-by-country levels regressions
#         y = a_i + b_i'(k, l, e) (heterogeneous long run);
#     (b) unrestricted form: lagged levels y, k, l, e as extra regressors.
#   Effects: ML (delta-method simulation) and wild-cluster bootstrap CIs.
# =============================================================================
Wl <- readRDS(file.path(root, "weights/weights.rds")); od <- file.path(root, "output/tables")
ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
raw <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
raw <- panel_sort(raw[raw$year >= 1990 & raw$year <= 2024 & raw$id %in% ids, ], ids)
W <- row_std(Wl$A18$contig[ids, ids])

# country-specific long-run residuals and lagged levels
raw$ect <- NA
for (i in ids) { r <- raw$id == i; raw$ect[r] <- residuals(lm(y ~ k + l + e, data = raw[r, ])) }
lagv <- function(v) ave(raw[[v]], raw$id, FUN = function(z) c(NA, z[-length(z)]))
for (v in c("ect", "y", "k", "l", "e")) raw[[paste0(v, "_1")]] <- lagv(v)
g <- growth_panel(raw, ids)

specs <- list("Baseline growth-rate SDM-FE" = c("dk", "dl", "de"),
              "+ lagged country-specific ECT" = c("dk", "dl", "de", "ect_1"),
              "+ lagged levels of y, k, l, e" = c("dk", "dl", "de", "y_1", "k_1", "l_1", "e_1"))
out <- do.call(rbind, lapply(names(specs), function(nm) {
  xv <- specs[[nm]]
  m <- sp_fit(g, W, ids, "SDM", xvars = xv); im <- sp_impacts(m, xvars = xv, R = 2000); im <- im[im$var == "de", ]
  wb <- wild_boot(g, W, ids, xv, B = 999)$summary
  adj <- if ("ect_1" %in% xv) "ect_1" else if ("y_1" %in% xv) "y_1" else NA
  se <- sqrt(diag(m$vcov))
  data.frame(spec = nm, rho = m$coef["rho"], direct = im$est[1], p_dir = im$p[1], indirect = im$est[2], p_ind = im$p[2],
             total = im$est[3], p_tot = im$p[3],
             tot_boot_lo = wb$ci_lo[wb$term == "total"], tot_boot_hi = wb$ci_hi[wb$term == "total"],
             ind_boot_p = wb$p_sym[wb$term == "indirect"],
             adj_coef = if (is.na(adj)) NA else m$coef[adj], adj_p = if (is.na(adj)) NA else 2 * pnorm(-abs(m$coef[adj] / se[adj])),
             row.names = NULL)
}))
print(out); write.csv(out, file.path(od, "R_T6f_ecm_check.csv"), row.names = FALSE)
}))

# ============================== 15. Size of the bootstrap Westerlund tests under no cointegration (Table 3 note) ==============================
section("15. Size of the bootstrap Westerlund tests under no cointegration (Table 3 note)", local({
# =============================================================================
# 22_revision_westerlund_size.R — size of the bootstrap Westerlund tests
#   Checks the procedure of script 19 by simulation under the null of no
#   cointegration. Each simulated panel cumulates circular moving blocks of
#   three years of the observed growth rates, drawn independently for Δy and
#   for (Δk, Δl, Δe): whole years are moved, so cross-country correlation and
#   short-run serial correlation are kept, and y and x are unrelated in the
#   long run. On each panel the full procedure is run (AIC lag choice where
#   used, sieve bootstrap with 199 draws), and the share of p-values at or
#   below 0.05 and 0.10 is the empirical size.
# =============================================================================
ids <- jsonlite::fromJSON(file.path(root, "data/clean/sample_config.json"))$ids$A18
d <- read.csv(file.path(root, "data/clean/panel_A18_rev.csv"))
d <- panel_sort(d[d$year >= 1990 & d$year <= 2024, ], ids); N <- length(ids); Tt <- 35
xv <- c("k", "l", "e")
L <- lapply(c(y = "y", k = "k", l = "l", e = "e"), function(v) matrix(d[[v]], N, Tt))
D <- lapply(L, function(m) m[, -1] - m[, -Tt])

lag_m <- function(m, j) if (j == 0) m else cbind(matrix(NA, nrow(m), j), m[, 1:(ncol(m) - j), drop = FALSE])
lead_m <- function(m, j) if (j == 0) m else cbind(m[, (j + 1):ncol(m), drop = FALSE], matrix(NA, nrow(m), j))
shift <- function(m, j) if (j >= 0) lag_m(m, j) else lead_m(m, -j)
lrv <- function(u, M) { u <- u - mean(u); n <- length(u); g0 <- sum(u^2) / n
  g0 + 2 * sum(sapply(seq_len(M), function(j) (1 - j / (M + 1)) * sum(u[-(1:j)] * u[1:(n - j)]) / n)) }
unit_design <- function(i, Y, Xs, sp, ecm = TRUE) {
  dY <- Y - lag_m(Y, 1); dX <- lapply(Xs, function(m) m - lag_m(m, 1))
  Z <- cbind(1, if (ecm) cbind(lag_m(Y, 1)[i, ], sapply(Xs, function(m) lag_m(m, 1)[i, ])),
             if (sp[1] > 0) sapply(seq_len(sp[1]), function(j) lag_m(dY, j)[i, ]),
             do.call(cbind, lapply(dX, function(m) sapply(c(0:sp[2], -seq_len(sp[3])), function(j) shift(m, j)[i, ]))))
  list(y = dY[i, ], Z = Z)
}
west_stats <- function(Y, Xs, spec) {
  M <- floor(4 * (ncol(Y) / 100)^(2 / 9))
  colMeans(t(sapply(seq_len(nrow(Y)), function(i) {
    u <- unit_design(i, Y, Xs, spec[i, ]); ok <- complete.cases(cbind(u$y, u$Z)); y <- u$y[ok]; Z <- u$Z[ok, ]
    fit <- lm.fit(Z, y); e <- fit$residuals; s2 <- sum(e^2) / (length(y) - ncol(Z))
    V <- s2 * chol2inv(qr.R(fit$qr)); a <- fit$coefficients[2]
    c(Gt = a / sqrt(V[2, 2]), Ga = length(y) * a / (sqrt(lrv(e, M)) / sqrt(lrv(y, M))))
  })))
}
aic_spec <- function(Y, Xs) {
  grid <- expand.grid(p = 0:1, q = 0:1, ld = 0:1)
  t(sapply(seq_len(nrow(Y)), function(i) { keep <- 4:(ncol(Y) - 1)
    aic <- apply(grid, 1, function(sp) { u <- unit_design(i, Y, Xs, sp); e <- lm.fit(u$Z[keep, ], u$y[keep])$residuals
      length(keep) * log(sum(e^2) / length(keep)) + 2 * ncol(u$Z) })
    unlist(grid[which.min(aic), ]) }))
}
west_p <- function(Y, Xs, spec, B) {                            # same algorithm as script 19, data as arguments
  obs <- west_stats(Y, Xs, spec); dX <- lapply(Xs, function(m) m - lag_m(m, 1))
  fits <- lapply(seq_len(N), function(i) {
    u <- unit_design(i, Y, Xs, spec[i, ], ecm = FALSE); ok <- complete.cases(cbind(u$y, u$Z))
    f <- lm.fit(u$Z[ok, , drop = FALSE], u$y[ok]); e <- rep(NA, Tt); e[ok] <- f$residuals; list(b = f$coefficients, e = e) })
  E <- t(sapply(fits, `[[`, "e")); tt <- which(colSums(is.na(E)) == 0); E <- E - rowMeans(E[, tt])
  sim <- t(replicate(B, {
    s <- sample(tt, Tt - 1, replace = TRUE)
    dXs <- lapply(dX, function(m) cbind(NA, m[, s])); Es <- cbind(NA, E[, s])
    Xb <- lapply(seq_along(Xs), function(k) cbind(Xs[[k]][, 1], Xs[[k]][, 1] + t(apply(dXs[[k]][, -1], 1, cumsum))))
    dYb <- matrix(0, N, Tt)
    for (t in 2:Tt) for (i in 1:N) { sp <- spec[i, ]; z <- 1
      for (j in seq_len(sp[1])) z <- c(z, if (t - j >= 2) dYb[i, t - j] else 0)
      for (k in seq_along(Xs)) for (j in c(0:sp[2], -seq_len(sp[3]))) { tj <- t - j; z <- c(z, if (tj >= 2 && tj <= Tt) dXs[[k]][i, tj] else 0) }
      dYb[i, t] <- sum(fits[[i]]$b * z) + Es[i, t] }
    Yb <- Y[, 1] + t(apply(dYb, 1, cumsum)); Yb[, 1] <- Y[, 1]
    west_stats(Yb, Xb, spec) }))
  c(Gt = mean(sim[, 1] <= obs[1]), Ga = mean(sim[, 2] <= obs[2]))
}
blocks <- function(n, b) { st <- sample(n, ceiling(n / b), TRUE); unlist(lapply(st, function(s0) ((s0 - 1 + 0:(b - 1)) %% n) + 1))[1:n] }
null_panel <- function() { py <- blocks(Tt - 1, 3); px <- blocks(Tt - 1, 3)
  cum <- function(v, p) cbind(L[[v]][, 1], L[[v]][, 1] + t(apply(D[[v]][, p, drop = FALSE], 1, cumsum)))
  list(Y = cum("y", py), Xs = lapply(xv, function(v) cum(v, px))) }

R <- 400; B <- 199
RNGkind("L'Ecuyer-CMRG"); set.seed(20261220)                   # reproducible streams across two cores
pv <- do.call(rbind, parallel::mclapply(seq_len(R), function(r) { s <- null_panel()
  c(AIC = west_p(s$Y, s$Xs, aic_spec(s$Y, s$Xs), B), fixed = west_p(s$Y, s$Xs, matrix(c(1, 1, 0), N, 3, byrow = TRUE), B)) },
  mc.cores = 2, mc.set.seed = TRUE))
out <- data.frame(procedure = c("AIC by country", "AIC by country", "p=1, dx lags 0-1, no leads", "p=1, dx lags 0-1, no leads"),
                  stat = rep(c("Gt", "Ga"), 2), size05 = colMeans(pv <= 0.05), size10 = colMeans(pv <= 0.10), R = R, B = B, row.names = NULL)
print(out); write.csv(out, file.path(root, "output/tables/R_T6g_westerlund_size.csv"), row.names = FALSE)
}))

cat("\nAll steps completed. Tables in output/tables, figures in output/figures.\n")