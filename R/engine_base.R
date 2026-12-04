# Motore "base": log-logistica a 3 parametri per dati censurati per
# intervallo, scritta in R base (stessa verosimiglianza di drcte::drmte con
# fct = LL.3()). Parametrizzazione: F(t) = d / (1 + exp(-b (log t - log e))),
# b > 0 (in drc/drcte il segno di b e' opposto). Stima su scala trasformata
# th = (log b, logit d, log e) per rispettare i vincoli b > 0, 0 < d < 1.

ll3_cdf <- function(t, p) {
  out <- p[2] / (1 + exp(-p[1] * (log(pmax(t, 1e-300)) - log(p[3]))))
  out[t <= 0] <- 0
  out[is.infinite(t)] <- 1          # riga finale: anche la frazione non germinabile
  out
}
th2par <- function(th) c(b = exp(th[[1]]), d = stats::plogis(th[[2]]), e = exp(th[[3]]))

ll3_loglik_rows <- function(p, d) {
  pr <- ll3_cdf(d$timeAf, p) - ll3_cdf(d$timeBef, p)
  ifelse(d$count > 0, d$count * log(pmax(pr, 1e-300)), 0)
}

num_grad <- function(f, x, h = 1e-5) {
  vapply(seq_along(x), function(i) {
    e <- replace(numeric(length(x)), i, h * max(1, abs(x[i])))
    (f(x + e) - f(x - e)) / (2 * e[i])
  }, numeric(1))
}

ll3_fit_base <- function(d, start = NULL, se = TRUE) {
  fin <- is.finite(d$timeAf)
  germ <- sum(d$count[fin]); tot <- sum(d$count)
  nll <- function(th) -sum(ll3_loglik_rows(th2par(th), d))
  if (germ == 0)
    return(list(ok = FALSE, ll = 0, par = c(b = NA, d = 0, e = NA), th = NULL,
                germ = 0, seeds = tot, V = matrix(NA, 3, 3), Vr = matrix(NA, 3, 3)))
  if (!is.null(start)) {                        # avvio unico (permutazioni)
    o <- stats::optim(start, nll, method = "BFGS", control = list(maxit = 500))
    return(list(ok = TRUE, ll = -o$value))
  }
  tt <- rep(d$timeAf[fin], d$count[fin])
  st <- expand.grid(lb = log(c(1, 3, 8)),
                    ld = stats::qlogis(min(max(germ / tot, 0.02), 0.98)),
                    le = log(unique(c(stats::median(tt), max(tt)))))
  best <- NULL
  for (i in seq_len(nrow(st))) {
    o <- try(stats::optim(unlist(st[i, ]), nll, method = "BFGS",
                          control = list(maxit = 2000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  th <- best$par; p <- th2par(th)
  res <- list(ok = TRUE, ll = -best$value, par = p, th = th, germ = germ, seeds = tot,
              converged = best$convergence == 0)
  if (se) {
    H <- try(stats::optimHess(th, nll), silent = TRUE)
    Hinv <- if (inherits(H, "try-error")) NULL else tryCatch(solve(H), error = function(e) NULL)
    if (is.null(Hinv)) Hinv <- matrix(NA, 3, 3)
    G <- t(vapply(split(d, d$Units), function(u)
      num_grad(function(q) sum(ll3_loglik_rows(th2par(q), u)), th), numeric(3)))
    J <- diag(c(p[1], p[2] * (1 - p[2]), p[3]))
    Vth_r <- Hinv %*% crossprod(G) %*% Hinv
    res$Vth <- Hinv; res$Vth_r <- Vth_r
    res$V  <- J %*% Hinv %*% J
    res$Vr <- J %*% Vth_r %*% J
    dimnames(res$V) <- dimnames(res$Vr) <- list(names(p), names(p))
  }
  res
}

# quantile non ristretto (prob riferita a TUTTI i semi) o ristretto
ll3_quant <- function(p, prob, restricted = FALSE) {
  b <- p[[1]]; d <- p[[2]]; e <- p[[3]]
  if (restricted) return(exp(log(e) - log(1 / prob - 1) / b))
  if (is.na(d) || prob >= d) return(NA_real_)
  exp(log(e) - log(d / prob - 1) / b)
}
ll3_quant_se <- function(fit, prob, restricted = FALSE, robust = TRUE) {
  V <- if (robust) fit$Vth_r else fit$Vth
  if (is.null(V) || is.na(ll3_quant(fit$par, prob, restricted))) return(NA_real_)
  g <- try(num_grad(function(q) ll3_quant(th2par(q), prob, restricted), fit$th), silent = TRUE)
  if (inherits(g, "try-error") || anyNA(g)) return(NA_real_)
  sqrt(max(drop(t(g) %*% V %*% g), 0))
}
