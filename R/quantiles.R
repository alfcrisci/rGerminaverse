#' Tempi di germinazione (T10, T50, ...) e velocita' dalle curve adattate
#'
#' Per default i quantili sono **non ristretti**: T50 e' il tempo al 50% di
#' TUTTI i semi. Se la frazione germinabile d e' minore di `probs`, il
#' quantile non esiste (`NA`): e' l'informazione corretta, non un errore.
#' I quantili ristretti (riferiti ai soli germinati, come MGT, il T50 di
#' Coolbear o `drc::ED()`) sono disponibili ma sconsigliati per confrontare
#' trattamenti (Onofri et al. 2022).
#'
#' @param fit oggetto `germfit`.
#' @param probs proporzioni (es. `c(0.1, 0.5)`).
#' @param rate `TRUE` per avere anche le velocita' (1 / tempo).
#' @param restricted quantili ristretti.
#' @param robust ES robusti per unita' (motori base e drcte).
#' @details Con `engine = "stan"` si ottengono mediana e intervallo credibile
#'   al 95% e `p_reached`, la probabilita' a posteriori che la proporzione
#'   `prob` venga raggiunta (cioe' che d > prob).
#' @return data frame.
#' @export
germ_quantiles <- function(fit, probs = c(0.1, 0.5), rate = TRUE,
                           restricted = FALSE, robust = TRUE) {
  stopifnot(inherits(fit, "germfit"))
  out <- lapply(names(fit$fits), function(s) {
    f <- fit$fits[[s]]
    if (fit$engine == "stan") return(quant_stan(f, s, probs, rate, restricted))
    if (fit$engine == "base") {
      if (fit$model != "LL.3") stop("Il motore base calcola i quantili solo per LL.3.")
      do.call(rbind, lapply(names(f), function(k) do.call(rbind, lapply(probs, function(p) {
        q <- if (f[[k]]$ok) ll3_quant(f[[k]]$par, p, restricted) else NA_real_
        se <- if (f[[k]]$ok) ll3_quant_se(f[[k]], p, restricted, robust) else NA_real_
        data.frame(stratum = s, curve = k, prob = p, time = q, se = se,
                   lower = q - 1.96 * se, upper = q + 1.96 * se,
                   rate = if (rate) 1 / q else NA_real_)
      }))))
    } else quant_drcte(f, s, probs, rate, restricted, robust)
  })
  res <- do.call(rbind, out); rownames(res) <- NULL
  if (!rate) res[c("rate", "rate_lower", "rate_upper")] <- NULL
  res
}

quant_drcte <- function(m, s, probs, rate, restricted, robust) {
  d <- attr(m, "rgv_data")
  mk <- function(r) {
    a <- list(quote(quantile), m, probs = probs, restricted = restricted,
              rate = r, interval = TRUE, display = FALSE)
    if (robust) { a$robust <- TRUE; a$units <- quote(Units) }
    q <- eval(as.call(a), d, environment())
    as.data.frame(q)
  }
  q <- mk(FALSE)
  res <- data.frame(stratum = s, label = rownames(q), q, row.names = NULL)
  if (rate) {
    r <- tryCatch(mk(TRUE), error = function(e) NULL)
    if (!is.null(r)) res$rate <- r[[1]]
  }
  res
}
