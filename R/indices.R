#' Indici di germinazione per unita' sperimentale
#'
#' Calcola gli indici classici per ogni capsula. Con `engine = "base"` gli
#' indici sono calcolati qui, con le formule di 'GerminaR' e
#' 'germinationmetrics'; con gli altri motori si chiama il pacchetto
#' corrispondente e si restituisce il suo output completo.
#'
#' Indici del motore base: `GRP` (% germinazione), `MGT` (tempo medio, sui
#' soli germinati), `MGR` (1/MGT), `SDG`, `CVG` (dev. standard e CV del
#' tempo), `UNC` (incertezza, bit), `SYN` (sincronia), `T50_Coolbear`
#' (ristretto), `T_first`, `T_last`.
#'
#' Attenzione: questi indici ignorano la censura e, tranne GRP, i semi non
#' germinati. Usarli per descrivere, non come unica base per i confronti:
#' vedi [germ_compare()].
#'
#' @param x oggetto `germdata`.
#' @param engine `"base"`, `"GerminaR"`, `"germinationmetrics"`.
#' @param strata fattori per cui i calendari di ispezione possono differire
#'   (default: tutti i fattori tranne l'ultimo).
#' @return data frame, una riga per unita'.
#' @examples
#' head(germ_indices(ugolini))
#' @export
germ_indices <- function(x, engine = c("base", "GerminaR", "germinationmetrics"),
                         strata = NULL) {
  stopifnot(inherits(x, "germdata"))
  engine <- match.arg(engine)
  g <- attr(x, "groups")
  if (is.null(strata)) strata <- g[-length(g)]
  if (engine == "base") {
    res <- do.call(rbind, lapply(split(as_df(x), x$Units), indices_unit, groups = c(g, attr(x, "unit_col"))))
    res <- res[order(match(res$Units, unique(x$Units))), ]
    rownames(res) <- NULL
    return(res)
  }
  if (!requireNamespace(engine, quietly = TRUE))
    stop("Il pacchetto '", engine, "' non e' installato.")
  w <- germ_wide(x, prefix = "D")
  key <- if (length(strata)) do.call(paste, c(unname(as.list(w[, strata, drop = FALSE])), sep = " / ")) else rep("all", nrow(w))
  out <- lapply(split(w, factor(key, levels = unique(key))), function(ws) {
    ws <- ws[, colSums(is.na(ws)) == 0, drop = FALSE]
    dc <- grep("^D[0-9.]+$", names(ws), value = TRUE)
    if (engine == "GerminaR") {
      GerminaR::ger_summary(SeedN = "Seeds", evalName = "D", data = ws)
    } else {
      germinationmetrics::germination.indices(ws, total.seeds.col = "Seeds",
        counts.intervals.cols = dc, intervals = as.numeric(sub("D", "", dc)),
        partial = TRUE)
    }
  })
  res <- do.call(rbind, out); rownames(res) <- NULL
  res
}

indices_unit <- function(u, groups) {
  S <- u$nSeeds[1]
  u <- u[is.finite(u$timeAf), ]
  n <- u$count; t <- u$timeAf; N <- sum(n)
  mgt <- if (N > 0) sum(n * t) / N else NA_real_
  vgt <- if (N > 1) sum(n * (t - mgt)^2) / (N - 1) else NA_real_
  f <- if (N > 0) n[n > 0] / N else NA_real_
  cn <- cumsum(n); t50 <- NA_real_
  if (N > 0) {
    h <- N / 2; j <- which(cn > h)[1]
    t50 <- if (j == 1) t[1] else t[j - 1] + (h - cn[j - 1]) * (t[j] - t[j - 1]) / (cn[j] - cn[j - 1])
  }
  data.frame(u[1, groups, drop = FALSE], Units = u$Units[1], Seeds = S, Germ = N,
             GRP = 100 * N / S, MGT = mgt, MGR = if (N > 0) 1 / mgt else NA_real_,
             SDG = sqrt(vgt), CVG = 100 * sqrt(vgt) / mgt,
             UNC = if (N > 0) -sum(f * log2(f)) else NA_real_,
             SYN = if (N > 1) sum(n * (n - 1) / 2) / (N * (N - 1) / 2) else NA_real_,
             T50_Coolbear = t50,
             T_first = if (N > 0) t[which(n > 0)[1]] else NA_real_,
             T_last = if (N > 0) t[max(which(n > 0))] else NA_real_,
             row.names = NULL)
}

#' ANOVA a una via su un indice, per strato
#'
#' L'approccio "classico" (come in 'GerminaR'): utile per confrontarlo con
#' [germ_compare()]. Per la % di germinazione e' disponibile anche un GLM
#' quasi-binomiale, piu' adatto a una proporzione.
#'
#' @param ind output di [germ_indices()] (motore base).
#' @param response nome dell'indice (es. `"GRP"`, `"MGT"`).
#' @param curve fattore dei trattamenti.
#' @param strata fattori che definiscono analisi separate.
#' @param binomial per `GRP`, usa un GLM quasi-binomiale invece dell'ANOVA.
#' @return data frame con P-value per strato.
#' @export
germ_anova <- function(ind, response = "GRP", curve, strata = NULL, binomial = FALSE) {
  key <- if (length(strata)) do.call(paste, c(unname(as.list(ind[, strata, drop = FALSE])), sep = " / ")) else rep("(tutti)", nrow(ind))
  res <- lapply(split(ind, factor(key, levels = unique(key))), function(d) {
    d <- d[is.finite(d[[response]]), ]
    d[[curve]] <- droplevels(factor(d[[curve]]))
    p <- NA_real_
    if (nlevels(d[[curve]]) > 1 && nrow(d) > nlevels(d[[curve]])) {
      if (binomial && response == "GRP") {
        m <- stats::glm(stats::as.formula(paste("cbind(Germ, Seeds - Germ) ~", curve)),
                        family = stats::quasibinomial, data = d)
        p <- stats::anova(m, test = "F")[2, "Pr(>F)"]
      } else {
        m <- stats::aov(stats::as.formula(paste(response, "~", curve)), data = d)
        p <- summary(m)[[1]][1, "Pr(>F)"]
      }
    }
    data.frame(response = response, method = if (binomial) "GLM quasi-binomiale" else "ANOVA",
               p_value = p)
  })
  out <- data.frame(stratum = names(res), do.call(rbind, res), row.names = NULL)
  out
}
