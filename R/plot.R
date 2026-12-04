#' Grafico delle curve adattate
#'
#' Una finestra per strato: proporzione cumulata osservata (punti, somma delle
#' unita') e curva adattata per ogni livello di `curve`. Con il motore drcte
#' si usa il metodo `plot()` di 'drcte'.
#'
#' @param x oggetto `germfit`.
#' @param strata nomi degli strati da disegnare (default: tutti).
#' @param ncol colonne della griglia.
#' @param col colori, uno per curva.
#' @param ... passati a [graphics::plot()].
#' @return `x`, invisibilmente.
#' @export
plot.germfit <- function(x, strata = names(x$fits), ncol = min(4, length(strata)),
                         col = NULL, ...) {
  if (!x$engine %in% c("base", "stan")) {
    for (s in strata) plot(x$fits[[s]], main = s, ...)
    return(invisible(x))
  }
  op <- graphics::par(mfrow = c(ceiling(length(strata) / ncol), ncol),
                      mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op))
  sl <- split_strata(x$data, x$strata)
  for (s in strata) {
    d <- sl[[s]]; f <- x$fits[[s]]; lv <- if (x$engine == "stan") f$levels else names(f)
    cc <- if (is.null(col)) grDevices::hcl.colors(length(lv), "Dark 3") else col
    tmax <- max(d$timeBef)
    graphics::plot(NA, xlim = c(0, tmax), ylim = c(0, 1), xlab = "Tempo",
                   ylab = "Proporzione cumulata", main = s, ...)
    for (i in seq_along(lv)) {
      di <- d[d[[x$curve]] == lv[i] & is.finite(d$timeAf), ]
      ag <- tapply(di$count, di$timeAf, sum)
      tot <- sum(d$count[d[[x$curve]] == lv[i]])
      graphics::points(as.numeric(names(ag)), cumsum(ag) / tot, col = cc[i], pch = 16, cex = .7)
      if (x$engine == "stan") {
        tt <- seq(tmax / 200, tmax, length.out = 200)
        dr <- f$draws; sel <- unique(round(seq(1, nrow(dr), length.out = min(400, nrow(dr)))))
        Fm <- sapply(tt, function(t) { v <- dr[sel, sprintf("d[%d]", i)] /
          (1 + exp(-dr[sel, sprintf("b[%d]", i)] * (log(t) - log(dr[sel, sprintf("e[%d]", i)]))))
          stats::quantile(v, c(0.025, 0.5, 0.975)) })
        graphics::polygon(c(tt, rev(tt)), c(Fm[1, ], rev(Fm[3, ])), border = NA,
                          col = grDevices::adjustcolor(cc[i], 0.25))
        graphics::lines(tt, Fm[2, ], col = cc[i], lwd = 2)
      } else if (x$model == "LL.3" && f[[i]]$ok) {
        tt <- seq(tmax / 200, tmax, length.out = 200)
        graphics::lines(tt, ll3_cdf(tt, f[[i]]$par), col = cc[i], lwd = 2)
      } else if (x$model == "NPMLE") {
        graphics::lines(f[[i]]$npmle$t, f[[i]]$npmle$F, type = "s", col = cc[i], lwd = 2)
      }
    }
    graphics::legend("topleft", legend = lv, col = cc, lwd = 2, bty = "n", cex = .8)
  }
  invisible(x)
}
