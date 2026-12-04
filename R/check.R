#' Controlla un dataset di germinazione prima dell'analisi
#'
#' Cerca i problemi che piu' spesso falsano le analisi: semi germinati piu'
#' dei seminati, numero di semi diverso fra le unita' dei trattamenti da
#' confrontare, gruppi senza germinazione, germinazione tutta nel primo
#' intervallo (censura a sinistra), poche unita' per gruppo, calendari di
#' ispezione diversi.
#'
#' @param x oggetto `germdata`.
#' @param curve fattore che definisce le curve da confrontare (default: ultimo
#'   fattore di `groups`).
#' @param strata fattori che definiscono analisi separate (default: gli altri
#'   fattori di `groups`).
#' @return data frame di classe `germcheck` con colonne `livello`
#'   (`ERRORE`, `ATTENZIONE`, `INFO`), `problema`, `dove`.
#' @examples
#' germ_check(ugolini)
#' @export
germ_check <- function(x, curve = NULL, strata = NULL) {
  stopifnot(inherits(x, "germdata"))
  g <- attr(x, "groups")
  if (is.null(curve)) curve <- g[length(g)]
  if (is.null(strata)) strata <- setdiff(g, curve)
  u <- unit_table(x)
  grp <- do.call(paste, c(unname(as.list(u[, c(strata, curve), drop = FALSE])), sep = " / "))
  str <- if (length(strata)) do.call(paste, c(unname(as.list(u[, strata, drop = FALSE])), sep = " / ")) else rep("(tutti)", nrow(u))
  out <- list()
  add <- function(l, p, w) out[[length(out) + 1]] <<- data.frame(livello = l, problema = p, dove = w)

  bad <- u$Units[u$germ > u$nSeeds]
  for (b in bad) add("ERRORE", "semi germinati > semi seminati", b)

  for (s in unique(str)) {
    us <- u[str == s, ]
    ms <- tapply(us$nSeeds, us[[curve]], mean)
    ms <- ms[!is.na(ms)]
    if (length(ms) > 1 && max(ms) / min(ms) > 1.4)
      add("ATTENZIONE", paste0("semi per unita' molto diversi fra i livelli di ", curve,
                               " (medie: ", paste(names(ms), round(ms, 1), sep = "=", collapse = ", "),
                               "): la % di germinazione non e' confrontabile se cambia la vitalita'"), s)
    nu <- table(droplevels(us[[curve]]))
    if (length(unique(nu)) > 1)
      add("INFO", paste0("numero di unita' diverso fra i livelli (",
                         paste(names(nu), nu, sep = "=", collapse = ", "), ")"), s)
    if (length(unique(us$tmax)) > 1)
      add("INFO", paste0("durata della prova diversa fra unita' (",
                         paste(sort(unique(us$tmax)), collapse = ", "), ")"), s)
  }
  for (k in unique(grp)) {
    ug <- u[grp == k, ]
    tot <- sum(ug$germ)
    if (nrow(ug) < 3)
      add("ATTENZIONE", paste0("solo ", nrow(ug), " unita': ES robusti e permutazioni poco affidabili"), k)
    if (tot == 0) add("ATTENZIONE", "nessun seme germinato: la curva non e' stimabile", k)
    else if (tot < 5) add("ATTENZIONE", paste0("solo ", tot, " semi germinati: curva poco stimabile"), k)
    if (tot > 0 && sum(ug$first_int) == tot)
      add("ATTENZIONE", "tutti i germinati nel primo intervallo (censura a sinistra): tempi < prima ispezione", k)
  }
  res <- if (length(out)) do.call(rbind, out) else
    data.frame(livello = character(), problema = character(), dove = character())
  res <- res[order(match(res$livello, c("ERRORE", "ATTENZIONE", "INFO"))), , drop = FALSE]
  rownames(res) <- NULL
  class(res) <- c("germcheck", "data.frame")
  res
}

#' @export
print.germcheck <- function(x, ...) {
  if (!nrow(x)) { cat("Nessun problema trovato.\n"); return(invisible(x)) }
  tab <- table(factor(x$livello, levels = c("ERRORE", "ATTENZIONE", "INFO")))
  cat("germ_check():", paste(names(tab), tab, sep = " ", collapse = " | "), "\n\n")
  for (i in seq_len(nrow(x)))
    cat(sprintf("[%s] %s\n    -> %s\n", x$livello[i], x$dove[i], x$problema[i]))
  invisible(x)
}
