#' Crea un oggetto `germdata` da conteggi per ispezione
#'
#' Converte dati con una riga per unita' sperimentale (capsula, vaso...) e per
#' ispezione nel formato LONG GROUPED con censura usato da tutte le funzioni
#' del pacchetto: ogni riga e' un intervallo `(timeBef, timeAf]` con il numero
#' di semi germinati (`count`); per ogni unita' si aggiunge una riga finale
#' `(tmax, Inf]` con i semi non germinati a fine prova (censura a destra).
#'
#' @param data data frame, una riga per unita' e tempo di ispezione.
#' @param time nome della colonna con il tempo di ispezione (es. giorni).
#'   Le righe con tempo 0 (avvio della prova) vengono ignorate.
#' @param count nome della colonna con i semi germinati.
#' @param units nome della colonna che identifica l'unita' sperimentale
#'   all'interno di ciascuna combinazione di `groups`.
#' @param groups nomi delle colonne con i fattori sperimentali (specie,
#'   trattamento, ...).
#' @param seeds numero di semi vitali per unita': un numero unico, oppure il
#'   nome di una colonna di `data`, oppure `NULL` se si usa `seeds_data`.
#' @param seeds_data data frame opzionale con le colonne `groups`, `units` e
#'   una colonna `seeds_col` con i semi per unita'.
#' @param seeds_col nome della colonna dei semi in `seeds_data`.
#' @param cumulative `TRUE` se `count` e' cumulato nel tempo (verra'
#'   de-cumulato).
#' @return un oggetto di classe `germdata` (data frame).
#' @seealso [germ_from_wide()], [germ_check()], [germ_wide()]
#' @examples
#' d <- data.frame(dish = rep(1:2, each = 3), day = rep(1:3, 2),
#'                 n = c(2, 5, 1, 3, 3, 0), trt = "A")
#' germ_from_daily(d, time = "day", count = "n", units = "dish",
#'                 groups = "trt", seeds = 10)
#' @export
germ_from_daily <- function(data, time, count, units, groups, seeds = NULL,
                            seeds_data = NULL, seeds_col = "seeds",
                            cumulative = FALSE) {
  data <- as.data.frame(data)
  need <- c(time, count, units, groups)
  miss <- setdiff(need, names(data))
  if (length(miss)) stop("Colonne mancanti in 'data': ", paste(miss, collapse = ", "))

  key <- c(groups, units)
  if (is.null(seeds)) {
    if (is.null(seeds_data)) stop("Indicare 'seeds' oppure 'seeds_data'.")
    sd <- as.data.frame(seeds_data)[, c(key, seeds_col)]
    names(sd)[ncol(sd)] <- ".seeds"
    data <- merge(data, sd, by = key, all.x = TRUE, sort = FALSE)
  } else if (is.character(seeds) && length(seeds) == 1 && seeds %in% names(data)) {
    data$.seeds <- data[[seeds]]
  } else if (is.numeric(seeds) && length(seeds) == 1) {
    data$.seeds <- seeds
  } else stop("'seeds' deve essere un numero o il nome di una colonna.")
  if (anyNA(data$.seeds)) stop("Numero di semi mancante per alcune unita'.")

  data <- data[data[[time]] > 0, , drop = FALSE]
  data <- data[do.call(order, unname(as.list(data[, c(key, time)]))), , drop = FALSE]
  uid <- do.call(paste, c(unname(as.list(data[, key, drop = FALSE])), sep = "_"))

  out <- lapply(split(seq_len(nrow(data)), factor(uid, levels = unique(uid))), function(i) {
    d <- data[i, , drop = FALSE]
    tt <- d[[time]]; n <- d[[count]]
    if (anyDuplicated(tt)) stop("Tempi duplicati nell'unita' ", uid[i[1]])
    if (cumulative) n <- c(n[1], diff(n))
    s <- d$.seeds[1]
    res <- d[rep(1, length(tt) + 1), groups, drop = FALSE]
    res[[units]] <- d[[units]][1]
    res$timeBef <- c(0, tt)
    res$timeAf  <- c(tt, Inf)
    res$count   <- c(n, s - sum(n))
    res$nSeeds  <- s
    res$Units   <- uid[i[1]]
    res
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  new_germdata(out, groups = groups, unit_col = units)
}

#' @rdname germ_from_daily
#' @export
germ_from_cumulative <- function(data, time, count, units, groups, seeds = NULL,
                                 seeds_data = NULL, seeds_col = "seeds") {
  germ_from_daily(data, time, count, units, groups, seeds, seeds_data,
                  seeds_col, cumulative = TRUE)
}

#' Crea un oggetto `germdata` dal formato WIDE
#'
#' Formato WIDE: una riga per unita' sperimentale e una colonna di conteggi
#' per ogni ispezione (come nei fogli di calcolo e in 'GerminaR').
#'
#' @inheritParams germ_from_daily
#' @param count_cols nomi (o posizioni) delle colonne con i conteggi, in
#'   ordine di tempo.
#' @param times tempi di ispezione, uno per colonna di `count_cols`. Se
#'   mancante, si ricavano dalle cifre nei nomi delle colonne.
#' @param seeds numero unico o nome della colonna con i semi per unita'.
#' @return un oggetto `germdata`.
#' @export
germ_from_wide <- function(data, count_cols, times = NULL, units, groups,
                           seeds, cumulative = FALSE) {
  data <- as.data.frame(data)
  if (is.numeric(count_cols)) count_cols <- names(data)[count_cols]
  if (is.null(times)) times <- as.numeric(gsub("[^0-9.]", "", count_cols))
  if (length(times) != length(count_cols) || anyNA(times))
    stop("Indicare 'times', uno per colonna di conteggio.")
  keep <- c(groups, units, if (is.character(seeds)) seeds)
  long <- do.call(rbind, lapply(seq_along(count_cols), function(j) {
    d <- data[, keep, drop = FALSE]
    d$.time <- times[j]; d$.count <- data[[count_cols[j]]]
    d
  }))
  long <- long[!is.na(long$.count), , drop = FALSE]
  germ_from_daily(long, ".time", ".count", units, groups, seeds,
                  cumulative = cumulative)
}

#' Costruttore e verifica di un oggetto `germdata`
#'
#' Per uso avanzato: trasforma un data frame gia' in formato LONG GROUPED
#' (colonne `timeBef`, `timeAf`, `count`, `nSeeds`, `Units`) in `germdata`.
#'
#' @param x data frame in formato LONG GROUPED.
#' @param groups colonne dei fattori sperimentali.
#' @param unit_col colonna con l'identificativo originale dell'unita'.
#' @return un oggetto `germdata`.
#' @export
new_germdata <- function(x, groups, unit_col = "Units") {
  x <- as.data.frame(x)
  core <- c("timeBef", "timeAf", "count", "nSeeds", "Units")
  miss <- setdiff(c(core, groups), names(x))
  if (length(miss)) stop("Colonne mancanti: ", paste(miss, collapse = ", "))
  neg <- unique(x$Units[x$count < 0])
  if (length(neg))
    warning("Semi germinati > semi seminati in ", length(neg), " unita' (",
            paste(utils::head(neg, 5), collapse = "; "),
            if (length(neg) > 5) "; ...", "). Vedi germ_check().", call. = FALSE)
  for (g in groups) if (!is.factor(x[[g]])) x[[g]] <- factor(x[[g]], levels = unique(x[[g]]))
  structure(x, class = c("germdata", "data.frame"),
            groups = groups, unit_col = unit_col)
}

#' @export
print.germdata <- function(x, n = 6, ...) {
  g <- attr(x, "groups")
  cat("<germdata>", length(unique(x$Units)), "unita',",
      sum(x$nSeeds[!duplicated(x$Units)]), "semi,",
      sum(x$count[is.finite(x$timeAf)]), "germinati\n")
  for (k in g) cat("  ", k, ": ", paste(levels(x[[k]]), collapse = ", "), "\n", sep = "")
  print(utils::head(as_df(x), n), ...)
  invisible(x)
}

#' @export
summary.germdata <- function(object, ...) {
  g <- attr(object, "groups")
  u <- object[!duplicated(object$Units), c(g, "Units", "nSeeds")]
  gm <- tapply(object$count * is.finite(object$timeAf), object$Units, sum)
  u$germ <- as.numeric(gm[u$Units])
  f <- stats::as.formula(paste("cbind(units = 1, seeds = nSeeds, germ) ~",
                               paste(g, collapse = " + ")))
  s <- stats::aggregate(f, data = u, FUN = sum)
  s$perc_germ <- round(100 * s$germ / s$seeds, 1)
  s
}

#' Converte un `germdata` nel formato WIDE
#'
#' Una riga per unita', una colonna `Seeds` e una colonna di conteggi per
#' ogni tempo di ispezione (prefisso `prefix`). E' il formato richiesto da
#' 'GerminaR' (`SeedN = "Seeds"`, `evalName = prefix`) e da
#' 'germinationmetrics'.
#'
#' @param x oggetto `germdata`.
#' @param prefix prefisso dei nomi delle colonne di conteggio.
#' @return data frame.
#' @export
germ_wide <- function(x, prefix = "D") {
  stopifnot(inherits(x, "germdata"))
  g <- attr(x, "groups"); uc <- attr(x, "unit_col")
  f <- x[is.finite(x$timeAf), c(g, uc, "Units", "nSeeds", "timeAf", "count")]
  w <- stats::reshape(f, idvar = c(g, uc, "Units", "nSeeds"), timevar = "timeAf",
                      direction = "wide", sep = "")
  names(w) <- sub("^count", prefix, names(w))
  names(w)[names(w) == "nSeeds"] <- "Seeds"
  rownames(w) <- NULL
  w
}

# helper: data frame semplice (senza la classe germdata)
as_df <- function(x) { attributes(x)[c("groups", "unit_col")] <- NULL; class(x) <- "data.frame"; x }

# helper: unita' -> riga riassuntiva
unit_table <- function(x) {
  g <- attr(x, "groups")
  u <- x[!duplicated(x$Units), c(g, "Units", "nSeeds")]
  fin <- is.finite(x$timeAf)
  u$germ <- as.numeric(tapply(x$count * fin, x$Units, sum)[u$Units])
  u$first_int <- as.numeric(tapply(ifelse(x$timeBef == 0 & fin, x$count, 0),
                                   x$Units, sum)[u$Units])
  u$tmax <- as.numeric(tapply(ifelse(fin, x$timeAf, -Inf), x$Units, max)[u$Units])
  u
}

#' Seleziona una parte di un `germdata`
#'
#' Come [subset()], ma restituisce un `germdata` valido con i livelli dei
#' fattori non usati eliminati.
#'
#' @param x oggetto `germdata`.
#' @param condition espressione logica valutata nelle colonne di `x`.
#' @return oggetto `germdata`.
#' @examples
#' pisum <- germ_subset(ugolini, Species == "Pisum sativum")
#' summary(pisum)
#' @export
germ_subset <- function(x, condition) {
  stopifnot(inherits(x, "germdata"))
  df <- as_df(x)
  r <- eval(substitute(condition), df, parent.frame())
  df <- droplevels(df[r & !is.na(r), , drop = FALSE])
  rownames(df) <- NULL
  new_germdata(df, groups = attr(x, "groups"), unit_col = attr(x, "unit_col"))
}
