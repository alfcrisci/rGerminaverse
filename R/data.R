#' Effetto dell'estratto di Abies alba sulla germinazione di 8 specie
#'
#' Prova di germinazione con un estratto acquoso di aghi di *Abies alba*
#' ottenuto per cavitazione idrodinamica (AWE), alle concentrazioni 50, 75 e
#' 100% e un controllo con acqua distillata. Otto specie: quattro infestanti
#' (*Amaranthus retroflexus*, *Chenopodium album*, *Conyza canadensis*,
#' *Lolium perenne*) e quattro orticole (*Lactuca sativa*, *Petroselinum
#' crispum*, *Pisum sativum*, *Solanum lycopersicum*). Quattro o cinque
#' capsule Petri per combinazione, conteggi giornalieri per 5-25 giorni.
#'
#' Note sui dati originali: per *Pisum sativum* le capsule 50-AWE e 75-AWE
#' risultano con 9 semi (6 negli altri trattamenti); per *Lactuca sativa* nel
#' controllo tutti i semi germinano il primo giorno. Vedi `germ_check(ugolini)`.
#'
#' @format Oggetto `germdata` (LONG GROUPED) con 1640 righe:
#' \describe{
#'   \item{Species}{specie (fattore)}
#'   \item{Treatment}{CTRL, 50-AWE, 75-AWE, 100-AWE (fattore)}
#'   \item{Dish}{numero della capsula}
#'   \item{timeBef, timeAf}{estremi dell'intervallo, in giorni (Inf = fine prova)}
#'   \item{count}{semi germinati nell'intervallo (ultima riga: non germinati)}
#'   \item{nSeeds}{semi nella capsula}
#'   \item{Units}{identificativo unico della capsula}
#' }
#' @source Ugolini F., Albanese L., Cencetti G., Maienza A., Michelozzi M.,
#'   Zabini F., Meneguzzo F. (IBE-CNR, IBBR-CNR). Dati:
#'   <https://github.com/alfcrisci/germination_ugolini>
"ugolini"
