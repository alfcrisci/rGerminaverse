## Crea data/ugolini.rda da paper_data.xlsx
## (https://github.com/alfcrisci/germination_ugolini, cartella code/)
## Eseguire dalla cartella del pacchetto con devtools::load_all().

library(openxlsx)
f <- "data-raw/paper_data.xlsx"
g <- read.xlsx(f, sheet = "data_trials")      # specie, treatment, reply, day, N_seeds_ger
s <- read.xlsx(f, sheet = "full_counts")[, 1:5]

names(g) <- c("Species", "Treatment", "Dish", "Day", "Count")
names(s) <- c("Treatment", "Dish", "Species", "germinated_sheet", "seeds")
lev <- c("CTRL", "50-AWE", "75-AWE", "100-AWE")
g$Treatment <- factor(g$Treatment, levels = lev)
s$Treatment <- factor(s$Treatment, levels = lev)

ugolini <- germ_from_daily(g, time = "Day", count = "Count", units = "Dish",
                           groups = c("Species", "Treatment"),
                           seeds_data = s, seeds_col = "seeds")
usethis::use_data(ugolini, overwrite = TRUE)
