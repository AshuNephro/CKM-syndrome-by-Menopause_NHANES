# Rebuild everything: data file, tables, and figure.
# In RStudio: open this file and click Source. It finds its own folder, wherever you unzipped it.

find_repo <- function() {
  ok <- function(p) length(p) == 1 && !is.na(p) && file.exists(file.path(p, "01_build_data.R")) && file.exists(file.path(p, "02_analysis.R"))
  if (ok(".")) return(".")
  for (f in sys.frames()) if (is.character(f$ofile) && ok(dirname(f$ofile))) return(dirname(f$ofile))            # clicked Source
  a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(a) && ok(dirname(a[1]))) return(dirname(a[1]))   # Rscript
  home <- unique(c(path.expand("~"), dirname(path.expand("~")), Sys.getenv("USERPROFILE"))); home <- home[nzchar(home)]
  places <- as.vector(outer(home, c("Downloads", "Desktop", "Documents", "Documents/GitHub"), file.path))
  hit <- Sys.glob(c(file.path(places, "CKM-syndrome-by-Menopause_NHANES*", "run_all.R"), file.path(places, "CKM-syndrome-by-Menopause_NHANES*", "CKM-syndrome-by-Menopause_NHANES*", "run_all.R")))
  for (h in hit) if (ok(dirname(h))) return(dirname(h))                                                         # usual folders
  if (interactive()) { message("Choose run_all.R inside the unzipped folder."); p <- dirname(file.choose()); if (ok(p)) return(p) }
  stop("Cannot find the other scripts. Unzip the whole folder first, then run run_all.R from inside it.", call. = FALSE)
}

{
  setwd(find_repo()); cat("Working in:", getwd(), "\n")
  for (p in c("foreign", "survey")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  source("01_build_data.R", local = new.env())   # downloads 85 CDC files the first time
  source("02_analysis.R", local = new.env())
  cat("Done. Results are in:", getwd(), "\n")
}

