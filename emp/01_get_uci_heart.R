#!/usr/bin/env Rscript
#
# 01_get_uci_heart.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Downloads the UCI Heart Disease archive (four centres; CC BY 4.0, see
# emp/DATA_CARDS.md) and unpacks the four processed files. Skips the download
# when the archive is present.
# Outputs: emp/data/raw/uci_heart/{heart+disease.zip, processed.*.data, SOURCE.txt}
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

zip <- get_raw("uci_heart",
               "https://archive.ics.uci.edu/static/public/45/heart+disease.zip",
               "heart+disease.zip")
files <- paste0("processed.", c("cleveland", "hungarian", "switzerland", "va"), ".data")
utils::unzip(zip, files = files, exdir = dirname(zip), overwrite = TRUE)
message("[01_uci_heart] done")
