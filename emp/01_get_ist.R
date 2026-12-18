#!/usr/bin/env Rscript
#
# 01_get_ist.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Downloads the International Stroke Trial database (version 2, corrected)
# and its variable list from Edinburgh DataShare (ODC-By licence; see
# emp/DATA_CARDS.md). Skips files that are already present.
# Outputs: emp/data/raw/ist/{IST_corrected.csv, IST_variables.csv, SOURCE.txt}
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

base <- "https://datashare.ed.ac.uk/bitstreams"
get_raw("ist", file.path(base, "eca52b56-6d1b-47b3-814a-0b7089f8c870", "download"),
        "IST_corrected.csv")
get_raw("ist", file.path(base, "069dc665-f3c8-4c95-8ec0-bf6736e0c8ac", "download"),
        "IST_variables.csv")
message("[01_ist] done")
