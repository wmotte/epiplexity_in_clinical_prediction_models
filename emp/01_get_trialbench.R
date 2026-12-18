#!/usr/bin/env Rscript
#
# 01_get_trialbench.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Downloads the TrialBench mortality-event task (Chen et al. 2025; Zenodo
# record 15455785, CC BY 4.0; DrugBank- and TrialTrove-derived parts carry
# stricter terms, see emp/DATA_CARDS.md), checks its md5 against the Zenodo
# record and unpacks it into its own directory. Skips the download when the
# archive is present.
# Outputs: emp/data/raw/trialbench/{mortality-event-prediction.zip, unzipped/, SOURCE.txt}
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

zip <- get_raw("trialbench",
               "https://zenodo.org/records/15455785/files/mortality-event-prediction.zip?download=1",
               "mortality-event-prediction.zip")
# md5 as listed in the Zenodo record (checked 2026-11-10)
stopifnot(unname(tools::md5sum(zip)) == "f0a9bad80d5abf5b6b8c42d0c7512c4e")
exdir <- file.path(dirname(zip), "unzipped")
if (!dir.exists(exdir)) utils::unzip(zip, exdir = exdir)
message("[01_trialbench] done")
