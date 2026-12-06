# paths.R: every place this project's R code reads or writes, under the lab's standard names
# (CFDLab_wiki AItools/CLAUDE_SetupNewProject.md, "Inside the folders"). Every R script starts with
#   Dir_M <- getwd()                                   # run with analysis/ as the working folder
#   source(file.path(Dir_M, "configs", "paths.R"))
# Places outside the project (the lab's R libraries, an atlas folder) come from
# configs/paths_local.R (untracked; copy paths_local.example.R). Without one, ../../lib_R is tried
# for the libraries, which is right inside a CFDLab_projects clone. Where neither finds them (a clone
# of the public repository), lib_R/ here is used: the functions the scripts call, copied verbatim from
# the lab's files (2026-12-06, PI).
if (!exists("Dir_M")) Dir_M <- getwd()
.paths_local <- file.path(Dir_M, "configs", "paths_local.R")
if (file.exists(.paths_local)) {
  source(.paths_local)
} else {
  Dir_R <- normalizePath(file.path(Dir_M, "..", "..", "lib_R"), mustWork = FALSE)
}
rm(.paths_local)
if (!file.exists(file.path(Dir_R, "basic_lib.R"))) {
  message("The lab's lib_R is not at ", Dir_R, "; using the copy in lib_R/ (see its files' headers)")
  Dir_R <- file.path(Dir_M, "lib_R")
}

# The standard places, the same in every project
DIR_PROJECT <- normalizePath(file.path(Dir_M, ".."), mustWork = TRUE)
DIR_DATA <- file.path(DIR_PROJECT, "data")                            # raw, never written
DIR_DERIV <- file.path(Dir_M, "derivatives")                           # rebuilt by the code; from Dir_M, so the lab's copy in CFDLab_projects finds it too
DIR_FIGSTATS <- file.path(DIR_PROJECT, "manuscripts", "figures_stats")  # panels and tables in <modality>/

# This project's places, built from the standard ones, under the names its scripts use
DIR_RSAMODELS <- file.path(Dir_M, "configs", "rsa_models")             # one folder per model set (*_M.txt); the older scripts still build it from getwd()
