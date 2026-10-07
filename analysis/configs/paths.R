# paths.R: where the lab's R libraries are. Every script starts with
#   Dir_M <- getwd()                                    # run with analysis/ as the working folder
#   source(file.path(Dir_M, "configs", "paths.R"))      # sets Dir_R
# A machine says where its CFDLab_projects/resources/lib_R is in configs/paths_local.R
# (untracked; copy paths_local.example.R). Without one, ../../lib_R is tried, which is right
# for the lab's reference copy of this folder (CFDLab_projects/resources/Simulation/<name>/).
.paths_root <- if (exists("Dir_M")) Dir_M else getwd()
.paths_local <- file.path(.paths_root, "configs", "paths_local.R")
if (file.exists(.paths_local)) {
  source(.paths_local)
} else {
  Dir_R <- normalizePath(file.path(.paths_root, "..", "..", "lib_R"), mustWork = FALSE)
}
if (!file.exists(file.path(Dir_R, "basic_lib.R"))) {
  stop("lib_R not found at ", Dir_R, ": write configs/paths_local.R (see configs/paths_local.example.R)")
}
rm(.paths_root, .paths_local)
