# The WB3b.5 manifest is copied from the frozen TOPMODEL experiment.
source(file.path(script_dir,"manifest_four_way.R"))
qbsat_reference <- file.path(century_dir,"stress",four_way_experiment)
four_way_experiment <- "fourway_112x100_qbsat_direct_core"
archive <- script_dir
modern_exe <- file.path(archive,"fuse.exe")
legacy_exe <- file.path(archive,"fuse-legacy.exe")
