# Runs the pipeline on two files and checks the result structure.  Rscript tests/smoke_test.R raw.txt protocol.xlsx
a <- commandArgs(TRUE); stopifnot(length(a) >= 2)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "run_app.R"), chdir = TRUE)
stopifnot(nrow(res$papp$summary) == nrow(res$protocol$peptides), all(file.exists(res$files)))
cat("smoke test passed\n")
