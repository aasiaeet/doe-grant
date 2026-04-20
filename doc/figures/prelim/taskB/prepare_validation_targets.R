base_dir <- "/home/amir/repo/DOE/doc/figures/prelim/taskB"
melonnpan_dir <- file.path(base_dir, "melonnpan_repo", "data")
public_dir <- file.path(base_dir, "data")
out_csv <- file.path(base_dir, "cache", "validation_targets.csv")

dir.create(file.path(base_dir, "cache"), showWarnings = FALSE, recursive = TRUE)

train_compounds <- read.delim(
  file.path(melonnpan_dir, "melonnpan.training.compounds.txt"),
  check.names = FALSE
)
train_compounds_raw <- colnames(train_compounds)[-1]
train_compounds_norm <- make.names(train_compounds_raw)

load(file.path(public_dir, "FranzosaMetabolite.rda"))

valid_idx <- grepl("^Validation\\|", rownames(FranzosaMetabolite))
valid <- FranzosaMetabolite[valid_idx, , drop = FALSE]

met_raw <- colnames(valid)[-ncol(valid)]
met_norm <- make.names(met_raw)
keep <- match(train_compounds_norm, met_norm)

if (any(is.na(keep))) {
  stop("Some MelonnPan metabolites are missing from the public validation table.")
}

valid_out <- data.frame(
  ID = rownames(valid),
  valid[, keep, drop = FALSE],
  check.names = FALSE
)
colnames(valid_out)[-1] <- train_compounds_raw

write.table(
  valid_out,
  file = out_csv,
  sep = ",",
  row.names = FALSE,
  quote = FALSE
)

cat("Wrote", out_csv, "\n")
