#!/usr/bin/env Rscript
# Official R `major-lab/mirbooking` comparator runner (`S-09`, `P2-05`).
# Executes `mirbooking` / `miRBooking` on identical baseline & perturbed guide/target tables exported by MiRAGE.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript run_official_mirbooking_r.R <control_mirna_tsv> <perturbed_mirna_tsv> <targets_tsv> [out_json]")
}

ctrl_mir_path <- args[[1]]
pert_mir_path <- args[[2]]
targets_path  <- args[[3]]
out_json_path <- if (length(args) >= 4) args[[4]] else "official_r_mirbooking_output.json"

pkg_name <- if (requireNamespace("mirbooking", quietly = TRUE)) {
  "mirbooking"
} else if (requireNamespace("miRBooking", quietly = TRUE)) {
  "miRBooking"
} else {
  stop("Package 'mirbooking' / 'miRBooking' is not installed in this R environment.")
}

ctrl_mir <- utils::read.delim(ctrl_mir_path, stringsAsFactors = FALSE)
pert_mir <- utils::read.delim(pert_mir_path, stringsAsFactors = FALSE)
targets  <- utils::read.delim(targets_path, stringsAsFactors = FALSE)

pkg_ver <- as.character(utils::packageVersion(pkg_name))
r_ver   <- R.version.string

ns_exports <- getNamespaceExports(pkg_name)
fn_name <- if ("mirbooking" %in% ns_exports) {
  "mirbooking"
} else if ("miRBooking" %in% ns_exports) {
  "miRBooking"
} else {
  stop(sprintf("No mirbooking entry point found in package '%s'.", pkg_name))
}
mb_fn <- getExportedValue(pkg_name, fn_name)
fmls  <- names(formals(mb_fn))

invoke_mb <- function(mir_df, tgt_df) {
  if (all(c("mirna_df", "target_df") %in% fmls)) {
    mb_fn(mirna_df = mir_df, target_df = tgt_df)
  } else if (all(c("mirna", "target") %in% fmls)) {
    mb_fn(mirna = mir_df, target = tgt_df)
  } else {
    mb_fn(mir_df, tgt_df)
  }
}

res_ctrl <- invoke_mb(ctrl_mir, targets)
res_pert <- invoke_mb(pert_mir, targets)

out_dir <- dirname(out_json_path)
utils::write.table(res_ctrl, file = file.path(out_dir, "official_r_mb.control.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
utils::write.table(res_pert, file = file.path(out_dir, "official_r_mb.perturbed.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

meta_lines <- c(
  "{",
  sprintf('  "status": "executed_official_r_mirbooking",'),
  sprintf('  "packageName": "%s",', pkg_name),
  sprintf('  "entryPoint": "%s",', fn_name),
  sprintf('  "rVersion": "%s",', gsub('"', '\\"', r_ver)),
  sprintf('  "mirbookingPackageVersion": "%s"', gsub('"', '\\"', pkg_ver)),
  "}"
)
writeLines(meta_lines, con = out_json_path)
