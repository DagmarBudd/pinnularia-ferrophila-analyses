# =====================================================================
#  outline_replicate() - measurement error of the OUTLINE (step 6, separate from step 5).
#
#  Input (prepared by R3_prepare_outline_replicate.ipynb), in <base6>/ALL and <base6>/<sample>:
#    cw.tps          internal landmarks 1-6 from mean.tps + ORIGINAL outline (final export)
#    ccw_as_cw.tps   internal landmarks 1-6 from mean.tps + REPLICATE outline (R1 + R2)
#    LM_pairs_left_right.txt, LM_pairs_top_bottom.txt
#  The internal landmarks are identical in both files, so the "error" term of the Procrustes
#  ANOVA is the outline error only (original vs independent replicate of the outline workflow).
#
#  The analysis itself is object_symmetry() from 5. Object_symmetry_R, unchanged (same GPA,
#  bilat.symmetry with seed 2026). Outputs go to <folder>/object_symmetry/ as in step 5.
#  This script adds a summary that puts the outline error next to the CW/CCW error of step 5:
#    <base6>/outline_error_summary.csv     per folder: Rsq, MS and F of FA and error, both analyses
#    <base6>/outline_error_landmarks.csv   ALL, per outline landmark: FA, outline error (um), FA/ME
#    <base6>/outline_error_log.txt         console output + package versions
#
#  Run:
#    base6 <- "D:/DP_FINAL/6. Outline_replicate_R"
#    source(file.path(base6, "outline_replicate.R"))
#    outline_replicate(base6, base5 = "D:/DP_FINAL/5. Object_symmetry_R")
#  ALL takes several minutes (2 x 1000 permutations), each sample under a minute.
# =====================================================================

outline_replicate <- function(base6, base5, samples = TRUE) {
  suppressPackageStartupMessages({ library(geomorph); library(MASS); library(shapes) })
  source(file.path(base5, "object_symmetry.R"), local = TRUE)        # the step-5 function, unchanged
  log_file <- file.path(base6, "outline_error_log.txt")
  sink(log_file, split = TRUE); on.exit(sink(), add = TRUE)
  cat(R.version.string, "\n")
  for (p in c("geomorph", "RRPP", "shapes", "MASS")) cat(sprintf("%-9s %s\n", p, as.character(packageVersion(p))))
  cat("date:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")

  dirs <- file.path(base6, "ALL")
  if (samples) dirs <- c(dirs, Filter(function(d) basename(d) != "ALL" && file.exists(file.path(d, "cw.tps")),
                                      list.dirs(base6, recursive = FALSE)))
  read_anova <- function(f) {
    a <- read.delim(f, check.names = TRUE)
    a$term <- sub(" \\(.*", "", a$Source); a
  }
  rows <- list()
  for (d in dirs) {
    res <- tryCatch(object_symmetry(d), error = function(e) { message("!! ", basename(d), ": ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    a8 <- read_anova(file.path(d, "object_symmetry", "anova_object_symmetry.txt"))
    f5 <- file.path(base5, basename(d), "object_symmetry", "anova_object_symmetry.txt")
    a5 <- if (file.exists(f5)) read_anova(f5) else NULL
    g <- function(a, term, col) if (is.null(a)) NA else a[a$term == term, col]
    rows[[basename(d)]] <- data.frame(
      folder = basename(d), n_valves = g(a8, "Individual", "Df") + 1,
      Rsq_FA = g(a8, "FA", "Rsq"), Rsq_outline_error = g(a8, "Error", "Rsq"),
      MS_FA = g(a8, "FA", "MS"), MS_outline_error = g(a8, "Error", "MS"),
      F_FA_vs_outline_error = g(a8, "FA", "F"), p_FA = g(a8, "FA", "Pr..F."),
      Rsq_CWCCW_error_step5 = g(a5, "Error", "Rsq"), F_FA_vs_CWCCW_step5 = g(a5, "FA", "F"))
  }
  summ <- do.call(rbind, rows)
  write.csv(summ, file.path(base6, "outline_error_summary.csv"), row.names = FALSE)
  cat("\n==== FA against outline error (step 6) and against CW/CCW error (step 5) ====\n")
  print(transform(summ, Rsq_FA = round(Rsq_FA, 4), Rsq_outline_error = round(Rsq_outline_error, 4),
                  F_FA_vs_outline_error = round(F_FA_vs_outline_error, 2)), row.names = FALSE)

  # per landmark (ALL): FA and outline error in um, ratio
  lm <- read.delim(file.path(base6, "ALL", "object_symmetry", "euclidean_distances_DA_FA.txt"))
  lm <- lm[, c("landmark", "partner", "mean_ED_FA_um", "mean_ED_ME_um", "FA_to_ME")]
  names(lm)[4:5] <- c("mean_outline_error_um", "FA_to_outline_error")
  write.csv(lm, file.path(base6, "outline_error_landmarks.csv"), row.names = FALSE)
  cat(sprintf("\nALL, outline landmarks 8-37: FA %.3f um, outline error %.3f um (means); FA / outline error median %.2f (range %.2f-%.2f)\n",
              mean(lm$mean_ED_FA_um), mean(lm$mean_outline_error_um), median(lm$FA_to_outline_error),
              min(lm$FA_to_outline_error), max(lm$FA_to_outline_error)))
  cat("landmarks with FA < 1.5 x outline error:", paste(lm$landmark[lm$FA_to_outline_error < 1.5], collapse = ", "), "\n")
  cat("\nHow to read: F_FA_vs_outline_error = MS(FA) / MS(outline error). F clearly > 1 with p = 0.001 means that\n",
      "fluctuating asymmetry is larger than the disagreement between two independent outline runs.\n",
      "FA_to_outline_error close to 1 at a landmark = FA there is not distinguishable from outline error.\n", sep = "")
  invisible(list(summary = summ, landmarks = lm))
}
