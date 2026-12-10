# =====================================================================
#  check_sliding() - sensitivity check: does sliding of semilandmarks change
#  the symmetric / asymmetric share of shape variation?
#
#  Builds the same doubled dataset (originals + mirror copies) as
#  symmetrize_top_bottom.R (axis = "top_bottom") or symmetrize_left_right.R
#  (axis = "left_right") and computes % symmetric / % asymmetric
#  variation three times: after GPA without sliding, with sliding by minimum
#  bending energy (ProcD = FALSE, gpagen default) and with sliding by minimum
#  Procrustes distance (ProcD = TRUE), sliders from sliders.csv. All use the same
#  PCA and the same classification of axes (correlation of the scores of
#  originals with their mirrors), so differences between rows are caused only
#  by sliding.
#
#  Input (folder of the export): mean.tps, sliders.csv (before, slide, after).
#  Output (subfolder sliding_check/): sliding_check_top_bottom.txt or sliding_check_left_right.txt
#  (rows without_sliding, with_sliding_BE, with_sliding_ProcD, difference_BE,
#   difference_ProcD; columns % symmetric, % asymmetric,
#   and absolute variances var_total, var_symmetric, var_asymmetric = sum of the PC
#   variances of the Procrustes coordinates; they show whether sliding removes
#   symmetric variation or adds asymmetric variation).
#
#  Use in RStudio:  source("check_sliding.R")
#                   check_sliding("D:/DP_FINAL/3. Symmetry_R/ALL", "top_bottom")
#                   check_sliding("D:/DP_FINAL/3. Symmetry_R/ALL", "left_right")
#  Difference up to ~1-2 percentage points = sliding does not matter.
#  The "No curves detected" message comes from the run without sliding (expected).
# =====================================================================

check_sliding <- function(dir, axis = c("top_bottom", "left_right"),
                          mean_file = "mean.tps", sliders_file = "sliders.csv",
                          out_sub = "sliding_check") {
  axis <- match.arg(axis)
  suppressPackageStartupMessages(library(geomorph))

  A <- readland.tps(file.path(dir, mean_file), specID = "ID",
                    readcurves = FALSE, warnmsg = FALSE)
  if (dim(A)[1] != 68) stop("Expected 68 points, got ", dim(A)[1])
  n  <- dim(A)[3]
  sl <- as.matrix(read.csv(file.path(dir, sliders_file)))   # before, slide, after

  # ---- mirror copies (same as in symmetrize_top_bottom.R / symmetrize_left_right.R) -------
  if (axis == "top_bottom") {
    perm <- c(4, 3, 2, 1, 6, 5, 45 - (7:38), 107 - (39:68)); refl <- 2      # reflect y
  } else {
    perm <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68)); refl <- 1 # reflect x
  }
  stopifnot(all(sort(perm) == 1:68), all(perm[perm] == 1:68))
  M <- A; M[, refl, ] <- -M[, refl, ]; M <- M[perm, , , drop = FALSE]
  D <- array(c(A, M), dim = c(dim(A)[1:2], 2 * n))          # originals, then mirrors

  # ---- PCA + % symmetric / asymmetric ----------------------------------
  part <- function(coords) {
    pc   <- prcomp(two.d.array(coords))
    pct  <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    keep <- which(pct > 1e-8)
    rr   <- sapply(keep, function(j)
      suppressWarnings(cor(pc$x[1:n, j], pc$x[n + (1:n), j])))
    v <- pc$sdev^2                         # variance of every PC (absolute)
    c(symmetric      = sum(pct[keep][rr > 0],  na.rm = TRUE),
      asymmetric     = sum(pct[keep][rr <= 0], na.rm = TRUE),
      var_total      = sum(v),
      var_symmetric  = sum(v[keep][rr > 0],  na.rm = TRUE),
      var_asymmetric = sum(v[keep][rr <= 0], na.rm = TRUE))
  }

  cat(">> ", basename(dir), " | axis ", axis, " | ", n, " valves\n", sep = "")
  out <- rbind(
    without_sliding    = part(gpagen(D, print.progress = FALSE)$coords),
    with_sliding_BE    = part(gpagen(D, curves = sl, ProcD = FALSE, print.progress = FALSE)$coords),  # bending energy (default)
    with_sliding_ProcD = part(gpagen(D, curves = sl, ProcD = TRUE,  print.progress = FALSE)$coords))  # Procrustes distance
  out <- rbind(out,
    difference_BE    = out["with_sliding_BE", ]    - out["without_sliding", ],
    difference_ProcD = out["with_sliding_ProcD", ] - out["without_sliding", ])
  print(signif(out, 4))

  # ---- save result -----------------------------------------------------
  out_dir <- file.path(dir, out_sub); dir.create(out_dir, showWarnings = FALSE)
  f_out <- file.path(out_dir, paste0("sliding_check_", axis, ".txt"))
  write.table(data.frame(alignment = rownames(out), signif(out, 6)), f_out,
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(">> saved: ", normalizePath(f_out), "\n", sep = "")
  invisible(out)
}
