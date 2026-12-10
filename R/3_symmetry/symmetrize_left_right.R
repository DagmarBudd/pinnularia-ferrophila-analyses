# =====================================================================
#  symmetrize_left_right() - doubled dataset (originals + mirror copies) and the
#  symmetric / asymmetric share of shape variation, for one folder of the
#  06 export (ALL or one sample).
#
#  Mirror axis: left <-> right half (mirror line = apical axis), landmark
#  pairs as in LM_pairs_left_right.txt.
#
#  Steps: mirror copy of every valve (reflection + relabelling of paired
#  landmarks) -> GPA + PCA of originals and mirrors together (shapes::procGPA)
#  -> each PC axis is symmetric if the scores of the mirrors equal the scores
#  of the originals (r = +1) and asymmetric if they have the opposite sign
#  (r = -1) -> % symmetric and % asymmetric variation. Symmetrized shapes =
#  mean of each aligned original and its mirror, final GPA.
#  Outline semilandmarks are NOT slid: they are defined as equidistant points
#  between the apices 7 and 38 (resampled in the export), and sliding would change
#  this definition.
#
#  Input (folder of the export): mean.tps (mean of the CW and CCW digitization
#  of each valve).
#
#  Use in RStudio:  source("symmetrize_left_right.R")
#                   v <- symmetrize_left_right("D:/DP_FINAL/3. Symmetry_R/ALL")
#  Outputs (in the same folder, subfolder symmetry_left_right/):
#   doubled_mirrored.txt / .tps  (for tpsRelw), pc_scores.csv, axes_classification.csv,
#   sym_asym_result.txt, symmetrized.txt, r_coords.txt, centroid_size.txt
# =====================================================================

symmetrize_left_right <- function(dir, mean_file = "mean.tps",
                          out_sub = "symmetry_left_right", verbose = TRUE) {
  suppressPackageStartupMessages({ library(geomorph); library(shapes) })
  say <- function(...) if (isTRUE(verbose)) cat(..., "\n")

  stopifnot(dir.exists(dir))
  f_mean <- file.path(dir, mean_file)
  stopifnot(file.exists(f_mean))
  out <- file.path(dir, out_sub); dir.create(out, showWarnings = FALSE)

  # ---- data ------------------------------------------------------------
  A <- readland.tps(f_mean, specID = "ID", readcurves = FALSE, warnmsg = FALSE)
  p <- dim(A)[1]; n <- dim(A)[3]
  if (p != 68) stop("Expected 68 points, got ", p)
  ids <- dimnames(A)[[3]]
  say(">> ", n, " valves, ", p, " points: ", f_mean)

  # ---- centroid size (GPA, no sliding) ---------------------------------
  g0 <- gpagen(A, print.progress = FALSE)
  write.table(data.frame(ID = ids, CS = g0$Csize), file.path(out, "centroid_size.txt"),
              row.names = FALSE, quote = FALSE)

  # ---- mirror copies: reflect x, relabel left <-> right ----------------
  # 1<->6 (HP-HL), 4<->5 (DP-DL), 2, 3, 7, 38 on the axis, 8..37 <-> 68..39: k<->76-k
  perm <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68))
  stopifnot(all(sort(perm) == 1:68), all(perm[perm] == 1:68))
  M <- A; M[, 1, ] <- -M[, 1, ]; M <- M[perm, , , drop = FALSE]
  dimnames(M)[[3]] <- paste0(ids, "__mirror")
  D <- abind_3(A, M)                         # 2N configurations
  write.table(two.d.array(D), file.path(out, "doubled_mirrored.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  writeland.tps(D, file.path(out, "doubled_mirrored.tps"), specID = TRUE)

  # ---- Procrustes + PCA (shapes::procGPA) ------------------------------
  r <- procGPA(D)
  sc <- as.matrix(r$scores); pct <- r$percent
  k <- min(ncol(sc), length(pct))
  write.csv2(data.frame(ID = dimnames(D)[[3]], sc[, 1:k]), file.path(out, "pc_scores.csv"),
             row.names = FALSE, quote = FALSE)

  # axis type from all valves: scores of mirrors = +scores (sym) or -scores (asym)
  rr <- sapply(1:k, function(j) suppressWarnings(cor(sc[1:n, j], sc[n + (1:n), j])))
  typ <- ifelse(rr > 0, "sym", "asym")
  axes <- data.frame(axis = 1:k, percent = round(pct[1:k], 4), r_orig_mirror = round(rr, 4), type = typ)
  write.csv(axes, file.path(out, "axes_classification.csv"), row.names = FALSE)
  unclear <- which(abs(rr) < 0.9 & pct[1:k] >= 1)
  if (length(unclear)) warning("Axes with >= 1 % and |r| < 0.9 (check in tpsRelw): ",
                               paste(unclear, collapse = ", "))
  res <- data.frame(symmetric = sum(pct[1:k][typ == "sym"], na.rm = TRUE),
                    asymmetric = sum(pct[1:k][typ == "asym"], na.rm = TRUE))
  write.table(res, file.path(out, "sym_asym_result.txt"), row.names = FALSE, quote = FALSE)
  say(">> sym ", round(res$symmetric, 2), " %, asym ", round(res$asymmetric, 2), " %")

  # ---- symmetrized shapes = mean of aligned original and its mirror ----
  R <- r$rotated
  S <- (R[, , 1:n] + R[, , n + (1:n)]) / 2
  dimnames(S) <- list(NULL, NULL, ids)
  write.table(two.d.array(S), file.path(out, "symmetrized.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  # ---- final GPA of symmetrized shapes, no sliding ---------------------
  g <- gpagen(S, print.progress = FALSE)
  write.table(two.d.array(g$coords), file.path(out, "r_coords.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  say(">> done: ", normalizePath(out))
  invisible(list(axes = axes, sym_asym = res, csize = g0$Csize, coords = g$coords, out = out))
}

# bind two p x k x n arrays along the 3rd dimension (no extra package)
abind_3 <- function(a, b) {
  out <- array(NA_real_, dim = c(dim(a)[1:2], dim(a)[3] + dim(b)[3]))
  out[, , 1:dim(a)[3]] <- a; out[, , dim(a)[3] + (1:dim(b)[3])] <- b
  dimnames(out) <- list(NULL, NULL, c(dimnames(a)[[3]], dimnames(b)[[3]]))
  out
}

# Run for ALL and every sample (every subfolder that contains mean.tps):
# base <- "D:/DP_FINAL/3. Symmetry_R"
# for (d in list.dirs(base, recursive = FALSE))
#   if (file.exists(file.path(d, "mean.tps"))) symmetrize_left_right(d)
