# =====================================================================
#  symmetrize_D2() - decomposition of shape variation by BOTH symmetry axes at once
#  (dihedral group D2, Savriama & Klingenberg 2011, BMC Evol. Biol. 11: 280),
#  for one folder of the 06 export (ALL or one sample).
#
#  symmetrize_left_right() and symmetrize_top_bottom() look at one axis at a time, so
#  their components overlap: variation "symmetric" along one axis can still be
#  asymmetric along the other. Here every valve gets four copies:
#    original | left<->right mirror | top<->bottom mirror | both mirrors (= 180 deg rotation)
#  After GPA + PCA of all copies together (shapes::procGPA) every PC axis belongs to
#  exactly one of four components, and the four percentages add up to 100 %:
#    symmetric  symmetric along both axes (the valve stays biradially symmetric:
#               length/width, shape of the apices, ...)
#    asym_LR    left side differs from the right side, top and bottom halves equal
#               (e.g. one side more convex, bent valve)
#    asym_TB    top half differs from the bottom half, left and right sides equal
#               (e.g. one apex wider than the other)
#    asym_rot   asymmetric along both axes but symmetric under 180 deg rotation
#               (sigmoid, S-shaped valve)
#  Axis type: correlation of the scores of the originals with the scores of each
#  mirror copy (+1 = symmetric for that mirror, -1 = asymmetric), as in the
#  one-axis scripts.
#  Mirror permutations: perm_lr and perm_tb, the same as in symmetrize_left_right.R,
#  symmetrize_top_bottom.R and object_symmetry.R (LM_pairs_*.txt).
#  Outline semilandmarks are NOT slid (equidistant points between the apices 7 and 38).
#
#  Input (folder of the export): mean.tps (mean of the CW and CCW digitization of each valve).
#
#  Use in RStudio:  source("symmetrize_D2.R")
#                   v <- symmetrize_D2("D:/DP_FINAL/3. Symmetry_R/ALL")
#  Outputs (subfolder symmetry_D2/):
#   quadrupled_mirrored.txt / .tps  all four copies (for tpsRelw)
#   pc_scores.csv                   PC scores of all copies
#   axes_classification.csv         per PC axis: % variance, r with each mirror, component
#   components.txt                  % variance of the four components (sum 100 %), number
#                                   of axes, and for the asymmetric components the share of
#                                   directional (shared by all valves) asymmetry
#   per_valve_components.csv        per valve: size of each component (square root of the
#                                   sum of squared PC scores of its axes, Procrustes units);
#                                   asym_total = total deviation from biradial symmetry
#                                   (includes directional asymmetry);
#                                   *_FA columns = the same with directional asymmetry
#                                   removed (deviation from the mean asymmetry)
#   symmetrized.txt / .tps          symmetrized shapes (mean of the four aligned copies),
#   r_coords.txt                    and their final GPA (no sliding)
#   centroid_size.txt
# =====================================================================

symmetrize_D2 <- function(dir, mean_file = "mean.tps", out_sub = "symmetry_D2", verbose = TRUE) {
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

  # ---- four copies -----------------------------------------------------
  # left <-> right: 1<->6, 4<->5, 2, 3, 7, 38 on the axis, 8..37 <-> 68..39 (k <-> 76-k)
  # top <-> bottom: 1<->4, 2<->3, 5<->6, 7..38: k <-> 45-k, 39..68: k <-> 107-k
  perm_lr <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68))
  perm_tb <- c(4, 3, 2, 1, 6, 5, 45 - (7:38), 107 - (39:68))
  for (pm in list(perm_lr, perm_tb)) stopifnot(all(sort(pm) == 1:68), all(pm[pm] == 1:68))
  stopifnot(all(perm_lr[perm_tb] == perm_tb[perm_lr]))   # the two mirrors commute (group D2)

  mirror <- function(X, perm, col) { X[, col, ] <- -X[, col, ]; X[perm, , , drop = FALSE] }
  M_lr <- mirror(A, perm_lr, 1)                 # reflect x, relabel left <-> right
  M_tb <- mirror(A, perm_tb, 2)                 # reflect y, relabel top <-> bottom
  M_rot <- mirror(M_tb, perm_lr, 1)             # both = 180 deg rotation + relabelling
  copies <- c("orig", "LR", "TB", "rot")
  D <- bind_configs(list(A, M_lr, M_tb, M_rot), ids, copies)   # 4N configurations
  write.table(two.d.array(D), file.path(out, "quadrupled_mirrored.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  writeland.tps(D, file.path(out, "quadrupled_mirrored.tps"), specID = TRUE)

  # ---- Procrustes + PCA (shapes::procGPA) ------------------------------
  r <- procGPA(D)
  sc <- as.matrix(r$scores); pct <- r$percent
  k <- min(ncol(sc), length(pct))
  write.csv2(data.frame(ID = dimnames(D)[[3]], copy = rep(copies, each = n), sc[, 1:k]),
             file.path(out, "pc_scores.csv"), row.names = FALSE, quote = FALSE)

  # ---- axis type -------------------------------------------------------
  i0 <- 1:n; iL <- n + 1:n; iT <- 2 * n + 1:n; iR <- 3 * n + 1:n
  rc <- function(j, ii) suppressWarnings(cor(sc[i0, j], sc[ii, j]))
  r_lr  <- sapply(1:k, rc, ii = iL)
  r_tb  <- sapply(1:k, rc, ii = iT)
  r_rot <- sapply(1:k, rc, ii = iR)
  if (anyNA(c(r_lr, r_tb))) warning("Axes with undefined correlation (no variation of the originals): ",
                                     paste(which(is.na(r_lr) | is.na(r_tb)), collapse = ", "), "; not assigned")
  typ <- ifelse(r_lr > 0 & r_tb > 0, "symmetric",
         ifelse(r_lr <= 0 & r_tb > 0, "asym_LR",
         ifelse(r_lr > 0 & r_tb <= 0, "asym_TB", "asym_rot")))
  # directional part of an asymmetric axis: mean score of the originals (all valves
  # asymmetric the same way); on symmetric axes it is 0 by construction
  m_orig <- colMeans(sc[i0, 1:k, drop = FALSE])
  ms_orig <- colMeans(sc[i0, 1:k, drop = FALSE]^2)
  axes <- data.frame(axis = 1:k, percent = round(pct[1:k], 4),
                     r_LR = round(r_lr, 4), r_TB = round(r_tb, 4), r_rot = round(r_rot, 4),
                     component = typ, mean_score_orig = signif(m_orig, 4))
  write.csv(axes, file.path(out, "axes_classification.csv"), row.names = FALSE)

  big <- pct[1:k] >= 1
  unclear <- which(big & (abs(r_lr) < 0.9 | abs(r_tb) < 0.9))
  if (length(unclear)) warning("Axes with >= 1 % and |r| < 0.9 (mixed components, check in tpsRelw): ",
                               paste(unclear, collapse = ", "))
  incons <- which(big & sign(r_rot) != sign(r_lr) * sign(r_tb))
  if (length(incons)) warning("Axes where r_rot does not match r_LR * r_TB: ", paste(incons, collapse = ", "))

  # ---- components ------------------------------------------------------
  comp_names <- c("symmetric", "asym_LR", "asym_TB", "asym_rot")
  res <- do.call(rbind, lapply(comp_names, function(cn) {
    j <- which(typ == cn)
    data.frame(component = cn, n_axes = length(j),
               percent = sum(pct[j], na.rm = TRUE),
               share_directional = if (cn == "symmetric" || !length(j)) NA
                                   else sum(m_orig[j]^2) / sum(ms_orig[j]))
  }))
  res$percent <- round(res$percent, 4); res$share_directional <- round(res$share_directional, 4)
  write.table(res, file.path(out, "components.txt"), row.names = FALSE, quote = FALSE, sep = "\t")
  say(">> symmetric ", round(res$percent[1], 2), " %, asym_LR ", round(res$percent[2], 2),
      " %, asym_TB ", round(res$percent[3], 2), " %, asym_rot ", round(res$percent[4], 2), " %")

  # ---- size of each component per valve ---------------------------------
  # procGPA scores are in the units of the input data (multiplied by the mean size);
  # rescale them to Procrustes units (shape of unit centroid size)
  cs_m <- sqrt(sum(scale(r$mshape, scale = FALSE)^2))
  resid <- sapply(1:dim(D)[3], function(i) (r$rotated[, , i] - r$mshape) / cs_m)
  f_units <- sqrt(sum(sc[, 1:k]^2) / sum(resid^2))
  sc_p <- sc[, 1:k, drop = FALSE] / f_units
  comp_size <- sapply(comp_names, function(cn) {
    j <- which(typ == cn); if (!length(j)) return(rep(0, n))
    sqrt(rowSums(sc_p[i0, j, drop = FALSE]^2))
  })
  # the same without directional asymmetry (scores minus their mean over the originals,
  # as euclidean_distances_FA.txt in object_symmetry.R); symmetric axes have mean 0 anyway
  sc_fa <- sweep(sc_p[i0, , drop = FALSE], 2, colMeans(sc_p[i0, , drop = FALSE]))
  comp_fa <- sapply(comp_names[-1], function(cn) {
    j <- which(typ == cn); if (!length(j)) return(rep(0, n))
    sqrt(rowSums(sc_fa[, j, drop = FALSE]^2))
  })
  colnames(comp_fa) <- paste0(comp_names[-1], "_FA")
  per_valve <- data.frame(ID = ids, signif(comp_size, 6),
                          asym_total = signif(sqrt(rowSums(comp_size[, -1, drop = FALSE]^2)), 6),
                          signif(comp_fa, 6),
                          asym_total_FA = signif(sqrt(rowSums(comp_fa^2)), 6))
  write.csv(per_valve, file.path(out, "per_valve_components.csv"), row.names = FALSE)

  # ---- symmetrized shapes = mean of the four aligned copies ---------------
  R <- r$rotated
  S <- (R[, , i0] + R[, , iL] + R[, , iT] + R[, , iR]) / 4
  dimnames(S) <- list(NULL, NULL, ids)
  write.table(two.d.array(S), file.path(out, "symmetrized.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  writeland.tps(S, file.path(out, "symmetrized.tps"), specID = TRUE)

  # ---- final GPA of symmetrized shapes, no sliding ---------------------
  g <- gpagen(S, print.progress = FALSE)
  write.table(two.d.array(g$coords), file.path(out, "r_coords.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  say(">> done: ", normalizePath(out))
  invisible(list(axes = axes, components = res, per_valve = per_valve,
                 csize = g0$Csize, coords = g$coords, out = out))
}

# bind a list of p x k x n arrays along the 3rd dimension; names = ID__copy
bind_configs <- function(lst, ids, copies) {
  n <- dim(lst[[1]])[3]
  out <- array(NA_real_, dim = c(dim(lst[[1]])[1:2], n * length(lst)))
  for (i in seq_along(lst)) out[, , (i - 1) * n + 1:n] <- lst[[i]]
  dimnames(out) <- list(NULL, NULL, c(ids, paste0(rep(ids, length(lst) - 1), "__",
                                                rep(copies[-1], each = n))))
  out
}

# Run for ALL and every sample (every subfolder that contains mean.tps):
# base <- "D:/DP_FINAL/3. Symmetry_R"
# for (d in list.dirs(base, recursive = FALSE))
#   if (file.exists(file.path(d, "mean.tps"))) symmetrize_D2(d)
