# =====================================================================
#  check_euclidean_axis() - does the Euclidean asymmetry per landmark depend
#  on the alignment axis?
#
#  Consensus-axis method (object_symmetry.R): partner of landmark k is mirrored across the
#  x axis of the consensus, distance = sqrt((x_k - x_p)^2 + (y_k + y_p)^2).
#  This assumes that the symmetry axis of every valve lies exactly on x.
#  Own-axis method: every valve is compared with its own mirror copy, optimally
#  rotated onto it (procOPA), i.e. each valve gets its own symmetry axis.
#  Both give the distance of landmark k from the mirrored position of its
#  partner, so the numbers are directly comparable.
#
#  Input:  <dir>/object_symmetry/mean_shapes.tps  (run object_symmetry(dir) first)
#  Output: <dir>/object_symmetry/euclidean_axis_check/
#            euclidean_distances_own_axis.txt   (ID + landmarks 8-37, as euclidean_distances.txt)
#            euclidean_distances_own_axis_FA.txt (the same with DA removed, as euclidean_distances_FA.txt)
#            comparison_per_landmark.txt        (mean per landmark, consensus vs own axis, ranks,
#                                                and the same means with DA removed)
#            tilt_per_valve.txt                 (tilt of the valve's own axis vs x, degrees)
#            comparison_plot.png
#
#  Use:  source("check_euclidean_axis.R")
#        check_euclidean_axis("D:/DP_FINAL/5. Object_symmetry_R/ALL")
#
#  Reading: correlation close to 1 and the same top-3 landmarks
#  -> the consensus-axis method holds. Different top landmarks -> use the own-axis values.
#  The same comparison is made for the distances with DA removed (FA only). If FA is not
#  larger than the digitization error (see the ANOVA), its top-3 landmarks are noise and
#  may differ between the methods without meaning anything.
# =====================================================================

check_euclidean_axis <- function(dir, out_dir = "object_symmetry") {
  suppressPackageStartupMessages({ library(geomorph); library(shapes) })
  o <- file.path(dir, out_dir)
  f <- file.path(o, "mean_shapes.tps")
  if (!file.exists(f)) stop("Run object_symmetry(dir) first: ", f)

  M <- readland.tps(f, specID = "ID", warnmsg = FALSE)
  if (dim(M)[1] != 68) stop("Expected 68 landmarks, got ", dim(M)[1])
  ids <- dimnames(M)[[3]]; n <- length(ids)
  perm_lr <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68))   # left <-> right
  right <- 8:37; partner <- 76 - right                                # 8<->68 ... 37<->39

  # ---- consensus axis: mirror across the x axis of the consensus ----------
  ed_cons <- t(sapply(1:n, function(i) {
    X <- M[, , i]
    sqrt((X[right, 1] - X[partner, 1])^2 + (X[right, 2] + X[partner, 2])^2)
  }))

  # ---- own axis: own mirror, optimally rotated onto the valve -------
  tilt <- numeric(n)
  own_x <- own_y <- matrix(0, n, length(right))      # asymmetry vectors, own axis
  ed_own <- t(sapply(1:n, function(i) {
    X <- M[, , i]
    Y <- X; Y[, 2] <- -Y[, 2]; Y <- Y[perm_lr, ]       # mirror copy across x, relabelled
    fit <- procOPA(X, Y, scale = FALSE)                # rotate the mirror onto the original
    tilt[i] <<- atan2(fit$R[2, 1], fit$R[1, 1]) / 2 * 180 / pi   # axis tilt = half the rotation
    v <- (fit$Ahat - fit$Bhat)[right, ]
    own_x[i, ] <<- v[, 1]; own_y[i, ] <<- v[, 2]
    sqrt(rowSums(v^2))
  }))

  # ---- FA only (DA removed), both methods: asymmetry vector minus its mean over valves
  cons_x <- t(sapply(1:n, function(i) M[right, 1, i] - M[partner, 1, i]))
  cons_y <- t(sapply(1:n, function(i) M[right, 2, i] + M[partner, 2, i]))
  fa_len <- function(vx, vy) sqrt(sweep(vx, 2, colMeans(vx))^2 + sweep(vy, 2, colMeans(vy))^2)
  ed_cons_fa <- fa_len(cons_x, cons_y); ed_own_fa <- fa_len(own_x, own_y)
  dimnames(ed_cons) <- dimnames(ed_own) <- dimnames(ed_cons_fa) <- dimnames(ed_own_fa) <-
    list(ids, paste0("LM", right))

  # ---- comparison ------------------------------------------------------
  m_cons <- colMeans(ed_cons); m_own <- colMeans(ed_own)
  cmp <- data.frame(landmark = right, partner = partner,
                    mean_cons = signif(m_cons, 5), mean_own = signif(m_own, 5),
                    ratio_own_cons = round(m_own / m_cons, 3),
                    rank_cons = rank(-m_cons), rank_own = rank(-m_own),
                    mean_cons_FA = signif(colMeans(ed_cons_fa), 5), mean_own_FA = signif(colMeans(ed_own_fa), 5))
  r_lm  <- cor(m_cons, m_own)
  r_sp  <- cor(m_cons, m_own, method = "spearman")
  r_sp_fa <- cor(colMeans(ed_cons_fa), colMeans(ed_own_fa), method = "spearman")
  top_cons <- right[order(m_cons, decreasing = TRUE)[1:3]]
  top_own <- right[order(m_own, decreasing = TRUE)[1:3]]
  top_cons_fa <- right[order(colMeans(ed_cons_fa), decreasing = TRUE)[1:3]]
  top_own_fa  <- right[order(colMeans(ed_own_fa),  decreasing = TRUE)[1:3]]

  od <- file.path(o, "euclidean_axis_check"); dir.create(od, showWarnings = FALSE)
  write.table(cbind(ID = ids, signif(ed_own, 6)), file.path(od, "euclidean_distances_own_axis.txt"),
              quote = FALSE, row.names = FALSE, sep = "\t")
  write.table(cbind(ID = ids, signif(ed_own_fa, 6)), file.path(od, "euclidean_distances_own_axis_FA.txt"),
              quote = FALSE, row.names = FALSE, sep = "\t")
  write.table(cmp, file.path(od, "comparison_per_landmark.txt"), quote = FALSE, row.names = FALSE, sep = "\t")
  write.table(data.frame(ID = ids, tilt_deg = round(tilt, 3)), file.path(od, "tilt_per_valve.txt"),
              quote = FALSE, row.names = FALSE, sep = "\t")

  png(file.path(od, "comparison_plot.png"), width = 1400, height = 600)
  op <- par(mfrow = c(1, 2))
  matplot(right, cbind(m_cons, m_own), type = "b", pch = 19, lty = 1, col = c("grey40", "red"),
          xlab = "landmark (right side)", ylab = "mean Euclidean distance",
          main = "Mean asymmetry per landmark")
  legend("top", c("consensus x axis", "own axis"), col = c("grey40", "red"), lty = 1, pch = 19)
  hist(tilt, breaks = 30, main = "Tilt of the valve's own axis vs x", xlab = "degrees")
  par(op); dev.off()

  cat("\n===== Euclidean distances, axis check:", basename(dir), "=====\n")
  cat(sprintf("  valves: %d\n", n))
  cat(sprintf("  tilt of own axis: median |tilt| %.3f deg, max |tilt| %.3f deg\n",
              median(abs(tilt)), max(abs(tilt))))
  cat(sprintf("  mean distance, all landmarks: consensus axis %.5f, own axis %.5f (ratio %.2f)\n",
              mean(ed_cons), mean(ed_own), mean(ed_own) / mean(ed_cons)))
  cat(sprintf("  correlation of per-landmark means: Pearson %.3f, Spearman %.3f\n", r_lm, r_sp))
  cat("  top-3 landmarks, consensus axis:", paste(top_cons, collapse = ", "),
      "| own axis:", paste(top_own, collapse = ", "), "\n")
  same_top <- setequal(top_cons, top_own)
  cat(if (same_top && r_sp > 0.9) "  -> CONSENSUS-AXIS METHOD HOLDS (same top landmarks, rank correlation > 0.9)\n"
      else "  -> RESULTS DIFFER: use euclidean_distances_own_axis.txt\n")
  cat(sprintf("  FA only (DA removed): Spearman %.3f, top-3 consensus axis: %s | own axis: %s\n",
              r_sp_fa, paste(top_cons_fa, collapse = ", "), paste(top_own_fa, collapse = ", ")))
  cat(if (setequal(top_cons_fa, top_own_fa) && r_sp_fa > 0.9) "  -> FA only: consensus-axis method holds\n"
      else "  -> FA only: results differ, use euclidean_distances_own_axis_FA.txt\n")
  cat("  outputs:", normalizePath(od), "\n")
  invisible(list(cons = ed_cons, own = ed_own, cons_FA = ed_cons_fa, own_FA = ed_own_fa,
                 tilt = setNames(tilt, ids), comparison = cmp,
                 pearson = r_lm, spearman = r_sp, spearman_FA = r_sp_fa,
                 top_cons = top_cons, top_own = top_own, top_cons_FA = top_cons_fa, top_own_FA = top_own_fa))
}

# Run for ALL (or every folder):
# source("D:/DP_FINAL/5. Object_symmetry_R/check_euclidean_axis.R")
# check_euclidean_axis("D:/DP_FINAL/5. Object_symmetry_R/ALL")
# base <- "D:/DP_FINAL/5. Object_symmetry_R"
# for (d in list.dirs(base, recursive = FALSE))
#   if (file.exists(file.path(d, "object_symmetry", "mean_shapes.tps"))) check_euclidean_axis(d)
