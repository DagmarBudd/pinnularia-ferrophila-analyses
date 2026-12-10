# =====================================================================
#  check_sliding_displacement() - how far does sliding move the outline
#  semilandmarks, and does it push them off the valve outline?
#
#  Complements check_sliding.R. Uses the same doubled dataset (originals +
#  mirror copies along the chosen axis) and the same sliders.csv, runs GPA
#  without sliding, with sliding by minimum bending energy (BE, ProcD = FALSE,
#  gpagen default) and by minimum Procrustes distance (ProcD = TRUE).
#
#  For every original valve the slid configuration is superimposed back onto
#  the raw configuration (in um) using only the fixed points (6 internal
#  landmarks + apices 7 and 38), so the remaining differences on the outline
#  are caused by sliding alone. For every sliding semilandmark:
#    tangential  = shift along the outline (along the local tangent)
#    normal      = shift perpendicular to the outline
#    off_outline = distance of the slid point from the digitized outline
#                  (closed polyline through points 7..68 of the raw valve)
#  and the spacing of the outline points (coefficient of variation of the gaps
#  between neighbouring points; equal spacing = 0).
#
#  Input (folder of the export): mean.tps, sliders.csv (before, slide, after).
#  Output (subfolder sliding_check/):
#    sliding_displacement_<axis>_summary.txt   one row per method
#    sliding_displacement_<axis>_landmarks.csv mean and 95th percentile per landmark
#    sliding_displacement_<axis>.png           valve with the largest BE shift,
#                                              whole valve and both apices
#
#  Use:  source("check_sliding_displacement.R")
#        check_sliding_displacement("D:/DP_FINAL/3. Symmetry_R/ALL", "top_bottom")
#  Units: um when SCALE in the .tps is um/px (readland.tps applies it).
# =====================================================================

check_sliding_displacement <- function(dir, axis = c("top_bottom", "left_right"),
                                       mean_file = "mean.tps", sliders_file = "sliders.csv",
                                       out_sub = "sliding_check") {
  axis <- match.arg(axis)
  suppressPackageStartupMessages(library(geomorph))

  A <- readland.tps(file.path(dir, mean_file), specID = "ID",
                    readcurves = FALSE, warnmsg = FALSE)
  if (dim(A)[1] != 68) stop("Expected 68 points, got ", dim(A)[1])
  n   <- dim(A)[3]
  ids <- dimnames(A)[[3]]
  sl  <- as.matrix(read.csv(file.path(dir, sliders_file)))   # before, slide, after
  slide <- sl[, 2]

  # ---- doubled dataset, same as in check_sliding.R ----------------------
  if (axis == "top_bottom") {
    perm <- c(4, 3, 2, 1, 6, 5, 45 - (7:38), 107 - (39:68)); refl <- 2
  } else {
    perm <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68)); refl <- 1
  }
  M <- A; M[, refl, ] <- -M[, refl, ]; M <- M[perm, , , drop = FALSE]
  D <- array(c(A, M), dim = c(dim(A)[1:2], 2 * n))

  cat(">> ", basename(dir), " | axis ", axis, " | ", n, " valves | GPA x3 ...\n", sep = "")
  slid <- list(
    none  = gpagen(D, print.progress = FALSE)$coords,
    BE    = gpagen(D, curves = sl, ProcD = FALSE, print.progress = FALSE)$coords,
    ProcD = gpagen(D, curves = sl, ProcD = TRUE,  print.progress = FALSE)$coords)

  fixed   <- c(1:7, 38)
  outline <- 7:68                       # closed outline: 7, right side, 38, left side
  nxt <- function(k) ifelse(k == 68, 7, k + 1)
  prv <- function(k) ifelse(k == 7, 68, k - 1)

  # superimpose Y onto X (rotation, translation, scaling) using the fixed points only
  fit_fixed <- function(Y, X) {
    Xf <- X[fixed, ]; Yf <- Y[fixed, ]
    mx <- colMeans(Xf); my <- colMeans(Yf)
    Xc <- sweep(Xf, 2, mx); Yc <- sweep(Yf, 2, my)
    s  <- svd(t(Yc) %*% Xc)
    R  <- s$u %*% t(s$v)
    if (det(R) < 0) stop("reflection needed in superimposition; check the data")
    b  <- sum(s$d) / sum(Yc^2)
    sweep(b * sweep(Y, 2, my) %*% R, 2, mx, "+")
  }
  # distance of points P (m x 2) from the closed polyline through rows of L
  dist_polyline <- function(P, L) {
    L2 <- L[c(2:nrow(L), 1), ]
    apply(P, 1, function(p) {
      v <- L2 - L; w <- sweep(-L, 2, p, "+")
      t <- pmin(pmax(rowSums(w * v) / rowSums(v^2), 0), 1)
      min(sqrt(rowSums((L + v * t - matrix(p, nrow(L), 2, byrow = TRUE))^2)))
    })
  }
  spacing_cv <- function(X) {
    g <- sqrt(rowSums((X[nxt(outline), ] - X[outline, ])^2)); sd(g) / mean(g)
  }

  res <- list(); per_lm <- list()
  for (m in c("none", "BE", "ProcD")) {
    tang <- norm <- off <- matrix(NA_real_, n, length(slide))
    cv <- numeric(n)
    for (i in 1:n) {
      X <- A[, , i]
      Y <- fit_fixed(slid[[m]][, , i], X)
      d <- Y[slide, ] - X[slide, ]
      tv <- X[nxt(slide), ] - X[prv(slide), ]
      tv <- tv / sqrt(rowSums(tv^2))
      nv <- cbind(-tv[, 2], tv[, 1])
      tang[i, ] <- rowSums(d * tv)
      norm[i, ] <- rowSums(d * nv)
      off[i, ]  <- dist_polyline(Y[slide, ], X[outline, ])
      cv[i] <- spacing_cv(Y)
    }
    q95 <- function(x) quantile(abs(x), 0.95, names = FALSE)
    res[[m]] <- c(tangential_median = median(abs(tang)), tangential_p95 = q95(tang),
                  tangential_max = max(abs(tang)),
                  normal_median = median(abs(norm)), normal_p95 = q95(norm),
                  off_outline_median = median(off), off_outline_p95 = q95(off),
                  off_outline_max = max(off),
                  spacing_cv = mean(cv))
    per_lm[[m]] <- data.frame(landmark = slide,
                              tangential_mean = colMeans(abs(tang)),
                              tangential_p95 = apply(tang, 2, q95),
                              off_outline_mean = colMeans(off),
                              off_outline_p95 = apply(off, 2, q95))
    if (m == "BE") worst <- which.max(rowMeans(abs(tang)))
  }
  gap <- mean(sapply(1:n, function(i) {
    X <- A[, , i]; mean(sqrt(rowSums((X[nxt(outline), ] - X[outline, ])^2)))
  }))

  summ <- do.call(rbind, res)
  cat(sprintf(">> mean gap between neighbouring outline points: %.2f (um)\n", gap))
  cat(">> 'none' = GPA without sliding (should be ~0 everywhere, checks the method)\n")
  print(signif(summ, 3))
  apex_zone <- c(8:12, 33:37, 39:43, 64:68)
  for (m in c("BE", "ProcD")) {
    pl <- per_lm[[m]]; z <- pl$landmark %in% apex_zone
    cat(sprintf(">> %-5s mean tangential shift: near apices %.2f, elsewhere %.2f | mean off-outline: near apices %.3f, elsewhere %.3f\n",
                m, mean(pl$tangential_mean[z]), mean(pl$tangential_mean[!z]),
                mean(pl$off_outline_mean[z]), mean(pl$off_outline_mean[!z])))
  }

  # ---- save ------------------------------------------------------------
  out_dir <- file.path(dir, out_sub); dir.create(out_dir, showWarnings = FALSE)
  f1 <- file.path(out_dir, paste0("sliding_displacement_", axis, "_summary.txt"))
  write.table(data.frame(method = rownames(summ), signif(summ, 5), mean_gap = signif(gap, 5)),
              f1, sep = "\t", row.names = FALSE, quote = FALSE)
  lm_tab <- data.frame(landmark = slide,
                       BE = per_lm$BE[, -1], ProcD = per_lm$ProcD[, -1])
  f2 <- file.path(out_dir, paste0("sliding_displacement_", axis, "_landmarks.csv"))
  write.csv(signif(lm_tab, 5), f2, row.names = FALSE)

  # ---- figure: valve with the largest BE shift -----------------------------
  f3 <- file.path(out_dir, paste0("sliding_displacement_", axis, ".png"))
  X  <- A[, , worst]
  YB <- fit_fixed(slid$BE[, , worst], X)
  YP <- fit_fixed(slid$ProcD[, , worst], X)
  png(f3, width = 2400, height = 1100, res = 200)
  op <- par(mfrow = c(1, 3), mar = c(3, 3, 3, 1), mgp = c(1.8, 0.6, 0))
  panel <- function(idx, main) {
    pts <- rbind(X[idx, ], YB[idx, ], YP[idx, ])
    plot(pts, type = "n", asp = 1, xlab = "x (um)", ylab = "y (um)", main = main, cex.main = 0.85)
    lines(X[c(outline, 7), ], col = "grey60")
    segments(X[idx, 1], X[idx, 2], YB[idx, 1], YB[idx, 2], col = "red")
    points(X[idx, ], pch = 16, cex = 0.7, col = "grey30")
    points(YB[idx, ], pch = 1, cex = 0.9, col = "red")
    points(YP[idx, ], pch = 3, cex = 0.7, col = "blue")
    points(X[c(7, 38), , drop = FALSE], pch = 17, col = "black")
  }
  panel(outline, paste0(ids[worst], " (", axis, ")"))
  panel(c(64:68, 7:12), "top apex (7)")
  panel(33:43, "bottom apex (38)")
  legend("bottomright", c("no sliding", "BE", "ProcD", "apex (fixed)"),
         pch = c(16, 1, 3, 17), col = c("grey30", "red", "blue", "black"), bty = "n")
  par(op); dev.off()

  cat(">> saved: ", normalizePath(f1), "\n          ", normalizePath(f2),
      "\n          ", normalizePath(f3), "\n", sep = "")
  invisible(list(summary = summ, landmarks = lm_tab, worst = ids[worst]))
}
