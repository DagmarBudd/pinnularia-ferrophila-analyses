# =====================================================================
#  test_symmetrize_D2(dir) - does symmetrize_D2() put known asymmetry into the right
#  component? Run AFTER symmetrize_D2(dir).
#
#  Artificial data built from the symmetrized valves of that folder
#  (symmetry_D2/symmetrized.tps, symmetric along both axes). Each valve is placed with
#  the apices 7 and 38 on the x axis, scaled to unit centroid size, and one known
#  deformation is added, with a random size per valve (amp = SD of the RMS shift of a
#  landmark, the same for all deformations), plus small noise at every landmark:
#    width      y * (1 + w)               symmetric along both axes  -> "symmetric"
#    bow        y + b (1 - (x/L)^2)       bent valve                 -> "asym_LR"
#    club       y + c y x / L             one apex wider             -> "asym_TB"
#    sigmoid    y + s sin(pi x / L)       S-shaped valve             -> "asym_rot"
#  Checks for every scenario: the deformation lands in its component (> 90 % of the
#  asymmetric variation, or asymmetry at noise level for "width"), per-valve size of the
#  component follows the size of the deformation, symmetrized shapes are symmetric.
#  Finally: per-valve sizes are in Procrustes units (a valve with a known deformation
#  gets the expected size).
#  Last scenario: the same bow in every valve (directional) -> share_directional high,
#  asym_LR_FA (directional part removed) small.
#  Cross-check on the real outputs: asym % of symmetrize_left_right = asym_LR + asym_rot,
#  asym % of symmetrize_top_bottom = asym_TB + asym_rot (if those scripts were run).
#  Runs in a temporary folder, the real outputs are not touched.
#
#  Use:  source("symmetrize_D2.R"); source("test_symmetrize_D2.R")
#        d <- "D:/DP_FINAL/3. Symmetry_R/ALL"
#        symmetrize_D2(d)
#        test_symmetrize_D2(d)
# =====================================================================

test_symmetrize_D2 <- function(dir, out_sub = "symmetry_D2", amp = 0.005, noise = 0.0005) {
  if (!exists("symmetrize_D2")) stop("source(\"symmetrize_D2.R\") first")
  suppressPackageStartupMessages({ library(geomorph); library(shapes) })
  ok <- function(cond, msg) cat(if (isTRUE(cond)) "  OK    " else "  CHECK ", msg, "\n", sep = "")

  B <- readland.tps(file.path(dir, out_sub, "symmetrized.tps"), specID = "ID", warnmsg = FALSE)
  n <- dim(B)[3]; ids <- dimnames(B)[[3]]
  # put every valve into the frame: midpoint of the apices 7, 38 at 0, apical axis = x
  for (i in 1:n) {
    X <- B[, , i]; c0 <- (X[7, ] + X[38, ]) / 2; v <- X[38, ] - X[7, ]; a <- atan2(v[2], v[1])
    Rm <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)  # rotation by -a: apex 38 onto +x
    Y <- sweep(X, 2, c0) %*% Rm
    B[, , i] <- Y / sqrt(sum(scale(Y, scale = FALSE)^2))   # unit centroid size
  }
  # the deformations below assume this frame: pairs mirror-wise across x and across y
  frame_err <- max(abs(B[8:37, 1, ] - B[68:39, 1, ]), abs(B[8:37, 2, ] + B[68:39, 2, ]),
                   abs(B[7:38, 1, ] + B[38:7, 1, ]), abs(B[7:38, 2, ] - B[38:7, 2, ]))
  if (frame_err > 1e-4) stop("Base shapes are not symmetric in the frame (max error ", signif(frame_err, 3),
                             "); run symmetrize_D2(dir) first")
  perm_lr <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68))
  perm_tb <- c(4, 3, 2, 1, 6, 5, 45 - (7:38), 107 - (39:68))
  mir <- function(X, perm, col) { X[, col] <- -X[, col]; X[perm, ] }

  deform <- list(
    width   = function(x, y, L, e) y * (1 + e),
    bow     = function(x, y, L, e) y + e * L * (1 - (x / L)^2),
    club    = function(x, y, L, e) y + e * y * x / L,
    sigmoid = function(x, y, L, e) y + e * L * sin(pi * x / L))
  target <- c(width = "symmetric", bow = "asym_LR", club = "asym_TB", sigmoid = "asym_rot")

  # every deformation is scaled to the same size: e = RMS shift of a landmark
  run <- function(name, f, e) {
    X <- B
    for (i in 1:n) {
      L <- B[38, 1, i]
      dy <- f(B[, 1, i], B[, 2, i], L, 1) - B[, 2, i]
      X[, 2, i] <- B[, 2, i] + e[i] * dy / sqrt(mean(dy^2))
    }
    X <- X + rnorm(length(X), 0, noise)
    tmp <- file.path(tempdir(), paste0("D2_", name)); unlink(tmp, recursive = TRUE); dir.create(tmp)
    writeland.tps(X, file.path(tmp, "mean.tps"), specID = TRUE)
    symmetrize_D2(tmp, verbose = FALSE)
  }

  set.seed(1)
  res <- list(); cmp <- NULL
  for (nm in names(deform)) {
    e <- rnorm(n, 0, amp)
    v <- run(nm, deform[[nm]], e); res[[nm]] <- v
    pc <- setNames(v$components$percent, v$components$component)
    cmp <- rbind(cmp, c(pc, r_size = suppressWarnings(cor(abs(e), v$per_valve[[target[nm]]]))))
  }
  rownames(cmp) <- names(deform)
  cat("\n===== D2 synthetic test (percent of total variation) =====\n"); print(round(cmp, 3))

  base_asym <- NULL
  for (nm in names(deform)) {
    pc <- cmp[nm, 1:4]; asym <- pc[2:4]
    cat(nm, "->", target[nm], "\n")
    if (target[nm] == "symmetric") {
      ok(sum(asym) < 5, sprintf("asymmetric components at noise level (%.2f %%)", sum(asym)))
      base_asym <- sum(asym)
    } else {
      ok(asym[target[nm]] / sum(asym) > 0.9,
         sprintf("%.1f %% of the asymmetric variation in %s", 100 * asym[target[nm]] / sum(asym), target[nm]))
      # (not for "width": the symmetric size also holds the natural differences between valves)
      ok(cmp[nm, "r_size"] > 0.9, sprintf("per-valve %s follows the size of the deformation (r = %.3f)",
                                           target[nm], cmp[nm, "r_size"]))
    }
    S <- readland.tps(file.path(res[[nm]]$out, "symmetrized.tps"), specID = "ID", warnmsg = FALSE)
    d_lr <- max(sapply(1:n, function(i) procdist(S[, , i], mir(S[, , i], perm_lr, 1))))
    d_tb <- max(sapply(1:n, function(i) procdist(S[, , i], mir(S[, , i], perm_tb, 2))))
    # tolerance 1e-4: symmetric only up to the convergence tolerance of the GPA (as in check_object_symmetry)
    ok(max(d_lr, d_tb) < 1e-4, sprintf("symmetrized shapes symmetric along both axes (max %.1e)", max(d_lr, d_tb)))
  }

  cat("units of per_valve_components\n")
  # asym_total of a valve = its distance from its own symmetrized shape (Procrustes units)
  v <- res$sigmoid
  O <- readland.tps(file.path(v$out, "..", "mean.tps"), specID = "ID", warnmsg = FALSE)
  S <- readland.tps(file.path(v$out, "symmetrized.tps"), specID = "ID", warnmsg = FALSE)
  pd <- sapply(1:n, function(i) procdist(O[, , i], S[, , i], type = "full"))
  ratio <- v$per_valve$asym_total / pd
  ok(abs(median(ratio) - 1) < 0.1, sprintf("asym_total / Procrustes distance from the symmetrized shape: median %.3f (should be ~1)",
                                         median(ratio)))

  cat("directional bow (the same in every valve)\n")
  v <- run("bow_directional", deform$bow, rep(amp, n) + rnorm(n, 0, amp / 10))
  sd_lr <- v$components$share_directional[v$components$component == "asym_LR"]
  ok(sd_lr > 0.8, sprintf("share_directional of asym_LR = %.3f (high = shared by all valves)", sd_lr))
  sd_fa <- res$bow$components$share_directional[res$bow$components$component == "asym_LR"]
  ok(sd_fa < 0.2, sprintf("random bow: share_directional of asym_LR = %.3f (low = individual)", sd_fa))
  pv <- v$per_valve
  ok(median(pv$asym_LR_FA) < median(pv$asym_LR) / 3,
     sprintf("directional bow removed in asym_LR_FA: median asym_LR %.4f, asym_LR_FA %.4f",
             median(pv$asym_LR), median(pv$asym_LR_FA)))
  pv <- res$bow$per_valve
  ok(median(pv$asym_LR_FA) > 0.9 * median(pv$asym_LR), "random bow kept in asym_LR_FA")

  # cross-check with the one-axis scripts (if they were run on this folder):
  # asym % (left_right) = asym_LR + asym_rot, asym % (top_bottom) = asym_TB + asym_rot
  real <- read.delim(file.path(dir, out_sub, "components.txt"))
  pc <- setNames(real$percent, real$component)
  for (ax in c("left_right", "top_bottom")) {
    f1 <- file.path(dir, paste0("symmetry_", ax), "sym_asym_result.txt")
    if (!file.exists(f1)) { cat("  (", ax, ": no sym_asym_result.txt, cross-check skipped)\n"); next }
    a1 <- read.table(f1, header = TRUE)$asymmetric
    a2 <- if (ax == "left_right") pc["asym_LR"] + pc["asym_rot"] else pc["asym_TB"] + pc["asym_rot"]
    ok(abs(a1 - a2) < 0.5, sprintf("real data, %s: asym %% of the one-axis script %.2f vs D2 %.2f", ax, a1, a2))
  }
  invisible(list(percent = cmp, results = res))
}
