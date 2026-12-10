# =====================================================================
#  Tests for object_symmetry.R
#
#  Part A  check_object_symmetry(dir)  - run AFTER object_symmetry(dir);
#          checks inputs and outputs of one folder (e.g. ALL).
#  Part B  synthetic_test(dir)         - runs object_symmetry() and check_euclidean_axis()
#          on artificial data built from the doubly symmetrized valves of that folder:
#          1) symmetric valves + small digitization noise
#             -> FA not larger than error, ED close to 0
#          2) + fluctuating asymmetry (random shift of landmarks 8-37, different per valve)
#             -> FA detected, mean ED about fa * sqrt(pi/2)
#          3) + directional asymmetry (the same shift of landmarks 8-37 in every valve)
#             -> DA detected, FA stays at the level of the error
#          4) + localized asymmetry (only a few landmarks shifted)
#             -> both Euclidean methods put exactly these landmarks into the top 3
#          5) localized FA + strong DA at three other landmarks
#             -> total ED puts the DA landmarks into the top 3, ED_FA (DA removed) the FA ones
#          In 2) and 3) also: ED_FA keeps the FA and removes the DA.
#          In 1) and 2): FA/ME (ED_FA vs digitization error) is ~1 without FA and > 2 with FA.
#          Runs in a temporary folder, the real outputs are not touched.
#
#  Use:  source("object_symmetry.R"); source("check_euclidean_axis.R")
#        source("test_object_symmetry.R")
#        d <- "D:/DP_FINAL/5. Object_symmetry_R/ALL"
#        object_symmetry(d)
#        check_euclidean_axis(d)
#        check_object_symmetry(d)
#        synthetic_test(d)
# =====================================================================

suppressPackageStartupMessages({ library(geomorph); library(shapes) })

# landmark permutations of the two mirrors (same as in the symmetrize scripts)
perm_lr <- c(6, 2, 3, 5, 4, 1, 7, 76 - (8:37), 38, 76 - (39:68))
perm_tb <- c(4, 3, 2, 1, 6, 5, 45 - (7:38), 107 - (39:68))

# permutation from a two-column file of landmark pairs
pairs_to_perm <- function(P, p = 68) {
  perm <- 1:p; perm[P[, 1]] <- P[, 2]; perm[P[, 2]] <- P[, 1]; perm
}

# mirror copy of one configuration (p x 2): reflect, relabel pairs
mirror <- function(X, perm) { Y <- X; Y[, 1] <- -Y[, 1]; Y[perm, ] }

ok <- function(cond, msg) cat(if (isTRUE(cond)) "  OK    " else "  CHECK ", msg, "\n", sep = "")

# ---------------------------------------------------------------------
check_object_symmetry <- function(dir, out_dir = "object_symmetry") {
  o <- file.path(dir, out_dir)
  stopifnot(dir.exists(o))
  cat("\n===== check:", basename(dir), "=====\n")

  # ---- 1. inputs ------------------------------------------------------
  cat("1. Inputs\n")
  A1 <- readland.tps(file.path(dir, "cw.tps"), specID = "ID", warnmsg = FALSE)
  A2 <- readland.tps(file.path(dir, "ccw_as_cw.tps"), specID = "ID", warnmsg = FALSE)
  ids <- dimnames(A1)[[3]]; n <- length(ids)
  ok(dim(A1)[1] == 68 && dim(A2)[1] == 68, "68 landmarks in cw and ccw_as_cw")
  ok(identical(ids, dimnames(A2)[[3]]), "same valve IDs in the same order")
  ok(!anyNA(A1) && !anyNA(A2), "no missing coordinates")
  ok(!anyDuplicated(ids), "no duplicated IDs")
  ok(identical(ids, sort(ids)), "IDs sorted alphabetically (otherwise the symm.shape order check may stop)")
  P_lr <- as.matrix(read.table(file.path(dir, "LM_pairs_left_right.txt")))
  P_tb <- as.matrix(read.table(file.path(dir, "LM_pairs_top_bottom.txt")))
  ok(identical(as.integer(pairs_to_perm(P_lr)), as.integer(perm_lr)),
     "perm_lr in the scripts matches LM_pairs_left_right.txt")
  ok(identical(as.integer(pairs_to_perm(P_tb)), as.integer(perm_tb)),
     "perm_tb in the scripts matches LM_pairs_top_bottom.txt")

  # ---- 2. digitization error per valve --------------------------------
  cat("2. Digitization error (CW vs CCW)\n")
  err <- sapply(1:n, function(i) procdist(A1[, , i], A2[, , i]))
  pda <- as.matrix(read.table(file.path(o, "proc_dist_all.txt"), row.names = 1))
  between <- median(pda[upper.tri(pda)])
  cat(sprintf("  median CW-CCW distance %.4f, median distance between valves %.4f (ratio %.2f)\n",
              median(err), between, median(err) / between))
  ok(median(err) < between / 2, "digitization error clearly smaller than differences between valves")
  bad <- ids[err > 3 * median(err)]
  ok(length(bad) == 0, paste0("no valve with CW-CCW distance > 3x median",
                              if (length(bad)) paste0(": ", paste(bad, collapse = ", ")) else ""))

  # ---- 3. orientation and landmark pairs ------------------------------
  # Checks the consensus only; the tilt of the individual valves is checked
  # by check_euclidean_axis() (tilt_per_valve.txt).
  cat("3. Orientation of the aligned shapes (assumption of the Euclidean distances)\n")
  M  <- readland.tps(file.path(o, "mean_shapes.tps"), specID = "ID", warnmsg = FALSE)
  cs <- apply(M, c(1, 2), mean)                      # consensus of the mean shapes
  sz <- sqrt(sum(cs^2))
  ok(diff(range(cs[, 1])) > diff(range(cs[, 2])), "apical (long) axis lies along x")
  dx <- max(abs(cs[8:37, 1] - cs[68:39, 1])) / sz
  dy <- max(abs(cs[8:37, 2] + cs[68:39, 2])) / sz
  cat(sprintf("  max |x_k - x_partner| = %.4f, max |y_k + y_partner| = %.4f (relative to size)\n", dx, dy))
  ok(dx < 0.02 && dy < 0.02, "pairs 8-68 ... 37-39 lie mirror-wise across the x axis in the consensus (a strong DA can exceed this)")
  png(file.path(o, "check_landmark_numbers.png"), width = 1400, height = 800)
  plot(cs, asp = 1, pch = 19, cex = 0.6, xlab = "x", ylab = "y", main = "Consensus with landmark numbers")
  text(cs, labels = 1:68, pos = 3, cex = 0.8); abline(h = 0, v = 0, lty = 3)
  dev.off()
  cat("  figure: check_landmark_numbers.png (check visually: 7 and 38 = apices, 8 opposite 68)\n")

  # ---- 4. symmetrized shapes are really symmetric ---------------------
  # tolerance 1e-4: symmetric only up to the convergence tolerance of the GPA
  cat("4. Symmetrized shapes\n")
  S1 <- readland.tps(file.path(o, "symmetrized_apical.tps"),    specID = "ID", warnmsg = FALSE)
  S2 <- readland.tps(file.path(o, "symmetrized_both_axes.tps"), specID = "ID", warnmsg = FALSE)
  d1  <- sapply(1:n, function(i) procdist(S1[, , i], mirror(S1[, , i], perm_lr)))
  d2l <- sapply(1:n, function(i) procdist(S2[, , i], mirror(S2[, , i], perm_lr)))
  d2t <- sapply(1:n, function(i) procdist(S2[, , i], mirror(S2[, , i], perm_tb)))
  cat(sprintf("  max distance from own mirror: apical %.2e, both axes L-R %.2e, T-B %.2e\n",
              max(d1), max(d2l), max(d2t)))
  ok(max(d1) < 1e-4, "symmetrized_apical symmetric along the apical axis")
  ok(max(d2l) < 1e-4 && max(d2t) < 1e-4, "symmetrized_both_axes symmetric along both axes")
  ok(identical(dimnames(S2)[[3]], ids), "symmetrized shapes in the same order as the valves")

  # ---- 5. ANOVA --------------------------------------------------------
  cat("5. Procrustes ANOVA\n")
  a <- read.delim(file.path(o, "anova_object_symmetry.txt"), check.names = FALSE)
  print(a, row.names = FALSE)
  ms <- setNames(a[["MS"]], a[[1]])
  r  <- ms["FA (ind:side)"] / ms["Error (ind:side:replicate)"]
  p_fa <- a[a[[1]] == "FA (ind:side)", grep("^Pr", names(a))]
  cat(sprintf("  MS(FA) / MS(error) = %.2f, p(FA) = %.4g\n", r, p_fa))
  ok(r > 1 && p_fa < 0.05, "FA significantly larger than digitization error (FA can be interpreted)")

  # ---- 6. distances ----------------------------------------------------
  cat("6. Euclidean and Procrustes distances\n")
  ed  <- as.matrix(read.table(file.path(o, "euclidean_distances.txt"))[, -1])
  pds <- read.table(file.path(o, "proc_dist_symm.txt"), row.names = 1)[, 1]
  ok(ncol(ed) == 30 && nrow(ed) == n && !anyNA(ed) && all(ed >= 0), "euclidean_distances: n x 30, no NA")
  top <- order(colMeans(ed), decreasing = TRUE)[1:3] + 7
  cat("  landmarks with the largest mean asymmetry:", paste(top, collapse = ", "), "\n")
  # FA-only distances: mean(ED^2) = |DA|^2 + mean(ED_FA^2) must hold for every landmark
  ed_fa <- as.matrix(read.table(file.path(o, "euclidean_distances_FA.txt"))[, -1])
  dafa  <- read.delim(file.path(o, "euclidean_distances_DA_FA.txt"))
  ok(identical(dim(ed_fa), dim(ed)) && !anyNA(ed_fa) && all(ed_fa >= 0), "euclidean_distances_FA: n x 30, no NA")
  lhs <- colMeans(ed^2); rhs <- dafa$DA^2 + colMeans(ed_fa^2)
  ok(max(abs(lhs - rhs) / lhs) < 1e-4, "mean(ED^2) = DA^2 + mean(ED_FA^2) for every landmark (DA and FA add up)")
  share_da <- sum(dafa$DA^2) / sum(lhs)
  cat(sprintf("  share of DA in the squared Euclidean distances: %.1f %%\n", 100 * share_da))
  cat("  largest FA (DA removed):", paste(dafa$landmark[order(dafa$mean_ED_FA, decreasing = TRUE)[1:3]], collapse = ", "),
      "| largest DA:", paste(dafa$landmark[order(dafa$DA, decreasing = TRUE)[1:3]], collapse = ", "), "\n")
  cat(sprintf("  FA / digitization error per landmark: median %.2f (about 1 = FA not above error)\n", median(dafa$FA_to_ME)))
  weak <- dafa$landmark[dafa$FA_to_ME < 1.5]   # information only, not an error
  cat("  landmarks with FA < 1.5x digitization error (do not interpret FA there):",
      if (length(weak)) paste(weak, collapse = ", ") else "none", "\n")
  ok(isTRUE(all.equal(pda, t(pda), check.attributes = FALSE)) && all(diag(pda) < 1e-6),
     "proc_dist_all symmetric with zero diagonal")
  ok(all(pds > 0) && !anyNA(pds), "proc_dist_symm positive, no NA")
  cat(sprintf("  proc_dist_symm median %.4f vs median distance between valves %.4f\n", median(pds), between))
  invisible(list(digitization_error = setNames(err, ids), ms_ratio = unname(r), p_FA = p_fa))
}

# ---------------------------------------------------------------------
synthetic_test <- function(dir, out_dir = "object_symmetry", noise = 0.001, fa = 0.005,
                           local_lm = c(12, 22, 31), local_shift = 0.02) {
  if (!exists("object_symmetry"))      stop("source(\"object_symmetry.R\") first")
  if (!exists("check_euclidean_axis")) stop("source(\"check_euclidean_axis.R\") first")
  stopifnot(all(local_lm %in% 8:37))
  B  <- readland.tps(file.path(dir, out_dir, "symmetrized_both_axes.tps"), specID = "ID", warnmsg = FALSE)
  n  <- dim(B)[3]
  rt <- 8:37                                         # right-side outline landmarks

  # X = "true" shapes; the two digitizations = X + independent noise
  run <- function(name, X) {
    tmp <- file.path(tempdir(), name); unlink(tmp, recursive = TRUE); dir.create(tmp)
    file.copy(file.path(dir, c("LM_pairs_left_right.txt", "LM_pairs_top_bottom.txt")), tmp)
    writeland.tps(X + rnorm(length(X), 0, noise), file.path(tmp, "cw.tps"),        specID = TRUE)
    writeland.tps(X + rnorm(length(X), 0, noise), file.path(tmp, "ccw_as_cw.tps"), specID = TRUE)
    res <- object_symmetry(tmp)
    a <- res$anova; pc <- grep("^Pr", names(a))
    da <- a[[1]] == "DA (side)"; fr <- a[[1]] == "FA (ind:side)"
    ed <- as.matrix(read.table(file.path(tmp, "object_symmetry", "euclidean_distances.txt"))[, -1])
    ed_fa <- as.matrix(read.table(file.path(tmp, "object_symmetry", "euclidean_distances_FA.txt"))[, -1])
    dafa <- read.delim(file.path(tmp, "object_symmetry", "euclidean_distances_DA_FA.txt"))
    ax <- check_euclidean_axis(tmp)
    list(stats = c(F_DA = a[da, "F"], p_DA = a[da, pc], F_FA = a[fr, "F"], p_FA = a[fr, pc],
                   median_pd_symm = median(res$proc_dist_symm),
                   mean_ED = mean(ed), mean_ED_own = mean(ax$own),
                   mean_ED_FA = mean(ed_fa), mean_ED_own_FA = mean(ax$own_FA),
                   FA_to_ME = median(dafa$FA_to_ME)),
         top_cons = ax$top_cons, top_own = ax$top_own,
         top_cons_FA = ax$top_cons_FA, top_own_FA = ax$top_own_FA)
  }

  set.seed(1)
  # 1) symmetric valves, the two digitizations differ only by noise
  r1 <- run("synthetic_symmetric", B)

  # 2) fluctuating asymmetry: random shift of landmarks 8-37, different for every valve
  Bfa <- B; Bfa[rt, , ] <- Bfa[rt, , ] + rnorm(30 * 2 * n, 0, fa)
  r2 <- run("synthetic_fa", Bfa)

  # 3) directional asymmetry: the same shift of landmarks 8-37 in every valve
  shift <- matrix(rnorm(30 * 2, 0, fa), 30, 2)
  Bda <- B; for (i in 1:n) Bda[rt, , i] <- Bda[rt, , i] + shift
  r3 <- run("synthetic_da", Bda)

  # 4) localized asymmetry: only local_lm shifted, fixed length, random direction per valve
  Bloc <- B
  for (i in 1:n) {
    th <- runif(length(local_lm), 0, 2 * pi)
    Bloc[local_lm, , i] <- Bloc[local_lm, , i] + local_shift * cbind(cos(th), sin(th))
  }
  r4 <- run("synthetic_local", Bloc)

  out <- rbind(symmetric = r1$stats, with_FA = r2$stats, with_DA = r3$stats, local = r4$stats)
  cat("\n===== synthetic test =====\n"); print(signif(out, 3))
  ed_exp <- fa * sqrt(pi / 2)                        # mean of a Rayleigh distribution with sigma = fa

  cat("1) symmetric\n")
  ok(r1$stats["F_FA"] < 2, "FA not larger than digitization error (F about 1)")
  ok(abs(r1$stats["FA_to_ME"] - 1) < 0.25,
     sprintf("ED_FA at the level of the digitization error (FA/ME = %.2f, should be ~1)", r1$stats["FA_to_ME"]))
  cat("2) fluctuating asymmetry\n")
  ok(r2$stats["F_FA"] > 2 && r2$stats["p_FA"] < 0.05, "FA detected (F > 2, p < 0.05)")
  ok(r2$stats["median_pd_symm"] > r1$stats["median_pd_symm"], "proc_dist_symm larger with FA than without")
  ok(abs(r2$stats["mean_ED"] / ed_exp - 1) < 0.5,
     sprintf("mean ED %.4f close to the expected %.4f (fa * sqrt(pi/2))", r2$stats["mean_ED"], ed_exp))
  ok(r1$stats["mean_ED"] < r2$stats["mean_ED"] / 3, "ED of symmetric data clearly smaller than with FA")
  ok(r2$stats["mean_ED_FA"] > 0.8 * r2$stats["mean_ED"],
     "without DA, ED_FA keeps almost all of ED (removing the near-zero DA changes little)")
  ok(r2$stats["FA_to_ME"] > 2, sprintf("FA clearly above the digitization error (FA/ME = %.2f)", r2$stats["FA_to_ME"]))
  cat("3) directional asymmetry\n")
  ok(r3$stats["p_DA"] < 0.05, "DA detected (p < 0.05)")
  ok(r3$stats["F_FA"] < 2, "DA does not leak into FA (F about 1)")
  ok(r3$stats["mean_ED_FA"] < r3$stats["mean_ED"] / 3,
     sprintf("ED_FA removes the DA: total %.4f, FA only %.4f", r3$stats["mean_ED"], r3$stats["mean_ED_FA"]))
  ok(r3$stats["mean_ED_FA"] < 2 * r1$stats["mean_ED_FA"], "ED_FA with pure DA stays at the level of symmetric data")
  ok(r3$stats["mean_ED_own_FA"] < r3$stats["mean_ED_own"] / 3, "the same for the own-axis method")
  cat("4) localized asymmetry, shifted landmarks:", paste(local_lm, collapse = ", "), "\n")
  ok(setequal(r4$top_cons, local_lm), paste("top 3, consensus axis:", paste(r4$top_cons, collapse = ", ")))
  ok(setequal(r4$top_own,  local_lm), paste("top 3, own axis:",       paste(r4$top_own,  collapse = ", ")))
  ok(setequal(r4$top_cons_FA, local_lm), paste("top 3, FA only, consensus axis:", paste(r4$top_cons_FA, collapse = ", ")))
  ok(setequal(r4$top_own_FA,  local_lm), paste("top 3, FA only, own axis:",       paste(r4$top_own_FA,  collapse = ", ")))
  # 5) localized FA hidden under a strong DA elsewhere: total ED shows the DA, ED_FA the FA
  cat("5) localized FA + strong DA at other landmarks\n")
  da_lm <- setdiff(rt, unlist(lapply(local_lm, function(k) (k - 3):(k + 3))))[1:3]
  Bmix <- Bloc; for (i in 1:n) Bmix[da_lm, 2, i] <- Bmix[da_lm, 2, i] + 2 * local_shift
  r5 <- run("synthetic_local_plus_DA", Bmix)
  out <- rbind(out, local_plus_DA = r5$stats); print(signif(out["local_plus_DA", , drop = FALSE], 3))
  ok(setequal(r5$top_cons, da_lm), paste("top 3 of total ED = DA landmarks", paste(da_lm, collapse = ", "), ":",
                                         paste(r5$top_cons, collapse = ", ")))
  ok(setequal(r5$top_cons_FA, local_lm), paste("top 3 of ED_FA = FA landmarks", paste(local_lm, collapse = ", "), ":",
                                               paste(r5$top_cons_FA, collapse = ", ")))
  invisible(list(stats = out, top_local = list(cons = r4$top_cons, own = r4$top_own)))
}
