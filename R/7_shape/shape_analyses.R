# =====================================================================
#  shape_analyses() - additional shape analyses of the whole dataset (ALL, 240 valves):
#    1. allometry           procD.lm(shape ~ log(CS)), common vs separate slopes per sample,
#                           sample effect after size, sensitivity without Kyselecky hamr
#    2. shape PCA           gm.prcomp, PC1 x PC2 coloured by sample, TPS grids of PC1/PC2 extremes
#    3. disparity           morphol.disparity per sample (Procrustes variance), pairwise tests,
#                           raw shape and size-corrected (residuals of shape ~ log(CS))
#
#  Data and GPA settings are the same as in run v2 (3. Symmetry_R, 5. Object_symmetry_R):
#    input  = mean.tps of ALL (mean of the CW and CCW digitization of each valve, 68 points,
#             SCALE in um/px), sample = text of the ID before "__"
#    GPA    = gpagen(A) with defaults and NO sliding (semilandmarks are equidistant points
#             between the apices 7 and 38, as in the symmetry scripts)
#    tests  = RRPP, 999 permutations, seed 2026 (same seed as object_symmetry.R)
#
#  Output (subfolder <out_sub>/ next to this script by default):
#    log_shape_analyses.txt                  all results + R and package versions
#    allometry_tests.csv, allometry_slopes.csv, sample_pairwise_after_size.csv
#    pca_scores.csv, pca_variance.csv, pca_sample_means.csv, pca_extremes.csv, pca_landmark_shifts.csv
#    disparity_raw.csv, disparity_raw_pairwise.csv, disparity_sizecorr.csv, disparity_sizecorr_pairwise.csv
#    Fig_allometry.(png|svg), Fig_PCA.(png|svg), Fig_disparity.(png|svg)
#
#  Run (paste as a whole into the R console; adjust the base path):
#    base7 <- "D:/DP_FINAL/7. Shape_R"
#    source(file.path(base7, "shape_analyses.R"))
#    res <- shape_analyses(mean_file = "D:/DP_FINAL/3. Symmetry_R/ALL/mean.tps",
#                          out_dir   = file.path(base7, "ALL"))
#  Takes about 2-4 minutes (several models with 999 permutations).
# =====================================================================

# Sample folder -> label, letter (a)-(h) = order by mean conductivity of the locality (Results chapter),
# colours = analyzy/obrazky/farby_vzoriek.md. \u escapes keep the diacritics safe on Windows.
SAMPLES <- data.frame(
  folder = c("farskakyselka_h2o2_2021_10_28", "farskakyselka_hno3_2025_03_11",
             "cihanasl_h2o2_2021_07_14",      "cihana_h2o2_2024_07_04",
             "ciperka_h2o2_2025_04_28",       "agnes_hno3_2024_12_27",
             "kyseleckyhamr_hno3_2024_10_26", "radiovka_hno3_2024_12_27"),
  label  = c("Farsk\u00e1 kyselka 2021", "Farsk\u00e1 kyselka 2025", "\u010c\u00edhan\u00e1 2021", "\u010c\u00edhan\u00e1 2024",
             "\u010ciperka 2025", "Agnes 2024", "Kyseleck\u00fd hamr 2024", "Radiovka 2024"),
  letter = letters[1:8],
  colour = c("#E6781E", "#FABE78", "#825AB4", "#C3AAE1", "#32965A", "#96D2A0", "#3478BE", "#8CBEE6"),
  stringsAsFactors = FALSE)

# Outline of the 68-point scheme: apex 7 -> 8..37 -> apex 38 -> 39..68 -> back to 7.
# Internal landmarks 1-6 are drawn as points; 2-3 = proximal raphe ends (joined by a line).
OUTLINE_LINKS <- rbind(cbind(7:67, 8:68), c(68, 7), c(2, 3))

shape_analyses <- function(mean_file, out_dir, iter = 999, seed = 2026,
                           drop_for_sensitivity = "kyseleckyhamr_hno3_2024_10_26") {
  suppressPackageStartupMessages({ library(geomorph); library(RRPP) })
  stopifnot(file.exists(mean_file))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(seed)
  log_file <- file.path(out_dir, "log_shape_analyses.txt")
  sink(log_file, split = TRUE); on.exit(sink(), add = TRUE)
  say <- function(...) cat(..., "\n", sep = "")
  hdr <- function(x) say("\n==================== ", x, " ====================")

  hdr("Environment")
  say(R.version.string)
  for (p in c("geomorph", "RRPP", "Matrix", "ape")) say(sprintf("%-10s %s", p, as.character(packageVersion(p))))
  say("date: ", format(Sys.time(), "%Y-%m-%d %H:%M"), " | seed: ", seed, " | iter: ", iter)
  say("input: ", normalizePath(mean_file))

  # ---- data ------------------------------------------------------------
  A <- readland.tps(mean_file, specID = "ID", readcurves = FALSE, warnmsg = FALSE)
  if (dim(A)[1] != 68) stop("Expected 68 points, got ", dim(A)[1])
  ids <- dimnames(A)[[3]]
  folder <- sub("__.*$", "", ids)
  if (!all(folder %in% SAMPLES$folder)) stop("Unknown sample in IDs: ", paste(setdiff(folder, SAMPLES$folder), collapse = ", "))
  sample <- factor(folder, levels = SAMPLES$folder)        # factor order = (a)-(h)
  lab <- setNames(paste0("(", SAMPLES$letter, ") ", SAMPLES$label), SAMPLES$folder)
  col <- setNames(SAMPLES$colour, SAMPLES$folder)
  say(dim(A)[3], " valves, ", dim(A)[1], " points; per sample: ",
      paste(table(sample), collapse = " / "))

  # ---- GPA (same as run v2: defaults, no sliding) ----------------------
  g <- gpagen(A, print.progress = FALSE)
  gdf <- geomorph.data.frame(coords = g$coords, CS = g$Csize, logCS = log(g$Csize), sample = sample)
  say("centroid size (um): median ", round(median(g$Csize), 1), ", range ",
      round(min(g$Csize), 1), "-", round(max(g$Csize), 1))

  pair_lab <- function(x) sapply(strsplit(x, ":"), function(p) paste(lab[p], collapse = " vs "))   # "f1:f2" -> "(a) .. vs (b) .."

  fmt_aov <- function(fit, model) {
    a <- fit$aov.table; a <- a[!rownames(a) %in% c("Residuals", "Total"), , drop = FALSE]
    data.frame(model = model, term = rownames(a), Df = a$Df, SS = signif(a$SS, 5), Rsq = round(a$Rsq, 4),
               F = round(a$F, 2), Z = round(a$Z, 2), p = a[["Pr(>F)"]], row.names = NULL)
  }

  # =====================================================================
  # 1. ALLOMETRY
  # =====================================================================
  hdr("1. Allometry")
  fit_pool   <- procD.lm(coords ~ logCS, data = gdf, iter = iter, seed = seed, print.progress = FALSE)
  fit_common <- procD.lm(coords ~ logCS + sample, data = gdf, iter = iter, seed = seed, print.progress = FALSE)
  fit_unique <- procD.lm(coords ~ logCS * sample, data = gdf, iter = iter, seed = seed, print.progress = FALSE)
  fit_sample <- procD.lm(coords ~ sample, data = gdf, iter = iter, seed = seed, print.progress = FALSE)
  say("\n-- pooled: shape ~ log(CS)"); print(summary(fit_pool))
  say("\n-- shape ~ log(CS) * sample (type I SS: size first, then sample, then slopes)"); print(summary(fit_unique))
  say("\n-- shape ~ sample (without size)"); print(summary(fit_sample))
  slopes_test <- anova(fit_common, fit_unique, print.progress = FALSE)   # homogeneity of allometric slopes
  say("\n-- common vs separate slopes (model comparison)"); print(slopes_test)

  # sensitivity: pooled allometry without the sample with the smallest valves
  keep <- folder != drop_for_sensitivity
  gdf_s <- geomorph.data.frame(coords = g$coords[, , keep], logCS = log(g$Csize[keep]), sample = droplevels(sample[keep]))
  fit_pool_s <- procD.lm(coords ~ logCS, data = gdf_s, iter = iter, seed = seed, print.progress = FALSE)
  fit_unique_s <- procD.lm(coords ~ logCS * sample, data = gdf_s, iter = iter, seed = seed, print.progress = FALSE)
  say("\n-- sensitivity without ", drop_for_sensitivity, " (n = ", sum(keep), ")")
  print(summary(fit_pool_s)); print(summary(fit_unique_s))

  allo <- rbind(fmt_aov(fit_pool, "shape ~ logCS"),
                fmt_aov(fit_sample, "shape ~ sample"),
                fmt_aov(fit_unique, "shape ~ logCS * sample"),
                fmt_aov(fit_pool_s, paste0("shape ~ logCS, without ", drop_for_sensitivity)),
                fmt_aov(fit_unique_s, paste0("shape ~ logCS * sample, without ", drop_for_sensitivity)))
  write.csv(allo, file.path(out_dir, "allometry_tests.csv"), row.names = FALSE)

  # per-sample allometry (within-sample regression of shape on log CS, 30 valves each)
  within <- do.call(rbind, lapply(levels(sample), function(s) {
    i <- sample == s
    d_i <- geomorph.data.frame(coords = g$coords[, , i], logCS = log(g$Csize[i]))
    f <- procD.lm(coords ~ logCS, data = d_i, iter = iter, seed = seed, print.progress = FALSE)
    a <- f$aov.table
    data.frame(sample = lab[s], n = sum(i), Rsq = round(a$Rsq[1], 4), F = round(a$F[1], 2),
               Z = round(a$Z[1], 2), p = a[["Pr(>F)"]][1], CS_min = round(min(g$Csize[i]), 1),
               CS_max = round(max(g$Csize[i]), 1), row.names = NULL)
  }))
  within$p_holm <- p.adjust(within$p, "holm")
  write.csv(within, file.path(out_dir, "allometry_within_samples.csv"), row.names = FALSE)
  say("\n-- allometry within each sample (Holm-adjusted p for 8 tests)"); print(within)

  # pairwise slope tests (vector lengths and angles) and sample differences after size
  pw_slopes <- pairwise(fit_unique, fit.null = fit_common, groups = gdf$sample, covariate = gdf$logCS, print.progress = FALSE)
  sl_len <- summary(pw_slopes, test.type = "dist", confidence = 0.95, stat.table = TRUE)$summary.table
  sl_ang <- summary(pw_slopes, test.type = "VC", angle.type = "deg", confidence = 0.95, stat.table = TRUE)$summary.table
  write.csv(cbind(comparison = pair_lab(rownames(sl_len)), sl_len), file.path(out_dir, "allometry_slopes_pairwise_length.csv"), row.names = FALSE)
  sl_ang <- cbind(comparison = pair_lab(rownames(sl_ang)), sl_ang, p_holm = p.adjust(sl_ang[["Pr > angle"]], "holm")); rownames(sl_ang) <- NULL
  write.csv(sl_ang, file.path(out_dir, "allometry_slopes_pairwise_angle.csv"), row.names = FALSE)
  say("\n-- pairwise angles between allometric slopes (deg), Holm over 28 pairs")
  print(sl_ang[, c("comparison", "angle", "Z", "Pr > angle", "p_holm")])

  pw_means <- pairwise(fit_common, fit.null = procD.lm(coords ~ logCS, data = gdf, iter = iter, seed = seed, print.progress = FALSE),
                       groups = gdf$sample, print.progress = FALSE)
  mt <- summary(pw_means, test.type = "dist", confidence = 0.95, stat.table = TRUE)$summary.table
  mt <- cbind(comparison = pair_lab(rownames(mt)), mt, p_holm = p.adjust(mt[["Pr > d"]], "holm")); rownames(mt) <- NULL
  write.csv(mt, file.path(out_dir, "sample_pairwise_after_size.csv"), row.names = FALSE)
  say("\n-- pairwise differences of mean shape after size (common slope), Holm over 28 pairs")
  print(mt[, c("comparison", "d", "Z", "Pr > d", "p_holm")])

  # figure: regression score vs log CS (Drake & Klingenberg 2008), and predicted shapes at min / max CS
  pdf(NULL)   # plotAllometry always draws; send it to a null device so no window opens
  rs <- plotAllometry(fit_pool, size = gdf$CS, logsz = TRUE, method = "RegScore", plot = FALSE)$RegScore
  dev.off()
  pred <- shape.predictor(g$coords, x = log(g$Csize), Intercept = TRUE,
                          small = min(log(g$Csize)), large = max(log(g$Csize)))
  ref <- mshape(g$coords)
  draw_allometry <- function() {
    layout(matrix(c(1, 1, 2, 1, 1, 3), 2, byrow = TRUE), widths = c(1, 1, 0.9))
    par(mar = c(4.2, 4.2, 1, 1), cex = 0.9)
    plot(log(gdf$CS), rs, pch = 21, bg = col[as.character(sample)], col = "grey20", lwd = 0.4, cex = 1.1,
         xlab = "log centroid size", ylab = "Shape (regression score)")
    abline(lm(rs ~ log(gdf$CS)), lty = 2)
    a <- fit_pool$aov.table
    legend("topleft", bty = "n", cex = 0.8,
           legend = sprintf("R\u00b2 = %.3f, F = %.1f, p = %.3f", a$Rsq[1], a$F[1], a[["Pr(>F)"]][1]))
    legend("bottomright", legend = lab, pt.bg = SAMPLES$colour, pch = 21, bty = "n", cex = 0.72)
    par(mar = c(0.5, 0.5, 1.5, 0.5))
    plotRefToTarget(ref, pred$small, method = "TPS", links = OUTLINE_LINKS, gridPars = gridPar(pt.size = 0.4, link.col = "black", tar.pt.size = 0.4))
    title("smallest valve (predicted)", cex.main = 0.85, font.main = 1)
    plotRefToTarget(ref, pred$large, method = "TPS", links = OUTLINE_LINKS, gridPars = gridPar(pt.size = 0.4, link.col = "black", tar.pt.size = 0.4))
    title("largest valve (predicted)", cex.main = 0.85, font.main = 1)
  }
  save_fig(draw_allometry, file.path(out_dir, "Fig_allometry"), width = 9, height = 5)

  # figure per sample: regression score (pooled fit, same axes in every panel) with the within-sample line,
  # and the within-sample predicted shapes at the smallest and largest valve of that sample (TPS grids, mag = 1)
  pred_s <- lapply(levels(sample), function(s) {
    i <- sample == s; x <- log(g$Csize[i])
    shape.predictor(g$coords[, , i], x = x, Intercept = TRUE, small = min(x), large = max(x))
  })
  names(pred_s) <- levels(sample)
  draw_allometry_by_sample <- function() {
    m <- matrix(0, 6, 4)
    for (j in 1:8) { r <- if (j <= 4) 0 else 3; c <- (j - 1) %% 4 + 1; m[r + 1:3, c] <- (j - 1) * 3 + 1:3 }
    layout(m, heights = rep(c(1, 0.42, 0.42), 2))
    xl <- range(log(gdf$CS)); yl <- range(rs)
    for (j in seq_along(levels(sample))) {
      s <- levels(sample)[j]; i <- sample == s; x <- log(gdf$CS)
      par(mar = c(3.2, 3.4, 1.8, 0.6), mgp = c(2, 0.6, 0), cex = 0.75)
      plot(x, rs, xlim = xl, ylim = yl, pch = 16, col = "grey88", cex = 0.7,
           xlab = "log centroid size", ylab = "Shape (regression score)")
      points(x[i], rs[i], pch = 21, bg = col[s], col = "grey20", lwd = 0.4, cex = 1.1)
      cf <- coef(lm(rs[i] ~ x[i])); xs <- range(x[i]); lines(xs, cf[1] + cf[2] * xs, lwd = 1.4)
      title(lab[s], font.main = 1, cex.main = 1)
      legend("topleft", bty = "n", cex = 0.85,
             legend = sprintf("R\u00b2 = %.2f, p(Holm) = %.3f", within$Rsq[j], within$p_holm[j]))
      for (e in c("small", "large")) {
        par(mar = c(0.2, 0.4, 1, 0.4))
        plotRefToTarget(ref, pred_s[[s]][[e]], method = "TPS", mag = 1, links = OUTLINE_LINKS,
                        gridPars = gridPar(pt.size = 0.3, link.col = "black", tar.pt.size = 0.3))
        title(if (e == "small") "smallest valve" else "largest valve", cex.main = 0.75, font.main = 1, line = 0.1)
      }
    }
  }
  save_fig(draw_allometry_by_sample, file.path(out_dir, "Fig_allometry_by_sample"), width = 12, height = 9.5)

  # =====================================================================
  # 2. SHAPE PCA
  # =====================================================================
  hdr("2. Shape PCA")
  pca <- gm.prcomp(g$coords)
  ve <- pca$sdev^2 / sum(pca$sdev^2)
  pv <- data.frame(PC = seq_along(ve), variance = signif(pca$sdev^2, 5), percent = round(100 * ve, 2),
                   cumulative = round(100 * cumsum(ve), 2))
  write.csv(pv[1:min(20, nrow(pv)), ], file.path(out_dir, "pca_variance.csv"), row.names = FALSE)
  print(head(pv, 10))
  sc <- pca$x[, 1:min(10, ncol(pca$x))]
  write.csv(data.frame(ID = ids, sample = folder, CS = round(g$Csize, 3), sc), file.path(out_dir, "pca_scores.csv"), row.names = FALSE)
  pm <- aggregate(as.data.frame(sc[, 1:4]), list(sample = lab[folder]), mean)
  write.csv(pm, file.path(out_dir, "pca_sample_means.csv"), row.names = FALSE)
  # how much of PC1 / PC2 is size: correlation of the scores with log CS
  r_size <- sapply(1:4, function(k) cor(sc[, k], log(g$Csize)))
  say("correlation of PC1-PC4 scores with log CS: ", paste(round(r_size, 3), collapse = ", "))

  # Description of the PC extremes (helps to interpret the deformation grids):
  #  length/width = distance of the apices 7-38 / extent across the apical axis (after GPA the apical axis is along x)
  #  landmark shifts = displacement of every point from the min to the max shape of the PC, split into the
  #  component along the apical axis (dx) and across it (dy); internal landmarks 1-6, apices 7 and 38, outline 8-37, 39-68
  len_wid <- function(M) sqrt(sum((M[7, ] - M[38, ])^2)) / diff(range(M[, 2]))
  ext <- do.call(rbind, lapply(1:4, function(k) data.frame(
    PC = k, percent = round(100 * ve[k], 2), r_logCS = round(r_size[k], 3),
    LW_min = round(len_wid(pca$shapes[[k]]$min), 2), LW_consensus = round(len_wid(ref), 2),
    LW_max = round(len_wid(pca$shapes[[k]]$max), 2))))
  write.csv(ext, file.path(out_dir, "pca_extremes.csv"), row.names = FALSE)
  say("\n-- length/width ratio of the PC extremes (consensus ", round(len_wid(ref), 2), ")"); print(ext)
  shifts <- do.call(rbind, lapply(1:4, function(k) {
    d <- pca$shapes[[k]]$max - pca$shapes[[k]]$min
    data.frame(PC = k, landmark = 1:nrow(d),
               type = ifelse(1:nrow(d) <= 6, "internal", ifelse(1:nrow(d) %in% c(7, 38), "apex", "outline")),
               dx_along_axis = signif(d[, 1], 4), dy_across_axis = signif(d[, 2], 4),
               shift = signif(sqrt(rowSums(d^2)), 4))
  }))
  write.csv(shifts, file.path(out_dir, "pca_landmark_shifts.csv"), row.names = FALSE)
  for (k in 1:4) {
    sk <- shifts[shifts$PC == k, ]; top <- sk[order(sk$shift, decreasing = TRUE)[1:8], ]
    share_int <- sum(sk$shift[sk$type == "internal"]^2) / sum(sk$shift^2)
    say(sprintf("PC%d: largest shifts (min -> max) at landmarks %s; internal landmarks 1-6 carry %.0f %% of the squared shift",
                k, paste(top$landmark, collapse = ", "), 100 * share_int))
  }

  draw_pca <- function() {
    layout(matrix(c(1, 1, 2, 3, 1, 1, 4, 5), 2, byrow = TRUE), widths = c(1, 1, 0.75, 0.75))
    par(mar = c(4.2, 4.2, 1, 1), cex = 0.9)
    plot(sc[, 1], sc[, 2], pch = 21, bg = col[folder], col = "grey20", lwd = 0.4, cex = 1.1, asp = 1,
         xlab = sprintf("PC1 (%.1f %%)", 100 * ve[1]), ylab = sprintf("PC2 (%.1f %%)", 100 * ve[2]))
    abline(h = 0, v = 0, col = "grey80", lty = 3)
    for (s in levels(sample)) {                              # convex hull of each sample
      i <- which(folder == s); h <- chull(sc[i, 1], sc[i, 2])
      polygon(sc[i[h], 1], sc[i[h], 2], border = col[s], lwd = 1.2)
    }
    legend("topleft", legend = lab, pt.bg = SAMPLES$colour, pch = 21, bty = "n", cex = 0.72)
    par(mar = c(0.5, 0.5, 1.5, 0.5))
    gp <- gridPar(pt.size = 0.4, link.col = "black", tar.pt.size = 0.4)
    for (k in 1:2) for (e in c("min", "max")) {
      plotRefToTarget(ref, pca$shapes[[k]][[e]], method = "TPS", links = OUTLINE_LINKS, gridPars = gp)   # consensus -> extreme
      title(sprintf("PC%d %s", k, e), cex.main = 0.85, font.main = 1)
    }
  }
  save_fig(draw_pca, file.path(out_dir, "Fig_PCA"), width = 10, height = 5.5)

  # =====================================================================
  # 3. MORPHOLOGICAL DISPARITY
  # =====================================================================
  hdr("3. Morphological disparity")
  run_disp <- function(form, name) {
    d <- morphol.disparity(form, groups = ~ sample, data = gdf, iter = iter, seed = seed, print.progress = FALSE)
    pv <- d$Procrustes.var[levels(sample)]
    tab <- data.frame(sample = lab[names(pv)], n = as.vector(table(sample)[names(pv)]),
                      Procrustes_var = signif(pv, 5), row.names = NULL)
    pm <- d$PV.dist; pp <- d$PV.dist.Pval
    pr <- which(upper.tri(pm), arr.ind = TRUE)
    pw <- data.frame(sample_1 = lab[rownames(pm)[pr[, 1]]], sample_2 = lab[colnames(pm)[pr[, 2]]],
                     abs_diff = signif(pm[pr], 5), p = pp[pr])
    pw$p_holm <- p.adjust(pw$p, "holm")
    write.csv(tab, file.path(out_dir, paste0("disparity_", name, ".csv")), row.names = FALSE)
    write.csv(pw, file.path(out_dir, paste0("disparity_", name, "_pairwise.csv")), row.names = FALSE)
    say("\n-- ", name, ": ", deparse(form)); print(tab)
    say("pairs with p < 0.05: ", sum(pw$p < 0.05), " of ", nrow(pw), " (after Holm: ", sum(pw$p_holm < 0.05), ")")
    print(pw[pw$p < 0.05, ])
    tab
  }
  disp_raw  <- run_disp(coords ~ 1, "raw")
  disp_size <- run_disp(coords ~ logCS, "sizecorr")   # residuals after the pooled allometry

  draw_disp <- function() {
    par(mfrow = c(1, 2), mar = c(7.5, 4.5, 2, 1), cex = 0.9)
    for (t in list(list(disp_raw, "Raw shape"), list(disp_size, "Size-corrected (residuals of shape ~ log CS)"))) {
      v <- t[[1]]$Procrustes_var * 1e3
      b <- barplot(v, col = SAMPLES$colour, border = "grey20", ylim = c(0, max(c(disp_raw$Procrustes_var, disp_size$Procrustes_var)) * 1.15e3),
                   ylab = expression("Procrustes variance (" %*% 10^-3 * ")"), names.arg = rep("", length(v)))
      text(b, par("usr")[3] - 0.02 * diff(par("usr")[3:4]), t[[1]]$sample, srt = 45, adj = 1, xpd = TRUE, cex = 0.8)
      title(t[[2]], cex.main = 0.85, font.main = 1)
    }
  }
  save_fig(draw_disp, file.path(out_dir, "Fig_disparity"), width = 9, height = 4.5)

  hdr("sessionInfo")
  print(sessionInfo())
  say("\nDone. Outputs in ", normalizePath(out_dir))
  invisible(list(gpa = g, fit_pool = fit_pool, fit_unique = fit_unique, slopes_test = slopes_test,
                 within = within, pca = pca, disparity = list(raw = disp_raw, sizecorr = disp_size)))
}

# Save one figure as PNG (300 dpi) and SVG (editable in Inkscape); SVG is skipped if the device is missing.
save_fig <- function(draw, stem, width, height) {
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300); draw(); dev.off()
  ok <- tryCatch({ svg(paste0(stem, ".svg"), width = width, height = height); draw(); dev.off(); TRUE },
                 error = function(e) { if (dev.cur() > 1) dev.off(); FALSE })
  cat("saved ", basename(stem), if (ok) " (.png, .svg)" else " (.png only, no svg device)", "\n", sep = "")
}
