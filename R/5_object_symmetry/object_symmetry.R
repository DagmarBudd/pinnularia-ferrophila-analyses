library(geomorph) ; library(MASS) ; library(shapes)

# =====================================================================
#  object_symmetry() - object symmetry analysis of one folder (one sample or ALL).
#  Based on the script by V. Belza.
#
#  Input files in the folder:
#    cw.tps, ccw_as_cw.tps     two digitizations of every valve (CCW in the CW point order)
#    LM_pairs_left_right.txt   landmark pairs for the left <-> right mirror (apical axis)
#    LM_pairs_top_bottom.txt   landmark pairs for the top <-> bottom mirror (transapical axis)
#
#  Mirror axes:
#    left <-> right (mirror line = apical axis): Procrustes ANOVA (individual, DA, FA,
#      digitization error), FA component and Euclidean distances.
#      DA = right side (side of the deflected raphe) vs left side; interpretable because
#      all valves are digitized in the same orientation (deflected raphe on the right).
#    top <-> bottom (mirror line = transapical axis): only to build the fully symmetric shape.
#    proc_dist_symm = Procrustes distance of a valve from its shape symmetrized along both
#      axes, i.e. the total deviation from biradial symmetry.
#
#  Outputs (subfolder object_symmetry/):
#    centroid_size.txt, anova_object_symmetry.txt, fluctuating_asymmetry.tps,
#    euclidean_distances.txt, euclidean_distances_mean.txt   (total asymmetry = DA + FA),
#    euclidean_distances_FA.txt, euclidean_distances_FA_mean.txt  (FA only, DA removed),
#    euclidean_distances_DA_FA.txt  (per landmark: DA vector and size, mean total, mean FA,
#                                    digitization error floor ME, FA/ME, means in um),
#    proc_dist_all.txt,
#    proc_dist_symm.txt, pca_scores.txt,
#    mean_shapes.tps (aligned mean shape of each valve),
#    symmetrized_apical.tps (symmetric along the apical axis),
#    symmetrized_both_axes.tps (symmetric along both axes = reference shape for proc_dist_symm)
# =====================================================================

object_symmetry <- function(dir, out_dir = "object_symmetry") {
old_wd <- setwd(dir); on.exit(setwd(old_wd))   # work in the input folder, return afterwards
dir.create(out_dir, showWarnings = FALSE)
cat("\n=====", basename(dir), "=====\n")

# Load both digitizations
rep_1 <- readland.tps(file = "cw.tps", specID = "ID")          # digitization 1 (CW)
rep_2 <- readland.tps(file = "ccw_as_cw.tps", specID = "ID")   # digitization 2 (CCW in the CW order)
stopifnot(identical(dimnames(rep_1)[[3]], dimnames(rep_2)[[3]]))  # same valves in the same order
ids <- dimnames(rep_1)[[3]]                                    # valve IDs

cm  <- two.d.array(rep_1)
cm2 <- two.d.array(rep_2)
rownames(cm) <- paste0(ids, "__CW"); rownames(cm2) <- paste0(ids, "__CCW")

n_landmarks <- ncol(cm) / 2 ; n_specimens <- nrow(cm)
if (n_landmarks != 68) stop("Expected 68 landmarks, got ", n_landmarks)   # Euclidean distances below assume the 68-point scheme


# GPA of both digitizations together
coords_all <- rbind(cm, cm2)
h <- arrayspecs(coords_all, n_landmarks, 2)

r <- gpagen(h)
write.table(r$Csize, file = file.path(out_dir, "centroid_size.txt"))   # centroid size of every configuration


# Mean shape of each valve from both digitizations
rr <- two.d.array(r$coords)
mean_shape <- (rr[1:(nrow(rr) / 2), ] + rr[(1:(nrow(rr) / 2)) + n_specimens, ]) / 2

# Factors: valve ID and digitization (a = CW, b = CCW)
individual <- c(ids, ids)
digitization <- rep(c("a", "b"), each = n_specimens)

lm_pairs_lr <- read.table(file = "LM_pairs_left_right.txt"); lm_pairs_lr <- as.matrix(lm_pairs_lr)


# Procrustes ANOVA: individual, DA, FA and digitization error (left <-> right)
sym_mod <- bilat.symmetry(r$coords, ind = individual, replicate = digitization, object.sym = T, land.pairs = lm_pairs_lr, data = NULL, seed = 2026, RRPP = T)   # fixed seed = reproducible p-values
sym_mod
anova_df <- as.data.frame(c(sym_mod$shape.anova))
anova_table <- cbind(Source = c("Individual (ind)", "DA (side)", "FA (ind:side)", "Error (ind:side:replicate)", "Total"), anova_df)
write.table(anova_table, file = file.path(out_dir, "anova_object_symmetry.txt"), row.names = F, sep = "\t", quote = F)

writeland.tps(sym_mod$FA.component, file.path(out_dir, "fluctuating_asymmetry.tps"), specID = F)   # FA component, for visualization


# Euclidean distances: how far each landmark lies from the mirrored position of its
# counterpart on the other side; the larger the value, the larger the asymmetry there.
# Computed for the 30 outline landmarks of the right side (8-37); the left side gives the same values.

eucl_dist <- matrix(0, n_specimens, 30)   # column 1 = landmark 8, ..., column 30 = landmark 37
x = 15   # X coordinate of landmark 8 (first outline landmark)

while (x < 75) {   # landmarks 8-37; partner of landmark k is 76-k
  eucl_dist[, (x - 13) / 2] <- sqrt((mean_shape[, x] - mean_shape[, 150 - x])^2 + (mean_shape[, x + 1] + mean_shape[, 151 - x])^2)
  x <- x + 2
}

write.table(cbind(ids, eucl_dist), file = file.path(out_dir, "euclidean_distances.txt"), append = FALSE, quote = FALSE, row.names = FALSE, col.names = FALSE)
eucl_dist_mean <- colMeans(eucl_dist)   # mean Euclidean distance per landmark
write(eucl_dist_mean, file = file.path(out_dir, "euclidean_distances_mean.txt"), ncolumns = 1)


# Euclidean distances without DA (FA only).
# The distances above contain DA + FA: DA = asymmetry shared by all valves, FA = the
# valve's own deviation from it. The asymmetry of landmark k is taken as a vector
#   a_k = (x_k - x_partner, y_k + y_partner)      (its length = eucl_dist above)
# DA_k = mean of a_k over all valves, FA of the valve = a_k - DA_k, ED_FA = its length.
# Vectors, not distances, are averaged: distances are always positive and cannot be
# subtracted. Per landmark: mean(ED^2) = |DA|^2 + mean(ED_FA^2) (exactly).
right   <- 8:37; partner <- 76 - right
asym_x  <- mean_shape[, 2 * right - 1, drop = FALSE] - mean_shape[, 2 * partner - 1, drop = FALSE]
asym_y  <- mean_shape[, 2 * right,     drop = FALSE] + mean_shape[, 2 * partner,     drop = FALSE]
stopifnot(isTRUE(all.equal(unname(sqrt(asym_x^2 + asym_y^2)), unname(eucl_dist))))   # same as eucl_dist
da_x <- colMeans(asym_x); da_y <- colMeans(asym_y)
eucl_dist_fa <- sqrt(sweep(asym_x, 2, da_x)^2 + sweep(asym_y, 2, da_y)^2)
eucl_dist_fa_mean <- colMeans(eucl_dist_fa)

# Digitization error (ME) at the same scale: the asymmetry vector of each replicate,
# half of their difference = error part of the mean shape's asymmetry vector
# (same variance as the error in mean_shape). ED_ME is the noise floor of ED_FA:
# FA_to_ME close to 1 = no FA beyond digitization error at that landmark.
# Only the CW vs CCW error; errors of the outline extraction itself are not included.
rep1 <- rr[1:n_specimens, ]; rep2 <- rr[n_specimens + (1:n_specimens), ]
me_x <- ((rep1[, 2 * right - 1] - rep1[, 2 * partner - 1]) - (rep2[, 2 * right - 1] - rep2[, 2 * partner - 1])) / 2
me_y <- ((rep1[, 2 * right] + rep1[, 2 * partner]) - (rep2[, 2 * right] + rep2[, 2 * partner])) / 2
eucl_dist_me <- sqrt(me_x^2 + me_y^2)
# micrometres: Procrustes coordinates have unit centroid size, so ED x CS = ED in the units
# of the .tps (um when SCALE = um/px); ED x 100 = % of centroid size
cs_valve <- (r$Csize[1:n_specimens] + r$Csize[n_specimens + (1:n_specimens)]) / 2

write.table(cbind(ids, eucl_dist_fa), file = file.path(out_dir, "euclidean_distances_FA.txt"), append = FALSE, quote = FALSE, row.names = FALSE, col.names = FALSE)
write(eucl_dist_fa_mean, file = file.path(out_dir, "euclidean_distances_FA_mean.txt"), ncolumns = 1)
eucl_da_fa <- data.frame(landmark = right, partner = partner,
                         DA_x = signif(da_x, 6), DA_y = signif(da_y, 6),
                         DA = signif(sqrt(da_x^2 + da_y^2), 6),      # size of the shared asymmetry
                         mean_ED_total = signif(eucl_dist_mean, 6),  # DA + FA (= euclidean_distances_mean.txt)
                         mean_ED_FA = signif(eucl_dist_fa_mean, 6),  # FA only (= euclidean_distances_FA_mean.txt)
                         mean_ED_ME = signif(colMeans(eucl_dist_me), 6),           # digitization error floor
                         FA_to_ME = round(eucl_dist_fa_mean / colMeans(eucl_dist_me), 3),
                         mean_ED_total_um = signif(colMeans(eucl_dist * cs_valve), 6),
                         mean_ED_FA_um = signif(colMeans(eucl_dist_fa * cs_valve), 6),
                         mean_ED_ME_um = signif(colMeans(eucl_dist_me * cs_valve), 6))
write.table(eucl_da_fa, file = file.path(out_dir, "euclidean_distances_DA_FA.txt"), quote = FALSE, row.names = FALSE, sep = "\t")
cat(sprintf("Euclidean distances, mean over landmarks: total %.5f, FA only %.5f, DA %.5f\n",
            mean(eucl_dist), mean(eucl_dist_fa), mean(sqrt(da_x^2 + da_y^2))))
cat("  top-3 landmarks: total", paste(right[order(eucl_dist_mean, decreasing = TRUE)[1:3]], collapse = ", "),
    "| FA only", paste(right[order(eucl_dist_fa_mean, decreasing = TRUE)[1:3]], collapse = ", "),
    "| DA", paste(right[order(da_x^2 + da_y^2, decreasing = TRUE)[1:3]], collapse = ", "), "\n")
cat(sprintf("  FA / digitization error per landmark: median %.2f, range %.2f-%.2f (about 1 = no FA beyond error)\n",
            median(eucl_da_fa$FA_to_ME), min(eucl_da_fa$FA_to_ME), max(eucl_da_fa$FA_to_ME)))


# Procrustes distances between all pairs of valves
proc_array <- arrayspecs(mean_shape, n_landmarks, 2)
dimnames(proc_array)[[3]] <- ids
writeland.tps(proc_array, file.path(out_dir, "mean_shapes.tps"), specID = TRUE)   # aligned mean shape of each valve
proc_dist_all <- matrix(0, n_specimens, n_specimens)
i <- 1

while (i < n_specimens + 1) {
  j <- 1
  while (j < n_specimens + 1) {
    d <- procdist(proc_array[, , i], proc_array[, , j])
    proc_dist_all[i, j] <- d
    j <- j + 1
  }
  i <- i + 1
}

write.table(proc_dist_all, file = file.path(out_dir, "proc_dist_all.txt"), append = F, quote = F, row.names = ids, col.names = F)


# Procrustes distance of each valve from its perfectly symmetric "ideal"
sym_1 <- sym_mod$symm.shape                        # symmetric along the apical axis
stopifnot(identical(dimnames(sym_1)[[3]], ids))    # order of valves is kept

lm_pairs_tb <- read.table(file = "LM_pairs_top_bottom.txt"); lm_pairs_tb <- as.matrix(lm_pairs_tb)
stopifnot(any(lm_pairs_tb[, 1] == 7 & lm_pairs_tb[, 2] == 38))   # the apex pair 7-38 must be present
sym_mod_2 <- bilat.symmetry(sym_1, ind = individual[1:n_specimens], object.sym = T, land.pairs = lm_pairs_tb, data = NULL, seed = 2026, RRPP = T)

sym_2x <- sym_mod_2$symm.shape   # every valve symmetric along both axes

# Symmetrized shapes, for visualization and checks (tpsDig, tpsRelw, MorphoJ)
writeland.tps(sym_1,  file.path(out_dir, "symmetrized_apical.tps"),    specID = TRUE)
writeland.tps(sym_2x, file.path(out_dir, "symmetrized_both_axes.tps"), specID = TRUE)

proc_dist_symm <- matrix(0, n_specimens, 1)
k <- 1

while (k < n_specimens + 1) {
  f <- procdist(proc_array[, , k], sym_2x[, , k])
  proc_dist_symm[k, ] <- f
  k <- k + 1
}

write.table(proc_dist_symm, file = file.path(out_dir, "proc_dist_symm.txt"), append = F, quote = F, row.names = ids, col.names = F)


# PCA of the mean shapes
mean_array <- arrayspecs(mean_shape, n_landmarks, 2)
pca_gpa <- procGPA(mean_array)
pca_scores <- pca_gpa$scores   # PCA scores of the valves

write.table(pca_scores, file = file.path(out_dir, "pca_scores.txt"), quote = F, row.names = ids, col.names = F)

print(anova_table)
cat("PD from the symmetric shape, median:", median(proc_dist_symm), "\n")
invisible(list(anova = anova_table, proc_dist_symm = setNames(proc_dist_symm[, 1], ids),
               eucl = list(total = eucl_dist, FA = eucl_dist_fa, ME = eucl_dist_me, DA_FA = eucl_da_fa)))
}

# Run:
# source("D:/DP_FINAL/5. Object_symmetry_R/object_symmetry.R")
# object_symmetry("D:/DP_FINAL/5. Object_symmetry_R/agnes_hno3_2024_12_27")   # one folder
#
# all folders (8 samples + ALL; every subfolder that contains cw.tps):
# base <- "D:/DP_FINAL/5. Object_symmetry_R"
# for (d in list.dirs(base, recursive = FALSE))
#   if (file.exists(file.path(d, "cw.tps"))) object_symmetry(d)
