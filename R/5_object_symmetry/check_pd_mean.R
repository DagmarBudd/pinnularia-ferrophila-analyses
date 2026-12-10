# =====================================================================
# check_pd_mean.R
# Does the averaged CW/CCW file (mean.tps) give the same PD as object_symmetry.R,
# which loads cw.tps and ccw_as_cw.tps separately as two digitizations?
#
# Reference: <dir>/object_symmetry/proc_dist_symm.txt (run object_symmetry() first).
# Test:      mean configuration of each valve = (cw + ccw_as_cw) / 2 (= mean.tps of the
#            export; optionally read mean.tps directly), GPA, symmetrization along the
#            apical axis and then the transapical axis with bilat.symmetry (same pair files,
#            iter = 9: symmetric shapes do not depend on permutations), PD = procdist(valve, its symmetric shape), as in object_symmetry.R.
# Also: the same from cw.tps alone and ccw_as_cw.tps alone (shows that the test can detect
#            a difference: one digitization differs by the digitization error).
#
# Output: <dir>/object_symmetry/pd_mean_check.csv (PD per valve) and a summary in the console.
# =====================================================================

check_pd_mean <- function(dir, mean_tps = NULL) {
  suppressPackageStartupMessages({ library(geomorph); library(shapes) })
  old_wd <- setwd(dir); on.exit(setwd(old_wd))

  ref_file <- file.path("object_symmetry", "proc_dist_symm.txt")
  if (!file.exists(ref_file)) stop("Run object_symmetry() first: ", ref_file, " not found")
  ref <- read.table(ref_file, row.names = 1)
  pd_ref <- setNames(ref[, 1], rownames(ref))

  rep_1 <- readland.tps("cw.tps", specID = "ID", warnmsg = FALSE)
  rep_2 <- readland.tps("ccw_as_cw.tps", specID = "ID", warnmsg = FALSE)
  stopifnot(identical(dimnames(rep_1)[[3]], dimnames(rep_2)[[3]]))
  ids <- dimnames(rep_1)[[3]]

  if (is.null(mean_tps)) {
    M <- (rep_1 + rep_2) / 2
  } else {                                      # mean.tps of the export (step 3 folder)
    M <- readland.tps(mean_tps, specID = "ID", warnmsg = FALSE)
    stopifnot(identical(dimnames(M)[[3]], ids))
    cat("max |mean.tps - (cw + ccw_as_cw)/2| =", signif(max(abs(M - (rep_1 + rep_2) / 2)), 3), "\n")
  }
  dimnames(M)[[3]] <- ids

  lr <- as.matrix(read.table("LM_pairs_left_right.txt"))
  tb <- as.matrix(read.table("LM_pairs_top_bottom.txt"))

  pd_of <- function(A) {
    g <- gpagen(A, print.progress = FALSE)
    s1 <- bilat.symmetry(g$coords, ind = ids, object.sym = TRUE, land.pairs = lr,
                         iter = 9, seed = 2026, RRPP = TRUE, print.progress = FALSE)$symm.shape
    s2 <- bilat.symmetry(s1, ind = ids, object.sym = TRUE, land.pairs = tb,
                         iter = 9, seed = 2026, RRPP = TRUE, print.progress = FALSE)$symm.shape
    sapply(seq_along(ids), function(k) procdist(g$coords[, , k], s2[, , k]))
  }

  cat("PD from the mean configuration ...\n"); pd_mean <- pd_of(M)
  cat("PD from cw only ...\n");                pd_cw   <- pd_of(rep_1)
  cat("PD from ccw only ...\n");               pd_ccw  <- pd_of(rep_2)

  out <- data.frame(ID = ids, PD_object_symmetry = pd_ref[ids], PD_mean = pd_mean,
                    PD_cw = pd_cw, PD_ccw = pd_ccw, row.names = NULL)
  write.csv(out, file.path("object_symmetry", "pd_mean_check.csv"), row.names = FALSE)

  summ <- function(x) {
    rel <- 100 * abs(x / out$PD_object_symmetry - 1)
    c(r = cor(out$PD_object_symmetry, x), median_diff_pct = median(rel), max_diff_pct = max(rel),
      max_abs_diff = max(abs(x - out$PD_object_symmetry)))
  }
  res <- rbind(mean_tps = summ(pd_mean), cw_only = summ(pd_cw), ccw_only = summ(pd_ccw))
  cat("\n=====", basename(dir), ":", length(ids), "valves; PD vs object_symmetry/proc_dist_symm.txt =====\n")
  print(round(res, 5))
  cat(if (res["mean_tps", "max_diff_pct"] < 1) "\nOK: mean configuration gives the same PD (< 1 % per valve)\n"
      else "\nCHECK: some valves differ by >= 1 % (see pd_mean_check.csv)\n")
  invisible(out)
}

# Usage (after object_symmetry):
# base5 <- "D:/DP_FINAL/5. Object_symmetry_R"
# source(file.path(base5, "check_pd_mean.R"))
# check_pd_mean(file.path(base5, "ALL"))
# check_pd_mean(file.path(base5, "ALL"), mean_tps = "D:/DP_FINAL/3. Symmetry_R/ALL/mean.tps")   # mean.tps of the export
# for (d in list.dirs(base5, recursive = FALSE))
#   if (file.exists(file.path(d, "object_symmetry", "proc_dist_symm.txt"))) check_pd_mean(d)
