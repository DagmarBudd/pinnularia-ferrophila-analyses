# =====================================================================
#  check_id_order() - is the order of the valves kept in object_symmetry()?
#
#  Risk: bilat.symmetry() turns the valve IDs into a factor; the levels of a factor
#  are sorted alphabetically, so symm.shape may come out in sorted order instead of
#  the order of the TPS file. object_symmetry() then stops on stopifnot(); in the
#  original script the k-th valve would silently be compared with another valve's
#  symmetric shape.
#
#  Tests:
#    1. IDs: identical in cw and ccw_as_cw, no duplicates, no NA
#    2. IDs sorted? (also compares the locale sort with the C sort: diacritics,
#       upper/lower case or numbers without leading zeros can sort differently)
#    3. order of symm.shape from bilat.symmetry for the data as they are
#    4. how geomorph behaves: the same data in reversed order -> does symm.shape
#       follow the input order or the sorted order?
#    5. content check (independent of names): the symmetric shape number k must be
#       the closest one to valve k symmetrized directly (valve averaged with its own
#       aligned mirror); this match is nearly exact, other valves are far away
#
#  Input: cw.tps, ccw_as_cw.tps, LM_pairs_left_right.txt in <dir>
#  Does not write anything.
#
#  Use:  source("check_id_order.R")
#        check_id_order("D:/DP_FINAL/5. Object_symmetry_R/ALL")
# =====================================================================

check_id_order <- function(dir) {
  suppressPackageStartupMessages({ library(geomorph); library(shapes) })
  ok <- function(cond, msg) cat(if (isTRUE(cond)) "  OK    " else "  CHECK ", msg, "\n", sep = "")
  cat("\n===== ID order check:", basename(dir), "=====\n")

  A1 <- readland.tps(file.path(dir, "cw.tps"),        specID = "ID", warnmsg = FALSE)
  A2 <- readland.tps(file.path(dir, "ccw_as_cw.tps"), specID = "ID", warnmsg = FALSE)
  ids <- dimnames(A1)[[3]]; n <- length(ids); p <- dim(A1)[1]
  pairs <- as.matrix(read.table(file.path(dir, "LM_pairs_left_right.txt")))

  # ---- 1. IDs ---------------------------------------------------------
  cat("1. IDs\n")
  ok(identical(ids, dimnames(A2)[[3]]), "same IDs in the same order in cw and ccw_as_cw")
  ok(!anyNA(ids) && all(nzchar(ids)), "no missing IDs")
  dup <- unique(ids[duplicated(ids)])
  ok(length(dup) == 0, paste0("no duplicated IDs", if (length(dup)) paste0(": ", paste(dup, collapse = ", ")) else ""))

  # ---- 2. sorted? ----------------------------------------------------
  cat("2. Sorting\n")
  s_loc <- sort(ids); s_c <- sort(ids, method = "radix")       # radix = C locale
  is_sorted <- identical(ids, s_loc)
  ok(is_sorted, "IDs in the TPS are sorted alphabetically")
  if (!is_sorted) {
    first <- which(ids != s_loc)[1]
    cat(sprintf("        first difference at position %d: file has '%s', sorted order has '%s'\n",
                first, ids[first], s_loc[first]))
  }
  ok(identical(s_loc, s_c), "locale sort = C sort (the result does not depend on the computer's settings)")
  ok(identical(levels(factor(ids)), s_loc), "factor() uses the same order as sort()")

  # ---- GPA + mean shapes (as in object_symmetry) ----------------------
  r  <- gpagen(bind_replicates(A1, A2), print.progress = FALSE)
  rr <- two.d.array(r$coords)
  mean_arr <- arrayspecs((rr[1:n, ] + rr[n + 1:n, ]) / 2, p, 2)
  dig <- rep(c("a", "b"), each = n)

  sym_fit <- function(coords, ind)
    bilat.symmetry(coords, ind = ind, replicate = dig, object.sym = TRUE, land.pairs = pairs,
                   iter = 9, seed = 1, print.progress = FALSE)$symm.shape

  # ---- 3. order of symm.shape, data as they are -----------------------
  cat("3. Order of symm.shape (data as they are)\n")
  S <- sym_fit(r$coords, c(ids, ids))
  sn <- dimnames(S)[[3]]
  if (is.null(sn)) {
    cat("        symm.shape has no names, only the content check (5) can tell\n")
  } else {
    ok(identical(sn, ids), "symm.shape in the same order as the TPS (object_symmetry will not stop)")
    if (!identical(sn, ids) && identical(sn, s_loc))
      cat("        symm.shape is in sorted order -> sort the TPS files by ID, or reorder in object_symmetry():\n",
          "        sym_1 <- sym_1[, , ids]\n", sep = "")
  }

  # ---- 4. geomorph behaviour: reversed order -------------------------
  cat("4. geomorph behaviour (the same valves in reversed order)\n")
  rev_i <- c(n:1, n + n:1)
  S_rev <- sym_fit(r$coords[, , rev_i], c(rev(ids), rev(ids)))
  rn <- dimnames(S_rev)[[3]]
  behaviour <- if (is.null(rn)) "unknown (no names)"
               else if (identical(rn, rev(ids))) "follows the input order"
               else if (identical(rn, sort(rev(ids)))) "SORTS the valves alphabetically"
               else "other order"
  cat("        symm.shape", behaviour, "\n")

  # ---- 5. content check --------------------------------------------
  # Valve k is symmetrized directly (averaged with its own mirror, optimally rotated
  # onto it). Comparing this shape, not the asymmetric mean shape, with symm.shape
  # makes the match unambiguous: own shape nearly identical, other valves ~1e-2 away.
  cat("5. Content check (symmetric shape k belongs to valve k)\n")
  perm <- 1:p; perm[pairs[, 1]] <- pairs[, 2]; perm[pairs[, 2]] <- pairs[, 1]
  own_sym <- function(X) {                       # valve averaged with its own aligned mirror
    Y <- X; Y[, 1] <- -Y[, 1]; Y <- Y[perm, ]
    f <- procOPA(X, Y, scale = FALSE); (f$Ahat + f$Bhat) / 2
  }
  d_own <- numeric(n); d_next <- numeric(n)
  nearest <- sapply(1:n, function(k) {
    Sk <- own_sym(mean_arr[, , k])
    d  <- sapply(1:n, function(j) procdist(Sk, S[, , j]))
    d_own[k]  <<- d[k]; d_next[k] <<- min(d[-k])
    which.min(d)
  })
  wrong <- which(nearest != 1:n)
  cat(sprintf("        distance to own symm.shape: max %.2e; to the nearest other: min %.2e\n",
              max(d_own), min(d_next)))
  ok(length(wrong) == 0, paste0("every valve matches its own symmetric shape",
     if (length(wrong)) paste0(" - mismatch for ", length(wrong), " valves, e.g. ",
                               paste(head(ids[wrong], 5), collapse = ", ")) else ""))

  invisible(list(ids = ids, sorted = is_sorted, symm_names = sn,
                 geomorph_behaviour = behaviour, mismatched = ids[wrong]))
}

# bind two p x k x n arrays along the 3rd dimension
bind_replicates <- function(a, b) {
  out <- array(c(a, b), dim = c(dim(a)[1:2], dim(a)[3] + dim(b)[3]))
  dimnames(out)[[3]] <- c(paste0(dimnames(a)[[3]], "__CW"), paste0(dimnames(b)[[3]], "__CCW"))
  out
}

# Run for every folder:
# source("D:/DP_FINAL/5. Object_symmetry_R/check_id_order.R")
# base <- "D:/DP_FINAL/5. Object_symmetry_R"
# for (d in list.dirs(base, recursive = FALSE))
#   if (file.exists(file.path(d, "cw.tps"))) check_id_order(d)
