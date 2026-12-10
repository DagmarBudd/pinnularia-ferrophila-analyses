# R scripts: symmetry and asymmetry of *Pinnularia ferrophila* valves (steps 3–7)

| Folder in this repository | Copy to (local working folder used in the thesis) | Step |
|---|---|---|
| `3_symmetry/` | `D:/DP_FINAL/3. Symmetry_R/` | 3: sym/asym decompositions, D2, sliding checks (appendix) |
| – | `D:/DP_FINAL/4. tpsRelw/` | 4: manual, tpsRelw |
| `5_object_symmetry/` | `D:/DP_FINAL/5. Object_symmetry_R/` | 5: object symmetry, PD, CS, ED (**main result**) |
| `6_outline_replicate/` | `D:/DP_FINAL/6. Outline_replicate_R/` | 6: outline measurement error |
| `7_shape/` | `D:/DP_FINAL/7. Shape_R/` | 7: allometry, shape PCA, disparity |

The R steps were run locally on Windows in `D:/DP_FINAL/` (steps 3 and 5) and in a copy of the same folders on the desktop (step 7); see `logs/README.md`. The paths in the scripts refer to `D:/DP_FINAL/`.
The same folders, with all inputs and outputs, are archived as `MyDrive/Diploma thesis/` and in the Zenodo data.

Every function takes the data folder as an argument and does not change the working directory.
Input data (`.tps`, `sliders.csv`) come from the export of part 2 and are not in this repository.

Shape analysis from landmarks (68 points: 6 internal, 2 apices, 60 outline semilandmarks).
Semilandmarks are **not slid**. They are defined as equidistant points between the apices 7 and 38 (resampled in the export).

## Structure

```
DP_FINAL/
├── 1. landmarks/                  export of the Landmark Maker (06, gross_only) -> .tps, sliders.csv
├── 2. tpsDig/                     landmark check in tpsDig2
├── 3. Symmetry_R/
│   ├── symmetrize_top_bottom.R    sym/asym decomposition, pole <-> pole mirror (transapical axis)
│   ├── symmetrize_left_right.R    sym/asym decomposition, side <-> side mirror (apical axis)
│   ├── symmetrize_D2.R            decomposition by both axes at once into 4 components (D2, Savriama & Klingenberg 2011)
│   ├── test_symmetrize_D2.R       D2 test on synthetic data + cross-check with 3a
│   ├── check_sliding.R            sensitivity analysis: effect of semilandmark sliding (appendix)
│   ├── check_sliding_displacement.R  how far sliding moves the outline points (appendix)
│   ├── ALL/                       mean.tps, sliders.csv
│   └── <sample>/ ... (8×)         mean.tps, sliders.csv
├── 4. tpsRelw/                    tpsRelw (input doubled_mirrored.tps or quadrupled_mirrored.tps from step 3)
└── 5. Object_symmetry_R/
    ├── object_symmetry.R          Procrustes ANOVA (individual, DA, FA, error), distances, symmetrization
    ├── test_object_symmetry.R     check of inputs and outputs + test on synthetic data
    ├── check_euclidean_axis.R     check: Euclidean distances do not depend on the alignment
    ├── check_id_order.R           check: the order of valves is kept in bilat.symmetry
    ├── check_pd_mean.R            check: PD from mean.tps = PD from cw.tps + ccw_as_cw.tps
    ├── LM_pairs_left_right.txt    landmark pairs for the side <-> side mirror
    ├── LM_pairs_top_bottom.txt    landmark pairs for the pole <-> pole mirror
    ├── ALL/                       cw.tps, ccw_as_cw.tps, LM_pairs_*.txt
    └── <sample>/ ... (8×)         cw.tps, ccw_as_cw.tps, LM_pairs_*.txt
```

The input `.tps` files and `sliders.csv` come from the export (06, folder 1). Only `check_sliding.R` still needs `sliders.csv`.
Steps 1 and 2 are not part of these R scripts. The R workflow starts with folder 3.

## Setup (once)

```r
install.packages(c("geomorph", "shapes", "MASS"))   # only if not installed yet
```

## Running

Go through the folders in order 3 -> 4 -> 5 -> 6 -> 7. Step 5 does not depend on steps 3 and 4 and can be run on its own; step 6 needs the script of step 5; step 7 needs only `3. Symmetry_R/ALL/mean.tps`.
Paste each block into the R console as a whole. The functions do not change the working directory. Adjust the paths if `DP_FINAL` is elsewhere.

## 3. Symmetry_R

### 3a. Decomposition into symmetric and asymmetric components

```r
base3 <- "D:/DP_FINAL/3. Symmetry_R"
source(file.path(base3, "symmetrize_top_bottom.R"))
source(file.path(base3, "symmetrize_left_right.R"))

# ALL only
symmetrize_top_bottom(file.path(base3, "ALL"))
symmetrize_left_right(file.path(base3, "ALL"))

# ALL + every sample
for (d in list.dirs(base3, recursive = FALSE))
  if (file.exists(file.path(d, "mean.tps")))
    tryCatch({ symmetrize_top_bottom(d); symmetrize_left_right(d) },
             error = function(e) message("!! ", basename(d), ": ", conditionMessage(e)))
```

Outputs are in `<folder>/symmetry_top_bottom/` and `<folder>/symmetry_left_right/`: `sym_asym_result.txt` (% sym and % asym), `axes_classification.csv`, `pc_scores.csv`, `centroid_size.txt`, `symmetrized.txt`, `r_coords.txt`, `doubled_mirrored.txt/.tps` (for tpsRelw).
The message "No curves detected" is expected, because there is no sliding.
The warning "Axes with >= 1 % and |r| < 0.9" means that some axis is neither clearly symmetric nor clearly asymmetric. Check it in tpsRelw.

### 3b. Decomposition by both axes at once (D2)

The one-axis decompositions of 3a overlap (the asym_rot component is in both). `symmetrize_D2` makes 4 copies of every valve (original, side↔side mirror, pole↔pole mirror, 180° rotation) and splits the variation into 4 components that **add up** to 100 %:
`symmetric` (biradially symmetric), `asym_LR` (sides differ, e.g. bent valve), `asym_TB` (poles differ, e.g. one apex wider), `asym_rot` (S-shaped, symmetric only under 180° rotation).

```r
source(file.path(base3, "symmetrize_D2.R"))
source(file.path(base3, "test_symmetrize_D2.R"))

symmetrize_D2(file.path(base3, "ALL"))
test_symmetrize_D2(file.path(base3, "ALL"))   # after 3a and symmetrize_D2; about 1 minute

# every sample (optional)
for (d in list.dirs(base3, recursive = FALSE))
  if (file.exists(file.path(d, "mean.tps")))
    tryCatch(symmetrize_D2(d), error = function(e) message("!! ", basename(d), ": ", conditionMessage(e)))
```

Outputs are in `<folder>/symmetry_D2/`:
`components.txt` (% of the four components, number of axes, `share_directional` = share of directional asymmetry in the component),
`axes_classification.csv` (per axis %, r_LR, r_TB, r_rot, component),
`per_valve_components.csv` (size of each component per valve in Procrustes units; `asym_total` = deviation from biradial symmetry including DA; `*_FA` columns = the same without directional asymmetry),
`pc_scores.csv`, `quadrupled_mirrored.txt/.tps` (for tpsRelw), `symmetrized.txt/.tps`, `r_coords.txt`, `centroid_size.txt`.
The "mixed components" warning means an axis with >= 1 % and |r| < 0.9; check it in tpsRelw.
All lines of `test_symmetrize_D2` should read `OK`. If 3a was run on the same folder, it also checks the cross-check (see below).


### 3c. Sensitivity to sliding (ALL only, for the appendix)

```r
source(file.path(base3, "check_sliding.R"))
check_sliding(file.path(base3, "ALL"), "top_bottom")
check_sliding(file.path(base3, "ALL"), "left_right")
```

Output is in `ALL/sliding_check/`. Requires `sliders.csv`.

How far sliding moves the outline points and whether it pushes them off the outline (complements `check_sliding`, same data):

```r
source(file.path(base3, "check_sliding_displacement.R"))
check_sliding_displacement(file.path(base3, "ALL"), "top_bottom")
check_sliding_displacement(file.path(base3, "ALL"), "left_right")
```

Output in `ALL/sliding_check/`: `sliding_displacement_<axis>_summary.txt` (shift along the outline, perpendicular to it, distance from the outline in um, evenness of spacing), `_landmarks.csv` (per point), `.png` (valve with the largest BE shift, whole and both apices). Row `none` must be ~0 (method check).

## 4. tpsRelw

Not an R script, a manual step in tpsRelw (optional, visualization and check of the axes):

- Data: `3. Symmetry_R/<folder>/symmetry_top_bottom/doubled_mirrored.tps` (or `symmetry_left_right/`, or `symmetry_D2/quadrupled_mirrored.tps`).
- **Do not load** a sliders file, the semilandmarks are not slid.
- If the script in step 3a warned about an unclear axis, look at it here.

## 5. Object_symmetry_R

First copy the pair files into every data folder (once):

```r
base5 <- "D:/DP_FINAL/5. Object_symmetry_R"
pairs <- file.path(base5, c("LM_pairs_left_right.txt", "LM_pairs_top_bottom.txt"))
for (d in list.dirs(base5, recursive = FALSE))
  if (file.exists(file.path(d, "cw.tps"))) file.copy(pairs, d, overwrite = TRUE)
```

### 5a. Object symmetry

```r
base5 <- "D:/DP_FINAL/5. Object_symmetry_R"
source(file.path(base5, "object_symmetry.R"))

# ALL only
object_symmetry(file.path(base5, "ALL"))

# ALL + every sample (a failing folder is reported and skipped)
for (d in list.dirs(base5, recursive = FALSE))
  if (file.exists(file.path(d, "cw.tps")))
    tryCatch(object_symmetry(d), error = function(e) message("!! ", basename(d), ": ", conditionMessage(e)))
```

Outputs are in `<folder>/object_symmetry/`: `anova_object_symmetry.txt`, `proc_dist_symm.txt`, `euclidean_distances*.txt` (see below), `centroid_size.txt`, `pca_scores.txt`, `mean_shapes.tps`, `symmetrized_apical.tps`, `symmetrized_both_axes.tps`, `fluctuating_asymmetry.tps`, `proc_dist_all.txt`.
The run on ALL takes several minutes (2× 1000 permutations).

Euclidean distances (ED, landmarks 8–37, Procrustes units):

| File | Content |
|---|---|
| `euclidean_distances.txt`, `_mean.txt` | total asymmetry of the landmark (DA + FA) |
| `euclidean_distances_FA.txt`, `_FA_mean.txt` | ED without DA: length of the deviation of the valve's asymmetry vector from the mean vector (FA + measurement error) |
| `euclidean_distances_DA_FA.txt` | per landmark: DA vector and size, mean total ED, ED without DA, `mean_ED_ME` (CW vs CCW digitization error level), `FA_to_ME` and means in µm |

For every landmark, exactly: mean(ED²) = DA² + mean(ED_FA²).

### 5b. Checks of object symmetry (ALL is enough)

Run them **after** step 5a. After updating the scripts, rerun 5a, otherwise `check_object_symmetry` will not find the new files `euclidean_distances_FA.txt` and `euclidean_distances_DA_FA.txt`.

```r
source(file.path(base5, "check_euclidean_axis.R"))
source(file.path(base5, "test_object_symmetry.R"))
source(file.path(base5, "check_id_order.R"))

check_euclidean_axis(file.path(base5, "ALL"))    # Euclidean distances: consensus axis vs own axis
check_object_symmetry(file.path(base5, "ALL"))   # inputs, pair files, digitization error, orientation, symmetry, ANOVA, ED = DA + FA
check_id_order(file.path(base5, "ALL"))          # order of valves kept in bilat.symmetry
synthetic_test(file.path(base5, "ALL"))          # artificial data: symmetric, FA, DA, localized, localized FA + DA

source(file.path(base5, "check_pd_mean.R"))
check_pd_mean(file.path(base5, "ALL"))           # PD from mean.tps equals PD from the two digitizations
```

All lines should read `OK` and the conclusion should be `CONSENSUS-AXIS METHOD HOLDS` (for the total ED). The "FA only" conclusion is meaningful only at landmarks where `FA_to_ME` is clearly above 1; otherwise the top-3 landmarks are noise. If a line reads `CHECK`, read its text.
`synthetic_test` runs `object_symmetry` five times on artificial data of the size of ALL and takes about 20–25 minutes. It needs `check_euclidean_axis.R` to be sourced.
For all samples (optional):

```r
for (d in list.dirs(base5, recursive = FALSE))
  if (file.exists(file.path(d, "object_symmetry", "mean_shapes.tps"))) {
    check_euclidean_axis(d); check_object_symmetry(d); check_id_order(d)
  }
```

## 6. Outline_replicate_R (outline measurement error, 27 Nov 2026)

Input: `R_input/` written by `R3_prepare_R_input.ipynb` of the Landmark Maker ([`replicate_outline/`](https://github.com/DagmarBudd/thelandmarkmaker/tree/main/replicate_outline)),
copied to `D:/DP_FINAL/6. Outline_replicate_R/` (ALL + 8 samples). In each folder `cw.tps` = internal landmarks
1–6 from `mean.tps` + the **original** outline, `ccw_as_cw.tps` = the same internal landmarks + the **replicate**
outline, plus `LM_pairs_*.txt`. The internal points are identical, so the "error" term of the Procrustes ANOVA is
the outline error only.

```r
base6 <- "D:/DP_FINAL/6. Outline_replicate_R"
source(file.path(base6, "outline_replicate.R"))
outline_replicate(base6, base5 = "D:/DP_FINAL/5. Object_symmetry_R")
```

The analysis is `object_symmetry()` from step 5, sourced from `base5` unchanged (same GPA, `bilat.symmetry`,
seed 2026). Outputs: `<folder>/object_symmetry/` as in step 5, plus `outline_error_summary.csv` (per folder: Rsq,
MS and F of FA and of the error in both analyses), `outline_error_landmarks.csv` (ALL, per outline landmark:
FA, outline error in µm, FA/error) and `outline_error_log.txt` (console output + package versions).
ALL takes several minutes. (The header of the script calls the notebook `R3_prepare_outline_replicate.ipynb`;
its final name is `R3_prepare_R_input.ipynb`.)

How to read: F (FA / outline error) clearly above 1 with p = 0.001 means FA is not outline error. A per-landmark
FA/error ratio near 1 means FA cannot be told apart from the outline error at that point.

## 7. Shape_R (additional shape analyses, 26 Nov 2026)

`shape_analyses.R`: allometry (`procD.lm`), shape PCA (`gm.prcomp`) and morphological disparity per sample (`morphol.disparity`) on ALL. Same data and GPA as run v2: `3. Symmetry_R/ALL/mean.tps`, `gpagen` with defaults, **no sliding**; RRPP 999 permutations, `seed = 2026`. Sample = ID text before `__`; samples ordered (a)–(h) as in the Results chapter, colours from `farby_vzoriek.md`.

```r
base7 <- "D:/DP_FINAL/7. Shape_R"
source(file.path(base7, "shape_analyses.R"))
res <- shape_analyses(mean_file = "D:/DP_FINAL/3. Symmetry_R/ALL/mean.tps",
                      out_dir   = file.path(base7, "ALL"))
```

Outputs in `ALL/`: `log_shape_analyses.txt` (all tables + R/package versions + sessionInfo), `allometry_tests.csv`, `allometry_within_samples.csv`, `allometry_slopes_pairwise_angle.csv` / `_length.csv`, `sample_pairwise_after_size.csv`, `pca_variance.csv`, `pca_scores.csv`, `pca_sample_means.csv`, `pca_extremes.csv` (length/width of the PC extremes), `pca_landmark_shifts.csv` (shift of every landmark from PC min to max), `disparity_raw*.csv`, `disparity_sizecorr*.csv`, `Fig_allometry`, `Fig_allometry_by_sample` (within-sample allometry + TPS grids of the smallest and largest valve of each sample), `Fig_PCA`, `Fig_disparity` (.png 300 dpi + .svg). Runs in under a minute.
The numbers for the thesis come from `ALL/` (R 4.5.1, geomorph 4.1.2, RRPP 2.2.6, seed 2026, 999 permutations); the versions are in the header of `log_shape_analyses.txt`.

## How to read the results

- **% sym/asym** (`sym_asym_result.txt`): the percentages for the top_bottom and left_right axes are **not additive**, each decomposes the variation along a different axis.
- **D2 (`components.txt`):** the four percentages add up to 100 %. The one-axis asym % of 3a has a different denominator: a one-axis analysis puts the directional asymmetry of the other axis into the mean shape (e.g. the shared bow in `top_bottom`), D2 counts it as variation. Exactly: asym % `top_bottom` = (asym_TB + asym_rot) / (1 − DA_LR), asym % `left_right` = (asym_LR + asym_rot) / (1 − DA_TB), where DA_LR = asym_LR × `share_directional` (as fractions). Without directional asymmetry this reduces to the sum. D2 is therefore the main decomposition; report one-axis % only as supplementary. (`test_symmetrize_D2` compares the sum with a 0.5 point tolerance; it passes on ALL, not on samples with a strong bow.)
- **Cross-check:** asym % from `symmetry_left_right` ≈ Rsq(DA) + Rsq(FA) from `anova_object_symmetry.txt` (ALL: 11.88 % vs 11.9 %).
- **D2 has no ANOVA and no measurement error:** the percentages and `per_valve_components` include digitization error (input is `mean.tps`). FA vs error is tested only for the side↔side axis (5a). State this in the text for small components (asym_TB, asym_rot).
- **Directional asymmetry (DA):** `share_directional` in D2 and DA in `euclidean_distances_DA_FA.txt` are descriptive (no p-value); DA is tested in the ANOVA (5a). In ALL, DA is the mean over all samples, so differences in DA between samples stay in "FA". To compare FA between samples, use the sample folders or state this in the text.
- **ED and µm:** ED is in Procrustes units (centroid size = 1), so ED × 100 = % CS and ED × CS = µm (`*_um` columns). `FA_to_ME` ≈ 1 means FA at that landmark is not larger than the digitization error. The error covers only CW vs CCW, not the error of the outline itself: the outline and the apices are identical in both digitizations, so the error in the ANOVA and in `mean_ED_ME` is only the placement error of the 6 internal landmarks, carried over to the outline by the superimposition. `FA_to_ME` at landmarks 8–37 is therefore inflated; report it descriptively only and state this as a limitation.
- **ANOVA:** for the individual term report only Rsq and F. The p-value of the `bilat.symmetry` permutation test cannot be interpreted for this term. DA and FA are tested correctly.
- **Comparing sites:** Rsq(FA) and Rsq(DA) are shares of the total variation within the sample, so they also depend on how much the valves of that sample differ. To compare FA between sites use absolute measures: `mean_ED_FA` (or `_um`), `proc_dist_symm` or MS(FA), not Rsq.
- **Centroid size as a covariate:** use `symmetry_*/centroid_size.txt` (one value per valve, from the mean of CW and CCW). `object_symmetry/centroid_size.txt` has one value per digitization.
- **tpsRelw:** input `doubled_mirrored.tps` or `quadrupled_mirrored.tps`, without a sliders file.

## Assumptions (checked by the scripts, which stop on failure)

- 68 points in the export scheme, apices 7 and 38, pairs as in `LM_pairs_*.txt`.
- `cw.tps` and `ccw_as_cw.tps` have the same IDs in the same (alphabetical) order.
- All valves are digitized in the same orientation (deflected raphe on the right), otherwise DA cannot be interpreted. This also fixes the "top" pole (a 180° rotation would move the raphe to the left), so DA in the asym_TB and asym_rot components refers to this convention.
- `SCALE` in the `.tps` files = µm/px, so CS is in µm.

## Reproducibility

All permutation tests use a fixed seed (`bilat.symmetry`: `seed = 2026`, default 999 permutations; step 7:
`seed = 2026`, `iter = 999`), so the p-values are identical in every run. RRPP reports 1000 = 999 + the observed value.
Final runs on R 4.5.1 (Windows x64):

| Step | Date | geomorph | RRPP | shapes | MASS | Versions recorded in |
|---|---|---|---|---|---|---|
| 3. Symmetry_R | 16 Nov 2026 | 4.1.1 | 2.2.0 | 1.2.8 | – | console log `Vypis_konzola.txt` |
| 5. Object_symmetry_R | 16–17 Nov 2026 | 4.1.2 | 2.2.6 (see note) | 1.2.8 | 7.3.65 | – (confirmed by the author) |
| 6. Outline_replicate_R | 27 Nov 2026 | 4.1.2 | 2.2.6 | 1.2.8 | 7.3.65 | `outline_error_log.txt` |
| 7. Shape_R | 26 Nov 2026 | 4.1.2 | 2.2.6.9000 | – | – | `log_shape_analyses.txt` (+ `sessionInfo()`) |

Note: the earlier version of this README listed RRPP 2.2.5 for step 5; the run notes and the author give 2.2.6,
and the log of step 7 on the same computer prints the development build 2.2.6.9000. `object_symmetry.R` does not
write a log. The packages were reinstalled before step 5 (Windows Smart App Control blocked DLLs of the old builds).
Step 3 uses no RRPP permutation tests, so its different versions do not affect its results.

## Changes in version 16-11 v2

- `object_symmetry.R`: ED without DA (`euclidean_distances_FA*.txt`, `euclidean_distances_DA_FA.txt`); v2 adds `mean_ED_ME`, `FA_to_ME` and means in µm.
- `check_euclidean_axis.R`: both methods also compared without DA (`euclidean_distances_own_axis_FA.txt`, new columns in `comparison_per_landmark.txt`).
- `test_object_symmetry.R`: check ED² = DA² + ED_FA², scenario 5 (localized FA + DA); v2 adds FA/ME in scenarios 1 and 2.
- New `symmetrize_D2.R` and `test_symmetrize_D2.R` (step 3b); v2 adds `*_FA` columns in `per_valve_components.csv` and the cross-check with 3a.
- The PDF versions of the 15-11 README are no longer current.
