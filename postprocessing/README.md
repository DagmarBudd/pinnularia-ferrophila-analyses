# Python postprocessing: notebooks A0–A13

The notebooks in this folder belong to `MyDrive/Diploma thesis/8. Postprocessing/` (one subfolder per notebook, e.g.
`5_statistical_analyses/A5_statistical_analyses.ipynb`). Notebooks that read chemistry values (A0, A1, A4, A5, A6, A10, A13) are stored without outputs; A2, A3, A7, A8, A9, A11 and A12 keep their outputs (no chemistry values; A7 shows only rs and p). Version of 3 Dec 2026
(the run that produced the numbers of the thesis).

Chemistry tables, statistics and thesis figures, prepared after the landmarking (steps 1–2) and the R analyses (steps 3–7). Google Drive + Colab:

```
MyDrive/Diploma thesis/
  1. landmarks/                  landmark export: ALL/cw.tps, ALL/mean.tps, <sample>/cw.tps, <sample>/img/*.png
  2. tpsDig/
  3. Symmetry_R/
  4. tpsRelw/
  5. Object_symmetry_R/          R step 5: ALL and one subfolder per sample (PD, CS, FA, Procrustes ANOVA)
  6. Outline_replicate_R/        outline measurement error (replicate outline, R)
  7. Shape_R/                    allometry, shape PCA, disparity (R)
  8. Postprocessing/             this folder (A0 to A13)
  Pin.fer_lokality-chemismus.xlsx   chemistry of the localities (read by A0 and A1)
```

Every notebook writes into its own folder. Landmarks come from `1. landmarks/ALL/cw.tps`, crops from `1. landmarks/<sample>/img/`; `proc_dist_symm.txt` and `centroid_size.txt` are read from `5. Object_symmetry_R/ALL/object_symmetry/` unless a copy is in the notebook's folder (`SET_NAME` is only for the original TheLandmarkMaker project layout with `input/` and `output/`).

| folder | content | input |
|---|---|---|
| `0_thesis_locality_table/` | A0: **table of sampling sites for the thesis** (Table S1 style): sample data, long-term means (min–max) of pH, conductivity, temperature, SO4, HCO3, Na, Mg, Ca, total Fe and dissolved Fe, descriptive classes and spring type; sample overview (sampling-day values, source of the ion chemistry at sample level) | `Pin.fer_lokality-chemismus.xlsx` |
| `1_locality_chemistry/` | A1: chemistry per locality for the analyses; `mean_all_INTERNAL` = long-term means (values of the statistics; ions incl. ČGS, pH, conductivity and temperature field only), `mean_without_CGS` for comparison, all single values with source and LOD | `Pin.fer_lokality-chemismus.xlsx` |
| `2_cell_plate/` | A2: plate of valves at one common scale (`between`: valve closest to the median CS and PD of each sample; `within_CS`, `within_PD`: most uniform and most variable sample) | `1. landmarks`, R step 5 (ALL) |
| `3_landmark_figure/` | A3: the 68 landmarks numbered in CW and CCW order, on the mean shape | `1. landmarks/ALL/cw.tps` |
| `4_PAST_inputs/` | A4: all inputs of A5 and PAST: CS, PD, FA, length, width per valve; by sample, group and gradient; summaries; environment × morphometry at locality (n = 6) and sample level (n = 8, the same locality means for every sample) with sensitivity variants (`sens_loc_*`: field + ČGS, ČGS only, without web data, median, Číhaná only as the spring outlet (2021 sample + spring chemistry) or only as the pool (2024 sample + pool chemistry), or both as separate units (n = 7); min/max of Farská kyselka and Číhaná rarefied to 30 valves (`rare30`); Farská kyselka and Číhaná from one sample each (`F21C21`, `F21C24`, `F25C21`, `F25C24`); with the pH of the AP analyses put back (`withAPpH`, also at sample level); `sens_smp_*`: sampling-day values incl. temperature (n = 6), Čiperka / Číhaná 2024 at the locality mean, without Číhaná 2024 (`noCih24`, main and sampling-day chemistry, n = 7); `sens_*_sizeres`: PD and FA as residuals on log10 CS); chemistry only (ions among themselves, PCA). Values below LOD = LOD/2 | R step 5 (ALL and per sample), `1. landmarks/ALL/cw.tps`, A1 |
| `5_statistical_analyses/` | A5: **primary source of all statistics and statistical figures in the thesis**: boxplots with fixed sample colours, Kruskal–Wallis + Mann–Whitney (Bonferroni), CS vs PD log-log OLS in both directions (log PD on log CS = main analysis) + AIC of 4 curves, Spearman environment × CS/PD/FA (exact p for n ≤ 9, permutation p, FDR and Bonferroni per family: a priori = conductivity, pH, Na, Cl, As, Fe; exploratory = all others), leave-one-locality-out Spearman for every pair at locality level (`LOO_Spearman_loc`), OLS regressions with leave-one-out for pairs with p < 0.1, the same regressions repeated in every sensitivity variant (`RegSens_loc`, `RegSens_smp`), ions among themselves, PCA. `SEED = 1`, 9999 permutations, 1999 bootstrap. Regression plots show the same x values as the test. Output: `output/<date>/1_samples_tests_CS_PD`, `2_a_priori`, `3_exploratory`, `4_chemistry` (xlsx + SVG). The same analyses run in PAST (18–19 Nov 2026) served as an independent check | A4 |
| `6_pairwise_table/` | A6: Table S3 style matrix of pairwise Mann–Whitney tests (Bonferroni; lower triangle CS, upper PD), samples ordered by conductivity, environment next to it, Kruskal–Wallis for the caption | latest A5 output (or PAST tables), A1 |
| `7_correlation_figure/` | A7: heatmaps of Spearman rs (ions among themselves; environment × CS/PD/FA, separate a priori and exploratory figures) + `correlation_tables.xlsx`; the figure note gives n per variable | latest A5 output (or PAST tables) |
| `8_FA_DA_table/` | A8: Procrustes ANOVA (individual, DA, FA, error) of all samples in one table (style of Kulichová et al. 2019); CS and FA (µm) per valve, CS–FA correlation | `5. Object_symmetry_R` (all samples) |
| `9_pipeline_figures/` | A9: histograms of length and width of the 240 landmarked valves, expert selection vs all accepted valves per sample (selection bias check), centroid size stacked by sample | `selection.csv`, `verification.csv` (detector step 05), `1. landmarks/<sample>/specimens.csv` |
| `10_variance_shares/` | A10: shares of shape variation (individual, DA, FA, error) per sample and for all valves from the Procrustes ANOVA, bar plots (black-and-white and colour) | `5. Object_symmetry_R/<sample>/object_symmetry/anova_object_symmetry.txt`; order of the samples from A1 (mean conductivity) |
| `11_raphe_offset/` | A11: offset of the proximal raphe ends from the midline of the outline (towards the right / left side), per valve and sample, in µm | `1. landmarks/ALL/mean.tps` |
| `12_clutter/` | A12: clutter at the valve margin (`rough` = RMS deviation of a classical edge from its smoothed version, px) and the sensitivity of FA and PD to it (Spearman, sample effect with and without clutter as a covariate, Kruskal–Wallis on the cleaner half of the valves). Step 1 takes several minutes | `1. landmarks/ALL/img/`, `4_PAST_inputs/PAST_inputs.xlsx` (sheet `cells`) |
| `13_chem_PCA_morphology/` | A13: Spearman CS, PD and FA × PC1 and PC2 of the chemistry PCA (scores from A5, the PCA is not recomputed); localities (n = 6, exact p) as the main level, samples with `p_perm_loc`, size residuals, leave-one-out, regressions for p < 0.1; exploratory, own FDR families `PCA` and `PCA FA` | A4, A5 `PCA_scores` |

**Order of work:** A1 → A4 → A5 → A6, A7 (A6 and A7 read the latest A5 output; rerun the whole chain whenever the chemistry or the valves change); A10 after A1 (order of the samples); A12 after A4 (reads `PAST_inputs.xlsx`, sheet `cells`); A13 after A4 and A5 (reads `PAST_inputs.xlsx` and the A5 `PCA_scores`); A0, A2, A3, A8, A9, A11 independently.

**Order of samples:** groups A–D (Kyselecký hamr 2024, Radiovka 2024, Farská kyselka 2021, Farská kyselka 2025, Čiperka 2025, Agnes 2024, Číhaná 2021, Číhaná 2024) in A0, A2, A4, A5, A8, A9; by the mean conductivity of the locality in A6, A10 and R step 7. Graphs along an environmental variable are ordered by that variable.

**ČGS data** (grey rows of the chemistry file, unpublished analyses of the Czech Geological Survey): used everywhere as long-term means and ranges, incl. the A0 table (ions and trace elements; pH, conductivity and temperature are field measurements only, `FIELD_FROM_CGS = False` in A0 and A1); no single ČGS measurement is given in the text, tables or figures. Publication of the thesis in SIS is postponed until the ČGS project ends. Sheets and files marked `INTERNAL` contain ČGS values and are not in this repository or on Zenodo; rs, p and test statistics computed from them are published. The ČGS data will be added, with the corresponding citation, after their official publication; until then they are available on reasonable request (see [`docs/data_availability.md`](../docs/data_availability.md)). Fe: total Fe (own and published analyses, without ČGS) and dissolved Fe (ČGS only) are two separate variables. Values below the detection limit = LOD/2 in A4 and everything after it.

**Excluded chemistry:** other springs of the Číhaná complex (Brodler, Obecní pramen), field ranges at Číhaná, diluted micro-habitats at Čiperka; single values: Fe and pH of the AP analyses of Aug 2026 (Fe precipitated before analysis, about 50-100x lower than all other analyses of the locality; pH 0.7-0.8 above all field values, i.e. measured after CO2 loss), Cl of Farská kyselka 1974 and SO4 of Čiperka 1974 (inconsistent with all later analyses); column R of the JK 2021 analyses at Číhaná and Kyselecký hamr (rows 10, 11, 88), which holds the alkalinity (KNK 4.5 = HCO3/61), not K+. Row 26 (Farská kyselka) is a duplicate of row 29 and is left out. Values written in another column of the same row are read from there (A1 `CELL_FROM`: NO3- of the JK 2021 analyses from column H, Li of the ČGS analyses of Číhaná from column J).

**p-values at the sample level (A5, A7, A13):** the 8 samples share the chemistry of 6 localities (two samples
each from Farská kyselka and Číhaná), so they are not independent. A5 therefore adds `p_perm_loc` = exact p from
permuting the 6 locality values (both samples of a locality move together; 720 permutations). `p_main` is the p
used for stars, FDR, Bonferroni and the choice of regressions: `p_exact` at the locality level, `p_perm_loc` at the
sample level where it exists, otherwise `p_exact`. The locality level (n = 6) is the main analysis.

**Checks built into A5:** section 7 compares a few values with the PAST run of 18–19 Nov 2026. These reference
values hold only for the chemistry of that day (before the switch to field-only pH and conductivity), so a
difference there is expected and not an error.

## Running in Colab

1. Put the numbered folders of part 3 on Drive (see `docs/pipeline_overview.md`), with the outputs of R steps 5–7.
2. Put `Pin.fer_lokality-chemismus.xlsx` into `MyDrive/Diploma thesis/` (not in this repository, see
   `docs/data_availability.md`). Without it A0, A1, A4–A7, A10 and A13 cannot run; A2, A3, A8, A9, A11 can.
3. Open each notebook, check the path cell (`LMM_ROOT`, `POST_ROOT`, `INPUT`, `OUTPUT`), *Run all*.
4. Packages: the Colab image of Dec 2026 (Python 3.13.18, NumPy 2.4.6, SciPy 1.16.3, pandas 2.2.3,
   Matplotlib 3.10.0) + statsmodels and openpyxl. See `environment/requirements_postprocessing.txt`.

Outputs whose name ends with `_INTERNAL` contain ČGS values; they are not committed or published until the ČGS data are officially published.
