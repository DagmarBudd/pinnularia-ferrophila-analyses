# Reproducibility

## Repositories

| Part | Repository |
|---|---|
| 1 detection, crops, verification | [pinnularia-ferrophila-detection](https://github.com/DagmarBudd/pinnularia-ferrophila-detection) |
| 2 The Landmark Maker | [thelandmarkmaker](https://github.com/DagmarBudd/thelandmarkmaker) |
| 3 analyses (R, Python, PAST) and this documentation | [pinnularia-ferrophila-analyses](https://github.com/DagmarBudd/pinnularia-ferrophila-analyses) |

Data (photos, labels, model weights, crops, landmark files, R outputs): Zenodo, [10.5281/zenodo.25075548](https://doi.org/10.5281/zenodo.25075548) (without the ČGS chemistry, see `data_availability.md`).

## 1. Environments and versions

| Part | Environment | Versions used | Where the versions are recorded |
|---|---|---|---|
| 1 detection | Google Colab, GPU T4 (02–04), CPU (00, 01, 05); Python 3.13.16 | `ultralytics==8.4.61` (pinned in 02, 03, 04), torch 2.14.1, OpenCV 4.14.0 | `runs/<RUN>/environment.json`, `crop_meta.json` |
| 2 Landmark Maker | Google Colab (GPU for 01) | `ultralytics==8.4.61` (pinned in 01 and R1), SAM checkpoint `sam_l.pt` | `output/<SET>/run_meta.json`: parameters, hash of `code/`, Python / NumPy / OpenCV / SciPy / torch / ultralytics versions, GPU, SHA1 of the SAM checkpoint (`manifest.env_versions`) |
| tpsDig2 / tpsRelw | Windows | tpsDig2 2.32 (64 bit), tpsRelw 1.75 (alpha = 0, no sliders) | – |
| 3 R, step 3 | R 4.5.1, Windows x64 | geomorph 4.1.1, RRPP 2.2.0, shapes 1.2.8 | console log `3. Symmetry_R/Vypis_konzola.txt` |
| 3 R, steps 5–7 | R 4.5.1, Windows x64 (same computer) | geomorph 4.1.2, RRPP 2.2.6, shapes 1.2.8, MASS 7.3.65 (5, 6) | step 6: `outline_error_log.txt`; step 7: header of `log_shape_analyses.txt` + `sessionInfo()`; step 5: no log (see §4) |
| 3 Python A0–A13 | Google Colab, Python 3.13.18 | NumPy 2.4.6, SciPy 1.16.3, pandas 2.2.3, Matplotlib 3.10.0; statsmodels, openpyxl (versions not recorded) | not written by the notebooks (see §4) |
| PAST | PAST 4.11 (June 2022) | – | `past/README.md` |

`environment/` lists the same versions as install files.

## 2. Seeds and random steps

| Step | Seed / rule | Effect |
|---|---|---|
| 01 train/val split | `SEED = 42`; stored in `split_assignment.csv`, never redrawn | an image keeps its split in every round |
| 02 training | `SEED = 42` for active-learning rounds; final model `r5_v3` = seed **2** (6 runs: n/s × seeds 42, 1, 2) | seed is in `runs/<RUN>/args.yaml` |
| 03 active learning | `SEED = 42` | which pool images are scored and which random ones are picked |
| 05 random selection | `SEED = 2026`, `N_PER_LOC = 30` | folder `verified_random_seed2026_n30` |
| Landmark Maker blinding | seed derived from `SET_NAME` + stage (02, 03 CW, 03 CCW, 04 each own order) | same order after a restart; seeds in `run_meta.json` |
| R `bilat.symmetry` (steps 5, 6) | `seed = 2026`, default `iter` = 999 permutations | identical p-values in every run |
| R step 7 | `seed = 2026`, `iter = 999` | identical p-values |
| R tests (`test_*.R`, `check_id_order.R`) | `set.seed(1)`, `seed = 1` | synthetic data only |
| A4 rarefaction | `RARE_SEED = 1` | `sens_loc_rare30` |
| A5, A13 | `SEED = 1`; 9,999 permutations, 1,999 bootstrap; exact Spearman p for n ≤ 9 | identical permutation p and CIs |

Training ran with `deterministic: true` (args.yaml), but GPU training is still not guaranteed bit-for-bit identical across hardware and driver versions. Re-training gives close, not identical
metrics; the weights of `r5_v3` are the reference (see `data_availability.md`).

## 3. Frozen states

Each step is closed before the next one starts. After these points the inputs were never changed:

1. **Verification table** of part 1 (`crops/verified/pinnularia_ferrophila_r5_v3/verification.csv`), from
   10 Nov 2026. Notebook 04 refuses to overwrite crops once verification exists.
2. **Set `expert_n30`** imported into the Landmark Maker with SHA1 of every file (`input_manifest.csv`).
3. **Export `gross_only`** of 11–12 Nov 2026 (= raw clicks of 03 + Fixator fixes > 6 px).
4. **R run v2** of 16–17 Nov 2026.

## 4. Known gaps (state them if asked)

| # | Gap | Consequence | What to do before publishing |
|---|---|---|---|
| G1 | Parameter cells in the notebooks keep the **last edited** values, not always the final run (e.g. `02_training_v7` shows `ROUND = 1, VER = 1, SEED = 42`; `03_active_learning_v7` shows `ROUND = 2`) | a reader cannot see the final settings from the notebook alone | the final settings are in the tables of the README of pinnularia-ferrophila-detection (§9) and in `runs/*/args.yaml`; keep it that way or add a `final_run_parameters.yaml` |
| G2 | The final model was chosen as the best of 6 runs **on the same validation set**; no separate test set | reported mAP is slightly optimistic | state it in the thesis; do not present it as test performance |
| G3 | Python packages of A0–A13 and of the Landmark Maker are not pinned (only `ultralytics` is); the Landmark Maker records its versions in `run_meta.json`, A0–A13 record none | a later Colab image may change numbers in the last digits | install `environment/requirements_postprocessing.txt`; for a strict rerun use the versions in §1 |
| G4 | `object_symmetry.R` does not write package versions; the versions of step 5 were confirmed by the author. The R README of 16 Nov lists RRPP **2.2.5** for step 5, the summary notes list **2.2.6**, the log of step 7 prints **2.2.6.9000** (development build) | the version of RRPP in step 5 is not documented by a file | rerun step 5 once with `sessionInfo()` appended, or report "RRPP 2.2.6" as confirmed by the author and keep the log of step 7 |
| G5 | Step 3 ran on another package installation (geomorph 4.1.1, RRPP 2.2.0) than steps 5–7 | none for the results (step 3 uses no RRPP permutation tests) | report the versions of step 3 separately (appendix) |
| G6 | All paths are Colab / Google Drive (`/content/drive/MyDrive/...`) or Windows (`D:/DP_FINAL/...`) | the code does not run elsewhere without editing the path cells | each notebook sets its paths in the first cells only; R functions take the folder as an argument |
| G7 | Outline error (step 6) measures manual-check variability, not image error: SAM is very stable to shifted prompts (0.2 px on 3 test valves) | the outline error is a lower bound | state it as a limitation (one sentence in Methods) |
| G8 | Digitization error covers only the 6 internal points; the outline and apices are identical in CW and CCW | `FA_to_ME` at landmarks 8–37 is inflated | report it descriptively only (see `R/README.md` of pinnularia-ferrophila-analyses) |

## 5. Paths

| Part | Root | Set in |
|---|---|---|
| 1 | `MyDrive/pinnularia_ferrophila_project/` | `DRIVE` in the first cell; all other paths from `config.get_paths()` |
| 2 | `MyDrive/thelandmarkmaker_project/` | `ROOT`, `SET_NAME` at the top of every notebook |
| 3 R | `D:/DP_FINAL/<n. Step>/` | argument of each R function (`object_symmetry(folder)`, ...) |
| 3 Python | `MyDrive/Diploma thesis/` (`LMM_ROOT`, `POST_ROOT`, `INPUT`) | first code cell of each notebook |
