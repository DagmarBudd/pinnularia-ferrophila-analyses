# Pipeline overview

## Repositories

| Part | Repository |
|---|---|
| 1 detection, crops, verification | [pinnularia-ferrophila-detection](https://github.com/DagmarBudd/pinnularia-ferrophila-detection) |
| 2 The Landmark Maker | [thelandmarkmaker](https://github.com/DagmarBudd/thelandmarkmaker) |
| 3 analyses (R, Python, PAST) and this documentation | [pinnularia-ferrophila-analyses](https://github.com/DagmarBudd/pinnularia-ferrophila-analyses) |

Data (photos, labels, model weights, crops, landmark files, R outputs): Zenodo, [10.5281/zenodo.25075548](https://doi.org/10.5281/zenodo.25075548) (without the ČGS chemistry, see `data_availability.md`).

## 1. Data flow

```
PHOTOS  pool/<sample>/*.jpg  (547 photos, 8 samples)
  │
  ├─ PART 1  pinnularia-ferrophila-detection  (Colab; Drive folder pinnularia_ferrophila_project)
  │    00 orientation + near-duplicate report (dHash)
  │    01 grayscale + CLAHE, persistent train/val split (by locality, twins kept together)
  │    02 YOLOv8 training (from COCO weights every round)        ┐ 5 active-learning
  │    03 active learning: 20 uncertain + 10 random images      ┘ rounds, 200 annotated photos
  │    04 crops with the final model r5_v3: angle from the box, rotation about the valve centre,
  │       fixed 384 x 1088 px window, NO resize; flags only, nothing dropped
  │    05 manual verification: accept/reject, apex clicks, raphe side (180° turn), deformation,
  │       expert pick; expert selection (30 per sample) and seeded random selection
  │    OUT  crops/verified_expert/<sample>/*.png + selection.csv
  │
  ├─ PART 2  thelandmarkmaker  (Colab; Drive folder thelandmarkmaker_project)
  │    00 import + freeze (SHA1) + blind codes        → input/<SET_NAME>/
  │    01 SAM outline (prompts on the apex-click axis) → 62 outline points (2 apices + 2 x 30)
  │    02 outline check (blinded, random order)
  │    03 6 internal points, CW session and a separate CCW session (another day)
  │    04 Fixator: CW vs CCW, only gross errors re-clicked
  │    05 measurement error from the RAW clicks of 03 (Procrustes ANOVA, ICC)
  │    06 export: CCW reordered to CW, mean of replicates, ALL + one folder per sample
  │    OUT  output/expert_n30/06_export_r/gross_only/{ALL,<sample>}/cw.tps, ccw_as_cw.tps, mean.tps, specimens.csv, ...
  │    replicate_outline/ R1–R3: second, independent outline of all 240 valves → R step 6
  │
  ├─ (manual)  tpsDig2 2.32: visual check of the export, valve by valve
  │
  └─ PART 3  pinnularia-ferrophila-analyses
       R  step 3   symmetrize_* (sym/asym, D2), check_sliding*      input mean.tps
          step 4   tpsRelw (manual, visual check of the axes)
          step 5   object_symmetry.R: bilat.symmetry (individual / DA / FA / error), PD, CS, ED   input cw.tps + ccw_as_cw.tps
          step 6   outline_replicate.R: outline measurement error     input R_input/ from replicate_outline
          step 7   shape_analyses.R: allometry, shape PCA, disparity  input mean.tps
       Python A0–A13: chemistry tables, statistics (A5 = primary source of all statistics in the thesis), figures
       PAST 4.11: the same univariate tests as A5, independent check (18–19 Nov 2026)
```

## 2. Files passed between the parts (contracts)

| From → to | File | Content | Defined in |
|---|---|---|---|
| 1 → 2 | `crops/verified_expert/<sample>/*.png` | crops, original colour, 384 x 1088 px, apical axis vertical, deflected raphe on the right | `04_crop_v7`, `05_verification_v7` |
| 1 → 2 | `selection.csv` | one row per selected valve: identity, selection type, apex and width clicks **in crop pixels**, length/width in px and µm, deformation flags, angle, confidence | `verif_utils.SELECTION_COLUMNS` |
| 1 → 3 (A9) | `verification.csv` | one row per reviewed crop (status, reason, raphe flip, expert pick, clicks in photo coordinates) | `verif_utils` |
| 2 → 3 | `cw.tps`, `ccw_as_cw.tps` | 68 landmarks per valve, CW replicate and CCW replicate reordered to CW; `ID=<sample>__<crop>`, `SCALE=0.0642` | `export_r.py`, `scheme.py` |
| 2 → 3 | `mean.tps` | mean of CW and CCW per valve | `export_r.py` |
| 2 → 3 | `specimens.csv` | metadata per valve: sample, length/width in µm, deformed | `export_r.py` |
| 2 → 3 | `sliders.csv`, `sliders_tpsrelw.nts` | outline as one closed curve, apices fixed (used only by `check_sliding*.R` and tpsRelw) | `export_r.py`, `tpsrelw_sliders.py` |
| 3 R → Python | `5. Object_symmetry_R/<folder>/object_symmetry/*.txt` | `proc_dist_symm.txt` (PD), `centroid_size.txt`, `anova_object_symmetry.txt`, `euclidean_distances_FA.txt`, ... | `object_symmetry.R` |

### Landmark scheme (68 points, `ORDER = internal_first`)

* **CW:** 1–6 = HP, raphe_top, raphe_bot, DP, DL, HL; 7 = apex_top; 8–37 = R1..R30 (right margin, top
  to bottom); 38 = apex_bot; 39–68 = L1..L30 (left margin, bottom to top).
* **CCW:** 1–6 = HL, raphe_top, raphe_bot, DL, DP, HP; 7 = apex_top; 8–37 = L1..L30; 38 = apex_bot;
  39–68 = R1..R30. Export 06 reorders CCW to CW; coordinates are never changed.
* HP/HL/DP/DL = first stria of each quadrant (type II); raphe_top/bot = proximal raphe ends (type I);
  apices = intersection of the PCA axis with the outline; 60 outline semilandmarks equidistant between the
  apices. Semilandmarks are **not slid** in any analysis.
* Pairs for the side ↔ side mirror: HP–HL, DP–DL, R_k–L_(31−k) (`LM_pairs_left_right.txt`).
* TPS y = (image height − 1) − image y. Orientation: deflected raphe on the right for every valve.

## 3. Folder layout of part 3

The R scripts expect a local folder (used: `D:/DP_FINAL`), the Python notebooks the same numbered
folders on Google Drive (`MyDrive/Diploma thesis/`):

```
1. landmarks/            export of part 2 (06_export_r/gross_only), ALL/ + <sample>/ + img/
2. tpsDig/               visual check in tpsDig2
3. Symmetry_R/           step 3; ALL/ and <sample>/ with mean.tps (+ sliders.csv)
4. tpsRelw/              step 4 (manual)
5. Object_symmetry_R/    step 5; ALL/ and <sample>/ with cw.tps, ccw_as_cw.tps, LM_pairs_*.txt
6. Outline_replicate_R/  step 6; R_input/ from replicate_outline R3
7. Shape_R/              step 7
8. Postprocessing/       notebooks A0–A13, each writes into its own subfolder
Pin.fer_lokality-chemismus.xlsx   chemistry of the localities (NOT in this repository, see data_availability.md)
```

> Naming note: the R README of 16 Nov 2026 calls folder 1 `1. Digitalization_part`; the postprocessing
> notebooks use `1. landmarks`. The content is the same export. Older notes call the outline replicate
> folder `8.`; the final number is `6.`.

## 4. Which code produced which result

| Result in the thesis | Produced by |
|---|---|
| detector metrics (mAP50, AP50 of *P. ferrophila*), choice of `r5_v3` | `02_training_v7` → `runs/*/results.csv`, `metrics_log.csv` |
| counts of crops, photos, rejections, raphe flips | `05_verification_v7` (`verification.csv`), printed by A9 section 5 |
| digitization error (ME %, ICC) | `05_measurement_error` (Landmark Maker) |
| Procrustes ANOVA of object symmetry, PD, CS, FA | R step 5 (`object_symmetry.R`) → A8, A10 tables and figures |
| outline measurement error | R step 6 (`outline_replicate.R`) |
| allometry, shape PCA, disparity | R step 7 (`shape_analyses.R`) |
| sym/asym decompositions, D2, sliding sensitivity (appendix) | R step 3 |
| KW / MW tests, CS–PD regression, Spearman with the environment, regressions, sensitivity variants | **A5** (A4 prepares the inputs) |
| locality table, chemistry classes | A0, A1 |
| pairwise table, correlation heatmaps | A6, A7 |
| raphe offset, clutter sensitivity, chemistry PCA × morphology | A11, A12, A13 |
| valve plate, landmark figure, pipeline histograms | A2, A3, A9 |
