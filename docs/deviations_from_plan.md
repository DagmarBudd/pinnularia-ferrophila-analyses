# Deviations from the original project plan

## Repositories

| Part | Repository |
|---|---|
| 1 detection, crops, verification | [pinnularia-ferrophila-detection](https://github.com/DagmarBudd/pinnularia-ferrophila-detection) |
| 2 The Landmark Maker | [thelandmarkmaker](https://github.com/DagmarBudd/thelandmarkmaker) |
| 3 analyses (R, Python, PAST) and this documentation | [pinnularia-ferrophila-analyses](https://github.com/DagmarBudd/pinnularia-ferrophila-analyses) |

Data (photos, labels, model weights, crops, landmark files, R outputs): Zenodo, [10.5281/zenodo.25075548](https://doi.org/10.5281/zenodo.25075548) (without the ČGS chemistry, see `data_availability.md`).

The thesis project started with a planned pipeline. The code changed during the work. Where the plan and
the code differ, **the code is what produced the results**. This table lists every difference.

| # | Original plan | What the code does |
|---|---|---|
| 1 | ~8 localities × ~20 individuals (~160 valves) | **8 samples from 6 localities × 30 = 240 valves** (Farská kyselka and Číhaná sampled twice). 160 valves only in the first, superseded version (`archive/`). |
| 2 | ~80 photos | 80 photos only in active-learning round 1; 200 annotated photos after 5 rounds; crops from the whole pool (547 photos, 515 with a candidate crop). |
| 3 | Grayscale + CLAHE shared by training and inference | True, but **only for the detector** (`image_utils.preprocess_grayscale_clahe`, clip 2.0, grid 8). Crops, outlines and landmarks use the original colour photos. |
| 4 | Active learning: predict → correct → retrain the previous model | Every round is trained **again from COCO weights** on all annotated data (`START_FROM = 'coco'`), so rounds differ only by data. Selection: 20 most uncertain (max 4 per locality) + 10 random images per round. Final model `r5_v3`, chosen from 6 runs. |
| 5 | Apical axis horizontal | Apical axis **vertical** (window 384 × 1088 px). Polarity from the apex clicks; deflected raphe on the right (180° turn, never a mirror). |
| 6 | Outline and measurement by classical CV in the box (adaptive threshold, saturation mask, morphology) | The classical method exists (`crop_utils.measure_shell`), but in the final run the angle comes from the YOLO box (`angle_from_box`) and length/width from manual clicks. **The outline for landmarks is from SAM**; classical segmentation is only a fallback in `outline.py`. |
| 7 | Landmarks in tpsDig2 (manual) / ml-morph (automatic) | Own tool *The Landmark Maker*. **ml-morph was not used**; tpsDig2 only for the visual check of the export. |
| 8 | geomorph: GPA with sliding semilandmarks, PCA, Procrustes ANOVA, deformation grids, `bilat.symmetry` | Semilandmarks are **not slid** (sensitivity in `check_sliding*.R`). Main analysis: `bilat.symmetry` with object symmetry + PD and CS (step 5); PCA, allometry and TPS grids in step 7; sym/asym decompositions and tpsRelw in the appendix. Statistics against the environment in Python (A5); PAST only as a check. |
| 9 | Development edge detection → Otsu → saturation masks → YOLO | Notebooks with edge detection are not among the project files, so this cannot be shown from code. Traces: Otsu and saturation mask in `crop_utils.measure_shell`, Otsu fallback in `outline.py`. |
| 10 | Measurements in µm | True from the clean run on (0.0642 µm/px, `SCALE` in `.tps`, so CS is in µm). The first version was in pixels. |
