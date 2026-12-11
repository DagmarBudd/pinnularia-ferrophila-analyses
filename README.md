# Valve shape, asymmetry and allometry of *Pinnularia ferrophila*: analyses

Part 3 of the workflow of the Master's thesis **Phenotypic Plasticity of the Diatom *Pinnularia ferrophila* in Iron-Rich Mineral Springs** (Dagmar Marguerite Budd, Faculty of Science, Charles University, Prague, 2026). This repository also holds the documentation of the whole workflow (`docs/`).

## Repositories

| Part | Repository |
|---|---|
| 1 detection, crops, verification | [pinnularia-ferrophila-detection](https://github.com/DagmarBudd/pinnularia-ferrophila-detection) |
| 2 The Landmark Maker | [thelandmarkmaker](https://github.com/DagmarBudd/thelandmarkmaker) |
| 3 analyses (R, Python, PAST) and this documentation | [pinnularia-ferrophila-analyses](https://github.com/DagmarBudd/pinnularia-ferrophila-analyses) |

Data (photos, labels, model weights, crops, landmark files, R outputs): Zenodo, [10.5281/zenodo.25075548](https://doi.org/10.5281/zenodo.25075548).

Input: the landmark export of part 2 (`06_export_r/gross_only/`, 240 valves, ALL + 8 samples) and, for the
statistics against the environment, the chemistry of the localities.

**Data availability.** The repositories and the Zenodo data are public. The chemistry from the Czech Geological
Survey (ČGS) is **not included yet**, because it has not been officially published; it will be added here and on
Zenodo with the corresponding citation after its official publication. Until then it can be provided on reasonable
request (e.g. for the review of the thesis), at the discretion of the author and in agreement with ČGS.
Details: [`docs/data_availability.md`](docs/data_availability.md).

```
R/                 steps 3, 5, 6, 7 (geomorph)            → README: R/README.md
postprocessing/    notebooks A0–A13 (Python, Colab)       → README: postprocessing/README.md
past/              PAST 4.11 as an independent check      → README: past/README.md
docs/              pipeline_overview, reproducibility, deviations_from_plan, data_availability
environment/       Python and R package versions
logs/              console logs of the final R runs
helpers/           notebooks that only draw figures (map, tpsRelw grids) → README: helpers/README.md
```

## Order of work

```
1. landmarks (export of part 2) ──► 2. tpsDig (visual check)
        │
        ├─► R step 3  symmetrize_top_bottom / _left_right / _D2, check_sliding*     (appendix)
        │       └─► step 4 tpsRelw (manual, visual check of the PC axes)
        ├─► R step 5  object_symmetry + checks                                       (main result)
        │       └─► R step 6  outline_replicate (needs object_symmetry.R and the replicate outline of part 2)
        ├─► R step 7  shape_analyses (input 3. Symmetry_R/ALL/mean.tps)
        │
        └─► Python   A1 → A4 → A5 → A6, A7, A10, A12, A13
                     A0, A2, A3, A8, A9, A11 independently
                     (A4, A8, A10 read the outputs of R step 5)
```

## What is measured

| Quantity | Definition | Units | Produced by |
|---|---|---|---|
| **CS** | centroid size of the 68-point configuration (mean of CW and CCW) | µm (`SCALE` = 0.0642 µm/px) | R step 5 (`centroid_size.txt`), A4 |
| **PD** | Procrustes distance of a valve from its own symmetrized shape (both axes) = overall deviation from biradial symmetry | Procrustes units | R step 5 (`proc_dist_symm.txt`) |
| **FA** | fluctuating asymmetry per valve: mean over the 30 landmark pairs (8–37) of the Euclidean distance between the valve's left–right asymmetry and the sample mean asymmetry (DA removed; includes digitization error), from the per-sample runs | Procrustes units (A4); µm in A8 | R step 5 per sample (`euclidean_distances_FA.txt`), A4 |
| **DA** | directional asymmetry (mean left–right difference) | Procrustes units | R step 5 ANOVA |
| Procrustes ANOVA | individual / DA / FA / error (CW vs CCW) of object symmetry | Rsq, MS, F; permutation p for DA and FA | R step 5, tables A8, A10 |

Report Rsq(FA) and Rsq(DA) only within a sample; compare samples with absolute measures (FA in µm, PD,
MS(FA)). For the individual term report only Rsq and F. Details: `R/README.md`, "How to read the results".

## Design notes a reader should know

* **Units of analysis.** 240 valves in 8 samples from 6 localities. Chemistry exists per locality, so tests
  against the environment run on **localities (n = 6, exact p)**; the 8 samples are a supplement with
  `p_perm_loc` (both samples of a locality permuted together). Valve-level tests (KW, MW, CS–PD) are
  between samples and do not use the chemistry.
* **Multiple testing.** Spearman tests are split into an a priori family (conductivity, pH, Na, Cl, As, Fe) and
  an exploratory family, each with FDR and Bonferroni; FA has its own families. A13 has its own families.
* **Sensitivity variants** (A4 `sens_*`, tested in A5): other chemistry rules, Číhaná split by micro-habitat,
  equal numbers of valves, sampling-day values, size residuals, leave-one-locality-out.
* **Measurement error.** Digitization error (CW vs CCW, 6 internal points; Landmark Maker 05 and R step 5) and
  outline error (R step 6) are estimated separately. Clutter at the margin is checked in A12.
* **No sliding.** Semilandmarks are equidistant and never slid; `check_sliding*.R` shows the effect (appendix).

## Licence

Code: MIT (`LICENSE`). Data on Zenodo: CC BY 4.0.
