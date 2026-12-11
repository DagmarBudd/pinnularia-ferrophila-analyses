# Data availability

## Repositories and data

| Part | Repository |
|---|---|
| 1 detection, crops, verification | [pinnularia-ferrophila-detection](https://github.com/DagmarBudd/pinnularia-ferrophila-detection) |
| 2 The Landmark Maker | [thelandmarkmaker](https://github.com/DagmarBudd/thelandmarkmaker) |
| 3 analyses (R, Python, PAST) and this documentation | [pinnularia-ferrophila-analyses](https://github.com/DagmarBudd/pinnularia-ferrophila-analyses) |

All three repositories and the data package on Zenodo are public from the submission of the thesis.
Zenodo DOI: [10.5281/zenodo.25075548](https://doi.org/10.5281/zenodo.25075548).

The repositories contain the code, the documentation and small text logs. The data package on Zenodo contains:

| Data | Part |
|---|---|
| Photographs (547), YOLO labels, train/val split | 1 |
| Training runs incl. the weights of the final model `r5_v3` | 1 |
| Crops, verification, expert and random selection | 1 |
| Landmark files (`.tps`), export for R (`06_export_r/gross_only/`), measurement error, outline replicate | 2 |
| Outputs of the R steps 3–7 and of the notebooks A0–A13, **without the ČGS data** (see below) | 3 |

## Chemistry of the Czech Geological Survey (ČGS)

Part of the ion and trace-element chemistry of the localities comes from analyses of the Czech Geological
Survey (ČGS) that are **not yet officially published**. In the thesis and in these repositories they are used
only as long-term means and ranges per locality, and test statistics computed from them (rs, p, H, …) are given;
no single ČGS measurement is shown.

**Current state:** the ČGS data are **not included** in the repositories or in the Zenodo package:

* the chemistry file of the localities and every file or sheet marked `INTERNAL` (outputs of A1, A4, A5) are
  left out (`.gitignore` blocks them);
* comments and markdown in A0, A1 and A4 that quoted single analyses or ranges including ČGS measurements were
  rewritten without numbers (10 Dec 2026), and the notebooks that read chemistry (A0, A1, A4, A5, A6, A10, A13) are stored without outputs;
* the notebooks A0, A1 and A4 therefore cannot be run by a third party at present; all other analyses can be
  reproduced from the Zenodo data.

**After the official publication of the ČGS data** they will be added here and to the Zenodo package (as a new
version), with the corresponding citation of the ČGS publication.

**Until then** the data can be provided on reasonable request (for example for the review of the thesis), at the
discretion of the author and in agreement with ČGS. Contact: Dagmar Marguerite Budd,
ORCID [0009-0000-9775-3583](https://orcid.org/0009-0000-9775-3583), GitHub [DagmarBudd](https://github.com/DagmarBudd).
