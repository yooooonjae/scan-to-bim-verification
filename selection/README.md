# Joint Wall Selection for Scan-to-BIM Verification under Ambiguous Correspondence

Yoonjae Seo · [Study snapshot v1.0](https://github.com/yooooonjae/scan-to-bim-verification/tree/wall-selection-v1.0) · [Download code and tables](https://github.com/yooooonjae/scan-to-bim-verification/archive/refs/tags/wall-selection-v1.0.zip)

This directory contains the code, example and numerical summaries for the wall selection study. The table and figure numbers below follow this manuscript. The older wall verification study has a separate archive and is not required for these checks.

## Check the main findings

In the extracted snapshot, run these commands from the directory containing this README. If you cloned the repository's main branch, enter the selection directory first. The check uses the Python 3.12 standard library and runs offline.

    python3 -B analysis/verify.py

For 20 primary reconstructions, joint selection secures 1,890.853 m of excess at the 10% budget. The gains over one allocation and individual ranking are 62.230 m and 19.007 m. One reconstruction accounts for 18.811 m of the latter gain. The six additional exports are analyzed separately. Files generally record lengths in millimeters. Surface areas are in square meters.

## Locate a result

| Manuscript item | What to check | Inputs and code |
| --- | --- | --- |
| Table 1 | Recovery of the edited span | [Controlled substitutions](analysis/results/controls.csv) and [edit procedure](analysis/study.py) |
| Table 2 | Ambiguity by building | [Field comparisons](analysis/results/field.csv) and [verifier](analysis/verify.py) |
| Table 3 | Matching parameter sensitivity | [Field settings](analysis/results/field.csv) and [matching rules](analysis/intervals.py) |
| Table 4 | Review budgets and guarantees | [Primary results](analysis/results/budgets.csv), [six further exports](analysis/results/additional.csv) and [independent optimum](analysis/results/cut.csv) |
| Fig. 1 | Why the best pair can exclude the best single wall | [Three-wall example](examples/wall_pair.py) |
| Fig. 2 | CRAS Lab lists | [Additional exports](analysis/results/additional.csv) and [projection code](analysis/cras_views.py) |
| Fig. 3 | Admissible residuals for two pairs | [Pair endpoints](analysis/results/pairs.csv) and [projection checks](analysis/case_views.py) |
| Fig. 4 | Exact and sampled review decisions | [Threshold sweep](analysis/results/profile.csv) and [order comparisons](analysis/results/reorders.csv) |
| Fig. 5 | Gain in guaranteed length and change in surface area | [Budget results](analysis/results/budgets.csv) and [plotting code](analysis/figures.py) |
| Fig. 6 | Four replacements and one retained wall in Vigo | [Five-wall data](analysis/results/vigo_group.csv) and [selection checks](analysis/case_views.py) |

The [group certificate](analysis/results/screen.csv), [uniqueness test](analysis/results/ties.csv) and [independent edit cases](analysis/results/external.csv) address the remaining comparisons. The [reproduction guide](analysis/README.md) defines the columns, matching parameters and external input requirements.

## Run the example and independent tests

    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install -r analysis/requirements.txt
    python3 -B examples/wall_pair.py
    python3 -B analysis/tests.py
    python3 -B analysis/test_budgets.py
    python3 -B analysis/figures.py build/figures

In the example, copies A and B compete for the same 4 m of reference wall. Wall C has no match. Reviewing C alone guarantees 3 m. Reviewing A and B together guarantees 4 m. Keeping C and adding one copy still guarantees just 3 m.

The figure command regenerates Figs. 1, 4 and 5 from the public files. Figs. 2, 3 and 6 need separately rendered views. The [input guide](analysis/README.md) explains how to regenerate them with authorized geometry. Raw scans, IFC files, rendered images, article files and project-specific review lists are excluded.

## Apply the method to another model

Use aligned IFC models and new output directories. The second command selects six walls. Generated reports may contain project identifiers.

    python3 -B analysis/intervals.py reference.ifc candidate.ifc reports/intervals
    python3 -B analysis/budget.py reference.ifc candidate.ifc 6 reports/six --screen

For the upstream reconstruction methods cited in the paper, see the [separate verification archive](https://github.com/yooooonjae/scan-to-bim-verification/tree/wall-verification-v2.0).
