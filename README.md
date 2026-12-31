# Scan-to-BIM wall verification and selection

Two studies use the same reconstructed buildings to answer different questions. Each directory contains its own instructions, analysis code and checksums.

| Question | Study | Pinned version |
| --- | --- | --- |
| Which walls should a reviewer check when several matches are equally good? | [Joint wall selection](selection/) | [wall-selection-v1.0](https://github.com/yooooonjae/scan-to-bim-verification/tree/wall-selection-v1.0) |
| Where can surface agreement conceal reconstruction errors? | [Reconstruction verification](verification/) | [wall-verification-v2.0](https://github.com/yooooonjae/scan-to-bim-verification/tree/wall-verification-v2.0) |

## Check the selection results

Run this from the repository root with Python 3.12. The summary checks require only the standard library and no downloads.

    python3 -B selection/analysis/verify.py

To run the [three-wall example](selection/examples/wall_pair.py), install the [selection dependencies](selection/analysis/requirements.txt) in a virtual environment. At a budget of one wall, the example selects C. At a budget of two, it selects A and B together.

    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install -r selection/analysis/requirements.txt
    python3 -B selection/examples/wall_pair.py

The [reproduction guide](selection/analysis/README.md) explains the [threshold sweep](selection/analysis/results/profile.csv), [budget comparisons](selection/analysis/results/budgets.csv) and [five-wall example](selection/analysis/results/vigo_group.csv). The [selection overview](selection/) includes instructions for comparing your own IFC pair.

## Find the earlier experiments

The original S1 records and S3 extensions are together under [verification/](verification/). On the current main branch, enter that directory before running the original commands. The pinned v2.0 tag retains all original root paths.

    cd verification
    python3 -B verify.py --solve
    python3 -B S3/verify_new.py .

| Earlier material | Location |
| --- | --- |
| S1 claims and recorded quantities | [Index](verification/claims.csv) and [data](verification/data/) |
| S3 tests and table crosswalk | [Guide](verification/S3/README.md) and [crosswalk](verification/S3/crosswalk.csv) |
| IFC solid repair and floorplan transfer | [Extended procedures](verification/S3/extension/README.md) |
| Survey and pipeline comparisons | [ISPRS](verification/isprs/README.md) and [Cloud2BIM](verification/comparison/README.md) |

## Access to input data

The checks above operate on numerical records. Full geometry replay requires separately obtained inputs. Consult the data credits and provider terms in each study guide. No original scans, provider IFCs or manuscripts are distributed with the wall selection release.
