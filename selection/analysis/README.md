# Reproducing the wall selection study

Analysis materials for *Joint Wall Selection for Scan-to-BIM Verification under Ambiguous Correspondence* by Yoonjae Seo. This release contains selection algorithms, verification scripts, generated test cases and numerical summaries. It excludes source geometry, rendered images, project correspondence and manuscripts. The primary counts pool alternative reconstructions of the same buildings.

## Checks without provider files

Run the following commands from this directory in a working copy. Python 3.12 suffices for the first command. Use normal Python assertions. The remaining commands use the versions in requirements.txt, tested on Python 3.12.16.

    python3 -B verify.py
    python3 -m pip install -r requirements.txt
    python3 -B tests.py
    python3 -B test_budgets.py
    python3 -B figures.py regenerated_figures

The verifier checks the saved numbers, including Tables 1–4 and the inputs to Figs. 3–6. This verifies summaries, without reconstructing source geometry. Fig. 1 is a constructed example. The tests use ten geometric assertions, 100 geometric comparisons to independently assembled linear programs, 200 random bipartite networks with 3,336 marginal endpoint solves, and additional degenerate cases. Independent refers to the optimization formulation. The optimizers use SciPy interfaces. The additional list test compares 5,116 subsets across 100 other networks against linear programs with total credit fixed, testing the exact tie rule and both search paths. The independent cut formulation on exports shares axis extraction and eligibility with the main algorithm.

## Check another IFC pair

Supply two nonempty models in matching world coordinates. The output directory must be new.

    python3 -B intervals.py reference.ifc candidate.ifc report --radius 150 --step 100 --angle 10

The report contains a JSON summary and two local CSVs. All lengths are integer millimeters. Each side has its own group labels. A group label is the smallest zero-based wall index in that component. Object and group labels depend on input order. Match objects by GlobalId when comparing runs. Group totals and shared amounts repeat on every member row, so count each group once. Output files for your own models can contain identifiers. Keep them within the scope of the project permissions.

* lower and upper delimit the attainable residual of this wall over all maximum flows. one is the residual returned by the particular solver allocation.
* With threshold t, lower > t requires an individual check, upper <= t cannot trigger this check, and lower <= t < upper calls for reviewing alternative allocations. This is not a determination of construction error.
* group_mm is the total residual of that group. shared is the portion left after subtracting all individual minima. They are not additive quantities.
* For the entire comparison R and P are reference and candidate spans, M is maximum credit, D and X are deficit and excess, H is the smaller residual, and pooled is the relaxed H0. D_near and X_near count spans without any eligible partner. H_near in the older stress table is their minimum and is unused. Compute H0 as min(R,P) minus min(R-D_near,P-X_near).

## Select a fixed number of candidate walls

    python3 -B budget.py reference.ifc candidate.ifc 14 queue --radius 150

Replace 14 with a positive integer no larger than the candidate count. The output directory must be new. inspect.csv marks the selected rows. summary.json contains the exact joint interval for the list. Its floor may exceed the sum of selected individual minima. A slot counts an object and makes no assumption about time. Scores are conditional on the graph. The exact search is exponential in the worst case. File order breaks tied optima and can change selected identities. This command uses 100 mm bins, an acute angle threshold of 10 degrees and half-height overlap. Keep files with GlobalIds local.

## Replay from source IFCs

The provider files and original exports are required for this step. Check SHA-256 and wall counts against results/control_inputs.csv and results/field_inputs.csv. Outputs of new reconstructions can have different file hashes or identifiers. Exact replay of the reported order experiment requires the same wall order and solver version. Keep the bundled results unchanged. Use a different output directory for recalculations.

    mkdir -p replay
    python3 -B study.py controls SUM4Re replay
    python3 -B stress.py SUM4Re replay
    python3 -B study.py field MODELS PATCH BAND replay
    python3 -B reorders.py MODELS PATCH BAND replay
    python3 -B timing.py MODELS PATCH BAND replay
    python3 -B mesh_check.py MODELS PATCH BAND private_mesh
    python3 -B budget_study.py MODELS PATCH BAND private_mesh replay
    python3 -B closure.py MODELS PATCH BAND replay

SUM4Re holds Anoeta.ifc, Jolastokieta.ifc and Longyearbyen.ifc. The field roots each contain TUB1, TUB2, Fire-Brigade, UVigo, UoM and GM subdirectories. For each site MODELS contains ref.ifc, E.ifc and C.ifc. PATCH contains P.ifc. BAND contains B.ifc. The three roots may coincide. Use full-input, unrepaired outputs. The reference and candidate axes are fit directly in supplied coordinates.

* SUM4Re models are from [Balado Frías et al. (2026)](https://doi.org/10.5281/zenodo.23808860) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The controls modify extracted spans, locations, or object subdivisions. They do not alter the provider files.
* We acknowledge ISPRS WG IV/5 for the [indoor modeling benchmark](https://www.isprs.org/resources/datasets/benchmarks/IndoorModeling/Default.aspx). Obtain the scans and IFCs directly from the provider. Respect the research-use and redistribution restrictions.
* [Earlier verification archive](https://github.com/yooooonjae/scan-to-bim-verification/tree/wall-verification-v2.0) contains the upstream full-input reconstruction procedures and records. See isprs and S3/extension for geometry regeneration. That public revision predates the interval study. The current code begins at the IFC comparison step.

The mesh step needs Open3D 0.20.0, installed separately on the test platform. The private_mesh directory contains object identifiers and must stay private. Results are estimates from 4,096 samples per candidate wall per seed. The cut verifier uses the budgets in the bundled results/budgets.csv as reference values, solves an independent optimization and writes its own cut.csv. In the cut program z selects walls, y selects their bins and t pays for opposite bins. Maximize u·y minus v·t subject to sum(z) = k, y ≤ z for each bin and owner, and y ≤ t for each eligible edge. Only z is binary. The score agrees with the list optimum by the minimum cut theorem. Nodes are solver diagnostics and can vary.

## External replay

    python3 -B fetch_external.py provider
    python3 -B external.py provider replay

The optional download uses curl and about 1.1 GB. It fetches data only. Pinned sources are [BIM Edit Benchmark Dataset v1.0](https://huggingface.co/datasets/BIM-Edit/BIM-Edit/tree/0ae510bd21865def4e2c6145c1244f01a1e3bcb9), released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and [BIM-Edit-Tasks](https://huggingface.co/datasets/BIM-Edit/BIM-Edit-Tasks/tree/2dc6462bfab145ddf81b43e9954322855b8443dc). See [Nithyanantham et al. (2026)](https://arxiv.org/abs/2606.20146v3). No task text or provider models are included. The numerical summaries are derived from the files without modifying them. external_inputs.csv gives hashes and measurement counts in filename order. In external.csv old_file and new_file are zero-based row indices into that manifest. Each row represents the direct instruction for one directed pair, grouping other descriptions with the same before and after filenames. The counts refer to IfcWall observations. none indicates no positive score. top_targets counts edited observations among positive maxima.

## Records

The design note predates the interval measurements. The order sweep, timing and selected two-wall examples are exploratory follow-ups. controls.csv contains 149 balanced and 149 displaced-copy trials. The same split control is recorded for each corresponding pair. The clone is appended, and input reversal puts it first. stress.csv gives 60 simultaneous-edit designs plus three identities under three translations. field.csv contains six profiles on two sides of 24 comparisons. Each comparison's whole-graph totals are repeated for each side. Exclude TUB2 for the primary results. variable counts positive interval widths, switch counts intervals with zero lower and positive upper endpoints, and flips counts changes on reversing both lists.

reorders.csv reports four review thresholds. profile.csv tabulates thresholds from 0 to 3,000 mm. The two sample counts are the numbers of walls whose sampled minimum and maximum, respectively, exceed the threshold. They are not the smallest and largest number flagged in a single run. pairs.csv contains the largest shared residual among two-wall groups on each side in the primary comparisons, labeled A and B in input order. timing.csv gives separate in-memory timings in milliseconds. Verification of timing refers to these observations. New runtimes depend on hardware and load.

budgets.csv has 24 exports × four budgets × eight rules. The labels pair, five, ten and twenty mean two slots or the named percentage rounded up. The one, reverse, distance, near, lower, upper, wall_mm and joint rules are original flow, reversed flow, minimum-distance maximum flow, unmatched by eligibility, individual lower endpoint, upper endpoint, longest wall and exact joint selection. The one column always scores the list under the original flow. All per-list lengths are millimeters. additive sums individual minima. matched_slots gives intersection size with the joint list. extra_solves counts restricted subset flow solves for the entire set of budgets, repeated per row. radius100 and radius200 freeze the selected objects. surface and total are selected and export areas in square meters, with all for all eligible faces and numeric suffixes for strict distance thresholds in mm. replicate is the selected area above 100 mm using seed 84. Equal maximum flows can give different distance tie allocations across library versions. See extension_design.md for exploratory decisions.


## Views used in Fig. 2

The six CRAS Lab projections generated locally are derived illustrations of [Abreu et al. (2023), Indoor point cloud dataset for BIM related applications](https://doi.org/10.5281/zenodo.7948116), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The survey is voxelized, clipped at z = 1.35 m for display and shaded by elevation. The registered IFC reference and reconstruction C use the same orthographic camera. The two exchanged walls are drawn over the other surfaces to show occluded geometry. No view clipping is applied to the measurements.

To recreate these views from the research files, provide the CRAS folder described below, including vox.npy with the 25 mm survey centroids. With Open3D 0.20.0 installed run

    python3 -B cras_views.py MODELS/CRAS regenerated_views
    python3 -B cras_views.py MODELS/CRAS regenerated_views 4850

The script checks both IFC hashes and the two exact six-wall minima before rendering. To rerun the composition alone, figures.py reads the locally generated views/ directory and results/*.csv. The second invocation renders the two detail views from the same camera at higher resolution. The reference build uses the STIXGeneral font bundled with Matplotlib.

## Projections used in Figs. 3 and 6

The [ISPRS indoor modeling benchmark](https://www.isprs.org/resources/datasets/benchmarks/IndoorModeling/Default.aspx) was provided by ISPRS Working Group IV/5. The projections show selected wall surfaces from the Grainger Museum reference model and the University of Vigo C reconstruction. Access to benchmark files is subject to provider terms. Obtain the originals directly from the provider. The archive includes no provider geometry files.

    python3 -B case_views.py MODELS PATCH regenerated_views

The script checks the input hashes, recomputes both residual intervals in each pair and verifies the UVigo selections. Fig. 3 retains one viewing angle and scale per site. Fig. 6 overlays the selected walls on pale context surfaces. Its lower row displays the four new objects and one retained object at a common camera scale. Compare regenerated_views/vigo_group.csv against results/vigo_group.csv. The repeated five-wall totals are counted once. The lengths are projected wall spans. The difference in list minima is measured over all 14 selected walls. By default the public files produce Figs. 1, 4 and 5. For Figs. 2, 3 and 6, use views in place of regenerated_views in all three projection commands above, then rerun figures.py. Each of these panels requires the full set of its local projections.

## Supplementary surveys and selection stability

These checks followed the primary analysis. The design decisions are in extension7.md. All scripts start from the original IFC exports. The survey roots are not distributed.

    python3 -B budget.py reference.ifc candidate.ifc 14 screened_queue --screen
    python3 -B additional.py MODELS/CRAS HL2 APARTMENTS replay
    python3 -B screen.py MODELS PATCH BAND HL2 APARTMENTS replay
    python3 -B tie_audit.py MODELS PATCH BAND replay

Screening uses only sorted group endpoints and group totals to give an upper bound, combined by the count recurrence. Equality with the sum of selected minima certifies the score immediately. Otherwise one joint minimum can still certify it. If both fail the optional command falls back to the exact solver. Tied optimal identities can differ from the default lexicographic rule. The certificate avoids searching subsets, not the endpoint computations or final list verification. The full sensitivity experiment took the exact path first. The optional flag has no effect on the primary results.

MODELS/CRAS contains ref.ifc, E.ifc, C.ifc and the previously fitted cras_icp.txt (4 by 4 reference-to-scan transform). A bounding-box center start, 25,000 reference samples and every fourth 25 mm voxel formed the inputs to point-to-point ICP with successive correspondence limits of 1.0 and 0.15 m. HL2 contains the two reference files. APARTMENTS contains unmodified room-by-room and merged files. Names and hashes are in results/additional_inputs.csv. For apartments, horizontal translation was estimated by a grid search on median point-to-triangle distance around the bounding-box center offset. The same frozen translations to eight decimal places appear in additional.py. All lengths are in millimeters. The *_changed columns count replacements compared with the chosen joint list. Repeated reconstructions are dependent.

The original [CRAS data](https://doi.org/10.5281/zenodo.7948116) and [HoloLens 2 data](https://doi.org/10.5281/zenodo.24345251) are credited in the paper. Both releases use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The analysis uses aligned reference geometry and derived numerical summaries. Full reconstruction and alignment require the original research files. The processing code here begins at the model comparison stage.

The tie audit minimizes overlap of a second list with the first at the same certified floor. Zero replacements prove uniqueness, so both area extrema coincide with the original measurement. This branch needs no new surface sampling. Results in ties.csv concern the 20 primary exports. In screen.csv the first 20 rows are primary, followed by four secondary TUB2 and six additional exports. All groups use the primary 10 percent budget. verify7.py checks the six new comparisons, the leave-one-building-out totals, the uniqueness results and the certificates. test_budgets.py checks that the bounds contain the independently calculated optimum.
