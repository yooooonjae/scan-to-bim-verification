# Supplementary material S3
## When surface agreement masks wall reconstruction errors in Scan-to-BIM

This supplement reports exploratory checks made after the primary E/C comparisons were known. They do not constitute prospective registration. The S1 archive has been retained byte for byte. Its table numbers refer to the earlier manuscript. See crosswalk.csv for the current numbering and records. The supplemental PDF S2 contains the point and byte budget experiments and exploratory mobile work. The journal copy includes the two TeX texts for checking table rows. The public release omits manuscript texts. The [additional checks](extension/README.md) cover Tables 7–9, the duplication controls, the UVigo map and reconstruction from the original providers.

### Checking without scans

Extract S1 and S3 into the same parent directory. From that directory, run the following in Python 3.12 with NumPy and SciPy.

    python3 -B S3/verify_new.py S1

With the two journal sources, also run

    python3 -B S3/verify_new.py S1 --article S3/texts/article.tex --methods S3/texts/methods.tex

This checks integrity, matches and summary calculations. It passes the original tables in S1 order to the original verifier using their labels. Counts for the former input table are now checked jointly in Table 1 and Table S1. Only the two verbal method names are mapped back for its exact string checks. The two new numerical tables are checked directly. S1 will print its archived table numbers. The protocol and software index tables are descriptive. The script cannot reconstruct surfaces from numbers alone or validate the survey reference geometry.

### Design and files

- PLAN.md, external_plan.md and quantity_plan.md give the scope. E is transitive grouping and C uses all-pairs compatibility. The original S1 metadata call these earlier and current. N and B are the Cloud2BIM wall extraction configurations. P uses robust planar patches with a separate research adapter.
- CRAS_factors.csv and TUB1_factors.csv report all 32 combinations per survey. Read bits and file_id as five-character strings. The order is offset, tangent, grouping, opening test and shape, with 0 for E and 1 for C. Shape includes simplification, extrusion and fallback. The shared normal is used for the sampled separation and the tangent sets the projection axis. Hybrid cells retain the C numerical tolerances. The unmodified endpoint outputs are checked. Repeated geometries share an export by ordered vertex and face hash. The scores files contain spans in metres, nonzero overlap scores in percent and zero-based [reference, prediction] pairs. Changing the tangent did not change either full-input output within the two tested designs. File identifiers do not denote replicates.
- switches.csv reports each C-setting minus E-setting contrast with others at E, others at C, and the mean and range over all 16 settings. interactions.csv uses the difference of those contrasts over eight settings. Contrast units are percentage points for error and F1, metres for span_m and counts otherwise. Contrasts are conditional on one set of proposals per survey.
- patch.csv compares P and C using full or common 1 m support with unrestricted recall. The P input and results files give detector counts, grid digests, spans, assignments and [prediction hits, prediction samples, reference hits, reference samples]. P is Open3D 0.20.0 detection followed by the stated conversion. See [Araújo and Oliveira](https://doi.org/10.1016/j.patcog.2019.107115) for plane detection. The implementation is neither the authors' full building system nor a commercial benchmark.
- object_measures.csv gives one row per wall of the original full-input E/C outputs and their references, with spans (m), elevation silhouettes (m²), qualifying individual volumes (m³) and exclusion reasons. Blank volumes are unavailable. totals.csv withholds every total that lacks one or more eligible walls. balance.csv and assignments.json record signed length accounting. edge_checks.csv counts reloaded walls with boundary, over-incident or collapsed edges after rounding. The categories can overlap. native.csv counts affected edges in stored IFC face sets before reloading and triangulation. No solids were repaired. Shell checks are necessary diagnostics and do not demonstrate billable quantities.
- inputs.sha256 records the analysed inputs. IFC identifiers and file hashes may vary across exports. Compare geometry, not IFC byte streams. The single archived alignment in cras_icp.txt fixes the laboratory frame. No registration optimization uses the test predictions.
- OpenAI Codex assisted with the scripts, numerical checks and text. The deliberately perturbed reference controls are recorded separately from the scan experiments.

### Geometry replay from provider files

Use a fresh working directory with S1 and S3 extracted. Never reuse untrusted pickle files. The commands below create caches locally. Allow storage for the provider files and run on a machine with a C++17 compiler, clang, unzip and a Python environment with S1/isprs/requirements.txt and S1/requirements-plots.txt installed. The recorded platform was an Apple M1 Pro, 16 GB, Python 3.12.16. Keep the two archives unchanged. Install dependencies into a separate environment if needed. Run with assertions enabled.

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
    mkdir work
    cp -R S1 work/S1
    cp -R S1/isprs/analysis/code work/code
    cp -R S3 addition
    python3 addition/prepare_cras.py /absolute/path/to/cras-files
    python3 S1/isprs/replay.py /absolute/path/to/isprs-files /absolute/path/to/new-isprs-run 1 2 3 4 5 6
    python3 addition/stage_isprs.py /absolute/path/to/isprs-files /absolute/path/to/new-isprs-run
    python3 addition/candidates.py TUB1
    python3 addition/factorial.py TUB1 CRAS
    python3 addition/effects.py
    for site in TUB1 TUB2 Fire-Brigade UVigo UoM GM
    do
        python3 addition/patch.py "$site" && python3 addition/evaluate_patch.py "$site" || exit 1
    done
    python3 addition/quantities.py
    python3 addition/edges.py
    python3 addition/native.py
    python3 addition/tabulate.py
    python3 addition/switch_plot.py work/F22.pdf
    python3 addition/redraw.py work/plots

Compare the new CSVs in addition with the unmodified S3 files. The archived manifest verifies the original bundle only. If versions, floating point, geometry order or tie handling affect results, preserve both runs and report those changes. The raw replay uses strict input and endpoint digests. A failed digest is a diagnostic and should be investigated. Plot scripts use the S1 asset identifiers. F22 is Figure 4. The new labels on the apartment plan require the original plan inputs. The development codec and reduced-cloud pipeline remain outside this replay. No Cloud2BIM checkout is needed to use the archived Cloud2BIM numbers. For its own reconstruction, follow S1/comparison/README.md.

Obtain the CRASLAB_annotated.asc member from craslabannotated.zip and craslabbim.ifc as distributed together by [Abreu et al.](https://doi.org/10.5281/zenodo.7948116), CC BY 4.0. Keep the scan zipped. ISPRS WG IV/5 supplies the [indoor modelling benchmark](https://www.isprs.org/resources/datasets/benchmarks/IndoorModeling/Default.aspx) for research use. See S1/isprs/README.md for the provider-file inventory. This supplement excludes raw scans, IFC files, derived meshes, benchmark grid coordinates, point arrays and executable binaries.


See [extension/README.md](extension/README.md) for the remaining experiments. The repository tag wall-verification-v2.0 puts the S1 records at its root and the new files under S3. From that root use python3 -B S3/verify_new.py . after the S1 checks. The steps above use the extracted journal layout. Create a separate S1 copy of the tag without its S3 subdirectory when reproducing from Git.
