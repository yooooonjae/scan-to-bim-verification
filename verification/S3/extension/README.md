# Additional wall verification

These follow-up tests use the original E (transitive) and C (all-pairs) endpoints. The original meshes remain the basis for the primary comparisons. Decisions about numerical repairs followed inspection of failures. The analyses are exploratory. The local notes and file digests in provenance.txt document order without claiming registration.

## Find a result

| Location | Evidence | Calculation |
| --- | --- | --- |
| Table 7 | RS.json and RC.json, *_transfer.csv and *_transfer.json | transfer.py, check_density.py and wall_scores.py |
| Table 8 | *_s0, *_s1, *_s2 CSV/JSON, *_repeats*.csv, original S3 *_factors.csv | reseeding.py and repeat_scores.py |
| Table 9 | *_audit.csv, *_geometry.json, *_repair.csv, *_repair.json, signed_check.csv, reference_exclusions.csv | trace.py, repair.py, audit_ifc.py and wall_scores.py |
| Controlled duplication | *_control.csv and JSON, flagged.csv | control.py |
| UVigo plan | uvigo_grid.csv, parent balance.csv and assignments.json | uvigo.py |

The offline verifier needs the original S1 records and S3. Run from the parent directory after extracting both supplements.

    python3 -B S3/verify_new.py S1

To include the revised table strings, supply --article and --methods as documented in the parent README. The verifier recomputes summary values and assignments from numerical records. It cannot independently establish the geometry or the correctness of the reference models. No scans, IFC files, predictor weights or vertex arrays are included.

## Full replay

First follow the S3 preparation steps through staging the provider files, compiling the clip library, building CRAS and TUB1 candidate caches and regenerating the parent results. Use a separate working directory. Set PYTHONPATH with the same order as below. Use Python 3.12.16 and the S1 ISPRS requirements and plotting versions. The recorded platform was an Apple M1 Pro. Provider paths and file checks are given in S1 and S3. Do not obtain pickle files from third parties. All caches are produced locally.

    cp -R S3/extension extension
    export PYTHONPATH="$PWD/extension:$PWD/addition:$PWD/work/code"
    export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    python3 addition/candidates.py TUB2 Fire-Brigade UVigo UoM GM
    python3 extension/trace.py
    python3 extension/repair.py
    python3 extension/wall_scores.py repair
    python3 extension/control.py
    python3 extension/reseeding.py CRAS
    python3 extension/reseeding.py TUB1
    python3 extension/repeat_scores.py 42 0 1 2
    python3 extension/uvigo.py work/uvigo.pdf --from-ifc

For a plot from published aggregates alone omit --from-ifc. The full reference load for CRAS can take several minutes. The original seed-42 control read the reference IFC directly. The additional scoring runs used the earlier local, hash-checked reference mesh cache. The public procedure rebuilds reference geometry from the IFC if that cache is absent. The scan-to-reference placement is unchanged. Verify the seed-42 hits against the archived records. A wall field is unrestricted surface F1, instance is F1 at 25% overlap and error is absolute relative error of summed oriented spans. All three use percentages. The m1 records use the exact S1 1 m support digests. No comparison uses the published room-level scores as wall metrics.

### Independent model

Use a separate environment with the dependencies above plus torch 2.8.0, torchvision 0.23.0 and the tabulate package (0.10.0 here). Ensure the installed tabulate package has priority over addition/tabulate.py during inference, for example by putting the environment site-packages directory first on PYTHONPATH. Obtain [RoomFormer](https://github.com/ywyue/RoomFormer/tree/e88a7e3a81e384e15ea5bdc02d893267a2b6cac1) and the [authors' checkpoints](https://polybox.ethz.ch/index.php/s/vlBo66X0NTrcsTC). Respect provider terms. The upstream repository provides a software licence. We make no separate claim about permission to redistribute trained weights. The checkpoint archive includes other models. We used the two non-semantic models named in the official Structured3D and SceneCAD evaluation scripts. Neither was selected by ISPRS scores.

    mkdir -p external
    git clone https://github.com/ywyue/RoomFormer.git external/RoomFormer
    git -C external/RoomFormer checkout --detach e88a7e3a81e384e15ea5bdc02d893267a2b6cac1
    unzip /path/to/checkpoints.zip checkpoints/roomformer_stru3d.pth checkpoints/roomformer_scenecad.pth -d external
    python3 extension/transfer.py
    python3 extension/check_density.py
    python3 extension/wall_scores.py transfer
    python3 extension/audit_ifc.py
    python3 extension/verify_extension.py work/S1 addition

Verify weights against RS.json and RC.json before loading. Inference uses the reference PyTorch deformable attention computation in the official source, CPU float32, evaluation mode, one thread and strict parameter loading. Training-only losses are skipped and the backbone is initialized without a separate ImageNet download. The implementation differs from the authors' CUDA runtime. Numerical identity with CUDA is untested. For each band, check_density.py checks all 8-bit pixel values using the upstream normalization. Each selected edge becomes a separate prism. Ten invalid Structured3D outlines among 68 were retained as edge lists, and none of ten SceneCAD outlines were invalid. A band may contain multiple storeys or only a fragment of a storey. For attribution see Yue et al., [CVPR 2023](https://doi.org/10.1109/CVPR52729.2023.00088).

### Interpretation and numerical details

* RANSAC used 400 hypotheses, a 35 mm tolerance, at least 220 inliers and up to 12 planes per tile. Each candidate seed is used in every tile, while the residual cylinder routine remains fixed. Raw candidates are shared within each 32-cell sweep. The ordered factors are offset, tangent, grouping, opening and shape. Preserve leading zeros. Equal mesh hashes share one score within a sweep. tp42 and tp0 through tp4 are matched counts on the same endpoint meshes. The whole-model surface draw remains fixed at 42.
* The primary exposure to duplicates is empirical and unknown. The controls deliberately copied long reference walls. The signature test ignores ordering and winding but requires the same triangulation after rounding vertices to a micrometre. It cannot diagnose all overlapping objects. No original walls were deleted.
* For unmerged or exterior-only prisms, recover the final planar boundary from the untouched ordered side rings. For C merged profiles, intercept the pre-extrusion polygon with its holes. The stored wall hash must equal the reloaded reproduction. Native and pre-write edge counts are compared for every original wall. The cap-side diagnostic compares cap edge parity with side incidence on one layer. A mismatch demonstrates incompatible cap and side connectivity. It does not assign one exclusive mechanism to each wall.
* A collapsed GM candidate appears at zero-based indices E 41 and C 149. Replaying tile 3,6 reproduced the candidate hash. The old intersection snap invalidated the profile and its zero-distance cleanup left a negligible remnant. Before the safeguard a regularized shell could pass despite this collapse. trace.json gives the original and snapped profile statistics. The corrected export uses the measured pre-snap polygon for this one candidate under both rules. No grouping was rerun with the restored object. An unknown collapsed profile stops the repair.
* A level of 0 means constrained caps and common side indices only after that safeguard. Subsequent levels try scales g of 0.01, 0.10, 0.25 and 0.50 mm, in order. At each scale, the first candidate rounds to a g grid, the second offsets out by g and in by g/2 with one segment per quadrant, and the third offsets out by g with a limited mitre. Each is simplified at 1.5 g preserving topology. The first numerically passing level is used. The largest level actually used was 8. The sequence was developed during debugging, without selecting by reference volume. Reported profile differences exclude the separate GM restoration. Internal rings may be numerical slivers or real features. Changes in their count preclude a blanket claim of opening preservation.
* signed_check.csv contains volumes computed directly from the IFC triangles in SI units before reorientation, cross-checked with reloaded geometry. Object sums do not subtract intersections or resolve openings omitted upstream. Reference exclusions are mandatory for the chosen single-shell comparison. Wall records are indexed in the original IfcOpenShell iteration order, starting at zero. An IFC file hash may change with generated identifiers. Compare the ordered wall mesh fingerprints instead.
* uvigo_grid.csv contains aggregate unmatched lengths by relative cell only. The 1.5 m plan grid for display is distinct from the 1 m three-dimensional evaluation mask. We acknowledge ISPRS WG IV/5 for the provision of the data. See [Khoshelham et al.](https://doi.org/10.5194/isprs-archives-XLII-2-W7-367-2017) and the parent S1 attribution and usage notes.
