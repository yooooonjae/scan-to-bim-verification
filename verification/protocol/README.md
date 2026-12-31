# Which records support which comparisons?

The historical plans include a contextual notice. The map parameters in the later plan are omitted from this extract. Statements about access dates, preregistration or freezing in these files describe the project record. They do not establish prospective registration independently. Hashes in [source_index.csv](source_index.csv) identify the full local files from which selected [implementation excerpts](definitions/) were taken. These are excerpts for inspection. Some helpers and inputs remain outside this release.

## Development scenes

The initial point clouds were voxelized at 25 mm. [Environment](environment.json) records the analysis revision, CPU, package versions and codec hash. A 44-byte package header contributes to each reported byte count. Direct coding uses the input geometry. Hybrid pre-coarsening uses 100 and 45 mm below complexity thresholds of 0.28 and 0.55, respectively. The remaining coordinates pass through. Compare absolute byte gaps with the direct stream as denominator and retain pairs with gaps at most 1%.

Table 2 uses group means within the 11 complex and seven planar scene–class groups. The stored streams were decoded and rescored in the revision. The rate sweep uses existing measurements. Figure 6 distinguishes the descriptive sweep from the 10 size-eligible RD pairs of 18. The D2 proxy is a sampled reference-to-decoded point-to-plane error.

The fixed-count comparison uses scene means at 10%, 20%, 35% and 50% of the input. A scene's random score is averaged over seeds 42–46. Other methods use seed 42. The rounded count is enforced after sampling. Earlier columns in development.csv retain the former correction rule. The archived results include rounded class scores. Verification allows half of the last displayed unit plus floating-point tolerance. The variables V, O and k in architecture.csv permit checking the final weighted relevance score from the saved components. They do not recreate covariance estimates from coordinates.

## Wall reconstruction and laboratory evaluation

Each apartment was partitioned by the supplied rooms. The per-room and merged outputs are evaluated after reloading IFC4. Candidate scores must reach 25% to qualify for one-to-one assignment. The list of accepted pairs and eligible candidates permits checking TP, FP, FN and excess-candidate counts. The earlier merger is taken from 557f029. The later rule introduced in 747c5ed was evaluated at 7a16022. Assignments for Figure 13 use the per-room and current rows.

In CRAS Lab, shared-wall consolidation alone changes across the two versions of each tile reconstruction. Wall assignments use pre-export horizontal centre distances with a 0.80 m limit. Extent error is the absolute relative difference from the total reference span. The surface measures use reloaded geometry. Seed 42 is for reconstruction and diagnostics. The OldFast pair concerns an earlier sampling implementation and is excluded from Table 6. The recorded assignment decisions and distances allow arithmetic checks without recomputing optimal matching.

The [earlier CRAS configuration](cras_external_frozen_protocol.json) names b555661, ten seeds, iso-quality time and separate peak memory. The evaluation source, plan and result summary first appear together in the available history at 04f2f06. Table 6 uses a later paired design with reconstruction seed 42. Table 9 uses five evaluation seeds. The stored direct score was 18.94%. Re-evaluation yielded 18.93%, which is used in the article. The architecture-aware parameter file is a record of development selection.

The [reloaded mesh evaluation](extension.md) supports Tables 7 and 8. See the [sensitivity analyses](sensitivity.md) for the apartment spans, assignment breakdown, three cutoffs and variation under repeated surface draws. Table B.14 compares the two wall algorithms.

## SUM4Re screening

| Local revision | Recorded time, UTC+9 on 30 December 2026 | Evidence |
|---|---|---|
| 74b60b8 | 11:23:34 | [Initial plan](74b60b8_protocol.md), uncompressed 25 mm input, median up to 250 mm and P95 up to 500 mm after rigid alignment |
| 807edc7 | 12:30:45 | [Amendment v1.1](807edc7_protocol.md), screening implementation and first results appear together |
| 3f73c91 | 12:55:52 | Separate unmasked reverse audit and post-hoc size analysis |

The two configuration JSON snapshots are byte-identical. The amendment appears in the written plan and implementation. Commit order alone cannot determine first download, inspection or the order of amendment and outcome review. Older labels such as “raw” should be read with the following population definitions.

1. The screen used 40,000 randomly sampled 25 mm voxel centroids and 25,000 sampled IFC points per site. The nearest-neighbour P95 is an approximation. Each value exceeds 500 mm.
2. The separate all-centroid diagnostic uses nearest-triangle distance on the selected mesh. Each occupied voxel contributes once. All three P95 values exceed 500 mm.
3. The percentile for every original laser return was never evaluated. Neither result above supplies it.
4. The amendment uses a mapped frame for Longyearbyen, with a yaw search and ICP elsewhere. The reverse distances query the same IFC sample against the full voxel cloud, then keep distances up to 150 mm. A nonempty masked set always satisfies 500 mm. The median and visibility tests distinguish sites. Only Longyearbyen was retained for exploration.
5. The later unmasked reverse check used 40,000 IFC samples and yielded P95 of 679.60 mm. It did not determine eligibility. A further ICP initialization sensitivity check is separate again.

Zero of 12 nominal-rate alternatives met the byte condition. Table A.12 uses cached post-hoc recalibration records with three direct anchors. Selection loss is the best observed complex F1 minus the F1 at minimum directional error. Table A.13 reports the five-class implementation and the four-class result excluding IfcMember. Neither analysis changes the selection status.

## Time measurements

Inputs were resident in memory. A 30,000-point warm-up per method preceded each suite. Jobs ran serially on AC with numerical thread limits. Elapsed time includes feature construction, rate tables where applicable, selection and count correction. Disk input, initial voxelization, accuracy scoring and IFC operations are excluded. No operating-system cache flush was used. Method order and relative start times are in timing_order.csv. The original and additional bisection runs have separate suite labels.

The original inclusion note proposed excluding desktop overlap. All observations are retained here. Two bisection calls overlapped a reported reading interval. Two further calls followed an idle check in a fresh process with reloaded input and a new warm-up. The verification script checks the original three runs, all five runs and the post-hoc non-overlap subset. At the reported endpoints the later desktop intervals did not overlap timed calls. Extending the scrolling interval to include its last full second could overlap the start of one diagnostic seed-42 Light call by 0.132 s. That call is outside the five-seed timing summary by design. System CPU includes the measured process. Ongoing screen capture and desktop activity were not isolated, and no causal effect can be assigned.

CRAS has 24 trials, of which four diagnostic seed-42 calls are omitted from the five-seed Table 9 summaries. Longyearbyen has 26 trials. Stochastic methods use seeds 0–4. Repeated seed-42 timings do not create independent accuracy observations or additional surveyed buildings.
