# Wall verification in Scan-to-BIM

**When surface agreement masks wall reconstruction errors in Scan-to-BIM**

Use tag [wall-verification-v2.0](https://github.com/yooooonjae/scan-to-bim-verification/tree/wall-verification-v2.0) to pin the S1 numerical records and all public S3 scripts and measurements together. Earlier file paths remain usable. The [S1 snapshot](https://github.com/yooooonjae/scan-to-bim-verification/tree/586ab008e369d851543e1d11596038f218c65442) retains its original index and manifest. Its 142 other files are byte-identical at the top level of this release.

## Check the results

Use Python 3.12, NumPy and SciPy. From the repository root run both commands without optimization.

    python3 -B verify.py --solve
    python3 -B S3/verify_new.py .

The checks above use recorded values. They do not require downloads, train a model or rebuild geometry. For a full replay see [S3](S3/README.md) and [the additional verification procedures](S3/extension/README.md). Use a fresh working copy and obtain the provider files separately. See the [claim index](S3/crosswalk.csv) for current locations.

| Revised result | Start here |
| --- | --- |
| Survey inputs, original CRAS and ISPRS cases | [Survey comparisons](data/isprs_summary.csv), [S1 index](claims.csv) |
| Elevation and original shell failures | [Totals](S3/totals.csv), [native edges](S3/native.csv) |
| Independent plane detector | [Full and common extents](S3/patch.csv) |
| Floorplan transfers | [Structured3D](S3/extension/RS.json), [SceneCAD](S3/extension/RC.json) |
| Reconstruction and matching seeds | [Factorial design](S3/factorial.py), [new draws](S3/extension/reseeding.py) |
| Solid repair and volume | [Profile repair](S3/extension/repair.py), [signed-volume check](S3/extension/signed_check.csv), [reference exclusions](S3/extension/reference_exclusions.csv) |
| Controlled copies and spatial evidence | [Duplication control](S3/extension/control.py), [UVigo plot](S3/extension/uvigo.py) |

The two supplementary text sources supplied with the journal package are omitted from this public archive. All S3 numerical files and scripts match the supplement. This release contains no manuscript, cover letter, source surveys, IFC files, trained weights or private development history. It makes no claim of journal approval. The following S1 guide uses the historical numbering.

---

# Scan-to-BIM verification records

**Supplementary material S1** for *When surface agreement masks wall reconstruction errors in Scan-to-BIM: From point cloud reduction to IFC verification*.

This snapshot supports an offline check of the tables from recorded measurements. The [claim index](claims.csv) lists the records, comparison units and limits of each check. For the historical plans, actual implementation and departures, see [protocol notes](protocol/README.md).

## Verify the reported results

From the repository root or the extracted S1 directory, run the offline check with Python 3.10 or later. It uses the standard library. Preserve the original line endings when downloading the records because the hashes cover the exact bytes. If Git converts line endings on your computer, use the repository ZIP.

```sh
python3 verify.py
```

To repeat the assignments, use a separate Python 3.12 environment and install the pinned dependencies. To check the paper as well, extract the separate manuscript source ZIP into the parent directory or adjust the path to the TeX file. The manuscript is not distributed here.

```sh
python3 -m pip install -r requirements-plots.txt
python3 verify.py --solve
python3 verify.py --solve --tex ../jbe_manuscript.tex
```

The script checks file digests, numerical records against checks/expected.json, the nine input counts in Table 1, and numerical rows of Tables 2–10, A.11–A.13, B.15 and C.17–C.19. Table B.14 compares the two algorithms and B.16 indexes the evidence. Without the article source omit the --tex option. With --solve the script repeats 14 centre assignments and 110 distinct mesh assignments from the recorded cost matrices or sparse overlaps. Object ordering and ties follow SciPy 1.17.0. All standard checks use recorded results. A successful check cannot validate the original scans, establish prospective registration, or rerun reconstruction. The new ISPRS comparison has a separate reproduction path below.

[Sensitivity analysis](protocol/sensitivity.md) describes the 42 wall partitions, apartment measurements and repeated surface sampling. Run python3 sensitivity.py to see the three overlap cutoffs. The input to this check is a collection of saved counts, spans, pairings and overlaps. The underlying geometry is not in the archive.

## New ISPRS analysis

[Study code and instructions](isprs/README.md) cover the six surveys in Table 10, Figure 17 and Table C.17. The replay can run from the original provider files without access to the development repository. The benchmark is for research use only. Redistribution of the survey files is prohibited. We acknowledge ISPRS WG IV/5. The additional 36 mesh assignments are included in the original set of 78. The earlier 42 are from the laboratory. TUB1 and TUB2 cover the same building. The [building summaries](data/isprs_buildings.csv) therefore use five units. The follow-up has a local analysis plan and no independent preregistration claim. The preserved mobile screening protocol applies only to SUM4Re.

## Cloud2BIM and shared spatial coverage

[Independent wall reconstruction and common cells](comparison/README.md) documents the follow-up in Figure 18 and Tables C.18–C.19. It adds 32 distinct assignments. Twelve full E/C controls are checked again without counting them twice. The external comparison covers the wall stages and a study adapter. Two slab-based runs produced no storey. Both remain in the records. The reference enters only the evaluation. See [scores](data/comparison_scores.csv), [contrasts](data/comparison_changes.csv) and [building summaries](data/comparison_buildings.csv).

## Recreate the figures

```sh
python3 render.py rendered
python3 graphic.py rendered
```

The output covers Figures 1, 4–6, 9–12, 14–18 and A.19–A.21 plus the graphical abstract. Three derived wall projections are included as inputs. Rendering these source projections from scratch requires the original reference and both exported models. Figures 2, 3, 7 and 8 use original 3DSES projections, and Figure 13 needs apartment plan coordinates. For Figure 13 the archive supports checks of the accepted pairs, counts and excess candidates. Times New Roman was used on macOS. Other available fonts may change spacing.

## Scope and data structure

The [claim index](claims.csv) maps comparisons to records. [Protocol notes](protocol/README.md) document the original and amended designs. [Follow-up methods](protocol/extension.md) explain the wall matching, grid, projection and sensitivity checks. The laboratory files under protocol document the instrumented analysis and need the separately maintained development modules and inputs. The full cross-study pipeline, raw scans, bitstreams and source IFC models are excluded. The numerical check and plotting scripts do not import those modules.

## Sources and attribution

[Source inventory](data/sources.csv) lists the 14 original input files, sizes, checksums and dataset identifiers. Scan reduction, reference sampling, registration, matching and statistical aggregation produced the reported numerical summaries. See each record for the source terms.

- Mérizette et al., [3DSES](https://doi.org/10.5281/zenodo.13323342), test area and CAD model, [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The same terms apply to adaptations of this material.
- Fernández Copóns et al., [HoloLens 2 apartment dataset](https://doi.org/10.5281/zenodo.24345251), apartments C and D, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Abreu et al., [CRAS Lab](https://doi.org/10.5281/zenodo.7948116), annotated scan and IFC, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Balado Frías et al., [SUM4Re](https://doi.org/10.5281/zenodo.23808860), three scan and IFC pairs, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

For ISPRS see the [separate inventory](data/isprs_files.csv) and [study code licence](isprs/LICENSE.txt). The [MIT notice](protocol/definitions/LICENSE.txt) applies to the original research code excerpts in that directory. No blanket licence is asserted over the source datasets or the article. The CRAS wall projections, spans and surface checks derive from the CRAS Lab data. The apartment spans derive from the HoloLens 2 reference and exported models. Both source records are CC BY 4.0. OpenAI Codex assisted with analysis, verification and plotting scripts. Gemini Neon (Medium) in Google Antigravity provided layout suggestions for charts and tables from earlier figure examples. The figures depict recorded data.
