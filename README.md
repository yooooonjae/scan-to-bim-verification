# Scan-to-BIM verification records

**Supplementary material S1** for *Building component fidelity and IFC reconstruction under storage and point-count constraints in Scan-to-BIM*.

This snapshot supports an offline check of the tables from recorded measurements. The [claim index](claims.csv) lists the records, comparison units and limits of each check. For the historical plans, actual implementation and departures, see [protocol notes](protocol/README.md).

## Check the numbers

From an extracted copy with Python 3.10 or newer, run

```sh
python3 verify.py
python3 verify.py --rows
```

No package installation, external service or scan download is needed. A successful check ends in `PASS`. To compare against the article, extract its source archive separately and supply the path to the TeX file.

```sh
python3 verify.py --tex ../jbe_manuscript.tex
```

The last command checks the nine input counts in Table 1 and the data rows of Tables 2–10 in the submitted TeX layout. Editing spaces or labels in that layout can also trigger a mismatch. Appendix Table A.11 is an index. The script checks file digests, reads the stored records, and compares regenerated values with [a frozen reference](checks/expected.json). It separately checks class averages, counts, assignment arithmetic, matched-rate criteria, selection losses, seeds and timing subsets. A digest detects accidental edits. It cannot establish when a plan was registered or validate the acquisition of the scans.

## Draw the numerical figures

The optional plotting scripts use the versions in [requirements-plots.txt](requirements-plots.txt). Python 3.12 was used to generate the manuscript plots.

```sh
python3 -m pip install -r requirements-plots.txt
python3 render.py rendered
python3 graphic.py rendered
```

These commands write the design diagram, Figures 4–9, 12–15 and 17–20, and the graphical abstract to a separate folder. Times New Roman is used when available, with STIX or DejaVu as fallbacks. Font substitution can change spacing. Figures 2, 3, 10 and 11 use original projections. Figure 16 requires wall coordinates. This release checks its assignments and counts without exposing the apartment plans.

## Interpretation

The records cover five development scenes, CRAS Lab and three SUM4Re screening cases. Longyearbyen was selected only under a revised rule. The stored values come from different stages of processing. The [protocol notes](protocol/README.md) identify the historical and new analyses. F1 is expressed in percent. Differences between F1 values use percentage points. Distances are in millimetres unless indicated. Timing records are in seconds.

The supplement verifies recorded outputs. It cannot independently regenerate the scans, compressed streams, alignments, IFC geometry, assignment cost matrices or elapsed times. Original scans, derived point coordinates, binaries and the development repository are outside this release. Unneeded paths, device information, absolute timestamps and geometry were removed from the numerical extracts. No trial was dropped from the timing records.

## Sources and attribution

[Source inventory](data/sources.csv) lists the 14 input files, sizes, checksums and dataset identifiers. Scan reduction, reference sampling, registration, matching and statistical aggregation produced the reported numerical summaries. See each record for the source terms.

- Mérizette et al., [3DSES](https://doi.org/10.5281/zenodo.13323342), test area and CAD model, [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The same terms apply to adaptations of this material.
- Fernández Copóns et al., [HoloLens 2 apartment dataset](https://doi.org/10.5281/zenodo.24345251), apartments C and D, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Abreu et al., [CRAS Lab](https://doi.org/10.5281/zenodo.7948116), annotated scan and IFC, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Balado Frías et al., [SUM4Re](https://doi.org/10.5281/zenodo.23808860), three scan and IFC pairs, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The [MIT notice](protocol/definitions/LICENSE.txt) applies to the original research code excerpts in that directory. No blanket licence is asserted over the source datasets or the article. OpenAI Codex assisted with preparing verification and plotting code. The calculations read recorded data and do not synthesize observations.
