> **Historical plan.** Statements about registration or access order below are contemporary project statements. The available history establishes revision order only. See [the protocol notes](README.md) for deviations and the actual evaluation.
>
> SHA-256 of the original text before adding this notice and omitting map parameters: 519ad04131cb769f778edde838f3129c5fcc2d6f619f93e6af7492076c227a81

# W09 Pre-Registered External Validation Protocol (SUM4Re Dataset)

> **Pre-Registration Rule (Condition 10):** This document and `configs/w09_sum4re_prereg_v1.json` are committed to Git **before** downloading any SUM4Re point-cloud/IFC files or inspecting any W09 results. Any subsequent deviation must be logged with explicit justification in `runs/revision_v2/w09_sum4re_external/protocol_deviations.md`.

---

## 1. Dataset Provenance, Version Relationship & Author-Group Linkage (Condition 1)
- **Dataset:** *SUM4Re: The LiDAR dataset* (EU Horizon SUM4Re project)
- **Concept DOI:** `10.5281/zenodo.19678607` → **Resolved Version Record:** `Zenodo 23808860` (`doi:10.5281/zenodo.23808860`, published `2026-10-30`, latest version as of `2026-12-30`).
- **License:** `CC-BY-4.0` (open access, no manual approval required).
- **Project / Research-Group Linkage Disclosure:** The creators of Zenodo 23808860 (*Balado Frías, Navares Vázquez, Garcia Moll, Fernández Copóns*) overlap with the creators of our existing development HoloLens 2 apartment dataset (`Zenodo 24345251`, *Fernández Copóns, Navares Vázquez, Arias, Balado Frias*). We explicitly disclose this shared authoring group while noting that the three SUM4Re sites below are **physically distinct buildings** captured with **different LiDAR sensors** (Leica RTC360 TLS and CHCNAV RS10 mobile SLAM) that were never inspected during development or parameter tuning.

---

## 2. Registered Buildings & Pre-Specified Exclusion Criteria (Condition 2)

| Site ID | Sensor | Point Cloud File (Expected Size / MD5) | Reference IFC (Expected Size / MD5) |
| :--- | :--- | :--- | :--- |
| **Anoeta** | Leica RTC360 TLS (1 cm indoor) | `Anoeta_RTC360_in_1cm.laz` (`158.91 MB`, `md5:6d3e41f09ca13aa40ce1e8ccb8a1ffea`) | `Anoeta.ifc` (`4.01 MB`, `md5:aacfb6f4a9e95fee3d7f73762223817d`) |
| **Longyearbyen** | CHCNAV RS10 Mobile SLAM (1 cm) | `Longyearbyen_RS10_1cm.laz` (`149.75 MB`, `md5:2d329171190837caa1dd2220e8308794`) | `Longyearbyen.ifc` (`1.45 MB`, `md5:14663ea2e7bced75299ed5dd2448f4ca`) |
| **Jolastokieta** | Leica RTC360 TLS (1 cm) | `Jolastokieta_RTC360_1cm.laz` (`398.02 MB`, `md5:e287776ba2b6a31fa407b234064bd0bb`) | `Jolastokieta.ifc` (`1.10 MB`, `md5:e3d5136f38338323c6781e1e923f6c54`) |

### Quantitative Pre-Analysis Exclusion Rules (Recorded Even If Excluded)
A building is excluded from primary quantitative tables (and reported separately in `excluded_sites.json` with full diagnostics) if **any** of the following holds on the 25 mm voxelized input:
1. Fewer than `5,000` surviving 25 mm input voxels (`N_25mm < 5,000`).
2. Fewer than `1` visible independent complex IFC component group (`IfcColumn`, `IfcBeam`, `IfcStair`, `IfcStairFlight`, `IfcDoor`, `IfcWindow`, `IfcRailing`) with `>= 80` observed GT samples within `150 mm` of the 25 mm input cloud.
3. Uncompressed 25 mm input registration residual (point-to-GT-mesh) exceeds `250 mm` median OR `500 mm` P95 after rigid ICP alignment (indicating misaligned/incompatible IFC geometry).
4. MD5 mismatch or unreadable `.laz`/`.ifc` archive.

---

## 3. Experimental Conditions, Fixed Metric Definitions & Selection-Loss Criteria (Conditions 3–9)

1. **Experiment 1 — Storage Budgets (4 Methods; Condition 3 & 8):**
   - **Direct Reproduction of W06:** (1) `Standard_GPCC_TMC13` vs. (2) `Hybrid_3DMCAQ_GPCC` (3-tier 100/45/25 mm spatial pre-coarsening + TMC13).
   - **Extended Multi-Bitrate Sweep:** (3) `MultiScale_RD_MCAQ_GPCC` and (4) `Uniform_Resample_GPCC` at nominal target bitrates `{1.0, 1.5, 2.0, 3.0}` bpp (primary target: `1.5 bpp`).
   - **Byte-Only Rate Search:** Codec quantization parameters are selected strictly by minimizing serialized `.gpccpkg` byte difference (including 44-byte header); **never** using IFC F1 or D2 to pick codec settings. Pairs with byte gap `> 1.0%` are reported in a separate non-compliant table and excluded from primary matched-byte success counts.
2. **Experiment 2 — Exact 35% Point-Count Budget:**
   - Six methods on the 25 mm voxelized cloud: `Random-Exact-N` (5 seeds `0..4`), `Fast-Uniform-Voxel` (5 seeds `0..4`), `Uniform-Voxel-Bisection`, `NormalEntropy-RD`, `LightMCAQ-v2` (5 seeds `0..4`), and `Multi-Scale RD-MCAQ` (local-origin RD table, duplicate-free top-up).
3. **Full-Cloud Bidirectional D1/D2 & Orthogonal Decomposition (Conditions 4 & 5):**
   - **Chunked Full-Cloud Evaluation:** Computes exact nearest-neighbor residuals over **100% of points** in both directions (`ref -> dec` and `dec -> ref`) via chunked `cKDTree` queries (no `max_full_n=200000` cap); also records the `6,000`-sample strided 1-way proxy for direct comparison with legacy Phase 28–29.
   - **Fixed Parameters:** Open3D KDTree PCA normals with `k = 12` (matching W06), coordinates in meters (reported in mm), exact orthogonal decomposition `D_perp^2 = (e·n)^2`, `D_parallel^2 = ||e||^2 - (e·n)^2` with Pythagorean identity check `< 1e-9`, symmetric `symD2_max = max(D2_fwd, D2_rev)` and `symD2_rms = sqrt(0.5*(D2_fwd^2 + D2_rev^2))`.
   - **Tie Rule:** Differences with `|ΔD2| < 0.01 mm` or `|ΔF1| < 0.05 pp` are flagged as ties and excluded from reversal counts.
4. **Selection Loss & Practical Effect Threshold (Condition 6):**
   - For each valid matched-byte comparison set within a building and target rate, selection loss is defined as `L_sel = F1_max - F1(argmin D2)` (in percentage points, `>= 0`).
   - **Primary Practical Effect Threshold:** `L_sel >= 2.0 pp`. **Auxiliary Sensitivity Thresholds:** `1.0`, `3.0`, and `5.0 pp`.
5. **Uncompressed Baseline & Shared Alignment/Mask (Condition 7):**
   - Record uncompressed 25 mm input `F1@20mm`, `F1@50mm`, registration median, RMSE, P90, P95, and GT visibility fraction per building. The rigid alignment transform and `150 mm` visibility mask determined on the uncompressed 25 mm input are applied identically to every method.
6. **Non-Pooling Reporting Rule (Condition 9):**
   - Report all results **per building** first; never pool buildings, bitrates, seeds, or component classes as independent statistical samples. Distinguish statistical significance from practical effect size.
7. **New Real-Data Verification Figures (Condition 11):**
   - **F15 (`F15_external_registration.pdf`):** External building registration & residual CDF/histogram verification across all registered SUM4Re sites.
   - **F16 (`F16_d2_f1_external.pdf`):** External D2 vs. F1 disagreement, tangential energy share (`D_parallel^2 / D1^2`), and selection loss (`L_sel`) showing both confirming and non-confirming points identically.

## 5. Protocol Amendment Log (Condition 10)
All changes after pre-registration commit `74b60b8720adce28f3d288580a3665bd29832c58` are recorded here with rationale prior to evaluating any compression/sampling results:
- **Amendment v1.1 (2026-12-30, Pre-Experiment Georeferencing & Clutter-Gate Audit):**
  - *Observation:* Inspection of downloaded IFC4X3 headers showed that `Longyearbyen.ifc` includes an exact `IfcMapConversion` (`EPSG:32633`, UTM Zone 33N, [map parameters omitted from extract]), whereas `Anoeta.ifc` and `Jolastokieta.ifc` omit `IfcMapConversion` (building-local IFC vs. UTM Zone 30N `.laz`).
  - *Change:* (1) Automatically apply exact `IfcMapConversion` whenever present (zero ICP, zero manual tuning); when absent, apply deterministic 36-angle yaw sweep (10° steps) + two-stage ICP prior to the exclusion gate. (2) Record **both** raw all-point Scan-to-IFC percentiles (which include unmodeled exterior/clutter points) and observed-IFC-to-Scan residuals (`<= 150 mm` visibility mask); evaluate the `500 mm` P95 gate on observed structural surfaces (`obs_reg_p95`) alongside `reg_median <= 250 mm` and `gt_visibility >= 20%` so unmodeled exterior clutter does not falsely exclude a georeferenced site while unaligned sites (`Anoeta`, `Jolastokieta`) are cleanly excluded and reported.

