# Screen

Implementation excerpts for inspection. See the parent protocol notes for context.

The historical comment “all points” is inaccurate. The code queries sampled voxel centroids and sampled surface points.

## Lines 292–292

```python
        pts, n_raw = _load_laz_voxelized_25mm(laz_p, 0.025, offset_xyz=offset_xyz)
```

## Lines 305–307

```python
        rng_al = np.random.default_rng(42)
        sub_scan = pts[rng_al.choice(len(pts), min(40000, len(pts)), replace=False)]
        gt_samp, _ = _sample_mesh_with_normals(all_gt_v, all_gt_f, pts_per_m2=60.0, min_pts=8000, max_pts=25000, seed=42)
```

## Lines 334–348

```python
        # Compute BOTH Scan-to-IFC (all points) and IFC-to-Scan (observed structural surfaces) residuals
        d_s2g, _ = cKDTree(gt_samp).query(sub_scan, k=1)
        d_mm = d_s2g * 1000.0
        reg_plot_data[sid] = d_mm
        reg_med = float(np.median(d_mm))
        reg_rmse = float(np.sqrt(np.mean(d_mm ** 2)))
        reg_p90 = float(np.percentile(d_mm, 90))
        reg_p95 = float(np.percentile(d_mm, 95))

        # Build independent GT groups with shared 150 mm visibility mask
        tree_25 = cKDTree(pts)
        d_g2s_all, _ = tree_25.query(gt_samp, k=1)
        d_g2s_mm = d_g2s_all * 1000.0
        obs_g2s = d_g2s_mm <= 150.0
        obs_reg_p95 = float(np.percentile(d_g2s_mm[obs_g2s], 95)) if np.any(obs_g2s) else 9999.0
```

