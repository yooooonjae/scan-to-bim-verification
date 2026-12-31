# Walls current

Implementation excerpts for inspection. See the parent protocol notes for context.

## Lines 193–278

```python
def _walls_pairwise_compatible(
    wi: dict[str, Any],
    wj: dict[str, Any],
    fi: dict[str, Any],
    fj: dict[str, Any],
    cos_thr: float,
    max_offset_m: float,
    min_z_overlap_frac: float,
    min_u_overlap_m: float,
    fixed_u_overlap: bool = False,
) -> tuple[bool, str]:
    """Translation-, rotation-, and order-invariant compatibility test between two wall meshes."""
    ni = fi["n_xy"].copy()
    nj = fj["n_xy"].copy()
    dot = float(np.dot(ni, nj))
    if abs(dot) < cos_thr:
        return False, "angle"
    if dot < 0.0:
        nj = -nj
    n_avg = ni + nj
    n_avg = n_avg / max(np.linalg.norm(n_avg), 1e-12)
    t_avg = np.array([-n_avg[1], n_avg[0]], dtype=np.float64)

    # Project both walls onto the shared symmetric tangent axis t_avg
    ui = wi["verts"][:, :2] @ t_avg
    uj = wj["verts"][:, :2] @ t_avg
    u0 = max(float(ui.min()), float(uj.min()))
    u1 = min(float(ui.max()), float(uj.max()))
    u_ov = u1 - u0
    u_min_len = min(float(ui.max() - ui.min()), float(uj.max() - uj.min()))
    req_u = min_u_overlap_m if fixed_u_overlap else min(min_u_overlap_m, 0.25 * max(u_min_len, 0.2))
    if u_ov < req_u - 1e-9:
        return False, "u_overlap"

    # Vertical overlap check
    z_ov = min(fi["z_max"], fj["z_max"]) - max(fi["z_min"], fj["z_min"])
    z_min_h = min(fi["z_max"] - fi["z_min"], fj["z_max"] - fj["z_min"])
    if z_ov < min_z_overlap_frac * max(z_min_h, 0.1) - 1e-9:
        return False, "z_overlap"

    # Translation- & rotation-invariant plane separation evaluated along the overlap segment [u0, u1]
    ci = fi["center"][:2]
    cj = fj["center"][:2]
    ti = np.array([-ni[1], ni[0]], dtype=np.float64)
    tj = np.array([-nj[1], nj[0]], dtype=np.float64)
    if np.dot(ti, t_avg) < 0:
        ti = -ti
    if np.dot(tj, t_avg) < 0:
        tj = -tj
    denom_i = max(float(np.dot(ti, t_avg)), 1e-6)
    denom_j = max(float(np.dot(tj, t_avg)), 1e-6)
    ci_u = float(np.dot(ci, t_avg))
    cj_u = float(np.dot(cj, t_avg))
    off_samples = []
    for u_s in (u0, 0.5 * (u0 + u1), u1):
        pi_s = ci + ((u_s - ci_u) / denom_i) * ti
        pj_s = cj + ((u_s - cj_u) / denom_j) * tj
        off_samples.append(abs(float(np.dot(pi_s - pj_s, n_avg))))
    off_diff = max(off_samples)

    same_room = wi.get("room") == wj.get("room")
    if same_room and off_diff > 0.12 + 1e-9:
        return False, "same_room_offset"
    if off_diff > max_offset_m + 1e-9:
        return False, "offset"

    # Check for conflicting openings (one wall has an opening where the other is solid)
    pi_uz = _wall_uz_polygon(wi, t_avg)
    pj_uz = _wall_uz_polygon(wj, t_avg)
    bbox_i = Polygon([
        (float(ui.min()), fi["z_min"]), (float(ui.max()), fi["z_min"]),
        (float(ui.max()), fi["z_max"]), (float(ui.min()), fi["z_max"]),
    ])
    bbox_j = Polygon([
        (float(uj.min()), fj["z_min"]), (float(uj.max()), fj["z_min"]),
        (float(uj.max()), fj["z_max"]), (float(uj.min()), fj["z_max"]),
    ])
    ov_box = bbox_i.intersection(bbox_j)
    if ov_box.area > 0.25:
        void_i = ov_box.difference(pi_uz)
        void_j = ov_box.difference(pj_uz)
        # If one wall has a substantial cutout (>0.25 m^2) that is solid in the other wall -> conflict!
        if void_i.intersection(pj_uz).area > 0.25 or void_j.intersection(pi_uz).area > 0.25:
            return False, "opening_conflict"

    return True, "ok"
```

## Lines 281–409

```python
def merge_shared_walls(
    pred_instances: list[dict[str, Any]],
    max_angle_deg: float = 10.0,
    max_offset_m: float = 0.28,
    min_z_overlap_frac: float = 0.55,
    min_u_overlap_m: float = 0.35,
    fixed_u_overlap: bool = False,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Merge duplicate shared partition walls across adjacent rooms without closing openings."""
    walls = [p for p in pred_instances if p["ifc_class"] == "IfcWall"]
    others = [p for p in pred_instances if p["ifc_class"] != "IfcWall"]
    if len(walls) <= 1:
        return list(pred_instances), {"walls_before": len(walls), "walls_after": len(walls), "merged_groups": 0, "opening_conflicts": 0}

    frames = [_wall_frame_from_mesh(w["verts"]) for w in walls]
    cos_thr = float(np.cos(np.deg2rad(max_angle_deg)))

    n_w = len(walls)
    compat = np.zeros((n_w, n_w), dtype=bool)
    opening_conflicts = 0
    for i in range(n_w):
        for j in range(i + 1, n_w):
            ok, reason = _walls_pairwise_compatible(
                walls[i], walls[j], frames[i], frames[j],
                cos_thr=cos_thr, max_offset_m=max_offset_m,
                min_z_overlap_frac=min_z_overlap_frac,
                min_u_overlap_m=min_u_overlap_m,
                fixed_u_overlap=fixed_u_overlap,
            )
            if ok:
                compat[i, j] = compat[j, i] = True
            elif reason == "opening_conflict":
                opening_conflicts += 1

    # Strict all-pairs clique grouping (prevents transitive chaining A-B & B-C -> {A,B,C} when A-C fails!)
    assigned = [False] * n_w
    group_list: list[list[int]] = []
    # Deterministic order: process higher-degree / larger-area walls first
    order = sorted(range(n_w), key=lambda k: (-int(compat[k].sum()), -float(walls[k].get("area_m2", 0.0)), k))
    for i in order:
        if assigned[i]:
            continue
        grp = [i]
        assigned[i] = True
        for j in order:
            if not assigned[j] and all(compat[j, m] for m in grp):
                grp.append(j)
                assigned[j] = True
        group_list.append(sorted(grp))

    merged_walls: list[dict[str, Any]] = []
    n_merged_groups = 0
    for g_idx, idxs in enumerate(group_list):
        if len(idxs) == 1:
            merged_walls.append(walls[idxs[0]])
            continue
        n_merged_groups += 1
        # Compute area-weighted mean horizontal normal aligned to first wall
        n0 = frames[idxs[0]]["n_xy"]
        n_sum = np.zeros(2, dtype=np.float64)
        for k in idxs:
            nk = frames[k]["n_xy"]
            if np.dot(nk, n0) < 0:
                nk = -nk
            n_sum += nk * max(walls[k].get("area_m2", 1.0), 0.1)
        n_xy = n_sum / max(np.linalg.norm(n_sum), 1e-12)
        t_xy = np.array([-n_xy[1], n_xy[0]], dtype=np.float64)

        all_v = np.vstack([walls[k]["verts"] for k in idxs])
        n_vals = all_v[:, :2] @ n_xy
        mean_off = float(0.5 * (n_vals.min() + n_vals.max()))
        meas_thick = float(np.clip(n_vals.max() - n_vals.min(), 0.12, 0.26))

        # Project actual mesh triangles of each member wall onto (u, z) (preserving doorway/window openings!)
        uz_polys = [_wall_uz_polygon(walls[k], t_xy) for k in idxs]
        uz_polys = [p for p in uz_polys if p.is_valid and p.area > 0.05]
        if not uz_polys:
            for k in idxs:
                merged_walls.append(walls[k])
            continue

        u_raw = unary_union(uz_polys)
        u_geom = u_raw.simplify(0.03, preserve_topology=True)
        # Guard: if simplification altered area or hole count significantly, revert to unsimplified geometry
        raw_holes = sum(len(g.interiors) for g in (u_raw.geoms if isinstance(u_raw, MultiPolygon) else [u_raw]) if isinstance(g, Polygon))
        sim_holes = sum(len(g.interiors) for g in (u_geom.geoms if isinstance(u_geom, MultiPolygon) else [u_geom]) if isinstance(g, Polygon))
        if abs(u_geom.area - u_raw.area) > 0.01 or sim_holes != raw_holes:
            u_geom = u_raw

        poly_list = list(u_geom.geoms) if isinstance(u_geom, MultiPolygon) else [u_geom]
        u_axis = np.array([t_xy[0], t_xy[1], 0.0], dtype=np.float64)
        v_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)
        n_axis = np.array([n_xy[0], n_xy[1], 0.0], dtype=np.float64)
        origin_3d = np.array([n_xy[0] * mean_off, n_xy[1] * mean_off, 0.0], dtype=np.float64)

        built_any = False
        for sub_i, poly in enumerate(poly_list):
            if not isinstance(poly, Polygon) or poly.area < 0.30:
                continue
            v_new, f_new = _polygon_to_extruded_mesh_3d(poly, origin_3d, u_axis, v_axis, n_axis, meas_thick)
            if len(v_new) == 0 or len(f_new) == 0:
                continue
            built_any = True
            tris = v_new[f_new]
            area = float(0.5 * np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1).sum())
            rooms_joined = sorted({walls[k].get("room", "r") for k in idxs})
            merged_walls.append({
                "name": f"MergedWall_{g_idx + 1}_{sub_i + 1}",
                "room": "+".join(rooms_joined),
                "ifc_class": "IfcWall",
                "verts": v_new,
                "faces": f_new,
                "area_m2": area,
                "elevation_area_m2": float(poly.area),
                "n_holes": len(poly.interiors),
                "bbox_min": v_new.min(axis=0),
                "bbox_max": v_new.max(axis=0),
            })
        if not built_any:
            for k in idxs:
                merged_walls.append(walls[k])

    stats = {
        "walls_before": len(walls),
        "walls_after": len(merged_walls),
        "merged_groups": n_merged_groups,
        "opening_conflicts": opening_conflicts,
    }
    return others + merged_walls, stats
```

