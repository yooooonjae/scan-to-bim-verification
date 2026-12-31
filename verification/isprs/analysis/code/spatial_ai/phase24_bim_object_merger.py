from __future__ import annotations
from typing import Any
import numpy as np
import shapely
from shapely.geometry import MultiPolygon, Polygon
from shapely.ops import unary_union
from spatial_ai.phase11c_concave_bim import extruded_concave_polygon_mesh


def _wall_frame_from_mesh(verts: np.ndarray) -> dict[str, Any]:
    """Extract horizontal normal, tangent, plane offset, u/z spans, and 2D (u, z) polygon from wall mesh."""
    center = 0.5 * (verts.min(axis=0) + verts.max(axis=0))
    xy = verts[:, :2] - center[:2]
    cov = (xy.T @ xy) / max(len(xy), 1)
    eigvals, eigvecs = np.linalg.eigh(cov)
    # Smallest XY eigenvalue = wall normal; largest XY eigenvalue = wall longitudinal tangent
    n_xy = eigvecs[:, 0]
    t_xy = eigvecs[:, 1]
    # Canonicalize normal sign so first non-zero component is positive
    if n_xy[0] < -1e-6 or (abs(n_xy[0]) <= 1e-6 and n_xy[1] < 0):
        n_xy = -n_xy
        t_xy = -t_xy
    n_xy = n_xy / max(np.linalg.norm(n_xy), 1e-12)
    t_xy = np.array([-n_xy[1], n_xy[0]], dtype=np.float64)

    n_proj = verts[:, :2] @ n_xy
    u_proj = verts[:, :2] @ t_xy
    z_proj = verts[:, 2]

    offset = float(np.mean(n_proj))
    thickness = float(np.max(n_proj) - np.min(n_proj))
    u_min, u_max = float(np.min(u_proj)), float(np.max(u_proj))
    z_min, z_max = float(np.min(z_proj)), float(np.max(z_proj))

    return {
        "n_xy": n_xy,
        "t_xy": t_xy,
        "offset": offset,
        "thickness": thickness,
        "u_min": u_min,
        "u_max": u_max,
        "z_min": z_min,
        "z_max": z_max,
        "center": center,
    }


def _polygon_to_extruded_mesh_3d(
    poly_2d: Polygon,
    origin_3d: np.ndarray,
    u_axis: np.ndarray,
    v_axis: np.ndarray,
    n_axis: np.ndarray,
    thickness: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Extrude a 2D shapely Polygon (with arbitrary concave cutouts and interior holes) along `n_axis`."""
    if not isinstance(poly_2d, Polygon) or poly_2d.is_empty or poly_2d.area < 1e-6:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.int32)
    poly_clean = poly_2d if poly_2d.is_valid else poly_2d.buffer(0)
    if not isinstance(poly_clean, Polygon) or poly_clean.is_empty:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.int32)

    # Fast path when no interior holes and simple exterior
    if len(poly_clean.interiors) == 0:
        coords = np.asarray(poly_clean.exterior.coords[:-1], dtype=np.float64)
        if len(coords) < 3:
            return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.int32)
        basis = np.column_stack([u_axis, v_axis, n_axis])
        vl, fl = extruded_concave_polygon_mesh(coords, origin_3d, basis, float(thickness))
        return np.asarray(vl, dtype=np.float64), np.asarray(fl, dtype=np.int32)

    # General hole-preserving extrusion using constrained Delaunay triangulation (Shapely >= 2.1)
    cdt = shapely.constrained_delaunay_triangles(poly_clean)
    tris_2d = []
    for geom in getattr(cdt, "geoms", [cdt]):
        if isinstance(geom, Polygon) and geom.area > 1e-8 and poly_clean.contains(geom.representative_point()):
            c = np.asarray(geom.exterior.coords[:-1], dtype=np.float64)
            if len(c) == 3:
                # Ensure CCW orientation in (u, v)
                cross = (c[1, 0] - c[0, 0]) * (c[2, 1] - c[0, 1]) - (c[1, 1] - c[0, 1]) * (c[2, 0] - c[0, 0])
                if cross < 0:
                    c = c[[0, 2, 1]]
                tris_2d.append(c)
    if not tris_2d:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.int32)

    # Build deduplicated 2D vertex table for front (+half_t) and back (-half_t) caps
    half_t = 0.5 * float(thickness)
    vert_map: dict[tuple[int, int], int] = {}
    pts_2d: list[tuple[float, float]] = []

    def _vid(xy: np.ndarray) -> int:
        key = (int(round(float(xy[0]) * 1e6)), int(round(float(xy[1]) * 1e6)))
        if key not in vert_map:
            vert_map[key] = len(pts_2d)
            pts_2d.append((float(xy[0]), float(xy[1])))
        return vert_map[key]

    cap_tris: list[tuple[int, int, int]] = []
    for tri in tris_2d:
        cap_tris.append((_vid(tri[0]), _vid(tri[1]), _vid(tri[2])))

    # Ensure every ring vertex (exterior + holes) is registered for side-wall quads
    rings: list[tuple[list[int], bool]] = []
    ext_c = np.asarray(poly_clean.exterior.coords[:-1], dtype=np.float64)
    # Signed area > 0 => CCW
    ext_area = 0.5 * float(np.sum(ext_c[:, 0] * np.roll(ext_c[:, 1], -1) - np.roll(ext_c[:, 0], -1) * ext_c[:, 1]))
    if ext_area < 0:
        ext_c = ext_c[::-1]
    rings.append(([_vid(p) for p in ext_c], False))
    for hole in poly_clean.interiors:
        hc = np.asarray(hole.coords[:-1], dtype=np.float64)
        h_area = 0.5 * float(np.sum(hc[:, 0] * np.roll(hc[:, 1], -1) - np.roll(hc[:, 0], -1) * hc[:, 1]))
        if h_area > 0:
            hc = hc[::-1]  # CW for interior holes so side normals point inward into the opening
        rings.append(([_vid(p) for p in hc], True))

    pts_2d_arr = np.asarray(pts_2d, dtype=np.float64)
    n_v = len(pts_2d_arr)
    front_3d = origin_3d[None, :] + pts_2d_arr[:, 0:1] * u_axis[None, :] + pts_2d_arr[:, 1:2] * v_axis[None, :] + half_t * n_axis[None, :]
    back_3d = origin_3d[None, :] + pts_2d_arr[:, 0:1] * u_axis[None, :] + pts_2d_arr[:, 1:2] * v_axis[None, :] - half_t * n_axis[None, :]
    verts_3d = np.vstack([front_3d, back_3d])

    faces: list[tuple[int, int, int]] = []
    for a, b, c in cap_tris:
        faces.append((a, b, c))                   # front cap (+n)
        faces.append((n_v + a, n_v + c, n_v + b)) # back cap (-n)
    for ring_ids, _is_hole in rings:
        m = len(ring_ids)
        for i in range(m):
            u0, u1 = ring_ids[i], ring_ids[(i + 1) % m]
            b0, b1 = n_v + u0, n_v + u1
            faces.append((u0, b0, b1))
            faces.append((u0, b1, u1))

    return verts_3d, np.asarray(faces, dtype=np.int32)


def _wall_uz_polygon(wall: dict[str, Any], t_xy: np.ndarray) -> Polygon:
    """Project actual wall mesh triangles onto the (u, z) elevation plane (preserving openings/holes)."""
    verts = np.asarray(wall["verts"], dtype=np.float64)
    faces = np.asarray(wall.get("faces", []), dtype=np.int32)
    u = verts[:, :2] @ t_xy
    z = verts[:, 2]
    if len(faces) > 0:
        tri_polys = []
        for f in faces:
            p0 = (float(u[f[0]]), float(z[f[0]]))
            p1 = (float(u[f[1]]), float(z[f[1]]))
            p2 = (float(u[f[2]]), float(z[f[2]]))
            area2 = abs((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]))
            if area2 > 1e-5:
                tp = Polygon([p0, p1, p2])
                if tp.is_valid and tp.area > 1e-5:
                    tri_polys.append(tp)
        if tri_polys:
            geom = unary_union(tri_polys)
            if not geom.is_valid:
                geom = geom.buffer(0)
            if isinstance(geom, MultiPolygon):
                geom = max(geom.geoms, key=lambda g: g.area)
            if isinstance(geom, Polygon) and geom.area > 0.05:
                return geom
    return Polygon([
        (float(u.min()), float(z.min())),
        (float(u.max()), float(z.min())),
        (float(u.max()), float(z.max())),
        (float(u.min()), float(z.max())),
    ])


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


def unify_storey_slabs(
    pred_instances: list[dict[str, Any]],
    target_class: str = "IfcSlab",
    z_tol_m: float = 0.25,
    wall_bridge_m: float = 0.14,
    thickness_m: float = 0.12,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Unify per-room horizontal slabs on the same storey elevation into continuous storey slabs."""
    slabs = [p for p in pred_instances if p["ifc_class"] == target_class]
    others = [p for p in pred_instances if p["ifc_class"] != target_class]
    if len(slabs) <= 1:
        return list(pred_instances), {f"{target_class}_before": len(slabs), f"{target_class}_after": len(slabs)}

    # Cluster slabs by median Z elevation
    z_meds = [float(np.median(s["verts"][:, 2])) for s in slabs]
    order = np.argsort(z_meds)
    clusters: list[list[int]] = []
    for idx in order:
        if not clusters or abs(z_meds[idx] - np.mean([z_meds[k] for k in clusters[-1]])) > z_tol_m:
            clusters.append([int(idx)])
        else:
            clusters[-1].append(int(idx))

    unified_slabs: list[dict[str, Any]] = []
    u_axis = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    v_axis = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    n_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    for c_idx, idxs in enumerate(clusters):
        if len(idxs) == 1:
            unified_slabs.append(slabs[idxs[0]])
            continue
        xy_polys = []
        z_all = []
        for k in idxs:
            vk = slabs[k]["verts"]
            fk = slabs[k]["faces"]
            z_all.append(float(np.median(vk[:, 2])))
            # Exact concave 2D footprint via union of horizontal mesh triangles (never ConvexHull!)
            tri_polys = []
            for tri in fk:
                pts2 = vk[tri, :2]
                p = Polygon(pts2)
                if p.is_valid and p.area > 1e-4:
                    tri_polys.append(p)
            if tri_polys:
                poly = unary_union(tri_polys).buffer(0)
                if poly.is_valid and poly.area > 0.25:
                    xy_polys.append(poly)
        if not xy_polys:
            for k in idxs:
                unified_slabs.append(slabs[k])
            continue

        # Morphological closing bridges ONLY the 12-20cm interior partition wall footprints between rooms
        u_geom = unary_union([p.buffer(wall_bridge_m, join_style=2) for p in xy_polys]).buffer(-wall_bridge_m, join_style=2)
        u_geom = u_geom.simplify(0.05, preserve_topology=True)
        poly_list = list(u_geom.geoms) if isinstance(u_geom, MultiPolygon) else [u_geom]
        z_mean = float(np.median(z_all))
        origin_3d = np.array([0.0, 0.0, z_mean], dtype=np.float64)

        for sub_i, poly in enumerate(poly_list):
            if not isinstance(poly, Polygon) or poly.area < 0.50:
                continue
            v_new, f_new = _polygon_to_extruded_mesh_3d(poly, origin_3d, u_axis, v_axis, n_axis, thickness_m)
            if len(v_new) == 0 or len(f_new) == 0:
                continue
            tris = v_new[f_new]
            area = float(0.5 * np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1).sum())
            unified_slabs.append({
                "name": f"Storey_{target_class}_{c_idx + 1}_{sub_i + 1}",
                "room": "StoreyUnified",
                "ifc_class": target_class,
                "verts": v_new,
                "faces": f_new,
                "area_m2": area,
                "bbox_min": v_new.min(axis=0),
                "bbox_max": v_new.max(axis=0),
            })

    stats = {
        f"{target_class}_before": len(slabs),
        f"{target_class}_after": len(unified_slabs),
    }
    return others + unified_slabs, stats
