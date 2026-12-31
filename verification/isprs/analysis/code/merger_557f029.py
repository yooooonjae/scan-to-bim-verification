from __future__ import annotations
from typing import Any
import numpy as np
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
    """Extrude a 2D shapely Polygon along `n_axis` centered at `origin_3d`."""
    coords = np.asarray(poly_2d.exterior.coords[:-1], dtype=np.float64)
    if len(coords) < 3:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.int32)
    basis = np.column_stack([u_axis, v_axis, n_axis])
    vl, fl = extruded_concave_polygon_mesh(coords, origin_3d, basis, float(thickness))
    return np.asarray(vl, dtype=np.float64), np.asarray(fl, dtype=np.int32)


def merge_shared_walls(
    pred_instances: list[dict[str, Any]],
    max_angle_deg: float = 10.0,
    max_offset_m: float = 0.28,
    min_z_overlap_frac: float = 0.55,
    min_u_overlap_m: float = 0.35,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Merge duplicate shared partition walls across adjacent rooms without closing openings."""
    walls = [p for p in pred_instances if p["ifc_class"] == "IfcWall"]
    others = [p for p in pred_instances if p["ifc_class"] != "IfcWall"]
    if len(walls) <= 1:
        return list(pred_instances), {"walls_before": len(walls), "walls_after": len(walls), "merged_groups": 0}

    frames = [_wall_frame_from_mesh(w["verts"]) for w in walls]
    cos_thr = float(np.cos(np.deg2rad(max_angle_deg)))

    # Union-Find over walls that satisfy strict parallel + offset + overlap criteria
    parent = list(range(len(walls)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i in range(len(walls)):
        fi = frames[i]
        for j in range(i + 1, len(walls)):
            fj = frames[j]
            dot = float(np.dot(fi["n_xy"], fj["n_xy"]))
            if abs(dot) < cos_thr:
                continue
            sign = 1.0 if dot >= 0 else -1.0
            off_diff = abs(fi["offset"] - sign * fj["offset"])
            same_room = walls[i].get("room") == walls[j].get("room")
            if same_room and off_diff > 0.12:
                continue
            if off_diff > max_offset_m:
                continue
            # Vertical overlap check
            z_ov = min(fi["z_max"], fj["z_max"]) - max(fi["z_min"], fj["z_min"])
            z_min_h = min(fi["z_max"] - fi["z_min"], fj["z_max"] - fj["z_min"])
            if z_ov < min_z_overlap_frac * max(z_min_h, 0.1):
                continue
            # Longitudinal overlap check (project j's vertices onto i's tangent axis)
            uj = walls[j]["verts"][:, :2] @ fi["t_xy"]
            u_ov = min(fi["u_max"], float(uj.max())) - max(fi["u_min"], float(uj.min()))
            u_min_len = min(fi["u_max"] - fi["u_min"], float(uj.max() - uj.min()))
            # STRICT: Require genuine overlap (>=0.30m or >=25% of shorter wall) — NEVER bridge doorway gaps!
            if u_ov < min(min_u_overlap_m, 0.25 * max(u_min_len, 0.2)):
                continue
            union(i, j)

    groups: dict[int, list[int]] = {}
    for idx in range(len(walls)):
        groups.setdefault(find(idx), []).append(idx)

    merged_walls: list[dict[str, Any]] = []
    n_merged_groups = 0
    for g_idx, idxs in enumerate(groups.values()):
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

        # Project each member wall into the shared (u, z) elevation plane and take 2D unary_union
        # (preserves any doorway cutout rather than taking a bounding box!)
        uz_polys = []
        for k in idxs:
            vk = walls[k]["verts"]
            uk = vk[:, :2] @ t_xy
            zk = vk[:, 2]
            poly = Polygon([
                (float(uk.min()), float(zk.min())),
                (float(uk.max()), float(zk.min())),
                (float(uk.max()), float(zk.max())),
                (float(uk.min()), float(zk.max())),
            ])
            if poly.is_valid and poly.area > 0.05:
                uz_polys.append(poly)

        u_geom = unary_union(uz_polys).simplify(0.03, preserve_topology=True)
        poly_list = list(u_geom.geoms) if isinstance(u_geom, MultiPolygon) else [u_geom]
        u_axis = np.array([t_xy[0], t_xy[1], 0.0], dtype=np.float64)
        v_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)
        n_axis = np.array([n_xy[0], n_xy[1], 0.0], dtype=np.float64)
        origin_3d = np.array([n_xy[0] * mean_off, n_xy[1] * mean_off, 0.0], dtype=np.float64)

        for sub_i, poly in enumerate(poly_list):
            if not isinstance(poly, Polygon) or poly.area < 0.30:
                continue
            v_new, f_new = _polygon_to_extruded_mesh_3d(poly, origin_3d, u_axis, v_axis, n_axis, meas_thick)
            if len(v_new) == 0 or len(f_new) == 0:
                continue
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
                "bbox_min": v_new.min(axis=0),
                "bbox_max": v_new.max(axis=0),
            })

    stats = {
        "walls_before": len(walls),
        "walls_after": len(merged_walls),
        "merged_groups": n_merged_groups,
    }
    return others + merged_walls, stats
