from __future__ import annotations
import math
from typing import Any
import numpy as np
from scipy.ndimage import binary_closing
from scipy.spatial import ConvexHull
from shapely.geometry import Polygon, box as shapely_box
from shapely.ops import triangulate, unary_union
from spatial_ai.phase9_bim import plane_orthonormal_basis


def concave_polygon_from_inliers(
    pts: np.ndarray,
    normal: np.ndarray,
    grid_res: float = 0.08,
    simplify_tol: float = 0.04,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Extract a concave 2D boundary polygon in plane-local (u, v) coordinates via morphological grid union.

    Returns (concave_poly_uv [K,2], center [3], basis [3,3], concave_area_m2, convex_area_m2).
    """
    center = pts.mean(axis=0)
    u, v, n = plane_orthonormal_basis(normal)
    basis = np.column_stack([u, v, n])
    uv = ((pts - center) @ basis)[:, :2]
    convex_area = float(ConvexHull(uv).volume) if len(uv) >= 3 else 0.0

    # Quantize to 2D occupancy grid
    uv_min = uv.min(axis=0) - grid_res
    uv_max = uv.max(axis=0) + grid_res
    ij = np.floor((uv - uv_min) / grid_res).astype(int)
    w = int(math.ceil((uv_max[0] - uv_min[0]) / grid_res)) + 2
    h = int(math.ceil((uv_max[1] - uv_min[1]) / grid_res)) + 2
    grid = np.zeros((h, w), dtype=bool)
    grid[ij[:, 1], ij[:, 0]] = True
    # Single-cell morphological closing bridges discretization noise without hallucinating large cutouts
    closed = binary_closing(grid, structure=np.ones((3, 3), dtype=bool))
    ys, xs = np.nonzero(closed)
    cells = [
        shapely_box(
            uv_min[0] + x * grid_res,
            uv_min[1] + y * grid_res,
            uv_min[0] + (x + 1) * grid_res,
            uv_min[1] + (y + 1) * grid_res,
        )
        for y, x in zip(ys, xs)
    ]
    merged = unary_union(cells)
    if merged.geom_type == "MultiPolygon":
        poly = max(merged.geoms, key=lambda g: g.area)
    else:
        poly = merged
    simp = poly.simplify(simplify_tol, preserve_topology=True)
    if simp.geom_type == "MultiPolygon":
        simp = max(simp.geoms, key=lambda g: g.area)
    coords = np.asarray(simp.exterior.coords[:-1], dtype=np.float64)
    return coords, center, basis, float(simp.area), convex_area


def extruded_concave_polygon_mesh(
    poly_uv: np.ndarray,
    center: np.ndarray,
    basis: np.ndarray,
    thickness: float,
) -> tuple[list[tuple[float, float, float]], list[tuple[int, int, int]]]:
    """Build a watertight triangulated 3D prism mesh from an arbitrary (possibly concave) 2D polygon."""
    poly = Polygon(poly_uv)
    if not poly.is_valid:
        poly = poly.buffer(0)
        if poly.geom_type == "MultiPolygon":
            poly = max(poly.geoms, key=lambda g: g.area)
    coords = np.asarray(poly.exterior.coords[:-1], dtype=np.float64)
    # Enforce CCW winding
    n_v = len(coords)
    signed_area = 0.5 * sum(
        coords[i, 0] * coords[(i + 1) % n_v, 1] - coords[(i + 1) % n_v, 0] * coords[i, 1]
        for i in range(n_v)
    )
    if signed_area < 0:
        coords = coords[::-1]
        poly = Polygon(coords)

    # Constrained triangulation inside the concave polygon
    coord_lookup = {(round(float(c[0]), 6), round(float(c[1]), 6)): idx for idx, c in enumerate(coords)}
    cap_tris: list[tuple[int, int, int]] = []
    for tri in triangulate(poly):
        if not poly.contains(tri.representative_point()):
            continue
        t_coords = list(tri.exterior.coords[:-1])
        idxs = []
        for tc in t_coords:
            key = (round(float(tc[0]), 6), round(float(tc[1]), 6))
            if key in coord_lookup:
                idxs.append(coord_lookup[key])
            else:
                # Nearest boundary vertex fallback
                dists = np.linalg.norm(coords - np.array(tc), axis=-1)
                idxs.append(int(np.argmin(dists)))
        if len(set(idxs)) == 3:
            # Ensure CCW in UV
            a, b, c = coords[idxs[0]], coords[idxs[1]], coords[idxs[2]]
            cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            cap_tris.append((idxs[0], idxs[1], idxs[2]) if cross > 0 else (idxs[0], idxs[2], idxs[1]))

    half_t = thickness / 2.0
    bot_local = np.column_stack([coords, np.full(n_v, -half_t)])
    top_local = np.column_stack([coords, np.full(n_v, +half_t)])
    verts_world = np.vstack([bot_local, top_local]) @ basis.T + center
    verts = [tuple(float(x) for x in v) for v in verts_world]

    faces: list[tuple[int, int, int]] = []
    for i0, i1, i2 in cap_tris:
        faces.append((i0, i2, i1))  # bottom (CW)
        faces.append((n_v + i0, n_v + i1, n_v + i2))  # top (CCW)
    for i in range(n_v):
        j = (i + 1) % n_v
        faces.append((i, j, n_v + j))
        faces.append((i, n_v + j, n_v + i))
    return verts, faces


def snap_wall_intersections(
    elements: list[dict[str, Any]],
    max_snap_dist: float = 0.22,
) -> list[dict[str, Any]]:
    """Snap adjacent wall polygon boundary vertices to their exact analytical 3D plane intersection line."""
    walls = [e for e in elements if e["semantic_class"] == "wall"]
    snap_log: list[dict[str, Any]] = []

    for i in range(len(walls)):
        for j in range(i + 1, len(walls)):
            w1, w2 = walls[i], walls[j]
            n1 = np.asarray(w1["normal"], dtype=np.float64)
            n2 = np.asarray(w2["normal"], dtype=np.float64)
            d1, d2 = float(w1["offset_m"]), float(w2["offset_m"])
            cos_a = abs(float(n1 @ n2))
            ang = math.degrees(math.acos(min(1.0, cos_a)))
            if ang < 25.0 or ang > 155.0:
                continue
            line_dir = np.cross(n1, n2)
            line_dir /= max(np.linalg.norm(line_dir), 1e-12)
            # Point on intersection line closest to origin
            A = np.vstack([n1, n2, line_dir])
            b = np.array([-d1, -d2, 0.0])
            p0 = np.linalg.solve(A, b)

            # Check if both walls actually approach this intersection line
            def world_verts(w: dict[str, Any]) -> np.ndarray:
                uv = np.asarray(w["polygon_uv"], dtype=np.float64)
                return np.column_stack([uv, np.zeros(len(uv))]) @ np.asarray(w["basis"]).T + np.asarray(w["center"])

            v1 = world_verts(w1)
            v2 = world_verts(w2)
            dist1 = np.linalg.norm(np.cross(v1 - p0, line_dir), axis=-1)
            dist2 = np.linalg.norm(np.cross(v2 - p0, line_dir), axis=-1)
            if dist1.min() > max_snap_dist or dist2.min() > max_snap_dist:
                continue

            # Check overlap along the intersection line
            t1 = (v1[dist1 <= max_snap_dist] - p0) @ line_dir
            t2 = (v2[dist2 <= max_snap_dist] - p0) @ line_dir
            if max(t1.min(), t2.min()) > min(t1.max(), t2.max()) + 0.15:
                continue

            before_mm = float(max(dist1[dist1 <= max_snap_dist].mean(), dist2[dist2 <= max_snap_dist].mean()) * 1000.0)

            for w, v_world, dists in ((w1, v1, dist1), (w2, v2, dist2)):
                basis = np.asarray(w["basis"], dtype=np.float64)
                center = np.asarray(w["center"], dtype=np.float64)
                uv = np.asarray(w["polygon_uv"], dtype=np.float64).copy()
                for idx in np.flatnonzero(dists <= max_snap_dist):
                    proj_pt = p0 + float((v_world[idx] - p0) @ line_dir) * line_dir
                    uv[idx] = ((proj_pt - center) @ basis)[:2]
                w["polygon_uv"] = uv.tolist()

            v1_after = world_verts(w1)
            v2_after = world_verts(w2)
            d1_a = np.linalg.norm(np.cross(v1_after - p0, line_dir), axis=-1)
            d2_a = np.linalg.norm(np.cross(v2_after - p0, line_dir), axis=-1)
            after_mm = float(max(d1_a[dist1 <= max_snap_dist].mean(), d2_a[dist2 <= max_snap_dist].mean()) * 1000.0)
            snap_log.append(
                {
                    "wall_a": w1["name"],
                    "wall_b": w2["name"],
                    "dihedral_deg": round(ang, 2),
                    "gap_before_mm": round(before_mm, 2),
                    "gap_after_mm": round(after_mm, 3),
                }
            )
    return snap_log
