from __future__ import annotations
from pathlib import Path
from typing import Any
import ifcopenshell.api as ifc_api
import numpy as np
from sklearn.cluster import DBSCAN
from spatial_ai.phase9_bim import ASSUMED_THICKNESS_M, fit_ransac_planes, validate_ifc4
from spatial_ai.phase11c_concave_bim import concave_polygon_from_inliers, extruded_concave_polygon_mesh, snap_wall_intersections
from spatial_ai.phase13_nonplanar_lidar_bim import fit_cylindrical_column_ransac
from spatial_ai.phase18_real_building_gt_cad_eval import _convex_polygon_from_inliers


def _voxel_downsample(pts: np.ndarray, vox: float = 0.025) -> np.ndarray:
    if len(pts) == 0:
        return np.empty((0, 3), dtype=np.float64)
    vk = np.floor(pts / vox).astype(np.int32)
    _, first, inv = np.unique(vk, axis=0, return_index=True, return_inverse=True)
    counts = np.bincount(inv).astype(np.float64)[:, None]
    out = np.zeros((len(first), 3), dtype=np.float64)
    np.add.at(out, inv, pts)
    return out / counts


def detect_residual_nonplanar_candidates(residual_pts: np.ndarray, z_floor: float, z_ceil: float) -> list[dict[str, Any]]:
    """Run geometry-only DBSCAN + cylindrical/verticality hypotheses on non-planar residual points.

    Strictly conservative: only promotes to IfcColumn if height >= 1.5 m, cylindrical fit passes
    >=110 deg arc & <=18 mm RMSE; otherwise abstains to IfcBuildingElementProxy (preventing furniture
    from being hallucinated as structural columns).
    """
    if len(residual_pts) < 120:
        return []
    sub = _voxel_downsample(residual_pts, vox=0.04)
    if len(sub) < 80:
        return []
    labels = DBSCAN(eps=0.14, min_samples=10).fit_predict(sub)
    out = []
    for cid in sorted(set(labels.tolist()) - {-1}):
        cpts = sub[labels == cid]
        if len(cpts) < 40:
            continue
        span = cpts.max(axis=0) - cpts.min(axis=0)
        h_z = float(span[2])
        w_xy = float(max(span[0], span[1]))
        # Candidate vertical slender column check
        if h_z >= 1.50 and w_xy <= 0.75 and float(cpts[:, 2].min()) <= z_floor + 0.35:
            fit = fit_cylindrical_column_ransac(cpts, seed=42 + cid, min_arc_deg=110.0, n_iters=80)
            if fit.get("valid") and fit.get("ifc_class") == "IfcColumn" and fit["rmse_mm"] <= 18.0:
                out.append({
                    "ifc_class": "IfcColumn",
                    "status": "promoted_residual_cylinder",
                    "pts": cpts,
                    "radius_m": float(fit["radius"]),
                    "rmse_mm": float(fit["rmse_mm"]),
                })
                continue
        # Otherwise abstain conservatively as non-planar proxy (furniture / fixtures / partial clutter)
        if h_z >= 0.40 and w_xy >= 0.30:
            out.append({
                "ifc_class": "IfcBuildingElementProxy",
                "status": "abstained_residual_nonplanar",
                "pts": cpts,
                "bbox_min": cpts.min(axis=0),
                "bbox_max": cpts.max(axis=0),
            })
    return out


def reconstruct_room_blind_ifc_elements(
    room_pts_world: np.ndarray,
    room_name: str,
    use_concave: bool = True,
    seed: int = 42,
) -> tuple[list[dict[str, Any]], int]:
    """Frozen blind geometry-only RANSAC + concave boundary + residual non-planar check on one room."""
    origin = room_pts_world.min(axis=0)
    pts_loc = room_pts_world - origin[None, :]
    z_min, z_max = float(pts_loc[:, 2].min()), float(pts_loc[:, 2].max())
    found, _ = fit_ransac_planes(pts_loc, seed=seed, threshold=0.035, min_points=220, max_planes=12, hypotheses=400)

    elements = []
    used = np.zeros(len(pts_loc), dtype=bool)
    for idx, pl in enumerate(found):
        inl = pts_loc[pl["indices"]]
        normal = pl["normal"]
        rmse_mm = pl["rmse_m"] * 1000.0
        if use_concave:
            poly_uv, center, basis, area, _ = concave_polygon_from_inliers(inl, normal, grid_res=0.14, simplify_tol=0.06)
        else:
            poly_uv, center, basis, area = _convex_polygon_from_inliers(inl, normal)
        if area < 0.65 or len(poly_uv) < 3:
            continue
        used[pl["indices"]] = True
        nz = abs(float(normal[2]))
        zc = float(center[2])
        if nz >= 0.85 and zc <= z_min + 0.40 and rmse_mm <= 28.0:
            cls_name, ifc_cls = "floor", "IfcSlab"
        elif nz >= 0.85 and zc >= z_max - 0.50 and rmse_mm <= 28.0:
            cls_name, ifc_cls = "ceiling", "IfcCovering"
        elif nz <= 0.25 and area >= 1.1 and rmse_mm <= 28.0:
            cls_name, ifc_cls = "wall", "IfcWall"
        else:
            cls_name, ifc_cls = "other", "IfcBuildingElementProxy"
        elements.append({
            "name": f"{room_name}_{ifc_cls}_{len(elements) + 1}",
            "room": room_name,
            "semantic_class": cls_name,
            "ifc_class": ifc_cls,
            "normal": normal.tolist(),
            "offset_m": float(pl["offset"]),
            "center": center.tolist(),
            "basis": basis.tolist(),
            "polygon_uv": poly_uv.tolist(),
            "assumed_thickness_m": ASSUMED_THICKNESS_M.get(cls_name, 0.12),
            "plane_rmse_mm": round(rmse_mm, 2),
            "origin_world": origin,
        })

    if use_concave:
        snap_wall_intersections(elements, max_snap_dist=0.25)

    # Convert elements to world meshes
    pred_instances = []
    for elem in elements:
        puv = np.asarray(elem["polygon_uv"], dtype=np.float64)
        bas = np.asarray(elem["basis"], dtype=np.float64)
        if puv.ndim != 2 or len(puv) < 3 or puv.shape[1] != 2 or bas.shape != (3, 3):
            continue
        try:
            vl, fl = extruded_concave_polygon_mesh(
                puv,
                np.asarray(elem["center"], dtype=np.float64),
                bas,
                float(elem["assumed_thickness_m"]),
            )
        except Exception:
            continue
        v = np.asarray(vl, dtype=np.float64) + origin[None, :]
        f = np.asarray(fl, dtype=np.int32)
        if len(v) == 0 or len(f) == 0:
            continue
        tris = v[f]
        area = float(0.5 * np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1).sum())
        pred_instances.append({
            "name": elem["name"],
            "room": room_name,
            "ifc_class": elem["ifc_class"],
            "verts": v,
            "faces": f,
            "area_m2": area,
            "bbox_min": v.min(axis=0),
            "bbox_max": v.max(axis=0),
        })

    # Residual non-planar cluster check (strictly abstains clutter/furniture; logs promoted columns)
    res_cands = detect_residual_nonplanar_candidates(pts_loc[~used], z_min, z_max)
    n_res_cols = sum(1 for c in res_cands if c["ifc_class"] == "IfcColumn")
    return pred_instances, n_res_cols


def export_building_ifc4(pred_instances: list[dict[str, Any]], building_name: str, out_ifc: Path) -> dict[str, Any]:
    """Export all reconstructed room elements into a single validated IFC4 file."""
    m = ifc_api.run("project.create_file", version="IFC4")
    project = ifc_api.run("root.create_entity", m, ifc_class="IfcProject", name=f"Phase 20 External — {building_name}")
    ifc_api.run("unit.assign_unit", m, units=[ifc_api.run("unit.add_si_unit", m, unit_type="LENGTHUNIT")])
    context = ifc_api.run("context.add_context", m, context_type="Model")
    body = ifc_api.run("context.add_context", m, context_type="Model", context_identifier="Body", target_view="MODEL_VIEW", parent=context)
    parent = project
    for cls, nm in [("IfcSite", building_name), ("IfcBuilding", building_name), ("IfcBuildingStorey", "Level 0")]:
        ent = ifc_api.run("root.create_entity", m, ifc_class=cls, name=nm)
        ifc_api.run("aggregate.assign_object", m, products=[ent], relating_object=parent)
        parent = ent
    storey = parent

    for inst in pred_instances:
        obj = ifc_api.run("root.create_entity", m, ifc_class=inst["ifc_class"], name=inst["name"])
        if inst["ifc_class"] == "IfcSlab":
            obj.PredefinedType = "FLOOR"
        elif inst["ifc_class"] == "IfcCovering":
            obj.PredefinedType = "CEILING"
        ifc_api.run("spatial.assign_container", m, products=[obj], relating_structure=storey)
        ifc_api.run("geometry.edit_object_placement", m, product=obj, matrix=np.eye(4))
        rep = ifc_api.run(
            "geometry.add_mesh_representation", m, context=body,
            vertices=[inst["verts"].tolist()], faces=[inst["faces"].tolist()],
        )
        ifc_api.run("geometry.assign_representation", m, product=obj, representation=rep)

    out_ifc.parent.mkdir(parents=True, exist_ok=True)
    m.write(str(out_ifc))
    return validate_ifc4(out_ifc)
