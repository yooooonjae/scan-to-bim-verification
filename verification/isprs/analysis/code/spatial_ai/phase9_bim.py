from __future__ import annotations
from pathlib import Path
from typing import Any
import ifcopenshell as ifc
import ifcopenshell.geom as ifc_geom
import ifcopenshell.validate as ifc_validate
import numpy as np


ASSUMED_THICKNESS_M = {
    "wall": 0.12,
    "floor": 0.12,
    "ceiling": 0.03,
    "door": 0.04,
    "window": 0.04,
    "other": 0.02,
}


def plane_orthonormal_basis(normal: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = np.asarray(normal, dtype=np.float64)
    n = n / max(np.linalg.norm(n), 1e-12)
    ref = np.array([0.0, 1.0, 0.0]) if abs(n[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(n, ref)
    u /= max(np.linalg.norm(u), 1e-12)
    v = np.cross(n, u)
    v /= max(np.linalg.norm(v), 1e-12)
    return u, v, n


def fit_ransac_planes(
    pts: np.ndarray,
    seed: int = 42,
    threshold: float = 0.03,
    min_points: int = 35,
    max_planes: int = 6,
    hypotheses: int = 300,
) -> tuple[list[dict[str, Any]], np.ndarray]:
    """Greedy RANSAC + SVD least-squares refinement; preserves arbitrary non-Manhattan planes."""
    rng = np.random.default_rng(seed)
    idx = np.arange(len(pts))
    out: list[dict[str, Any]] = []
    for _ in range(max_planes):
        if len(idx) < min_points:
            break
        sub = pts[idx]
        best_mask = None
        best_count = 0
        for _ in range(hypotheses):
            q = sub[rng.choice(len(sub), 3, replace=False)]
            n = np.cross(q[1] - q[0], q[2] - q[0])
            norm = np.linalg.norm(n)
            if norm < 1e-8:
                continue
            n /= norm
            d = -float(n @ q[0])
            mask = np.abs(sub @ n + d) < threshold
            c = int(mask.sum())
            if c > best_count:
                best_count = c
                best_mask = mask
        if best_mask is None or best_count < min_points:
            break
        center = sub[best_mask].mean(axis=0)
        _, _, vt = np.linalg.svd(sub[best_mask] - center, full_matrices=False)
        n = vt[-1]
        n /= max(np.linalg.norm(n), 1e-12)
        d = -float(n @ center)
        refined = np.abs(sub @ n + d) < threshold
        if int(refined.sum()) < min_points:
            break
        rmse = float(np.sqrt(np.mean((sub[refined] @ n + d) ** 2)))
        out.append({"normal": n, "offset": d, "indices": idx[refined], "rmse_m": rmse})
        idx = idx[~refined]
    return out, idx


def validate_ifc4(path: Path) -> dict[str, Any]:
    m = ifc.open(str(path))
    logger = ifc_validate.json_logger()
    ifc_validate.validate(m, logger, express_rules=True)
    settings = ifc_geom.settings()
    settings.set(settings.USE_WORLD_COORDS, True)
    products = {p.id(): p for p in (m.by_type("IfcBuildingElement") + m.by_type("IfcCovering"))}.values()
    geoms = []
    for p in products:
        shape = ifc_geom.create_shape(settings, p)
        verts = np.asarray(shape.geometry.verts).reshape(-1, 3)
        geoms.append(
            {
                "name": p.Name,
                "ifc_class": p.is_a(),
                "vertices": int(len(verts)),
                "bbox_min": verts.min(axis=0).tolist(),
                "bbox_max": verts.max(axis=0).tolist(),
            }
        )
    return {
        "file": str(path).replace("\\", "/"),
        "schema": m.schema,
        "schema_validation_issues": len(logger.statements),
        "issues": logger.statements,
        "n_elements_validated": len(geoms),
        "geometry": geoms,
    }
