from __future__ import annotations
import math
from typing import Any
import numpy as np


def _fit_circle_kasa(xy: np.ndarray) -> tuple[float, float, float]:
    """Fast algebraic Kasa circle fit in 2D: returns (cx, cy, radius)."""
    A = np.column_stack([2.0 * xy[:, 0], 2.0 * xy[:, 1], np.ones(len(xy))])
    b = xy[:, 0] ** 2 + xy[:, 1] ** 2
    sol, _, _, _ = np.linalg.lstsq(A, b, rcond=None)
    cx, cy = float(sol[0]), float(sol[1])
    r = math.sqrt(max(1e-8, float(sol[2]) + cx ** 2 + cy ** 2))
    return cx, cy, r


def fit_cylindrical_column_ransac(
    pts: np.ndarray,
    seed: int = 42,
    inlier_thresh: float = 0.02,
    min_arc_deg: float = 110.0,
    max_rmse_mm: float = 18.0,
    n_iters: int = 250,
) -> dict[str, Any]:
    """Fit a vertical cylindrical column with RANSAC + algebraic refinement and conservative arc-coverage gating."""
    if len(pts) < 25:
        return {"valid": False, "promotion": "abstained_insufficient_points", "observed_arc_deg": 0.0}

    xy = pts[:, :2]
    rng = np.random.default_rng(seed)
    best_inliers = None
    best_count = 0

    for _ in range(n_iters):
        idx = rng.choice(len(xy), size=3, replace=False)
        p1, p2, p3 = xy[idx]
        # 3-point circumcircle
        ax, ay = p1
        bx, by = p2
        cx_, cy_ = p3
        d = 2.0 * (ax * (by - cy_) + bx * (cy_ - ay) + cx_ * (ay - by))
        if abs(d) < 1e-6:
            continue
        ux = ((ax**2 + ay**2) * (by - cy_) + (bx**2 + by**2) * (cy_ - ay) + (cx_**2 + cy_**2) * (ay - by)) / d
        uy = ((ax**2 + ay**2) * (cx_ - bx) + (bx**2 + by**2) * (ax - cx_) + (cx_**2 + cy_**2) * (bx - ax)) / d
        r = math.hypot(ax - ux, ay - uy)
        if not (0.08 <= r <= 1.20):
            continue
        resid = np.abs(np.hypot(xy[:, 0] - ux, xy[:, 1] - uy) - r)
        inl = resid <= inlier_thresh
        cnt = int(inl.sum())
        if cnt > best_count:
            best_count = cnt
            best_inliers = inl

    if best_inliers is None or best_count < 20:
        return {"valid": False, "promotion": "abstained_ransac_failed", "observed_arc_deg": 0.0}

    # Refine on inliers with Kasa least squares
    cx, cy, r = _fit_circle_kasa(xy[best_inliers])
    radial_err = np.abs(np.hypot(xy[best_inliers, 0] - cx, xy[best_inliers, 1] - cy) - r)
    rmse_mm = float(np.sqrt(np.mean(radial_err ** 2)) * 1000.0)
    z0, z1 = float(pts[best_inliers, 2].min()), float(pts[best_inliers, 2].max())
    height = z1 - z0

    # Compute observed azimuthal arc coverage in 5-degree bins (72 bins)
    angles = np.mod(np.rad2deg(np.arctan2(xy[best_inliers, 1] - cy, xy[best_inliers, 0] - cx)), 360.0)
    bins = np.floor(angles / 5.0).astype(int) % 72
    observed_arc_deg = float(len(np.unique(bins)) * 5.0)

    promoted = (observed_arc_deg >= min_arc_deg) and (rmse_mm <= max_rmse_mm) and (height >= 1.2) and (0.08 <= r <= 1.0)
    return {
        "valid": True,
        "primitive_type": "cylinder",
        "ifc_class": "IfcColumn" if promoted else "IfcBuildingElementProxy",
        "promotion": "promoted_ifc_column" if promoted else "abstained_low_arc_or_noise",
        "cx": cx, "cy": cy, "radius": r, "z0": z0, "z1": z1, "height": height,
        "rmse_mm": rmse_mm,
        "observed_arc_deg": observed_arc_deg,
        "inlier_count": best_count,
    }
