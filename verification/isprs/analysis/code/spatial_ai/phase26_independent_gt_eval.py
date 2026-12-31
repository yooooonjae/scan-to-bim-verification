from __future__ import annotations
import numpy as np


def _sample_mesh_with_normals(
    verts: np.ndarray,
    faces: np.ndarray,
    pts_per_m2: float = 320.0,
    min_pts: int = 800,
    max_pts: int = 40000,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Uniformly sample points on triangles AND return exact unit triangle face normals."""
    if len(faces) == 0:
        return np.empty((0, 3)), np.empty((0, 3))
    v0 = verts[faces[:, 0]]
    v1 = verts[faces[:, 1]]
    v2 = verts[faces[:, 2]]
    cross = np.cross(v1 - v0, v2 - v0)
    areas = 0.5 * np.linalg.norm(cross, axis=1)
    tot = float(areas.sum())
    if tot <= 1e-10:
        return np.empty((0, 3)), np.empty((0, 3))
    n_s = int(np.clip(round(tot * pts_per_m2), min_pts, max_pts))
    probs = areas / tot
    rng = np.random.default_rng(seed)
    tri_idx = rng.choice(len(faces), size=n_s, p=probs)
    r1 = np.sqrt(rng.random(n_s))[:, None]
    r2 = rng.random(n_s)[:, None]
    pts = (1.0 - r1) * v0[tri_idx] + r1 * (1.0 - r2) * v1[tri_idx] + r1 * r2 * v2[tri_idx]
    fn = cross[tri_idx]
    fn_norm = np.linalg.norm(fn, axis=1, keepdims=True)
    fn = fn / np.maximum(fn_norm, 1e-12)
    return pts, fn
