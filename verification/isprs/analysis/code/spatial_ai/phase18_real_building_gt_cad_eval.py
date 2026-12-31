from __future__ import annotations
import numpy as np
from scipy.spatial import ConvexHull


def _point_to_tris_sqdist_batch(pts: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Exact Ericson vectorized 3D point-to-triangle squared distance.

    pts: (N, 1, 3) or (N, K, 3); a, b, c: (N, K, 3) -> returns (N, K) squared distances.
    """
    ab = b - a
    ac = c - a
    ap = pts - a
    d1 = np.sum(ab * ap, axis=-1)
    d2 = np.sum(ac * ap, axis=-1)

    bp = pts - b
    d3 = np.sum(ab * bp, axis=-1)
    d4 = np.sum(ac * bp, axis=-1)

    cp = pts - c
    d5 = np.sum(ab * cp, axis=-1)
    d6 = np.sum(ac * cp, axis=-1)

    vc = d1 * d4 - d3 * d2
    vb = d5 * d2 - d1 * d6
    va = d3 * d6 - d5 * d4

    # Default: face interior projection
    denom = 1.0 / np.maximum(va + vb + vc, 1e-18)
    v_face = vb * denom
    w_face = vc * denom
    closest = a + ab * v_face[..., None] + ac * w_face[..., None]

    # Edge BC
    m_bc = (va <= 0.0) & ((d4 - d3) >= 0.0) & ((d5 - d6) >= 0.0)
    w_bc = np.clip((d4 - d3) / np.maximum((d4 - d3) + (d5 - d6), 1e-18), 0.0, 1.0)
    closest = np.where(m_bc[..., None], b + (c - b) * w_bc[..., None], closest)

    # Edge AC
    m_ac = (vb <= 0.0) & (d2 >= 0.0) & (d6 <= 0.0)
    w_ac = np.clip(d2 / np.maximum(d2 - d6, 1e-18), 0.0, 1.0)
    closest = np.where(m_ac[..., None], a + ac * w_ac[..., None], closest)

    # Edge AB
    m_ab = (vc <= 0.0) & (d1 >= 0.0) & (d3 <= 0.0)
    v_ab = np.clip(d1 / np.maximum(d1 - d3, 1e-18), 0.0, 1.0)
    closest = np.where(m_ab[..., None], a + ab * v_ab[..., None], closest)

    # Vertex C
    m_c = (d6 >= 0.0) & (d5 <= d6)
    closest = np.where(m_c[..., None], c, closest)

    # Vertex B
    m_b = (d3 >= 0.0) & (d4 <= d3)
    closest = np.where(m_b[..., None], b, closest)

    # Vertex A
    m_a = (d1 <= 0.0) & (d2 <= 0.0)
    closest = np.where(m_a[..., None], a, closest)

    diff = pts - closest
    return np.sum(diff * diff, axis=-1)


def sample_triangles_uniform(
    verts: np.ndarray,
    faces: np.ndarray,
    face_gids: np.ndarray | None = None,
    pts_per_m2: float = 200.0,
    min_pts: int = 500,
    max_pts: int = 180000,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Uniformly sample points on triangle surfaces proportional to triangle area."""
    if len(faces) == 0 or len(verts) == 0:
        return np.empty((0, 3), dtype=np.float64), np.empty((0,), dtype=np.int32)

    rng = np.random.default_rng(seed)
    tris = verts[faces]
    v0, v1, v2 = tris[:, 0], tris[:, 1], tris[:, 2]
    areas = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)
    tot_area = float(areas.sum())
    if tot_area <= 1e-10:
        return np.empty((0, 3), dtype=np.float64), np.empty((0,), dtype=np.int32)

    n_samp = int(np.clip(int(round(tot_area * pts_per_m2)), min_pts, max_pts))
    probs = areas / tot_area
    tri_idx = rng.choice(len(tris), size=n_samp, p=probs)
    r1 = np.sqrt(rng.random(n_samp))[:, None]
    r2 = rng.random(n_samp)[:, None]
    pts = (1.0 - r1) * v0[tri_idx] + r1 * (1.0 - r2) * v1[tri_idx] + r1 * r2 * v2[tri_idx]
    gids = face_gids[tri_idx] if face_gids is not None else np.zeros(n_samp, dtype=np.int32)
    return pts, gids


def _convex_polygon_from_inliers(inliers: np.ndarray, normal: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Naive Convex-Hull 2D plane polygon (baseline without concave boundary tracing)."""
    center = inliers.mean(axis=0)
    n = normal / max(float(np.linalg.norm(normal)), 1e-12)
    ref = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    u = np.cross(n, ref); u /= max(float(np.linalg.norm(u)), 1e-12)
    v = np.cross(n, u)
    basis = np.vstack([u, v, n])
    uv = (inliers - center) @ basis[:2].T
    if len(uv) < 3:
        return uv, center, basis, 0.0
    hull = ConvexHull(uv)
    poly = uv[hull.vertices]
    return poly, center, basis, float(hull.volume)
