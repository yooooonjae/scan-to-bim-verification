from __future__ import annotations
import heapq
import numpy as np
from spatial_ai.phase18_real_building_gt_cad_eval import _point_to_tris_sqdist_batch


try:
    import open3d as o3d
    HAS_OPEN3D = True
except Exception:
    o3d = None
    HAS_OPEN3D = False


def _filter_valid_faces(verts: np.ndarray, faces: np.ndarray) -> np.ndarray:
    """Remove out-of-range or fully NaN faces while retaining degenerate (zero-area) triangles safely."""
    if len(verts) == 0 or len(faces) == 0:
        return np.empty((0, 3), dtype=np.int32)
    f = np.asarray(faces, dtype=np.int32).reshape(-1, 3)
    valid = (f >= 0).all(axis=1) & (f < len(verts)).all(axis=1)
    return f[valid]


class ExactFloat64BVH:
    """Pure-NumPy exact float64 AABB-BVH with priority-queue branch-and-bound nearest-triangle search."""

    def __init__(self, verts: np.ndarray, faces: np.ndarray, leaf_size: int = 16) -> None:
        self.v = np.asarray(verts, dtype=np.float64).reshape(-1, 3)
        self.f = _filter_valid_faces(self.v, faces)
        self.leaf_size = max(4, int(leaf_size))
        self.nodes: list[tuple[np.ndarray, np.ndarray, int, int, np.ndarray | None]] = []
        if len(self.f) == 0:
            self.a = self.b = self.c = np.empty((0, 3), dtype=np.float64)
            return
        self.a = self.v[self.f[:, 0]]
        self.b = self.v[self.f[:, 1]]
        self.c = self.v[self.f[:, 2]]
        self.tri_min = np.minimum(np.minimum(self.a, self.b), self.c)
        self.tri_max = np.maximum(np.maximum(self.a, self.b), self.c)
        self.tri_cent = (self.a + self.b + self.c) / 3.0
        self._build(np.arange(len(self.f), dtype=np.int32))

    def _build(self, idx: np.ndarray) -> int:
        bmin = self.tri_min[idx].min(axis=0)
        bmax = self.tri_max[idx].max(axis=0)
        node_id = len(self.nodes)
        if len(idx) <= self.leaf_size:
            self.nodes.append((bmin, bmax, -1, -1, idx))
            return node_id
        span = bmax - bmin
        axis = int(np.argmax(span))
        order = idx[np.argsort(self.tri_cent[idx, axis])]
        mid = len(order) // 2
        self.nodes.append((bmin, bmax, -1, -1, None))
        left = self._build(order[:mid])
        right = self._build(order[mid:])
        self.nodes[node_id] = (bmin, bmax, left, right, None)
        return node_id

    @staticmethod
    def _point_aabb_sqdist(p: np.ndarray, bmin: np.ndarray, bmax: np.ndarray) -> float:
        dx = bmin[0] - p[0] if p[0] < bmin[0] else (p[0] - bmax[0] if p[0] > bmax[0] else 0.0)
        dy = bmin[1] - p[1] if p[1] < bmin[1] else (p[1] - bmax[1] if p[1] > bmax[1] else 0.0)
        dz = bmin[2] - p[2] if p[2] < bmin[2] else (p[2] - bmax[2] if p[2] > bmax[2] else 0.0)
        return float(dx * dx + dy * dy + dz * dz)

    def query(self, query_pts: np.ndarray) -> np.ndarray:
        q = np.asarray(query_pts, dtype=np.float64).reshape(-1, 3)
        if len(q) == 0 or len(self.nodes) == 0:
            return np.full(len(q), np.nan, dtype=np.float64)
        out = np.empty(len(q), dtype=np.float64)
        nodes = self.nodes
        a_all, b_all, c_all = self.a, self.b, self.c
        for qi in range(len(q)):
            p = q[qi]
            best_sq = float("inf")
            heap: list[tuple[float, int]] = [(self._point_aabb_sqdist(p, nodes[0][0], nodes[0][1]), 0)]
            while heap:
                lb, nid = heapq.heappop(heap)
                if lb >= best_sq:
                    break
                bmin, bmax, left, right, leaf_idx = nodes[nid]
                if leaf_idx is not None:
                    sq = _point_to_tris_sqdist_batch(
                        p[None, None, :],
                        a_all[leaf_idx][None, :, :],
                        b_all[leaf_idx][None, :, :],
                        c_all[leaf_idx][None, :, :],
                    )
                    m = float(sq.min())
                    if m < best_sq:
                        best_sq = m
                else:
                    lb_l = self._point_aabb_sqdist(p, nodes[left][0], nodes[left][1])
                    if lb_l < best_sq:
                        heapq.heappush(heap, (lb_l, left))
                    lb_r = self._point_aabb_sqdist(p, nodes[right][0], nodes[right][1])
                    if lb_r < best_sq:
                        heapq.heappush(heap, (lb_r, right))
            out[qi] = float(np.sqrt(max(best_sq, 0.0)))
        return out


def exact_global_point_to_mesh_distance(
    query_pts: np.ndarray,
    verts: np.ndarray,
    faces: np.ndarray,
    backend: str = "auto",
) -> tuple[np.ndarray, str]:
    """Exact global unsigned point-to-mesh distance (m).

    - backend='open3d': Shifts vertices & queries to common float64 local origin before float32
      Open3D RaycastingScene.compute_distance (unsigned global BVH, Embree on CPU).
    - backend='bvh_f64': Pure-NumPy exact float64 AABB-BVH branch-and-bound.
    - backend='auto': Uses Open3D RaycastingScene when available, else ExactFloat64BVH.
    """
    q = np.asarray(query_pts, dtype=np.float64).reshape(-1, 3)
    v = np.asarray(verts, dtype=np.float64).reshape(-1, 3)
    f = _filter_valid_faces(v, faces)
    if len(q) == 0 or len(f) == 0:
        return np.full(len(q), np.nan, dtype=np.float64), "empty"

    use_o3d = (backend == "open3d") or (backend == "auto" and HAS_OPEN3D)
    if use_o3d:
        if not HAS_OPEN3D:
            raise RuntimeError("Open3D requested but not installed")
        # Shift to common float64 local origin to avoid float32 precision loss on large CRS coordinates
        origin = v.mean(axis=0)
        v_loc = np.ascontiguousarray((v - origin[None, :]).astype(np.float32))
        q_loc = np.ascontiguousarray((q - origin[None, :]).astype(np.float32))
        f_u32 = np.ascontiguousarray(f.astype(np.uint32))
        scene = o3d.t.geometry.RaycastingScene()
        scene.add_triangles(o3d.core.Tensor(v_loc), o3d.core.Tensor(f_u32))
        d = scene.compute_distance(o3d.core.Tensor(q_loc)).numpy().astype(np.float64)
        return d, "open3d_raycasting_local_f32"

    bvh = ExactFloat64BVH(v, f, leaf_size=16)
    return bvh.query(q), "exact_bvh_f64"
