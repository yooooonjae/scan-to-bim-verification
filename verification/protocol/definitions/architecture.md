# Architecture

Implementation excerpts for inspection. See the parent protocol notes for context.

## Lines 60–130

```python
def compute_architectural_relevance_vectorized(pts: np.ndarray, cell_size: float = 0.40) -> np.ndarray:
    """Compute strictly geometry-only architectural relevance A_i in [0, 1] per point (O(N) vectorized)."""
    n = len(pts)
    if n < 20:
        return np.ones(n, dtype=np.float64)

    origin = pts.min(axis=0)
    loc = pts - origin[None, :]
    ijk = np.floor(loc / cell_size).astype(np.int64)
    # Pack 3D cell key and 2D XY column key
    sx = int(ijk[:, 0].max()) + 3
    sy = int(ijk[:, 1].max()) + 3
    sz = int(ijk[:, 2].max()) + 3
    cell_key = (ijk[:, 0] * sy + ijk[:, 1]) * sz + ijk[:, 2]
    uniq_c, inv_c, cnt_c = np.unique(cell_key, return_inverse=True, return_counts=True)
    m = len(uniq_c)

    # Recover cell (ix, iy, iz)
    c_iz = uniq_c % sz
    tmp = uniq_c // sz
    c_iy = tmp % sy
    c_ix = tmp // sy

    # 1. Vertical persistence per XY column: Z-span of occupied cells in each (ix, iy) column
    col_key = c_ix * sy + c_iy
    uniq_col, inv_col = np.unique(col_key, return_inverse=True)
    col_zmin = np.full(len(uniq_col), 10**9, dtype=np.int64)
    col_zmax = np.full(len(uniq_col), -10**9, dtype=np.int64)
    np.minimum.at(col_zmin, inv_col, c_iz)
    np.maximum.at(col_zmax, inv_col, c_iz)
    z_span_m = (col_zmax[inv_col] - col_zmin[inv_col] + 1) * cell_size
    # Normalize: architectural vertical elements (walls/columns/doors/stairs) span >= 1.8 m
    p_vert_c = np.clip((z_span_m - 0.40) / 1.80, 0.0, 1.0)

    # 2. Orthogonal architectural orientation + planarity via batched 3x3 cell PCA
    cnt_f = np.maximum(cnt_c.astype(np.float64), 1.0)
    mx = np.bincount(inv_c, weights=loc[:, 0], minlength=m) / cnt_f
    my = np.bincount(inv_c, weights=loc[:, 1], minlength=m) / cnt_f
    mz = np.bincount(inv_c, weights=loc[:, 2], minlength=m) / cnt_f
    dx = loc[:, 0] - mx[inv_c]
    dy = loc[:, 1] - my[inv_c]
    dz = loc[:, 2] - mz[inv_c]
    cov = np.zeros((m, 3, 3), dtype=np.float64)
    cov[:, 0, 0] = np.bincount(inv_c, weights=dx * dx, minlength=m) / cnt_f
    cov[:, 0, 1] = cov[:, 1, 0] = np.bincount(inv_c, weights=dx * dy, minlength=m) / cnt_f
    cov[:, 0, 2] = cov[:, 2, 0] = np.bincount(inv_c, weights=dx * dz, minlength=m) / cnt_f
    cov[:, 1, 1] = np.bincount(inv_c, weights=dy * dy, minlength=m) / cnt_f
    cov[:, 1, 2] = cov[:, 2, 1] = np.bincount(inv_c, weights=dy * dz, minlength=m) / cnt_f
    cov[:, 2, 2] = np.bincount(inv_c, weights=dz * dz, minlength=m) / cnt_f
    evals, evecs = np.linalg.eigh(cov)
    evals = np.maximum(evals, 0.0)
    nz_abs = np.abs(evecs[:, 2, 0])  # smallest eigenvector = local surface normal Z
    planarity = (evals[:, 1] - evals[:, 0]) / np.maximum(evals[:, 2], 1e-9)
    # High if normal is vertical (floor/ceiling/treads) OR horizontal (walls/columns/risers)
    ortho_align = np.maximum(
        np.clip((nz_abs - 0.78) / 0.20, 0.0, 1.0),
        np.clip((0.30 - nz_abs) / 0.25, 0.0, 1.0),
    )
    p_ortho_c = np.clip(0.65 * ortho_align + 0.35 * planarity, 0.0, 1.0)

    # 3. Structural connectivity (6-connected neighbor count in 0.40 m voxel grid)
    deg = np.zeros(m, dtype=np.float64)
    for d_off in (1, -1, sz, -sz, sy * sz, -sy * sz):
        nb_key = uniq_c + d_off
        pos = np.searchsorted(uniq_c, nb_key)
        valid = (pos < m) & (uniq_c[np.minimum(pos, m - 1)] == nb_key)
        deg += valid.astype(np.float64)
    p_conn_c = np.clip(deg / 4.0, 0.0, 1.0)

    a_cell = np.clip(0.45 * p_vert_c + 0.30 * p_ortho_c + 0.25 * p_conn_c, 0.0, 1.0)
    return a_cell[inv_c]
```

## Lines 133–212

```python
def sample_architecture_aware_balanced(
    pts: np.ndarray,
    target_n: int,
    alpha: float = 0.70,
    beta: float = 0.25,
    gamma: float = 1.6,
    w_min: float = 0.28,
    eta: float = 0.5,
    seed: int = 42,
    precomputed_c: np.ndarray | None = None,
    precomputed_a: np.ndarray | None = None,
) -> tuple[np.ndarray, float]:
    """Phase 40-41 Architecture-Aware & Spatially Balanced Exact-N Sampler (A-MCAQ).

    Stage 1: Spatial coverage (alpha * target_n) via single-pass uniform voxel representatives.
    Stage 2: Diminishing-returns detail allocation ((1 - alpha) * target_n) weighted by
             U_i = w_i / (1 + n_{cell(i)})^eta on remaining unselected points.
    """
    t0 = time.perf_counter()
    n = len(pts)
    if target_n >= n:
        return pts.copy(), 0.0

    c_scores = compute_light_multiscale_features(pts) if precomputed_c is None else precomputed_c
    a_scores = compute_architectural_relevance_vectorized(pts, cell_size=0.40) if precomputed_a is None else precomputed_a

    rng = np.random.default_rng(seed)
    n_cov = int(round(alpha * target_n))
    selected_mask = np.zeros(n, dtype=bool)

    # Stage 1: Uniform spatial coverage (preserving original point coordinates!)
    if n_cov > 0:
        origin = pts.min(axis=0)
        loc = pts - origin[None, :]
        keep_cov = n_cov / max(n, 1)
        vox_cov = float(np.clip(0.025 / np.sqrt(max(keep_cov * 1.15, 0.01)), 0.025, 0.30))
        ijk = np.floor(loc / vox_cov).astype(np.int64)
        sy = int(ijk[:, 1].max()) + 2
        sz = int(ijk[:, 2].max()) + 2
        vkey = (ijk[:, 0] * sy + ijk[:, 1]) * sz + ijk[:, 2]
        # Deterministic-per-seed random representative per occupied voxel (O(N log N) lex/sort)
        perm = rng.permutation(n)
        vkey_p = vkey[perm]
        _, first_idx = np.unique(vkey_p, return_index=True)
        cov_candidates = perm[first_idx]
        if len(cov_candidates) > n_cov:
            cov_idx = cov_candidates[rng.choice(len(cov_candidates), size=n_cov, replace=False)]
        else:
            cov_idx = cov_candidates
        selected_mask[cov_idx] = True

    n_selected = int(selected_mask.sum())
    n_det = target_n - n_selected

    # Stage 2: Architecture-aware diminishing-returns detail allocation on remaining points
    if n_det > 0:
        rem_idx = np.flatnonzero(~selected_mask)
        if len(rem_idx) <= n_det:
            selected_mask[rem_idx] = True
        else:
            # Compute per-0.40m-cell already-selected count n_i for diminishing returns U_i = w_i / (1 + n_i)^eta
            origin = pts.min(axis=0)
            ijk40 = np.floor((pts - origin[None, :]) / 0.40).astype(np.int64)
            sy40 = int(ijk40[:, 1].max()) + 2
            sz40 = int(ijk40[:, 2].max()) + 2
            k40 = (ijk40[:, 0] * sy40 + ijk40[:, 1]) * sz40 + ijk40[:, 2]
            _, inv40 = np.unique(k40, return_inverse=True)
            n_cell_sel = np.bincount(inv40, weights=selected_mask.astype(np.float64))

            s_rem = np.power(np.clip(c_scores[rem_idx], 0.0, 1.0), gamma) * (beta + (1.0 - beta) * a_scores[rem_idx])
            w_rem = w_min + (1.0 - w_min) * s_rem
            u_rem = w_rem / np.power(1.0 + n_cell_sel[inv40[rem_idx]], eta)

            u_rand = rng.uniform(1e-12, 1.0, size=len(rem_idx))
            keys = np.log(u_rand) / np.maximum(u_rem, 1e-6)
            pick_local = np.argpartition(keys, -n_det)[-n_det:]
            selected_mask[rem_idx[pick_local]] = True

    out = pts[selected_mask]
    return out, (time.perf_counter() - t0) * 1000.0
```

