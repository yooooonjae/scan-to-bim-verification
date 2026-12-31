# Count current

Implementation excerpts for inspection. See the parent protocol notes for context.

## Lines 66–103

```python
def _match_exact_count(
    sampled: np.ndarray,
    full_pts: np.ndarray,
    target_n: int,
    priority_scores: np.ndarray | None = None,
    seed: int = 42,
) -> np.ndarray:
    """Guarantee exact duplicate-free output count == target_n (N_output == N_unique == target_n)."""
    # Deduplicate sampled input first (rounded to 1e-6 m)
    if len(sampled) > 0:
        _, uniq_s_idx = np.unique(np.round(sampled, 6), axis=0, return_index=True)
        sampled = sampled[np.sort(uniq_s_idx)]
    n_cur = len(sampled)
    if n_cur == target_n:
        return sampled
    rng = np.random.default_rng(seed)
    if n_cur > target_n:
        idx = rng.choice(n_cur, size=target_n, replace=False)
        return sampled[idx]
    # Top up deterministically from remaining UNSELECTED unique points (never reusing sampled coords!)
    need = target_n - n_cur
    _, uniq_f_idx = np.unique(np.round(full_pts, 6), axis=0, return_index=True)
    uniq_f_idx = np.sort(uniq_f_idx)
    if n_cur > 0:
        s_keys = set(map(tuple, np.round(sampled, 6)))
        f_rounded = np.round(full_pts[uniq_f_idx], 6)
        unselected_mask = np.fromiter((tuple(r) not in s_keys for r in f_rounded), dtype=bool, count=len(uniq_f_idx))
        rem_idx = uniq_f_idx[unselected_mask]
    else:
        rem_idx = uniq_f_idx
    if len(rem_idx) < need:
        raise ValueError(f"Insufficient unique points to meet target_n={target_n}: have {n_cur} + {len(rem_idx)} unique remaining.")
    if priority_scores is not None and len(priority_scores) == len(full_pts):
        order_local = np.argsort(-priority_scores[rem_idx])
        add_pts = full_pts[rem_idx[order_local[:need]]]
    else:
        add_pts = full_pts[rng.choice(rem_idx, size=need, replace=False)]
    return np.vstack([sampled, add_pts])
```

## Lines 106–124

```python
def _uniform_exact_n(pts: np.ndarray, target_n: int, seed: int = 42) -> tuple[np.ndarray, float]:
    t0 = time.perf_counter()
    origin = pts.min(axis=0)
    loc = pts - origin[None, :]
    lo, hi = 0.025, 0.350
    best = pts
    best_d = 10**12
    for _ in range(12):
        mv = 0.5 * (lo + hi)
        sub = _voxel_centroids(loc, mv)
        d = abs(len(sub) - target_n)
        if d < best_d:
            best_d, best = d, sub + origin[None, :]
        if len(sub) > target_n:
            lo = mv
        else:
            hi = mv
    out = _match_exact_count(best, pts, target_n, seed=seed)
    return out, (time.perf_counter() - t0) * 1000.0
```

