# Fast earlier

Implementation excerpts for inspection. See the parent protocol notes for context.

## Lines 80–101

```python
def fast_uniform_voxel_exact_n(pts: np.ndarray, target_n: int, seed: int = 42) -> tuple[np.ndarray, float]:
    """Strong fast Uniform Voxel baseline: analytical single-pass voxel estimate + residual trim (NO bisection!)."""
    t0 = time.perf_counter()
    n_in = len(pts)
    if target_n >= n_in:
        return pts.copy(), 0.0
    origin = pts.min(axis=0)
    loc = pts - origin[None, :]
    # For a 2D surface cloud voxelized at 25 mm, surviving count scales ~ (25 mm / v)^2
    keep_frac = target_n / max(n_in, 1)
    # Slightly finer analytical voxel so len(sub) >= target_n in 1 pass, then fast uniform trim
    vox_est = float(np.clip(0.025 / np.sqrt(max(keep_frac * 1.18, 0.02)), 0.025, 0.250))
    sub = _voxel_centroids(loc, vox_est) + origin[None, :]
    rng = np.random.default_rng(seed)
    if len(sub) > target_n:
        out = sub[rng.choice(len(sub), size=target_n, replace=False)]
    elif len(sub) < target_n:
        need = target_n - len(sub)
        out = np.vstack([sub, pts[rng.choice(n_in, size=need, replace=False)]])
    else:
        out = sub
    return out, (time.perf_counter() - t0) * 1000.0
```

