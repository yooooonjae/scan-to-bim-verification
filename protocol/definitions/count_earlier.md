# Count earlier

Implementation excerpts for inspection. See the parent protocol notes for context.

## Lines 66–88

```python
def _match_exact_count(
    sampled: np.ndarray,
    full_pts: np.ndarray,
    target_n: int,
    priority_scores: np.ndarray | None = None,
    seed: int = 42,
) -> np.ndarray:
    """Guarantee exact output count == target_n (zero count mismatch across methods)."""
    n_cur = len(sampled)
    if n_cur == target_n:
        return sampled
    rng = np.random.default_rng(seed)
    if n_cur > target_n:
        idx = rng.choice(n_cur, size=target_n, replace=False)
        return sampled[idx]
    # Top up deterministically from remaining points (highest priority if provided, else uniform)
    need = target_n - n_cur
    if priority_scores is not None and len(priority_scores) == len(full_pts):
        order = np.argsort(-priority_scores)
        add_pts = full_pts[order[:need]]
    else:
        add_pts = full_pts[rng.choice(len(full_pts), size=need, replace=False)]
    return np.vstack([sampled, add_pts])
```

