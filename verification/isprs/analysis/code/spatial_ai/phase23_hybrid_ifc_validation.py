from __future__ import annotations
from typing import Any
import numpy as np
from scipy.optimize import linear_sum_assignment
from spatial_ai.phase18_real_building_gt_cad_eval import sample_triangles_uniform
from spatial_ai.phase19_exact_geometry_and_coord_audit import exact_global_point_to_mesh_distance


def strict_hungarian_instance_eval(
    pred_instances: list[dict[str, Any]],
    gt_instances: list[dict[str, Any]],
    match_dist_mm: float = 150.0,
    min_overlap_pct: float = 25.0,
) -> list[dict[str, Any]]:
    """Strict class-matched Hungarian evaluation:
    - Proxy (`IfcBuildingElementProxy`) is NEVER counted as TP.
    - Predicted classes absent in GT are explicitly logged as FP!
    - Logs TP, FP, FN, duplicate_preds, Precision, Recall, F1, median position/length/height/thickness errors.
    """
    gt_classes = {g["canonical_class"] for g in gt_instances}
    pred_classes = {p["ifc_class"] for p in pred_instances if p["ifc_class"] != "IfcBuildingElementProxy"}
    all_classes = sorted(gt_classes | pred_classes)
    n_proxies = sum(1 for p in pred_instances if p["ifc_class"] == "IfcBuildingElementProxy")

    rows: list[dict[str, Any]] = []
    for cls in all_classes:
        gts = [g for g in gt_instances if g["canonical_class"] == cls]
        preds = [p for p in pred_instances if p["ifc_class"] == cls]
        if len(gts) == 0:
            # Predicted class absent in GT -> every prediction is a strict False Positive
            rows.append({
                "ifc_class": cls, "gt_count": 0, "pred_count": len(preds),
                "tp": 0, "fp": len(preds), "fn": 0, "duplicates": 0,
                "precision_pct": 0.0, "recall_pct": "N/A", "f1_pct": 0.0,
                "pos_err_mm": "N/A", "len_err_mm": "N/A", "height_err_mm": "N/A", "thick_err_mm": "N/A",
                "proxy_excluded": n_proxies,
            })
            continue
        if len(preds) == 0:
            rows.append({
                "ifc_class": cls, "gt_count": len(gts), "pred_count": 0,
                "tp": 0, "fp": 0, "fn": len(gts), "duplicates": 0,
                "precision_pct": 0.0, "recall_pct": 0.0, "f1_pct": 0.0,
                "pos_err_mm": "N/A", "len_err_mm": "N/A", "height_err_mm": "N/A", "thick_err_mm": "N/A",
                "proxy_excluded": n_proxies,
            })
            continue

        # Build overlap & distance matrix
        n_g, n_p = len(gts), len(preds)
        gt_samples = [
            sample_triangles_uniform(g["verts"], g["faces"], pts_per_m2=80.0, min_pts=120, max_pts=600, seed=42)[0]
            for g in gts
        ]
        pred_samples = [
            sample_triangles_uniform(p["verts"], p["faces"], pts_per_m2=80.0, min_pts=120, max_pts=600, seed=42)[0]
            for p in preds
        ]
        cost = np.full((n_g, n_p), 1e6, dtype=np.float64)
        overlap_mat = np.zeros((n_g, n_p), dtype=np.float64)
        gt_hits_per_gt = np.zeros(n_g, dtype=np.int32)

        for i, g in enumerate(gts):
            gmin, gmax = g["bbox_min"] - 0.30, g["bbox_max"] + 0.30
            for j, p in enumerate(preds):
                if np.any(p["bbox_max"] < gmin) or np.any(p["bbox_min"] > gmax):
                    continue
                d_p2g, _ = exact_global_point_to_mesh_distance(pred_samples[j], g["verts"], g["faces"], backend="auto")
                d_g2p, _ = exact_global_point_to_mesh_distance(gt_samples[i], p["verts"], p["faces"], backend="auto")
                ov_p = float((d_p2g * 1000.0 <= match_dist_mm).mean() * 100.0)
                ov_g = float((d_g2p * 1000.0 <= match_dist_mm).mean() * 100.0)
                f_ov = 2.0 * ov_p * ov_g / max(ov_p + ov_g, 1e-9)
                overlap_mat[i, j] = f_ov
                if f_ov >= min_overlap_pct:
                    cost[i, j] = 100.0 - f_ov
                    gt_hits_per_gt[i] += 1

        row_ind, col_ind = linear_sum_assignment(cost)
        tp = 0
        pos_errs, len_errs, h_errs, th_errs = [], [], [], []
        for r, c in zip(row_ind, col_ind):
            if overlap_mat[r, c] >= min_overlap_pct:
                tp += 1
                gc = 0.5 * (gts[r]["bbox_min"] + gts[r]["bbox_max"])
                pc = 0.5 * (preds[c]["bbox_min"] + preds[c]["bbox_max"])
                pos_errs.append(float(np.linalg.norm(pc - gc) * 1000.0))
                gs = np.sort(gts[r]["bbox_max"] - gts[r]["bbox_min"])
                ps = np.sort(preds[c]["bbox_max"] - preds[c]["bbox_min"])
                # Sorted spans: [0]=thickness, [1]=mid/height, [2]=length
                th_errs.append(abs(float(ps[0] - gs[0])) * 1000.0)
                h_errs.append(abs(float(ps[1] - gs[1])) * 1000.0)
                len_errs.append(abs(float(ps[2] - gs[2])) * 1000.0)

        fp = n_p - tp
        fn = n_g - tp
        duplicates = int(np.maximum(gt_hits_per_gt - 1, 0).sum())
        prec = 100.0 * tp / max(n_p, 1)
        rec = 100.0 * tp / max(n_g, 1)
        f1 = 2.0 * prec * rec / max(prec + rec, 1e-9)
        rows.append({
            "ifc_class": cls, "gt_count": n_g, "pred_count": n_p,
            "tp": tp, "fp": fp, "fn": fn, "duplicates": duplicates,
            "precision_pct": round(prec, 2), "recall_pct": round(rec, 2), "f1_pct": round(f1, 2),
            "pos_err_mm": round(float(np.median(pos_errs)), 1) if pos_errs else "N/A",
            "len_err_mm": round(float(np.median(len_errs)), 1) if len_errs else "N/A",
            "height_err_mm": round(float(np.median(h_errs)), 1) if h_errs else "N/A",
            "thick_err_mm": round(float(np.median(th_errs)), 1) if th_errs else "N/A",
            "proxy_excluded": n_proxies,
        })
    return rows
