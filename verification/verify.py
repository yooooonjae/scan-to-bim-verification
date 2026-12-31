"""Offline numerical review. Run with Python 3.10+ and no external dependencies."""

import sys

if not __debug__:
    raise SystemExit("Please run without -O so checks are enabled.")
sys.dont_write_bytecode = True
import argparse, re, hashlib
from collections import Counter
from statistics import mean, median, correlation
from pathlib import Path
import aggregate as a

root = Path(__file__).resolve().parent
data = root / "data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--tex", type=Path, help="Compare with an extracted manuscript source."
)
parser.add_argument(
    "--rows", action="store_true", help="Print the regenerated table rows."
)
parser.add_argument("--solve", action="store_true",help="Repeat 124 distinct one-to-one assignments with SciPy.")
args = parser.parse_args()
import extension
extension.verify(args.solve)
import sensitivity
sensitivity.verify()
import transfer
transfer.verify(args.solve, args.tex.read_text() if args.tex else None)
import compare
compare.verify(args.solve, args.tex.read_text() if args.tex else None)
if (root / "SHA256SUMS").exists():
    for line in (root / "SHA256SUMS").read_text().splitlines():
        h, p = line.split("  ", 1)
        assert hashlib.sha256((root / p).read_bytes()).hexdigest() == h, p


def near(x, y, d=0.005001):
    assert abs(float(x) - float(y)) < d, (x, y)


def ranks(key):
    v = [float(r[key]) for r in a.sns]
    return [sum(x < t for x in v) + (1 + v.count(t)) / 2 for t in v]


x, y, z = map(ranks, ["c_morph_mean", "sensitivity_s_25_100", "density_pts_per_m3"])
xy, xz, yz = correlation(x, y), correlation(x, z), correlation(y, z)
partial = (xy - xz * yz) / ((1 - xz * xz) * (1 - yz * yz)) ** 0.5
near(xy, 0.589, 0.00051)
near(partial, 0.214, 0.00051)
print(f"Rank correlations, pooled {xy:.3f}, adjusted for density {partial:.3f}")
for r in a.read(root / "claims.csv"):
    for rel in r["records"].split("|"):
        assert (root / rel).is_file(), rel
assert (root / "protocol/74b60b8_config.json").read_bytes() == (
    root / "protocol/807edc7_config.json"
).read_bytes()
assert len(a.read(data / "sources.csv")) == 14
for r in a.read(data / "sources.csv"):
    assert r["prior_source_md5"] == r["copy_md5"]
    assert r["license"] == (
        "cc-by-sa-4.0" if r["path"].startswith("3DSES") else "cc-by-4.0"
    )
for r in a.cr_methods[1:]:
    for rows in [a.cr_s, a.cr_t]:
        assert sorted(t["seed"] for t in a.filt(a.lab(rows), method=r)) == list(
            range(5)
        )
for method in a.long_methods:
    assert sorted(t["seed"] for t in a.filt(a.long_s, method=method)) == (
        list(range(5)) if method in ("Random", "Fast", "Light") else [42]
    )
original = a.js(data / "cras_storage_archive.json")
near(a.first(original, method="Standard_GPCC_TMC13")["complex_f1_20mm"], 18.94)
near(a.first(a.cr_s, method="cras_std_gpcc")["complex_f1_20mm"], 18.93)
near(a.first(a.cr_s, method="cras_hybrid")["complex_f1_20mm"], 14.72)
audit = a.js(data / "reverse_audit.json")
for x, k in zip(a.gates[1]["unmasked_ifc_scan_med_p95_mm"], ["median", "p95"]):
    near(x, audit[k])
obs = a.js(data / "counts.json")
assert len(obs) == 9 and obs["CRAS Lab"] == a.first(a.cr_s, method="Original")["n"]
for r in a.read(data / "architecture.csv"):
    score = 0.45 * float(r["V"]) + 0.3 * float(r["O"]) + 0.25 * min(1, int(r["k"]) / 4)
    near(score, r["impl"], 1e-9)
assert len(a.storage) == 72 and len(a.dev) == 100
for r in a.storage:
    p, q = map(float, (r["prec_20mm"], r["rec_20mm"]))
    near(2 * p * q / max(p + q, 1e-10), r["f1_20mm"], 0.016)
for group, n in [(a.comp, 11), (a.plan, 7)]:
    for method in [a.standard, a.hybrid]:
        assert len(a.filt(a.storage, codec=method, group_type=group)) == n
for r in a.pairs:

    def row(m):
        return a.first(a.mb, scene=r["scene"], target_bpp=r["target_bpp"], codec=m)

    s, t = row("Standard_GPCC_TMC13"), row(r["candidate"])
    near(100 * abs(int(t["bytes"]) / int(s["bytes"]) - 1), r["gap_pct"], 1e-8)
    for k, field in [("global_d2_mm", "d2_proxy_mm"), ("complex_f1_20mm", "f20_pp")]:
        near(float(t[k]) - float(s[k]), r[field], 1e-6)
assert all(float(r["f20_pp"]) < 0 and float(r["d2_proxy_mm"]) < 0 for r in a.eligible)
print("Storage: 72 method/group rows, 10 eligible RD pairs of 18.")
classes = a.js(data / "development_classes.json")
for r in a.dev:
    assert round(obs[r["scene"]] * float(r["keep_frac"])) == int(r["actual_n"])
    random = r["method"] == "Random_5Seed"
    group = a.filt(
        classes,
        method="Random" if random else r["method"],
        scene=r["scene"],
        rate=float(r["keep_frac"]),
    )
    assert len(group) == (5 if random else 1)
    for typ, mm in [("complex", 20), ("complex", 50), ("planar", 20)]:
        scores = [
            mean(
                t[f"f1_{mm}mm"]
                for t in row["classes"].values()
                if t["group"].lower().startswith(typ)
            )
            for row in group
        ]
        near(mean(scores), r[f"{typ}_f1_{mm}mm"])
for x in a.js(data / "roi.json"):
    k = {"Uniform": a.u, "Entropy_RD": "NormalEntropy_RD", "MS_RD": a.rd}[x["method"]]
    t = a.first(classes, method=k, scene=x["scene"], rate=0.35)["classes"][
        "IfcStair" if x["scene"] == "S180" else "IfcDoor"
    ]
    assert t["rec_20mm"] == x["recall_20mm_pct"] and t["n_gt_obs"] == x["n_obs"]
print("Development: 100 exact-count rows, 180 class records, six region recalls.")
for obj in [a.cs, a.ls]:
    for p in obj["plans"]:
        r = a.first(
            obj["instances"],
            building=p["building"],
            mode=p["mode"],
            ifc_class="IfcWall",
        )
        pairs = p["pairs"]
        assert (
            len(set(i for i, j, v in pairs))
            == len(set(j for i, j, v in pairs))
            == len(pairs)
            == r["tp"]
        )
        assert all(v >= 25 and [i, j, v] in p["candidates"] for i, j, v in pairs)
        assert r["fp"] == p["n_pred"] - len(pairs) and r["fn"] == p["n_ref"] - len(
            pairs
        )
        assert (
            sum(n - 1 for n in Counter(i for i, j, v in p["candidates"]).values())
            == r["duplicates"]
        )
        near(200 * r["tp"] / (p["n_pred"] + p["n_ref"]), r["f1_pct"])
for r in a.cm:
    assert a.cr(r["method"])["input_sha256"] == r["input_sha256"]
    assert sum(d <= 0.8 for i, j, d, hit in r["center_assignment"]) == r["wall_tp"]
    near(200 * r["wall_tp"] / (61 + r["wall_pred"]), r["wall_f1_pct"])
    near(abs(r["wall_sum"] / r["gt_sum"] - 1) * 100, r["total_wall_len_err_pct"])
express = a.read(data / "ifc_schema.csv")
assert len(express) == 24 and all(r["issues"] == "0" for r in express)
print(
    "Walls: accepted apartment pairs, excess candidates, CRAS assignments and extent errors."
)
for g in a.gates:
    assert (
        obs[g["site"]] == g["n"]
        and g["sample_scan"] == 40000
        and g["sample_ifc"] == 25000
    )
    assert g["observed_reverse_p95_mm"] <= 150
    assert g["amended_gate"] == (
        g["median_mm"] <= 250
        and g["visible_pct"] >= 20
        and g["observed_reverse_p95_mm"] <= 500
    )
    p = a.first(a.read(data / "screen_populations.csv"), site=g["site"])
    assert p["raw_returns_p95_mm"] == "not evaluated"
    near(g["p95_mm"], p["sample_to_sample_p95"])
    near(g["all_voxels_mesh_med_p95_mm"][1], p["all_centroids_to_triangles_p95_mm"])
print(
    "Screen: neither forward voxel statistic met 500 mm at any site. Raw-return P95 unknown."
)
print(
    "Post-hoc reverse selection loss (pp):",
    *[a.fmt(a.selection(k, "rev_d2_mm")) for k in a.anchors],
)
planar = {"IfcWall", "IfcSlab"}
for r in a.long_s:
    for t in ["20", "50"]:
        for key, excluded in [
            ("complex", planar),
            ("restricted", planar | {"IfcMember"}),
            ("planar", set(r["classes"]) - planar),
        ]:
            near(
                mean(v[t] for k, v in r["classes"].items() if k not in excluded),
                r[key + t],
                1e-7,
            )
for r in a.cr_s:
    for t in [20, 50]:
        for key in ["complex", "planar"]:
            near(
                mean(
                    v[f"f1_{t}mm"]
                    for k, v in r["per_class"].items()
                    if (k in planar) == (key == "planar")
                ),
                r[f"{key}_f1_{t}mm"],
                1e-7,
            )
order = a.read(data / "timing_order.csv")
assert len(order) == 50
for r in order:
    entries = a.lines(r["suite"] + ".jsonl")
    row = a.first(
        entries, method=r["method"], block=int(r["block"]), seed=int(r["seed"])
    )
    near(row["total_s"], r["elapsed_s"], 1e-6)
    assert r["output_sha256"] == row["hash"]
b = [r for r in order if r["method"] == "Bisection"]
assert len(set(r["output_sha256"] for r in b)) == 1 and len(b) == 5
for rows, v in [
    (b[:3], 37.974),
    (b, 36.544),
    ([r for r in b if float(r["reading_overlap_s"]) == 0], 36.542),
]:
    near(median(float(r["elapsed_s"]) for r in rows), v, 0.00051)
print("Timing: 50 trials, including 2 reading overlaps and 2 additional runs.")
values = a.calc()
assert values == a.js(
    root / "checks/expected.json"
), "Difference from the frozen results"
if args.tex:
    tex = args.tex.read_text()
    for sc, n in obs.items():
        label = (
            sc.replace("Apartment", "Apartment ") if sc.startswith("Apartment") else sc
        )
        assert re.search(
            re.escape(label) + r" & [^&\n]+ & " + f"{n:,}" + r" & ", tex
        ), sc
    keys = [
        "STOREROWS",
        "DEVROWS",
        "PAIRROWS",
        "APTROWS",
        "CRASROWS",
        "MESHROWS",
        "LINKROWS",
        "CPUROWS",
        "GATEROWS",
        "BYTEROWS",
        "LONGROWS",
    ]
    tables = tex.split(r"\begin{table}")[1:]
    assert len(tables) == 19
    del tables[9]
    for i, key in enumerate(keys, 2):
        raw = tables[i - 1].split(r"\end{table}")[0]
        assert values[key] in raw, (i, key, "manuscript rows differ")
    for k,label in [('PARTROWS','mesh'),('SENSROWS','repeats')]:
        body,=[s.split(r"\end{table}")[0] for s in tables if r"\label{tab:"+label+"}" in s.split(r"\end{table}")[0]]
        assert values[k] in body,(k,"manuscript rows differ")
    print("Source match: Table 1 counts and numerical data rows in Tables 2-10, A.11-A.13, B.15 and C.17-C.19.")
if args.rows:
    for key, v in values.items():
        if key.endswith("ROWS"):
            print(key, v, sep="\n")
print(
    "PASS. Stored-record verification only. No reconstruction, re-encoding or retiming."
)
