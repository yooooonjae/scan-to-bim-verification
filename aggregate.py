"""Aggregate archived observations into the manuscript row order. No downloads."""

from pathlib import Path
import csv, json, statistics as st

W = Path(__file__).resolve().parent
E = R = W / "data"


def js(f):
    return json.loads(f.read_text())


def lines(p):
    return list(map(json.loads, (E / p).read_text().splitlines()))


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def csvout(path, rows):
    with path.open("w") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


def table(rows):
    return "\n".join(" & ".join(str(v) for v in row) + r" \\" for row in rows)


def avg(ls, key):
    return st.mean(float(a[key]) for a in ls)


def filt(ls, **kwargs):
    return [r for r in ls if all(r[k] == v for k, v in kwargs.items())]


def fmt(v):
    return f"{v:.2f}"


def sign(v):
    return ("+" if v > 0 else "") + fmt(v)


def first(ls, **kw):
    a = filt(ls, **kw)
    assert len(a) == 1, (len(a), kw)
    return a[0]


def pct(a):
    return fmt(a) + r"\%"


def timefmt(g):
    v = [r["total_s"] for r in g]
    return f"{st.median(v):.3f} ({min(v):.3f}--{max(v):.3f})"


def spearman(data):
    from scipy.stats import spearmanr

    return spearmanr(
        [float(a["c_morph_mean"]) for a in data],
        [float(a["sensitivity_s_25_100"]) for a in data],
    ).statistic


scene = ["S170", "S171", "S180", "ApartmentC", "ApartmentD"]
labels = ["S170", "S171", "S180", "Apt C", "Apt D"]
storage = read(R / "independent_region_metrics.csv")
sizes = read(R / "packages.csv")
sns = [r for r in read(R / "sensitivity.csv") if r["domain"] != "Synthetic"]
assert len(sns) == 40 and len(storage) == 72
stnames = ["25mm_Baseline", "Standard_GPCC_IsoByte", "Hybrid_MCAQ_GPCC"]
stshort = ["Input", "Direct", "Hybrid"]


def means(m, typ, mm):
    r = filt(storage, codec=m, group_type=typ)
    return avg(r, f"f1_{mm}mm")


comp = "Complex_Architectural"
plan = "Planar_Envelope"
standard = stnames[1]
hybrid = stnames[2]
bt = [
    [int(first(sizes, scene=s, codec=m)["bytes"]) for m in [standard, hybrid]]
    for s in scene
]
gaps = [100 * (b - a) / a for a, b in bt]
assert max(map(abs, gaps)) < 1
mb = read(R / "multibitrate_independent_gt.csv")
pairs = filt(read(R / "pairs.csv"), candidate="MultiScale_RD_MCAQ_GPCC")
eligible = [a for a in pairs if float(a["gap_pct"]) <= 1]
assert (
    len(eligible) == 10
    and len(pairs) == 18
    and all(float(x["lower_d2_lower_f20"]) == 1 for x in eligible)
)
post = R
ar = read(post / "w09_posthoc_isobyte_matched_to_std.csv")
anchors = sorted(set(a["anchor_rate"] for a in ar))
nominal = read(post / "w09_storage_noncompliant_gt1pct.csv")
assert len(nominal) == 12 and min(float(a["byte_gap_vs_std_pct"]) for a in nominal) > 1
for a in anchors:
    sub = filt(ar, anchor_rate=a)
    s = first(sub, method="Standard_GPCC_TMC13")
    for r in sub:
        gap = abs(int(r["bytes"]) / int(s["bytes"]) - 1) * 100
        assert gap < 0.40 and abs(gap - float(r["byte_gap_vs_std_pct"])) <= 0.00051
        assert float(r["sym_d2_max_mm"]) == float(r["fwd_d2_mm"])
    assert (
        min(sub, key=lambda r: float(r["fwd_d2_mm"]))
        == max(sub, key=lambda r: float(r["complex_f1_20mm"]))
        == s
    )


def selection(a, d):
    sub = filt(ar, anchor_rate=a)
    return max(float(r["complex_f1_20mm"]) for r in sub) - float(
        min(sub, key=lambda x: float(x[d]))["complex_f1_20mm"]
    )


assert [fmt(selection(a, "rev_d2_mm")) for a in anchors] == ["7.37", "9.05", "9.06"]
dev = read(E / "development.csv")
assert len(dev) == 100 and all(
    a["target_n"] == a["actual_n"] and int(a["current_duplicates"]) == 0 for a in dev
)
methods = [
    "Random_5Seed",
    "Uniform_Voxel",
    "Curvature_RD",
    "NormalEntropy_RD",
    "MultiScale_RD_MCAQ",
]
methodlabels = ["Random", "Bisection", "Curvature-RD", "Entropy-RD", "RD-MCAQ"]
rates = ["0.1", "0.2", "0.35", "0.5"]
u = methods[1]
rd = methods[-1]
mainf = "complex_f1_20mm"
planf = "planar_f1_20mm"
f50 = "complex_f1_50mm"


def point(m, k=".35", key=mainf):
    return avg(filt(dev, method=m, keep_frac=str(float(k))), key)


def val(m, s, k="0.35", key=mainf):
    return float(first(dev, scene=s, method=m, keep_frac=k)[key])


cs = js(E / "apt_current.json")
ls = js(E / "apt_legacy.json")


def apartment(b, v, typ="IfcWall"):
    source = ls if v == "Legacy" else cs
    mode = "Baseline_PerRoom" if v == "Input" else "Phase24B_Merged"
    g = dict(building=b, mode=mode)
    return {
        **first(source["instances"], ifc_class=typ, **g),
        **first(source["surfaces"], **g),
    }


cm = lines("cras_paired.jsonl")
assert len(cm) == 12


def cr(m, tag="current"):
    return first(cm, method=m, tag=tag)


def tm(name):
    return [a for a in lines(name + "_runs.jsonl")] + (
        lines("long_repeats.jsonl") if name == "long" else []
    )


long_t = tm("long")
cr_t = tm("cras")
long_s = lines("long_scores.jsonl")
cr_s = lines("cras_scores.jsonl")
assert (
    len(long_t) == 26 and len(cr_t) == 24 and len(long_s) == 19 and len(cr_s) == 28
), (len(long_s), len(cr_s))
cr_methods = ["Original", "Random", "Fast", "Light", "Arch"]
long_methods = ["Random", "Fast", "Light", "Bisection", "Entropy", "RD"]
display = dict(
    Random="Random",
    Fast="Fast-Uniform",
    Light="Light",
    Arch="A-MCAQ",
    Bisection="Bisection",
    Entropy="Entropy-RD",
    RD="RD-MCAQ",
    Original="Input",
)


def lab(a):
    return [x for x in a if x["seed"] != 42]


def lscore(m, k):
    return avg(filt(long_s, method=m), k)


def cscore(m, k):
    return avg(filt(lab(cr_s), method=m), k)


def med(data, m):
    return st.median(x["total_s"] for x in filt(data, method=m))


gates = [js(E / f"gate_{k}.json") for k in ["Anoeta", "Longyearbyen", "Jolastokieta"]]
for row in gates:
    old = first(read(post / "site_counts.csv"), site_id=row["site"])
    assert row["n"] == int(old["n_25mm_voxels"]) and row["raw"] == int(old["n_raw_pts"])
    assert row["p95_mm"] > 500 and row["all_voxels_mesh_med_p95_mm"][1] > 500
    assert row["amended_gate"] == (row["site"] == "Longyearbyen")
assert gates[1]["extra_icp_mesh_med_p95_mm"][1] > 500


def calc():
    values = {}

    def add(**kwargs):
        values.update(kwargs)

    add(
        RD35=fmt(point(rd)),
        UN35=fmt(point(u)),
        RDDELTA=fmt(point(rd) - point(u)),
        PLANRD=fmt(point(rd, key=planf)),
        PLANU=fmt(point(u, key=planf)),
        ACDIFF=sign(
            apartment(scene[3], "Current")["f1_pct"]
            - apartment(scene[3], "Input")["f1_pct"]
        ),
        ADDIFF=sign(
            apartment(scene[4], "Current")["f1_pct"]
            - apartment(scene[4], "Input")["f1_pct"]
        ),
    )
    add(
        STOREROWS=table(
            [
                [
                    lab,
                    *[
                        fmt(means(m, t, mm))
                        for t in [comp, plan]
                        for mm in [20, 50, 100]
                    ],
                ]
                for m, lab in zip(stnames, stshort)
            ]
        )
    )
    add(
        DEVROWS=table(
            [
                [lab, *[fmt(point(m, k)) for k in rates], fmt(point(m, key=planf))]
                for m, lab in zip(methods, methodlabels)
            ]
        )
    )
    add(
        PAIRROWS=table(
            [
                [
                    l,
                    fmt(val(u, s)),
                    fmt(val(rd, s)),
                    sign(val(rd, s) - val(u, s)),
                    sign(val(rd, s, key=f50) - val(u, s, key=f50)),
                    sign(val(rd, s, key=planf) - val(u, s, key=planf)),
                ]
                for s, l in zip(scene, labels)
            ]
        )
    )
    aptrows = []
    for s in scene[3:]:
        for v in ["Input", "Legacy", "Current"]:
            x = apartment(s, v)
            aptrows.append(
                [
                    s[-1],
                    {"Input": "Per room", "Legacy": "Earlier", "Current": "Current"}[v],
                    x["pred_count"],
                    x["tp"],
                    x["fp"],
                    x["fn"],
                    x["duplicates"],
                    fmt(x["f1_pct"]),
                    fmt(x["obs_f1_50mm"]),
                    fmt(x["obs_f1_100mm"]),
                ]
            )
    add(APTROWS=table(aptrows))
    rc = []
    for m in cr_methods:
        a, b = cr(m, "legacy"), cr(m)
        rc.append(
            [
                display[m],
                a["wall_pred"],
                b["wall_pred"],
                b["wall_tp"],
                fmt(a["wall_f1_pct"]),
                fmt(b["wall_f1_pct"]),
                fmt(a["total_wall_len_err_pct"]),
                fmt(b["total_wall_len_err_pct"]),
                fmt(b["obs_f1_100mm"]),
            ]
        )
    add(CRASROWS=table(rc))
    add(
        CPUROWS=table(
            [
                [
                    display[m],
                    fmt(cscore(m, mainf)),
                    fmt(cscore(m, f50)),
                    fmt(cscore(m, planf)),
                    timefmt(filt(lab(cr_t), method=m)),
                ]
                for m in cr_methods[1:]
            ]
        )
    )
    add(
        CRASFAST=fmt(cscore("Fast", mainf)),
        CRASLIGHT=fmt(cscore("Light", mainf)),
        CRASARCH=fmt(cscore("Arch", mainf)),
    )
    add(
        LONGROWS=table(
            [
                [
                    display[m],
                    fmt(lscore(m, "complex20")),
                    fmt(lscore(m, "restricted20")),
                    fmt(lscore(m, "complex50")),
                    fmt(lscore(m, "planar20")),
                    timefmt(filt(long_t, method=m)),
                ]
                for m in long_methods
            ]
        )
    )
    add(
        GATEROWS=table(
            [
                [
                    g["site"],
                    fmt(g["median_mm"]),
                    fmt(g["p95_mm"]),
                    fmt(g["all_voxels_mesh_med_p95_mm"][1]),
                    fmt(g["observed_reverse_p95_mm"]),
                    fmt(g["visible_pct"]),
                ]
                for g in gates
            ]
        ),
        AUDMED=fmt(gates[1]["unmasked_ifc_scan_med_p95_mm"][0]),
        AUDP=fmt(gates[1]["unmasked_ifc_scan_med_p95_mm"][1]),
        EXTRA=fmt(gates[1]["extra_icp_mesh_med_p95_mm"][1]),
    )
    add(
        BYTEROWS=table(
            [
                [
                    a["anchor_rate"][:5],
                    a["method"]
                    .split("_")[0]
                    .replace("Standard", "Direct")
                    .replace("MultiScale", "RD"),
                    f"{int(a['bytes']):,}",
                    a["byte_gap_vs_std_pct"],
                    a["complex_f1_20mm"],
                    a["fwd_d2_mm"],
                    a["rev_d2_mm"],
                ]
                for a in ar
            ]
        )
    )
    add(
        LFAST=f"{med(long_t,'Fast'):.3f}",
        LLIGHT=f"{med(long_t,'Light'):.3f}",
        LFEAT=f"{st.median(x['prep_s'] for x in filt(long_t,method='Light')):.3f}",
        CFAST=f"{med(lab(cr_t),'Fast'):.3f}",
        CLIGHT=f"{med(lab(cr_t),'Light'):.3f}",
    )
    add(
        BISOVERLAP=" and ".join(
            f"{x['total_s']:.3f}"
            for x in lines("long_runs.jsonl")
            if x["method"] == "Bisection" and x["block"] < 2
        ),
        BISALL=fmt(med(long_t, "Bisection")),
    )
    add(
        DUPCOUNT=str(sum(int(r["prior_duplicates"]) > 0 for r in dev)),
        NDIFF=str(sum(r[mainf] != r["legacy_" + mainf] for r in dev)),
    )
    add(
        OLDFASTF=fmt(cr("OldFast", "legacy")["wall_f1_pct"]),
        OLDFASTE=fmt(cr("OldFast", "legacy")["total_wall_len_err_pct"]),
        CFASTF=fmt(cr("Fast", "legacy")["wall_f1_pct"]),
        CFASTE=fmt(cr("Fast", "legacy")["total_wall_len_err_pct"]),
    )
    add(
        CRASOLD=fmt(cr("Original", "legacy")["obs_f1_100mm"]),
        CRASNEW=fmt(cr("Original")["obs_f1_100mm"]),
        CRASSTD=fmt(first(cr_s, method="cras_std_gpcc")[mainf]),
        CRASHYB=fmt(first(cr_s, method="cras_hybrid")[mainf]),
        FAST20=fmt(lscore("Fast", "complex20")),
        LIGHT20=fmt(lscore("Light", "complex20")),
        FAST50=fmt(lscore("Fast", "complex50")),
        LIGHT50=fmt(lscore("Light", "complex50")),
    )
    return values
