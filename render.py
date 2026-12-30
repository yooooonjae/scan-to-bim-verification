"""Regenerate the study diagram, numerical figures and graphical abstract from the supplement."""

from aggregate import *
from pathlib import Path
import sys, numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

out = (
    Path(sys.argv[1])
    if __name__ == "__main__" and len(sys.argv) > 1
    else Path("rendered")
)
ink, blue, sea, rust, purple, grey, pale, ochre = (
    "#212327",
    "#1D5174",
    "#246660",
    "#9C4228",
    "#323339",
    "#616770",
    "#d9dde0",
    "#9A492C",
)
sky = "#f2f4f6"
pal = [grey, ochre, sea, "#614760", blue]
mpl.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 9.6,
        "axes.labelsize": 9.5,
        "axes.titlesize": 10.2,
        "axes.titleweight": "normal",
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": ink,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.65,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.color": ink,
        "ytick.color": ink,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "pdf.compression": 8,
        "axes.axisbelow": True,
        "lines.linewidth": 1.16,
        "grid.linewidth": 0.45,
        "grid.color": pale,
        "grid.linestyle": "-",
        "axes.titlepad": 6.0,
        "axes.unicode_minus": True,
    }
)


def flow():
    fig = plt.figure(figsize=(6.6, 2.16))

    def text(x, y, s, **kw):
        fig.text(x, y, s, ha="left", va="center", **kw)

    def line(y, lw=0.52):
        fig.add_artist(
            Line2D([0.007, 0.992], [y, y], lw=lw, c=ink, transform=fig.transFigure)
        )

    line(0.975, 0.9)
    text(0.011, 0.89, "Input", weight="bold")
    text(0.212, 0.89, "Comparison", weight="bold")
    text(0.637, 0.89, "Evaluation", weight="bold")
    line(0.81)
    text(0.011, 0.635, "Indoor scans", weight="bold")
    text(0.011, 0.524, "25 mm voxel")
    text(0.011, 0.425, "centroids")
    for yy, h, c1, c2, c3 in [
        (
            0.70,
            "(a) Matched storage",
            "Direct and hybrid G-PCC",
            "Package sizes within 1%",
            "Component F1 and directional error",
        ),
        (
            0.40,
            "(b) Fixed point count",
            "Uniform and adaptive sampling",
            "10%, 20%, 35% or 50% retained",
            "Component F1 and processing time",
        ),
        (
            0.11,
            "(c) Wall reconstruction",
            "Paired consolidation rules",
            "Shared input within each pair",
            "Wall assignments and surface F1",
        ),
    ]:
        text(0.21, yy, h, color=blue, weight="bold")
        text(0.21, yy - 0.112, c1)
        text(0.637, yy, c2)
        text(0.637, yy - 0.112, c3)
        fig.add_artist(
            Line2D(
                [0.168, 0.19],
                [yy - 0.047, yy - 0.047],
                lw=0.65,
                c=ink,
                transform=fig.transFigure,
            )
        )
        fig.add_artist(
            Line2D(
                [0.573, 0.613],
                [yy - 0.047, yy - 0.047],
                lw=0.65,
                c=ink,
                transform=fig.transFigure,
            )
        )
    fig.add_artist(
        Line2D(
            [0.168, 0.168], [0.063, 0.653], lw=0.65, c=ink, transform=fig.transFigure
        )
    )
    line(-0.10, 0.9)
    save(fig, 1)


def axes(h=2.8, n=1, **kw):
    return plt.subplots(1, n, figsize=(6.55, h), layout="constrained", **kw)


def save(f, num):
    for i, ax in enumerate(f.axes):
        if len(f.axes) > 1 and num != 16 and ax.get_title():
            ax.set_title(
                "(" + chr(97 + i) + ")  " + ax.get_title(),
                loc="left",
                weight="bold",
                pad=6,
            )
            ax.set_title("")
    out.mkdir(exist_ok=True, parents=True)
    f.savefig(
        out / f"F{num:02d}.pdf",
        dpi=500,
        bbox_inches="tight",
        pad_inches=0.045,
        metadata={
            "CreationDate": None,
            "Creator": "Matplotlib | building survey study",
        },
    )
    plt.close(f)


def heat(a, vals, cols, rows, cmap, fmt, norm=None):
    m = a.imshow(vals, cmap=cmap, norm=norm, aspect="auto")
    a.set_xticks(range(len(cols)), cols)
    a.set_yticks(range(len(rows)), rows)
    for i, row in enumerate(vals):
        for j, v in enumerate(row):
            if np.isfinite(v):
                color = "white" if np.mean(m.cmap(m.norm(v))[:3]) < 0.55 else ink
                a.text(
                    j, i, fmt(v), ha="center", va="center", color=color, fontsize=9.5
                )
    for s in a.spines.values():
        s.set_visible(False)
    a.tick_params(length=0)
    a.set_xticks(np.arange(len(cols) + 1) - 0.5, minor=True)
    a.set_yticks(np.arange(len(rows) + 1) - 0.5, minor=True)
    a.grid(which="minor", color="white", lw=1.25, ls="-")
    a.tick_params(which="both", length=0)


def label(a, x, y, t, **kw):
    a.text(x, y, t, ha="center", va="center", **kw)


def start():
    flow()
    f, ax = axes(2.6, 2, sharex=True, sharey=True)
    for a, dom, cap, c in zip(
        ax,
        ["Real_ESGT", "Real_HoloLens2"],
        ["ESGT groups", "Apartment objects"],
        [blue, sea],
    ):
        rows = filt(sns, domain=dom)
        a.scatter(
            [float(r["c_morph_mean"]) for r in rows],
            [float(r["sensitivity_s_25_100"]) for r in rows],
            s=35,
            color=c,
            ec="white",
            lw=0.55,
        )
        a.set_title(f"{cap}  (n = {len(rows)})")
        a.set_xlabel("Mean complexity")
        a.grid(axis="y")
        a.text(
            0.04,
            0.94,
            f"ρ = {spearman(rows):.3f}",
            transform=a.transAxes,
            va="top",
            bbox=dict(fc="white", ec="none", alpha=0.9),
        )
    ax[0].set_ylabel("Sensitivity (mm/mm)")
    ax[0].margins(y=0.21)
    save(f, 4)
    f, (a, b) = axes(2.65, 2, sharey=True)
    j = np.arange(5)
    a.barh(
        j - 0.16,
        np.array(bt)[:, 0] / 1000,
        height=0.29,
        label="Direct",
        color="#a6afb6",
        ec=ink,
        lw=0.36,
    )
    a.barh(
        j + 0.16,
        np.array(bt)[:, 1] / 1000,
        height=0.29,
        label="Hybrid",
        color=blue,
        ec=ink,
        lw=0.36,
    )
    a.set_yticks(j, labels)
    a.invert_yaxis()
    a.grid(axis="x")
    a.set_xlabel("Package size (kB)")
    a.legend(loc="upper right", ncol=1)
    a.set_title("Serialized packages")
    b.hlines(j, 0, gaps, color=grey, lw=1.12)
    b.scatter(gaps, j, color=blue, s=32)
    for x in [-1, 0, 1]:
        b.axvline(x, ls="--" if x else "-", color=grey, lw=0.8)
    b.set(xlim=(-1.12, 1.12), xlabel="Signed difference (%)")
    b.set_title("Hybrid relative to direct")
    save(f, 5)
    f, ax = axes(2.8, 2, sharey=True)
    for q, (a, t, cap) in enumerate(zip(ax, [comp, plan], ["Complex", "Planar"])):
        for m, l, c, marker, ls0 in zip(
            stnames, stshort, [grey, rust, blue], ["s", "D", "^"], [":", "-", "--"]
        ):
            z = [10, 20, 50, 100]
            a.plot(
                z,
                [means(m, t, k) for k in z],
                marker=marker,
                color=c,
                label=l,
                ls=ls0,
                ms=(7 if l == "Input" else 4.5),
                fillstyle="none" if l == "Input" else "full",
            )
        a.grid(axis="y")
        a.set_title(cap)
        a.set(xlabel="Tolerance (mm)", xticks=z, ylim=(0, 100))
    ax[0].set_ylabel("Component F1 (%)")
    ax[0].legend(loc="lower right")
    save(f, 6)
    f, a = axes(3.73)
    for q, r in enumerate(filt(storage, codec=standard, group_type=comp)):
        z = first(storage, scene=r["scene"], ifc_class=r["ifc_class"], codec=hybrid)
        x, y = [float(v["f1_20mm"]) for v in (r, z)]
        a.plot([x, y], [q, q], color="#90989D", lw=1.03)
        a.scatter([x], [q], c=rust, s=32, label="Direct" if not q else None, zorder=3)
        a.scatter(
            [y],
            [q],
            c=blue,
            marker="^",
            s=34,
            label="Hybrid" if not q else None,
            zorder=3,
        )
    labs = [
        labels[scene.index(r["scene"])] + "  " + r["ifc_class"][3:]
        for r in filt(storage, codec=standard, group_type=comp)
    ]
    a.set_yticks(range(len(labs)), labs)
    a.set_xlabel("Component F1 at 20 mm (%)")
    a.set_xlim(left=0)
    a.grid(axis="x")
    a.invert_yaxis()
    a.legend(ncol=2, loc="lower right", bbox_to_anchor=(1, 1), borderaxespad=0)
    save(f, 7)
    f, a = axes(2.86)
    for k, l, c, d in [
        ("Standard_GPCC_TMC13", "Direct", ink, "D"),
        ("Uniform_Resample_GPCC", "Uniform + coding", ochre, "s"),
        ("MultiScale_RD_MCAQ_GPCC", "RD + coding", blue, "o"),
    ]:
        data = filt(mb, codec=k)
        x = []
        y = []
        for rate in sorted(set(z["target_bpp"] for z in data), key=float):
            el = filt(data, target_bpp=rate)
            x.append(avg(el, "actual_bpp"))
            y.append(avg(el, mainf))
        a.plot(x, y, label=l, color=c, marker=d, ls="--" if c == ochre else "-", ms=4.5)
    a.set(
        xlabel="Achieved bits per input point",
        ylabel="Complex F1 at 20 mm (%)",
        ylim=(0, 31),
    )
    a.grid(axis="y")
    a.legend(loc="lower center", ncol=3, bbox_to_anchor=(0.5, 1.01), borderaxespad=0)
    save(f, 8)
    f, a = axes(3.04)
    for i, l in enumerate(scene[:3]):
        for r in filt(pairs, scene=l):
            a.scatter(
                float(r["d2_proxy_mm"]),
                float(r["f20_pp"]),
                s=40,
                marker="os^"[i],
                facecolor=[blue, sea, rust][i] if r in eligible else "white",
                edgecolor=[blue, sea, rust][i],
                zorder=3,
            )
    a.axvline(0, color=ink, lw=0.9)
    a.axhline(0, color=ink, lw=0.9)
    a.grid(axis="y")
    a.set(
        xlabel="Change in sampled forward point-to-plane RMSE (mm)",
        ylabel="Change in complex F1 (pp)",
    )
    a.legend(
        handles=[
            Line2D([], [], marker=k, color=c, label=l, ls="")
            for k, c, l in zip("os^", [blue, sea, rust], scene[:3])
        ],
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        borderaxespad=0,
    )
    save(f, 9)


def development():
    f, ax = axes(3.1, 2, sharey=True)
    for a, k, l in zip(ax, [mainf, planf], ["Complex", "Planar"]):
        for m, title, c, s in zip(methods, methodlabels, pal, "o^sDv"):
            a.plot(
                [10, 20, 35, 50],
                [point(m, z, k) for z in rates],
                ls=[":", "--", "-.", "--", "-"][methods.index(m)],
                color=c,
                label=title,
                marker=s,
                ms=4,
            )
        a.set(xlabel="Retention (%)", xticks=[10, 20, 35, 50], ylim=(0, 40))
        a.grid(axis="y")
        a.set_title(l)
    ax[0].set_ylabel("F1 at 20 mm (%)")
    f.legend(
        *ax[0].get_legend_handles_labels(),
        loc="outside upper center",
        ncol=5,
        fontsize=8.8,
        columnspacing=1.25,
        handletextpad=0.55,
    )
    save(f, 12)
    f, a = axes(2.75)
    for m, l, c, mark, p in zip(
        methods,
        methodlabels,
        pal,
        "o^sDv",
        [(6, 4), (-8, -14), (7, 3), (7, -2), (-6, 7)],
    ):
        h = point(m, key=planf)
        v = point(m)
        a.scatter(h, v, s=52, c=c, marker=mark, zorder=4)
        a.annotate(
            l,
            (h, v),
            xytext=p,
            textcoords="offset points",
            ha="right" if p[0] < 0 else "left",
            color=c,
            weight="bold",
        )
    a.set(
        xlabel="Planar F1 at 20 mm (%)",
        ylabel="Complex F1 at 20 mm (%)",
        xlim=(22.5, 30.1),
        ylim=(15.9, 20.05),
    )
    a.grid(axis="y")
    save(f, 13)
    f, ax = axes(2.6, 2, sharey=True)
    for a, field, ttl in zip(ax, [mainf, f50], ["20 mm", "50 mm"]):
        mat = np.array([[val(m, s, key=field) for s in scene] for m in methods])
        heat(
            a,
            mat,
            ["170", "171", "180", "C", "D"],
            methodlabels,
            LinearSegmentedColormap.from_list("v", [sky, blue, ink]),
            lambda z: f"{z:.1f}",
        )
        a.set_title(ttl)
        a.set_xlabel("Room or apartment")
    save(f, 14)


def buildings():
    f, ax = axes(2.7, 2, sharey=True)
    for a, s in zip(ax, scene[3:]):
        for kind, l, c, m in zip(
            ["Input", "Legacy", "Current"],
            ["Per room", "Earlier", "Current"],
            [grey, rust, blue],
            "o^s",
        ):
            t = [10, 25, 50, 100]
            x = apartment(s, kind)
            a.plot(
                t,
                [x[f"obs_f1_{v}mm"] for v in t],
                label=l,
                marker=m,
                color=c,
                ls="--" if kind == "Legacy" else (":" if kind == "Input" else "-"),
                ms=4.8,
            )
        a.set_title("Apartment " + s[-1])
        a.set(xticks=t, xlabel="Tolerance (mm)", ylim=(0, 100))
        a.grid(axis="y")
    ax[0].legend(loc="upper left", fontsize=8)
    ax[0].set_ylabel("Surface F1 (%)")
    save(f, 15)

    f, (a, b) = axes(2.57, 2, sharey=True)
    y = np.arange(len(cr_methods))
    for axis, key, title, lim in [
        (a, "wall_pred", "Predicted walls", 73),
        (b, "total_wall_len_err_pct", "Extent error (%)", 92),
    ]:
        earlier = [cr(m, "legacy")[key] for m in cr_methods]
        current = [cr(m)[key] for m in cr_methods]
        axis.hlines(y, earlier, current, color="#98a2a8", lw=1.0)
        axis.scatter(
            earlier, y, marker="o", fc="white", ec=ink, s=28, zorder=3, label="Earlier"
        )
        axis.scatter(
            current, y, marker="s", fc=blue, ec=blue, s=23, zorder=3, label="Current"
        )
        axis.set(
            yticks=y,
            yticklabels=["Input", "Random", "Fast-Uniform", "Light", "A-MCAQ"],
            xlim=(0, lim),
        )
        axis.grid(axis="x")
        axis.set_title(title)
    a.set_ylim(4.58, -0.52)
    a.axvline(61, lw=0.86, ls="--", c=rust, zorder=1)
    f.legend(*a.get_legend_handles_labels(), loc="outside upper center", ncol=2)
    save(f, 17)


def external():
    f, a = axes(2.40)
    for i, g in enumerate(gates):
        for j, (v, label, mark, col) in enumerate(
            [
                (g["p95_mm"], "40,000 centroids to IFC sample", "o", blue),
                (
                    g["all_voxels_mesh_med_p95_mm"][1],
                    "All centroids to IFC mesh",
                    "s",
                    rust,
                ),
            ]
        ):
            x = v / 1000
            y = i + (-0.165 if j == 0 else 0.165)
            a.hlines(y, 0, x, color=col, lw=1)
            a.scatter(
                x, y, marker=mark, color=col, s=23, label=label if i == 0 else None
            )
            a.text(x + 0.18, y, f"{x:.2f}", va="center", fontsize=8.9)
    a.axvline(0.5, color=ink, lw=0.84, ls="--")
    a.set_yticks(range(3), [x["site"] for x in gates])
    a.set(xlabel="Unmasked scan-to-IFC P95 (m)", xlim=(0, 13.95), ylim=(2.5, -0.50))
    a.grid(axis="x")
    a.legend(loc="lower center", bbox_to_anchor=(0.46, 1.03), ncol=2, borderaxespad=0)
    save(f, 18)
    f, a = axes(2.35)
    z = np.arange(3)
    loss = [selection(k, "rev_d2_mm") for k in anchors]
    a.vlines(z, 0, loss, lw=1.2, color=grey)
    a.scatter(
        z, [0] * 3, color=blue, s=33, label="Reference to decoded and maximum", zorder=3
    )
    a.scatter(
        z, loss, color=rust, marker="s", s=31, label="Decoded to reference", zorder=4
    )
    for x, v in zip(z, loss):
        a.text(x, v + 0.52, f"{v:.2f}", ha="center")
    a.set_xticks(z, [k[:5] for k in anchors])
    a.set(
        xlabel="Achieved anchor rate (bits per input point)",
        ylim=(-0.6, 11.1),
        xlim=(-0.5, 2.5),
        ylabel="F1 loss (pp)",
    )
    a.grid(axis="y")
    a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, borderaxespad=0)
    save(f, 19)
    f, a = axes(3.15)
    for i, m in enumerate(long_methods):
        vals = [r["total_s"] for r in filt(long_t, method=m)]
        a.scatter(
            vals,
            i + np.linspace(-0.22, 0.22, len(vals)),
            marker="o",
            edgecolors=blue,
            facecolors=(["white"] * 2 + [blue] * 3 if m == "Bisection" else blue),
            alpha=0.85,
            s=22,
            zorder=3,
        )
        a.plot([st.median(vals)] * 2, [i - 0.28, i + 0.28], color=rust, lw=2.3)
        a.text(
            max(vals) * 1.22, i, f"{st.median(vals):.3f} s", va="center", fontsize=8.8
        )
    a.set_xscale("log")
    a.minorticks_off()
    a.set_yticks(range(6), [display[m] for m in long_methods])
    a.invert_yaxis()
    a.set(xlim=(0.08, 370), xlabel="Complete preprocessing time (s)")
    a.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    a.grid(axis="x")
    save(f, 20)


if __name__ == "__main__":
    start()
    development()
    buildings()
    external()
