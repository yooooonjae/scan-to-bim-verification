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
import theme as style
import aggregate
ink,blue,sea,rust,purple,grey,pale,ochre=style.ink,style.navy,style.sage,style.brick,style.plum,style.slate,style.grid,style.ochre
sky='#f4f6f8'
pal=[grey,ochre,sea,purple,blue]
style.style()

def axes(h=2.8, n=1, **kw):
    return plt.subplots(1, n, figsize=(6.55, h), layout="constrained", **kw)


def save(f, num):
    for i, ax in enumerate(f.axes):
        if len(f.axes) > 1 and num != 16 and ax.get_title():
            ax.set_title(
                "(" + chr(97 + i) + ")  " + ax.get_title(),
                loc="center",
                weight="bold",
                pad=6,
            )

    out.mkdir(exist_ok=True, parents=True)
    f.savefig(
        out / style.filename(num),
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
    plates.draw_all(out)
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
            s=31,
            color=c,
            ec="white",
            lw=0.55,
        )
        a.set_title(f"{cap}  (n = {len(rows)})")
        a.set_xlabel("Mean complexity")
        a.grid(axis="both")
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

def development():
    f, ax=axes(2.83,2)
    style.retention(f,ax,aggregate)
    save(f, 12)
    f, a = axes(2.75)
    for m, l, c, mark, p in zip(
        methods,
        methodlabels,
        pal,
        "xs^Do",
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
    a.grid(axis="both")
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
            [grey, ochre, blue],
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
        a.grid(axis="both")
    ax[0].legend(loc="upper left", fontsize=8)
    ax[0].set_ylabel("Surface F1 (%)")
    save(f, 15)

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
    a.grid(axis="both")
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
    import plates
    style.style()
    start()
    development()
    buildings()
    external()
    import transfer_plot
    transfer_plot.build(out)

    import compare_plot
    compare_plot.build(out)
