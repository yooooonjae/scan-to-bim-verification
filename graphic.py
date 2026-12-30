"""Graphical abstract from the same stored observations as Tables 2, 3 and 6."""

from render import plt, Line2D, ink, blue, rust, grey, Path, sys
import aggregate as a


def build(folder):
    folder.mkdir(parents=True, exist_ok=True)
    f = plt.figure(figsize=(7.1, 3.03))

    def text(x, y, s, size=10, **kw):
        f.text(x, y, s, va="center", fontsize=size, **kw)

    def rule(x, z, y, w=0.6):
        f.add_artist(Line2D([x, z], [y, y], transform=f.transFigure, lw=w, color=ink))

    text(0.015, 0.931, "Scan reduction and wall reconstruction", 14.3, weight="bold")
    rule(0.016, 0.984, 0.853, 0.88)
    text(0.016, 0.781, "Five development scenes", 11.3, weight="bold")
    text(0.596, 0.781, "CRAS Lab", 11.3, weight="bold")
    text(0.016, 0.691, "Complex-component F1 at 20 mm (%)", 10)
    text(0.596, 0.691, "Same input, two wall mergers", 10)
    ax = f.add_axes([0.196, 0.17, 0.315, 0.46])
    for y, label, num, color, mark in [
        (3.65, "Direct G-PCC", a.means(a.standard, a.comp, 20), blue, "o"),
        (2.82, "Hybrid G-PCC", a.means(a.hybrid, a.comp, 20), blue, "o"),
        (1.4, "RD-MCAQ", a.point(a.rd), rust, "s"),
        (0.57, "Bisection", a.point(a.u), rust, "s"),
    ]:
        ax.hlines(y, 0, num, lw=1.3, color=color)
        ax.plot(num, y, marker=mark, ms=5, color=color)
        ax.text(num + 1.25, y, f"{num:.2f}", va="center", size=9.7)
        ax.text(-1.6, y, label, va="center", ha="right", size=9.7)
    ax.set(xlim=(0, 36), ylim=(0, 4.35), yticks=[], xticks=[0, 10, 20, 30])
    ax.tick_params(axis="x", labelsize=9.2)
    ax.grid(axis="x", lw=0.38)
    ax.spines["left"].set_visible(False)
    earlier = a.cr("Original", "legacy")
    current = a.cr("Original")
    for x, s in [(0.837, "Earlier"), (0.968, "Current")]:
        text(x, 0.567, s, 9.8, weight="bold", ha="right")
    rule(0.594, 0.982, 0.515, 0.52)
    for y, label, k in [
        (0.436, "Walls", "wall_pred"),
        (0.329, "Wall F1 (%)", "wall_f1_pct"),
        (0.222, "Surface F1 (%)", "obs_f1_100mm"),
    ]:
        text(0.595, y, label, 9.6)
        for x, r in [(0.837, earlier), (0.968, current)]:
            text(
                x, y, str(r[k]) if k == "wall_pred" else f"{r[k]:.2f}", 9.9, ha="right"
            )
    rule(0.594, 0.982, 0.159, 0.5)
    for x, lab, c, m in [
        (0.024, "Matched size", blue, "o"),
        (0.277, "35% retention", rust, "s"),
    ]:
        f.add_artist(
            Line2D([x], [0.04], transform=f.transFigure, color=c, marker=m, ms=4.7)
        )
        text(x + 0.015, 0.04, lab, 9.3)
    text(0.594, 0.073, "61 reference walls", 9.2)
    text(0.594, 0.023, "Surface tolerance of 100 mm", 9.2)
    for ext in ["pdf", "png"]:
        f.savefig(
            folder / ("graphical_abstract." + ext),
            bbox_inches="tight",
            pad_inches=0.085,
            dpi=480,
            **({"metadata": {"CreationDate": None}} if ext == "pdf" else {}),
        )
    plt.close(f)


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("rendered"))
