"""Score receptorview and IgBLAST AIRR tables against the simulation truth; write a
Markdown table and a figure.

    python bench/compare.py truth.tsv receptorview.tsv igblast.tsv [igblast.tsv …] out.png out.md

A V/J call is right when the first allele named belongs to one of the true genes (alleles
identical over the simulated part count as the truth). The junction must match to the
base; productive must match the truth.
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

BLUE, ORANGE = "#257de0", "#f47230"  # categorical slots 1 and 2
INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
LOCI = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"]


def rows(paths):
    out = {}
    for p in paths:
        with open(p, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                out[r["sequence_id"]] = r
    return out


gene = lambda a: a.split("*")[0].strip()


def first(call):
    return (call or "").split(",")[0].strip()


def score(truth, got):
    """Per sequence: dict of metric -> True/False (or None when it doesn't apply)."""
    res = {}
    for sid, t in truth.items():
        g = got.get(sid, {})
        tv = {gene(x) for x in t["v_call"].split(",")}
        tj = {gene(x) for x in t["j_call"].split(",")}
        m = {
            "V gene": gene(first(g.get("v_call"))) in tv,
            "J gene": gene(first(g.get("j_call"))) in tj,
            "D gene": (gene(first(g.get("d_call"))) == gene(t["d_call"])) if t["d_call"] else None,
            "Junction (exact)": (g.get("junction") or "").upper() == t["junction"].upper(),
            "Productive": (g.get("productive") or "") == t["productive"],
        }
        res[sid] = m
    return res


def summary(truth, scored, filt=lambda t: True):
    acc = {}
    for metric in ["V gene", "J gene", "D gene", "Junction (exact)", "Productive"]:
        vals = [scored[s][metric] for s, t in truth.items() if filt(t) and scored[s][metric] is not None]
        acc[metric] = (sum(vals) / len(vals), len(vals)) if vals else (float("nan"), 0)
    return acc


def main():
    truth = rows([sys.argv[1]])
    rv = rows([sys.argv[2]])
    ib = rows(sys.argv[3:-2])
    out_png, out_md = Path(sys.argv[-2]), Path(sys.argv[-1])
    tools = [("receptorview", score(truth, rv), BLUE), ("IgBLAST", score(truth, ib), ORANGE)]
    metrics = ["V gene", "J gene", "D gene", "Junction (exact)", "Productive"]
    overall = {name: summary(truth, sc) for name, sc, _ in tools}

    # by SHM level (antibodies only)
    levels = sorted({float(t["shm"]) for t in truth.values() if t["locus"].startswith("IG")})
    by_locus = {
        name: {l: summary(truth, sc, lambda t, l=l: t["locus"] == l) for l in {t["locus"] for t in truth.values()}}
        for name, sc, _ in tools
    }

    loci = [l for l in LOCI if l in by_locus["receptorview"]]

    # Markdown: overall, then every metric by locus
    n = len(truth)
    md = [f"| Correct ({n} simulated sequences) | receptorview | IgBLAST |", "|---|---:|---:|"]
    for m in metrics:
        md.append(f"| {m} | {overall['receptorview'][m][0]:.1%} | {overall['IgBLAST'][m][0]:.1%} |")
    md += ["", "| By locus: receptorview / IgBLAST | n | " + " | ".join(metrics) + " |", "|---|---:|" + "---:|" * len(metrics)]
    pct = lambda a: "–" if a[1] == 0 else f"{a[0]:.1%}"
    for l in loci:
        cells = [f"{pct(by_locus['receptorview'][l][m])} / {pct(by_locus['IgBLAST'][l][m])}" for m in metrics]
        md.append(f"| {l} | {by_locus['receptorview'][l]['V gene'][1]} | " + " | ".join(cells) + " |")
    out_md.write_text("\n".join(md) + "\n")
    print("\n".join(md))

    # Figure: top, each metric by locus (dot plot, zoomed); bottom, antibodies by mutation rate per locus
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": INK})
    fig = plt.figure(figsize=(13, 8.4))
    grid = fig.add_gridspec(2, len(metrics) * 2, height_ratios=[1.15, 1], hspace=0.55, wspace=1.1)
    marker = {"receptorview": "o", "IgBLAST": "D"}
    offset = {"receptorview": -0.16, "IgBLAST": 0.16}
    style = lambda ax: (
        [ax.spines[k].set_visible(False) for k in ("top", "right")],
        [ax.spines[k].set_color(GRID) for k in ("left", "bottom")],
        ax.set_axisbelow(True),
        ax.tick_params(length=0),
    )
    def floor(vals):
        """Lower axis limit: a whole percent under the lowest value, at most 98 (zoomed, no baseline)."""
        return max(0, min(98, int(min(vals) * 100) - 1))

    for k, m in enumerate(metrics):
        lo = floor([by_locus[t][l][m][0] for t in by_locus for l in loci if by_locus[t][l][m][1]])
        ax = fig.add_subplot(grid[0, 2 * k : 2 * k + 2])
        for name, _, color in tools:
            pts = [(i + offset[name], by_locus[name][l][m][0] * 100) for i, l in enumerate(loci) if by_locus[name][l][m][1]]
            ax.scatter([v for _, v in pts], [y for y, _ in pts], s=42, marker=marker[name], color=color, edgecolor="white", linewidth=1.2, zorder=3, label=name)
        ax.set_yticks(range(len(loci)), loci if k == 0 else [""] * len(loci))
        ax.set_ylim(len(loci) - 0.5, -0.5)
        ax.set_xlim(lo, 100.3)
        ax.set_title(m, loc="left", fontsize=10.5, color=INK)
        ax.set_xlabel("% correct")
        ax.grid(axis="x", color=GRID, lw=0.8)
        style(ax)
        if k == 0:
            ax.legend(loc="lower left", bbox_to_anchor=(0, 1.13), ncol=2, frameon=False, borderaxespad=0, handletextpad=0.3)
    fig.text(0.01, 0.985, f"Accuracy by locus ({n} simulated sequences, {n // max(1, len(loci))} per locus)", fontsize=12, color=INK, va="top")

    ig = [l for l in loci if l.startswith("IG")]
    xs = [lv * 100 for lv in levels]
    width = len(metrics) * 2 // max(1, len(ig))
    shm = {
        (name, l, m): [summary(truth, sc, lambda t, lv=lv, l=l: t["locus"] == l and float(t["shm"]) == lv)[m][0] for lv in levels]
        for name, sc, _ in tools for l in ig for m in ("V gene", "Junction (exact)")
    }
    lo = floor([v for vs in shm.values() for v in vs])
    for k, l in enumerate(ig):
        ax = fig.add_subplot(grid[1, k * width : (k + 1) * width])
        for name, sc, color in tools:
            for m, ls in [("V gene", "-"), ("Junction (exact)", "--")]:
                ys = [v * 100 for v in shm[(name, l, m)]]
                ax.plot(xs, ys, color=color, lw=2, ls=ls, marker=marker[name], ms=5.5, markeredgecolor="white", label=f"{name}: {m.split(' (')[0]}")
        ax.set_xticks(xs, [f"{x:.0f}%" for x in xs])
        ax.set_xlabel("somatic mutation rate")
        ax.set_title(f"{l} by mutation rate", loc="left", fontsize=10.5, color=INK)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_ylim(lo, 100.3)
        if k == 0:
            ax.set_ylabel("% correct")
            ax.legend(frameon=False, fontsize=8.5, loc="lower left", handlelength=3)
        style(ax)
    fig.savefig(out_png, dpi=150, facecolor="white", bbox_inches="tight")


if __name__ == "__main__":
    main()
