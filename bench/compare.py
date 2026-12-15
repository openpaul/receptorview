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
    by_shm = {
        name: {m: [summary(truth, sc, lambda t, lv=lv: t["locus"].startswith("IG") and float(t["shm"]) == lv)[m][0] for lv in levels] for m in ["V gene", "Junction (exact)"]}
        for name, sc, _ in tools
    }
    by_locus = {
        name: {l: summary(truth, sc, lambda t, l=l: t["locus"] == l) for l in sorted({t["locus"] for t in truth.values()})}
        for name, sc, _ in tools
    }

    # Markdown
    n = len(truth)
    md = [f"| Correct ({n} simulated sequences) | receptorview | IgBLAST |", "|---|---:|---:|"]
    for m in metrics:
        md.append(f"| {m} | {overall['receptorview'][m][0]:.1%} | {overall['IgBLAST'][m][0]:.1%} |")
    md += ["", "| V gene correct, by locus | receptorview | IgBLAST |", "|---|---:|---:|"]
    for l in by_locus["receptorview"]:
        md.append(f"| {l} ({by_locus['receptorview'][l]['V gene'][1]}) | {by_locus['receptorview'][l]['V gene'][0]:.1%} | {by_locus['IgBLAST'][l]['V gene'][0]:.1%} |")
    md += ["", "| Junction exact, by locus | receptorview | IgBLAST |", "|---|---:|---:|"]
    for l in by_locus["receptorview"]:
        md.append(f"| {l} | {by_locus['receptorview'][l]['Junction (exact)'][0]:.1%} | {by_locus['IgBLAST'][l]['Junction (exact)'][0]:.1%} |")
    out_md.write_text("\n".join(md) + "\n")
    print("\n".join(md))

    # Figure: left, accuracy per metric; right, V gene and junction accuracy by SHM
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": INK})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.15, 1]})
    h = 0.36
    for k, (name, _, color) in enumerate(tools):
        ys = [i + (k - 0.5) * (h + 0.04) for i in range(len(metrics))]
        vals = [overall[name][m][0] * 100 for m in metrics]
        a1.barh(ys, vals, height=h, color=color, label=name)
        for y, v in zip(ys, vals):
            a1.text(v + 0.8, y, f"{v:.1f}", va="center", fontsize=8.5, color=INK)
    a1.set_yticks(range(len(metrics)), metrics)
    a1.invert_yaxis()
    a1.set_xlim(0, 109)
    a1.set_xlabel("% correct")
    a1.set_title("Accuracy on simulated rearrangements", loc="left", fontsize=11, color=INK, pad=24)
    a1.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, borderaxespad=0.2)

    xs = [lv * 100 for lv in levels]
    for name, _, color in tools:
        a2.plot(xs, [v * 100 for v in by_shm[name]["V gene"]], color=color, lw=2, marker="o", ms=6, label=f"{name}: V gene")
        a2.plot(xs, [v * 100 for v in by_shm[name]["Junction (exact)"]], color=color, lw=2, ls="--", marker="s", ms=5, label=f"{name}: junction")
    a2.set_xticks(xs, [f"{x:.0f}%" for x in xs])
    a2.set_xlabel("somatic mutation rate (antibodies)")
    a2.set_ylabel("% correct")
    a2.set_ylim(min(min(v) for d in by_shm.values() for v in d.values()) * 100 - 1.5, 100.5)
    a2.set_title("Antibodies by mutation rate", loc="left", fontsize=11, color=INK, pad=24)
    a2.legend(frameon=False, fontsize=8.5, loc="lower left")
    for ax in (a1, a2):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(GRID)
        ax.grid(axis="x" if ax is a1 else "y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor="white")


if __name__ == "__main__":
    main()
