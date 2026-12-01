#!/usr/bin/env python3
"""Draw the read pile-ups and the graph schematic of the graph-coordinate example from pileups.json (make_data.py).

usage: /wanglab/jshen/anaconda3/envs/sambcfenv/bin/python render.py
Writes fig5_example_pileups.{pdf,png,svg} (three views side by side), one file per view
(fig5_example_{GRCh38,haplotype,graph}.{pdf,png}) and fig5_example_schematic.{pdf,png,svg}.
Reads are drawn IGV-style: grey bars, mismatches as coloured bases, deletions as a line, insertions as a purple mark;
a track shows at most MAXROWS reads, sampled with a fixed seed in proportion to the bases at the site and sorted with
the reads carrying the ALT base on top. The counts in the track titles are of all reads.
"""
import json
import random
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "pileups.json").read_text())
META, VIEWS = D["meta"], D["views"]
BASE = {"A": "#1a9641", "C": "#2c5fd6", "G": "#d1710a", "T": "#d7191c", "N": "#777777"}
READ, INK, MUTED, INSC, SITE = "#c9cdd2", "#222222", "#666666", "#7b3fbf", "#fde8e6"
MAXROWS = {"GRCh38": 22, "haplotype": 22, "graph": 14}
SUB = {"GRCh38": "reads as aligned by the data provider",
       "haplotype": "HCC1395-BL hap1; reads realigned with minimap2",
       "graph": "reads as aligned by vg Giraffe"}
SHORT = {"HCC1395 tumor, PacBio HiFi": "Tumor, PacBio HiFi", "HCC1395-BL normal, PacBio HiFi": "Matched normal, PacBio HiFi",
         "HCC1395 tumor, Illumina": "Tumor, Illumina", "HCC1395 tumor, ONT": "Tumor, ONT"}
TITLE = {"GRCh38": "GRCh38", "haplotype": "Matched-normal haplotype", "graph": "HPRC v2.1 graph, node 4379492"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "pdf.fonttype": 42, "svg.fonttype": "none"})
REF, ALT = "G", "A"


def base_at(r, col):
    if col in r["dels"]:
        return "del"
    return r["mm"].get(str(col)) or ("ref" if r["lo"] <= col <= r["hi"] else None)


def choose(reads, site, maxrows, seed=7):
    """Reads to draw: those covering the site (when there is one), sampled per base in proportion; ALT on top."""
    rng = random.Random(seed)
    if site is None:
        groups = {"ins": [r for r in reads if any(v >= 1000 for v in r["ins"].values())],
                  "clip": [r for r in reads if any(v[0] >= 500 for v in r["clip"].values()) and not any(v >= 1000 for v in r["ins"].values())],
                  "other": [r for r in reads if not any(v[0] >= 500 for v in r["clip"].values()) and not any(v >= 1000 for v in r["ins"].values())]}
        order = ["ins", "clip", "other"]
    else:
        cov = [r for r in reads if r["lo"] <= site <= r["hi"]]
        groups = {}
        for r in cov:
            groups.setdefault(base_at(r, site), []).append(r)
        order = [ALT] + [k for k in groups if k not in (ALT, "ref")] + ["ref"]
    total = sum(len(v) for v in groups.values())
    out = []
    for k in order:
        v = groups.get(k, [])
        if not v:
            continue
        n = len(v) if total <= maxrows else max(1, round(maxrows * len(v) / total))
        out += [(k, r) for r in sorted(rng.sample(v, min(n, len(v))), key=lambda r: (r["lo"], -r["hi"]))]
    return out[:maxrows], {k: len(v) for k, v in groups.items()}


def pack(reads):
    """Rows of non-overlapping reads (short reads); long reads end up one per row."""
    rows = []
    for k, r in reads:
        for row in rows:
            if row[-1][1]["hi"] + 2 < r["lo"]:
                row.append((k, r))
                break
        else:
            rows.append([(k, r)])
    return rows


def draw_track(ax, view, name, reads, maxrows, key, who=None):
    n = len(view["ref"])
    site = view.get("site")
    chosen, groups = choose(reads, site, maxrows)
    rows = pack(chosen) if "Illumina" in name else [[x] for x in chosen]
    rows = rows[:maxrows]
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(maxrows + 0.2, -7.2)
    if site is not None:
        ax.add_patch(Rectangle((site - 0.5, -3.6), 1, maxrows + 3.8, color=SITE, lw=0, zorder=0))
    # coverage (all reads of the track), split by base at the site
    cov = [sum(1 for r in reads if r["lo"] <= c <= r["hi"]) for c in range(n)]
    top = max(cov) or 1
    for c in range(n):
        h = 2.6 * cov[c] / top
        if c == site:
            a = groups.get(ALT, 0)
            tot = sum(groups.values()) or 1
            ax.add_patch(Rectangle((c - 0.45, -0.5 - h), 0.9, h * (1 - a / tot), color=BASE[REF], lw=0))
            ax.add_patch(Rectangle((c - 0.45, -0.5 - h * (a / tot)), 0.9, h * (a / tot), color=BASE[ALT], lw=0))
        else:
            ax.add_patch(Rectangle((c - 0.45, -0.5 - h), 0.9, h, color="#9aa1a8", lw=0))

    for y, row in enumerate(rows):
        for k, r in row:
            ax.add_patch(Rectangle((r["lo"] - 0.5, y + 0.12), r["hi"] - r["lo"] + 1, 0.76, color=READ, lw=0))
            for c in r["dels"]:
                ax.add_patch(Rectangle((c - 0.5, y + 0.12), 1, 0.76, color="white", lw=0))
                ax.plot([c - 0.5, c + 0.5], [y + 0.5, y + 0.5], color=INK, lw=0.5)
            for c, b in r["mm"].items():
                c = int(c)
                ax.add_patch(Rectangle((c - 0.5, y + 0.12), 1, 0.76, color=BASE.get(b, BASE["N"]), lw=0))
            for c, ln in r["ins"].items():
                c = int(c)
                big = ln >= 50
                ax.add_patch(Rectangle((c - 0.5 - (0.5 if big else 0.12), y + 0.05), 1.0 if big else 0.24, 0.9, color=INSC, lw=0, zorder=3))
            for c, (ln, side) in r["clip"].items():
                c = int(c)
                ax.plot([c - 0.5, c - 0.5], [y + 0.02, y + 0.98], color="#111111", lw=1.0, zorder=3)
    if site is not None:
        other = sum(v for k, v in groups.items() if k not in (ALT, "ref"))
        note = f"{ALT} {groups.get(ALT, 0)} / {REF} {groups.get('ref', 0)}" + (f" / other {other}" if other else "")
    else:
        h = view["summary"][who]
        clipped = sum(v for k, v in h.items() if k.startswith("clipped"))
        note = f"insertion {h.get('insertion', 0)} / clipped {clipped} / other {h.get('other', 0)}"
    ax.text(-0.5, -5.6, SHORT.get(name, name), ha="left", va="bottom", fontsize=5.4, color=INK, fontweight="bold")
    shown = sum(len(r) for r in rows)
    sub = f"depth 0–{top}" + (f"; {shown} of {len(reads)} reads shown" if shown < len(reads) else "")
    if site is not None:
        ax.text(n - 0.5, -5.6, note, ha="right", va="bottom", fontsize=5.4, color=INK, fontweight="bold")
    else:
        sub = note + (f" ({shown} of {len(reads)} reads shown)" if shown < len(reads) else "")
    ax.text(-0.5, -3.75, sub, ha="left", va="bottom", fontsize=4.4, color=MUTED)
    ax.axis("off")


def draw_ref(ax, view, key):
    n = len(view["ref"])
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(0, 3.2)
    site = view.get("site")
    if site is not None:
        ax.add_patch(Rectangle((site - 0.5, 1.9), 1, 1.3, color=SITE, lw=0))
    for c, b in enumerate(view["ref"]):
        ax.text(c, 2.5, b, ha="center", va="center", fontsize=4.2, color=BASE.get(b, MUTED), family="DejaVu Sans Mono",
                fontweight="bold" if c == site else "normal")
    ax.plot([-0.5, n - 0.5], [1.85, 1.85], color=MUTED, lw=0.4)
    ticks = [0, n // 2, n - 1] if key != "graph" else []
    for c in ticks:
        ax.plot([c, c], [1.85, 1.6], color=MUTED, lw=0.4)
        ax.text(c, 1.45, f"{view['x0'] + c:,}", ha="left" if c == 0 else "right" if c == n - 1 else "center", va="top", fontsize=4.6, color=MUTED)
    if key == "graph":
        for node, lo, hi in view["node_bounds"]:
            ax.plot([lo - 0.5, hi - 0.5], [1.55, 1.55], color=INK if node == int(META["call"].split(":")[0]) else MUTED, lw=1.4 if hi - lo > 1 else 2.2,
                    solid_capstyle="butt")
            if hi - lo >= 6:
                right = (lo + hi - 1) / 2 > n - 8
                ax.text(n - 0.5 if right else (lo + hi - 1) / 2, 1.3, f"node {node}", ha="right" if right else "center", va="top", fontsize=4.6, color=INK)
            ax.plot([lo - 0.5, lo - 0.5], [1.4, 1.7], color=MUTED, lw=0.4)
        ax.text(site, 0.55, f"offset {META['call'].split(':')[1]}  {REF}>{ALT}", ha="center", va="top", fontsize=4.8, color="#b2182b")
    elif key == "haplotype":
        ax.text(site, 0.75, f"{view['x0'] + site:,}  {REF}>{ALT} in the tumor only", ha="center", va="top", fontsize=4.8, color="#b2182b")
    else:
        j = view["junction"]
        ax.annotate("", xy=(j - 0.5, 1.9), xytext=(j - 0.5, 0.95), arrowprops=dict(arrowstyle="-|>", color="#b2182b", lw=0.6, mutation_scale=5))
        ax.text(min(j - 0.5, n - 22), 0.9, "the 2,111-bp graph branch joins here;\nthe call has no GRCh38 coordinate", ha="center", va="top", fontsize=4.6, color="#b2182b", linespacing=1.1)
    ax.axis("off")


def figure(keys, path, width):
    cols = []
    for k in keys:
        names = list(VIEWS[k]["tracks"])
        cols.append((k, names))
    tr_h = {k: (MAXROWS[k] + 7.4) for k in keys}
    unit = 0.052
    height = max(sum(tr_h[k] for _ in names) * unit + 0.80 + 0.04 * len(names) for k, names in cols) + 0.05
    fig = plt.figure(figsize=(width, height))
    w = 1 / len(cols)
    for ci, (k, names) in enumerate(cols):
        v = VIEWS[k]
        x0, x1 = ci * w + 0.012, (ci + 1) * w - 0.012
        y = 1 - 0.30 / height
        fig.text((x0 + x1) / 2, 1 - 0.03 / height, TITLE[k], ha="center", va="top", fontsize=6.6, color=INK, fontweight="bold")
        fig.text((x0 + x1) / 2, 1 - 0.155 / height, SUB[k], ha="center", va="top", fontsize=4.6, color=MUTED)
        for name in names:
            h = tr_h[k] * unit / height
            ax = fig.add_axes([x0, y - h, x1 - x0, h])
            draw_track(ax, v, name, v["tracks"][name], MAXROWS[k], k, who="normal" if "normal" in name else "tumor")
            y -= h + 0.04 / height
        ax = fig.add_axes([x0, y - 0.42 / height, x1 - x0, 0.42 / height])
        draw_ref(ax, v, k)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{path}.{ext}", dpi=400)
    plt.close(fig)


def schematic(path):
    fig, ax = plt.subplots(figsize=(6.5, 1.75))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 27)
    ax.axis("off")
    box = dict(lw=0.6, ec=INK)
    # GRCh38 path
    ax.text(0, 22.5, "GRCh38 path", fontsize=6, fontweight="bold", va="center")
    for x, w_, lab, sub in ((14, 16, f"node {META['left']['node']}", META["left"]["grch38"]), (70, 16, f"node {META['right']['node']}", META["right"]["grch38"])):
        ax.add_patch(Rectangle((x, 20.5), w_, 4, fc="#dfe7f3", **box))
        ax.text(x + w_ / 2, 22.5, lab, ha="center", va="center", fontsize=5.4)
        ax.text(x + w_ / 2, 25.0, sub, ha="center", va="bottom", fontsize=4.8, color=MUTED)
    ax.add_patch(FancyArrowPatch((30, 22.5), (70, 22.5), arrowstyle="-|>", mutation_scale=6, lw=0.7, color="#3b6fb6"))
    ax.text(50, 23.3, "direct edge: GRCh38 only (1 of 464 haplotypes)", ha="center", va="bottom", fontsize=4.8, color="#3b6fb6")
    # branch
    ax.text(0, 12, "Graph branch", fontsize=6, fontweight="bold", va="center")
    ax.add_patch(Rectangle((31, 10), 38, 4, fc="#f1f1f1", **box))
    nx, nw = 31 + 38 * META["node_branch_offset"] / META["branch_bp"], 38 * META["node_len"] / META["branch_bp"]
    ax.add_patch(Rectangle((nx, 10), nw, 4, fc="#fbd9a5", **box))
    ax.plot([nx + nw * 231 / 256] * 2, [9.2, 14.8], color="#b2182b", lw=1.0)
    ax.text(50, 15.2, f"{META['branch_bp']:,} bp absent from GRCh38, carried by {META['node_haplotypes']} of 464 haplotypes", ha="center", va="bottom", fontsize=4.8, color=INK)
    ax.text(nx + nw / 2, 9.0, f"node {META['call'].split(':')[0]} ({META['node_len']} bp)\noffset {META['call'].split(':')[1]}: {REF}>{ALT} in the tumor", ha="center", va="top", fontsize=4.8,
            color="#b2182b", linespacing=1.15)
    for (xa, ya), (xb, yb) in (((22, 20.5), (31, 13.2)), ((69, 13.2), (78, 20.5))):
        ax.add_patch(FancyArrowPatch((xa, ya), (xb, yb), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=INK, connectionstyle="arc3,rad=0"))
    # sequence
    v = VIEWS["graph"]
    s, site = v["ref"], v["site"]
    lo, hi = site - 20, site + 21
    for i, b in enumerate(s[lo:hi]):
        x = 31 + i * 0.93
        ax.text(x, 2.6, b, ha="center", va="center", fontsize=5, family="DejaVu Sans Mono", color=BASE[b] if lo + i == site else INK,
                fontweight="bold" if lo + i == site else "normal")
        ax.text(x, 0.8, ALT if lo + i == site else "·", ha="center", va="center", fontsize=5, family="DejaVu Sans Mono", color=BASE[ALT] if lo + i == site else "#aaaaaa",
                fontweight="bold")
    ax.text(30, 2.6, "graph / matched-normal haplotype", ha="right", va="center", fontsize=4.8, color=MUTED)
    ax.text(30, 0.8, "tumor reads (ALT)", ha="right", va="center", fontsize=4.8, color=MUTED)
    ax.text(70.5, 1.7, f"CHM13 {META['chm13']}", ha="left", va="center", fontsize=4.8, color=MUTED)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{path}.{ext}", dpi=400)
    plt.close(fig)


figure(["GRCh38", "haplotype", "graph"], HERE / "fig5_example_pileups", 6.5)
for k in ("GRCh38", "haplotype", "graph"):
    figure([k], HERE / f"fig5_example_{k}", 3.2)
schematic(HERE / "fig5_example_schematic")
print("done")
