"""Matplotlib plasmid 'radar' map and linear exon/intron track."""
from math import pi

import matplotlib.pyplot as plt
import numpy as np

from .parser import case_blocks

PALETTE = ["#f59e0b", "#a78bfa", "#34d399", "#f472b6", "#60a5fa", "#fb7185"]


def draw_map(c, variants, meta, col):
    L = len(c.seq)
    ang = lambda p: 2 * pi * p / L
    fig = plt.figure(figsize=(5, 5), facecolor=col["bg"])
    ax = fig.add_subplot(111, projection="polar", facecolor=col["bg"])
    ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)
    ax.set_ylim(0, 1.4); ax.set_xticks([]); ax.set_yticks([]); ax.spines["polar"].set_visible(False)
    th = np.linspace(0, 2 * pi, 400)
    for r, a in ((0.35, .15), (0.55, .2), (0.8, .6)):
        ax.plot(th, [r] * 400, color=col["tx"], alpha=a, lw=.8, ls="-" if r == .8 else ":")
    for i, f in enumerate(f for f in c.features if f["type"] != "source"):
        w = max(ang(f["end"] - f["start"]), .015)
        is_ins = f["label"] == "insert"
        color = col["ac"] if is_ins else (col["tx"] if f["type"] == "primer_bind" else PALETTE[i % len(PALETTE)])
        ax.bar(ang(f["start"]), .08, w, bottom=.76, align="edge", color=color, alpha=.9)
        ax.text(ang(f["start"]) + w / 2, 1.0 + .1 * (i % 2), f["label"][:16], color=color, fontsize=6, ha="center")
    for name, pos in (meta or {}).get("sites", []):
        ax.plot([ang(pos)] * 2, [.7, .92], color=col["tx"], lw=1.2)
        ax.text(ang(pos), 1.28, f"{name}", color=col["tx"], fontsize=7, ha="center")
    for v in variants:
        ax.plot([ang(v.pos)] * 2, [.45, .76], color="#ef4444", lw=1)
        ax.scatter([ang(v.pos)], [.45], color="#ef4444", s=14, zorder=5)
        ax.text(ang(v.pos), .36, v.id, color="#ef4444", fontsize=6, ha="center")
    ax.text(0, 0, f"{c.id[:22]}\n{L} bp", color=col["ac"], ha="center", va="center", fontsize=8)
    fig.tight_layout()
    return fig


def draw_linear(c, variants, meta, col):
    a, b = ((meta or {}).get("insert_start"), (meta or {}).get("insert_end"))
    a, b = (a, b) if a is not None else (0, len(c.seq))
    fig, ax = plt.subplots(figsize=(6, 1.5), facecolor=col["bg"])
    ax.set_facecolor(col["bg"]); ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(col["tx"]); ax.tick_params(colors=col["tx"], labelsize=7)
    ax.add_patch(plt.Rectangle((a + 1, .4), b - a, .1, color=col["tx"], alpha=.4))
    for s, e, kind in case_blocks(c.raw):
        if kind == "exon" and s < b and e > a:
            ax.add_patch(plt.Rectangle((max(s, a) + 1, .3), min(e, b) - max(s, a), .3, color=col["ac"]))
    for v in variants:
        if a <= v.pos < b:
            ax.plot([v.pos + 1] * 2, [.6, .85], color="#ef4444"); ax.text(v.pos + 1, .88, v.id, color="#ef4444", fontsize=6, ha="center")
    ax.set_xlim(a, b); ax.set_ylim(0, 1.1); ax.set_xlabel("construct coordinate (bp); bright = exon (UPPERCASE)", color=col["tx"], fontsize=7)
    fig.tight_layout()
    return fig
