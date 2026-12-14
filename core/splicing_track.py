"""Bidirectional Interactive Splicing Track & Repeat Annotations component for Tool B."""
from pathlib import Path

import streamlit.components.v1 as components

from .parser import case_blocks

_COMPONENT_DIR = Path(__file__).resolve().parent / "splicing_track_component"
_splicing_track = components.declare_component("splicing_track", path=str(_COMPONENT_DIR))


def _gc_profile(seq: str, win: int = 25, step: int = 5) -> list[tuple[int, float]]:
    n = len(seq)
    if n == 0:
        return []
    pts = []
    half = win // 2
    for i in range(0, n, step):
        a = max(0, i - half)
        b = min(n, i + half + 1)
        sub = seq[a:b].upper()
        gc = 100.0 * (sub.count("G") + sub.count("C")) / max(len(sub), 1)
        pts.append((i, round(gc, 1)))
    if pts and pts[-1][0] != n - 1:
        sub = seq[max(0, n - win):n].upper()
        pts.append((n - 1, round(100.0 * (sub.count("G") + sub.count("C")) / max(len(sub), 1), 1)))
    return pts


def track_data(reg: dict, fwd_range: tuple[int, int] | None = None, rev_range: tuple[int, int] | None = None) -> dict:
    raw = reg["raw_seq"]
    total = len(raw)
    flank = reg.get("flank_bp")
    exon_bp = reg.get("exon_bp")
    if isinstance(flank, int) and isinstance(exon_bp, int) and exon_bp > 0 and flank * 2 + exon_bp <= total + 2:
        ex_start = flank
        ex_end = min(total, flank + exon_bp)
        blocks = []
        if ex_start > 0:
            blocks.append({"start": 0, "end": ex_start, "exon": False, "label": f"5' Intron ({ex_start} bp)"})
        blocks.append({"start": ex_start, "end": ex_end, "exon": True,
                       "label": f"{reg.get('gene', 'Gene')} Exon {reg.get('exon_num', 1)} ({ex_end - ex_start} bp)"})
        if ex_end < total:
            blocks.append({"start": ex_end, "end": total, "exon": False, "label": f"3' Intron ({total - ex_end} bp)"})
    else:
        blocks = []
        for a, b, is_up in case_blocks(raw, min_len=10):
            lbl = (f"{reg.get('gene', 'Gene')} Exon {reg.get('exon_num', 1)} ({b - a} bp)"
                   if is_up else f"{'5' if a == 0 else '3'}' Intron ({b - a} bp)")
            blocks.append({"start": a, "end": b, "exon": is_up, "label": lbl})
        if not blocks:
            blocks = [{"start": 0, "end": total, "exon": True,
                       "label": f"{reg.get('gene', 'Gene')} Exon {reg.get('exon_num', 1)} ({total} bp)"}]
    return {
        "gene": reg.get("gene", "Gene"),
        "exon_num": reg.get("exon_num", 1),
        "total_bp": total,
        "raw": raw,
        "seq": raw.upper(),
        "blocks": blocks,
        "repeats": reg.get("repeats", []),
        "gc": _gc_profile(raw),
        "fwd": list(fwd_range) if fwd_range else None,
        "rev": list(rev_range) if rev_range else None,
    }


def render_splicing_track(
    reg: dict,
    fwd_range: tuple[int, int] | None = None,
    rev_range: tuple[int, int] | None = None,
    height: int = 326,
    key: str = "ucsc_splicing_track",
    **kwargs,
):
    return _splicing_track(data=track_data(reg, fwd_range, rev_range), key=key, default=None)
