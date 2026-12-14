"""Tool B, Tab 1: QuikChange primer design, IDT plate sheet and mutant plasmid files."""
import io
import re
import zipfile

import pandas as pd

from .parser import SeqEntry, SeqError, revcomp
from .spellchecker import _stem, tm_quikchange


def _window(seq, a, b, circular):
    L = len(seq)
    if a >= 0 and b <= L:
        return seq[a:b]
    return "".join(seq[i % L] for i in range(a, b)) if circular else None


def design_pair(c, v, min_flank=12, max_flank=18, tm_min=78.0, gc_min=40.0):
    """Centered, fully complementary primer pair. Returns a dict (forward primer + its reverse complement)."""
    mism = max(len(v.ref), len(v.alt), 1)
    good, other = [], []
    for total in range(25, 46):
        for lf in range(min_flank, max_flank + 1):
            rf = total - lf - len(v.alt)
            if not min_flank <= rf <= max_flank:
                continue
            left = _window(c.seq, v.pos - lf, v.pos, c.circular)
            right = _window(c.seq, v.pos + len(v.ref), v.pos + len(v.ref) + rf, c.circular)
            if left is None or right is None:
                continue
            p = left + v.alt + right
            tm, gc = tm_quikchange(p, mism)
            r = revcomp(p)
            issues = ((tm < tm_min) + (gc < gc_min) + (p[0] not in "GC") + (p[-1] not in "GC")
                      + _stem(p, 5) + (revcomp(p[-4:]) in p or revcomp(r[-4:]) in r))
            (good if issues == 0 else other).append((issues, total, abs(lf - rf), p, lf, rf, tm, gc))
    pool = sorted(good, key=lambda x: x[1:3]) or sorted(other, key=lambda x: (x[0], round(max(0.0, tm_min - x[6]), 1), x[1], x[2]))
    if not pool:
        raise SeqError(f"{v.id}: there is not enough DNA around this variant to build a primer (it may sit too close to the end of a linear sequence).")
    _, _, _, p, lf, rf, tm, gc = pool[0]
    warn = []
    if tm < tm_min:
        warn.append(f"The melting temperature ({tm:.1f} C) is below your {tm_min:.0f} C target. Allow longer flanks or accept a lower target.")
    if gc < gc_min:
        warn.append(f"The GC content ({gc:.0f}%) is below {gc_min:.0f}%.")
    if p[-1] not in "GC" or p[0] not in "GC":
        warn.append("The primer does not end in G or C on both ends, so one 3' end lacks a G/C clamp.")
    r = revcomp(p)
    if _stem(p, 5):
        warn.append("The primers could fold back on themselves (hairpin).")
    if revcomp(p[-4:]) in p or revcomp(r[-4:]) in r:
        warn.append("The 3' end of one primer could stick to another copy of the same primer (primer dimer).")
    return dict(variant=v.id, fwd=p, rev=revcomp(p), length=len(p), gc=gc, tm=tm, flanks=(lf, rf), warnings=warn)


def apply_variant(c, v, name):
    """Return a new SeqEntry with the variant applied and a misc_feature marking it."""
    ref = c.seq[v.pos:v.pos + len(v.ref)]
    if ref != v.ref:
        raise SeqError(f"{v.id}: the construct has '{ref}' where the variant expects '{v.ref}'.")
    end = v.pos + len(v.ref)
    seq = c.seq[:v.pos] + v.alt + c.seq[end:]
    keep = c.raw[v.pos:v.pos + 1]
    alt_raw = v.alt.lower() if keep.islower() else v.alt
    raw = c.raw[:v.pos] + alt_raw + c.raw[end:]
    delta, feats = len(v.alt) - len(v.ref), []
    for f in c.features:
        f = dict(f)
        if f["start"] >= end:
            f["start"] += delta; f["end"] += delta
        elif f["end"] > v.pos:
            f["end"] = max(f["end"] + delta, f["start"] + 1)
        feats.append(f)
    feats.append(dict(type="misc_feature", label=f"mutation {v.id} {v.ref or '-'}>{v.alt or '-'}",
                      start=v.pos, end=v.pos + max(len(v.alt), 1), strand=1))
    return SeqEntry(name, seq.upper(), raw, c.circular, feats)


def _record(e):
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord
    safe = re.sub(r"[^A-Za-z0-9_]", "_", e.id)[:40]
    rec = SeqRecord(Seq(e.seq), id=safe, name=safe[:16], description=e.id)
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["topology"] = "circular" if e.circular else "linear"
    for f in e.features:
        rec.features.append(SeqFeature(FeatureLocation(f["start"], f["end"], strand=f["strand"]),
                                       type=f["type"], qualifiers={"label": [f["label"]]}))
    return rec


def to_genbank(e):
    from Bio import SeqIO
    h = io.StringIO()
    SeqIO.write(_record(e), h, "genbank")
    return h.getvalue().encode()


def to_xdna(e):
    from Bio import SeqIO
    h = io.BytesIO()
    SeqIO.write(_record(e), h, "xdna")   # binary mode, as Serial Cloner files require
    return h.getvalue()


def idt_frames(pairs, scale="25nm", purification="STD"):
    """One DataFrame per 96-well plate, in IDT's plate upload layout (A1, B1 ... H1, A2 ...)."""
    wells = [f"{r}{c}" for c in range(1, 13) for r in "ABCDEFGH"]
    items = []
    for d in pairs:
        items += [(f"{d['variant']}_F", d["fwd"]), (f"{d['variant']}_R", d["rev"])]
    frames = []
    for k in range(0, len(items), 96):
        chunk = items[k:k + 96]
        frames.append(pd.DataFrame([{"Well Position": wells[i], "Name": n, "Sequence": s, "Scale": scale,
                                     "Purification": purification} for i, (n, s) in enumerate(chunk)]))
    return frames


def excel_bytes(frames):
    h = io.BytesIO()
    with pd.ExcelWriter(h, engine="openpyxl") as w:
        for i, df in enumerate(frames, 1):
            df.to_excel(w, sheet_name=f"Plate {i}", index=False)
    return h.getvalue()


def build_zip(wt, mutants):
    """wt: SeqEntry; mutants: [(variant_id, SeqEntry)]. Returns (zip bytes, list of plain-English notes)."""
    notes, buf = [], io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for label, e in [("wild_type", wt)] + [(vid, m) for vid, m in mutants]:
            safe = re.sub(r"[^A-Za-z0-9_.-]", "_", label)
            z.writestr(f"{safe}.gb", to_genbank(e))
            try:
                z.writestr(f"{safe}.xdna", to_xdna(e))
            except Exception as err:
                if not any("xdna" in n for n in notes):
                    notes.append(f"Serial Cloner (.xdna) files could not be written here ({err}). GenBank (.gb) files are included and open in Serial Cloner and SnapGene.")
        if notes:
            z.writestr("README.txt", "\n".join(notes))
    return buf.getvalue(), notes
