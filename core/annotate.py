"""Variant-effect calls (silent / missense / nonsense / frameshift) from the reading frame."""
from Bio.Seq import Seq

from .parser import revcomp


def classify(c, v, frame=None, insert_start=None):
    """frame: None (unknown) or int 0-2 = reading-frame offset from the insert start.
    Uses an annotated CDS covering the variant when one exists."""
    if len(v.ref) != len(v.alt):
        d = abs(len(v.alt) - len(v.ref))
        return "in-frame indel" if d % 3 == 0 else "frameshift"  # needs a frame, see below
    cds = next((f for f in c.features if f["type"] == "CDS" and f["start"] <= v.pos < f["end"]), None)
    if cds:
        a, b, strand = cds["start"], cds["end"], cds["strand"]
    elif frame is not None and insert_start is not None:
        a, b, strand = insert_start + frame, len(c.seq), 1
        if not a <= v.pos < b:
            return "outside reading frame"
    else:
        return "N/A (no frame specified)"
    if len(v.ref) != 1:
        return "complex substitution (not classified)"
    region = c.seq[a:b]
    if strand == -1:
        region, i, alt = revcomp(region), b - 1 - v.pos, revcomp(v.alt)
    else:
        i, alt = v.pos - a, v.alt
    k = 3 * (i // 3)
    codon = region[k:k + 3]
    if len(codon) < 3:
        return "incomplete codon"
    mut = codon[:i - k] + alt + codon[i - k + 1:]
    r, m = str(Seq(codon).translate()), str(Seq(mut).translate())
    n = k // 3 + 1
    if r == m:
        return f"silent ({codon}→{mut}, codon {n})"
    if m == "*":
        return f"nonsense ({r}{n}*)"
    if r == "*":
        return f"stop-loss (*{n}{m})"
    return f"missense (p.{r}{n}{m})"
