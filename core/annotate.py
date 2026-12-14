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


CORE_MCS_ENZYMES = (
    "EcoRI", "BamHI", "HindIII", "XhoI", "SalI", "PstI", "KpnI", "SacI", "XbaI", "SpeI",
    "NheI", "NdeI", "BglII", "NcoI", "AgeI", "MluI", "ClaI", "SmaI", "EcoRV", "ApaI",
    "AvrII", "NotI", "PacI", "AscI", "PmeI",
)

STANDARD_CLONING_ENZYMES = (
    # Classic 6-cutters (53)
    "EcoRI", "BamHI", "HindIII", "XhoI", "SalI", "PstI", "KpnI", "SacI", "SacII", "XbaI",
    "SpeI", "NheI", "NdeI", "BglII", "NcoI", "AgeI", "MluI", "ClaI", "SmaI", "XmaI",
    "EcoRV", "ApaI", "AvrII", "BspEI", "BsrGI", "BstBI", "BstEII", "DraI", "EagI", "HpaI",
    "MfeI", "NaeI", "NarI", "NruI", "NsiI", "PmlI", "PvuI", "PvuII", "ScaI", "SnaBI",
    "SphI", "SspI", "StuI", "AatII", "Acc65I", "AflII", "BclI", "BglI", "BsiWI", "BstXI",
    "HincII", "PspOMI", "SfoI",
    # 8-cutters & Type IIS (13)
    "NotI", "PacI", "AscI", "FseI", "SbfI", "SfiI", "PmeI", "SwaI",
    "BsaI", "BsmBI", "BbsI", "SapI", "AarI",
)

COMMON_CLONING_ENZYMES = STANDARD_CLONING_ENZYMES

_FALLBACK_ENZYMES = {
    "EcoRI": ("GAATTC", 1, "5' overhang"), "BamHI": ("GGATCC", 1, "5' overhang"),
    "HindIII": ("AAGCTT", 1, "5' overhang"), "XhoI": ("CTCGAG", 1, "5' overhang"),
    "SalI": ("GTCGAC", 1, "5' overhang"), "XbaI": ("TCTAGA", 1, "5' overhang"),
    "NheI": ("GCTAGC", 1, "5' overhang"), "NotI": ("GCGGCCGC", 2, "5' overhang"),
    "AscI": ("GGCGCGCC", 2, "5' overhang"), "KpnI": ("GGTACC", 5, "3' overhang"),
    "PacI": ("TTAATTAA", 5, "3' overhang"), "NdeI": ("CATATG", 2, "5' overhang"),
    "BglII": ("AGATCT", 1, "5' overhang"), "MluI": ("ACGCGT", 1, "5' overhang"),
    "PstI": ("CTGCAG", 5, "3' overhang"), "SacI": ("GAGCTC", 5, "3' overhang"),
    "SmaI": ("CCCGGG", 3, "Blunt"), "SpeI": ("ACTAGT", 1, "5' overhang"),
    "ApaI": ("GGGCCC", 5, "3' overhang"), "AgeI": ("ACCGGT", 1, "5' overhang"),
    "AvrII": ("CCTAGG", 1, "5' overhang"), "BsiWI": ("CGTACG", 1, "5' overhang"),
    "ClaI": ("ATCGAT", 2, "5' overhang"), "EcoRV": ("GATATC", 3, "Blunt"),
    "FseI": ("GGCCGGCC", 6, "3' overhang"), "HpaI": ("GTTAAC", 3, "Blunt"),
    "NcoI": ("CCATGG", 1, "5' overhang"), "PmeI": ("GTTTAAAC", 4, "Blunt"),
    "SbfI": ("CCTGCAGG", 6, "3' overhang"), "StuI": ("AGGCCT", 3, "Blunt"),
    "AflII": ("CTTAAG", 1, "5' overhang"), "BspEI": ("TCCGGA", 1, "5' overhang"),
    "BsrGI": ("TGTACA", 1, "5' overhang"), "EagI": ("CGGCCG", 1, "5' overhang"),
    "NruI": ("TCGCGA", 3, "Blunt"), "PvuI": ("CGATCG", 4, "3' overhang"),
    "PvuII": ("CAGCTG", 3, "Blunt"), "SacII": ("CCGCGG", 4, "3' overhang"),
    "ScaI": ("AGTACT", 3, "Blunt"), "SphI": ("GCATGC", 5, "3' overhang"),
    "SwaI": ("ATTTAAAT", 4, "Blunt"), "XmaI": ("CCCGGG", 1, "5' overhang"),
    "AluI": ("AGCT", 2, "Blunt"), "DpnI": ("GATC", 2, "Blunt"),
    "HaeIII": ("GGCC", 2, "Blunt"), "HhaI": ("GCGC", 3, "3' overhang"),
    "HinfI": ("GANTC", 1, "5' overhang"), "MboI": ("GATC", 0, "5' overhang"),
    "MspI": ("CCGG", 1, "5' overhang"), "RsaI": ("GTAC", 2, "Blunt"),
    "Sau3AI": ("GATC", 0, "5' overhang"), "TaqI": ("TCGA", 1, "5' overhang"),
}


def _format_overhang(raw_ov: str) -> str:
    low = (raw_ov or "").lower()
    if "5'" in low:
        return "5' overhang"
    if "3'" in low:
        return "3' overhang"
    return "Blunt"


def scan_restriction_sites(seq: str, circular: bool = False, mode: str = "standard", insert_span=None) -> list[dict]:
    """Scan DNA for restriction enzyme sites using Bio.Restriction.CommOnly (with fallback)."""
    clean = (seq or "").upper()
    if not clean:
        return []
    core_set = set(CORE_MCS_ENZYMES)
    std_set = set(STANDARD_CLONING_ENZYMES)
    target_names = CORE_MCS_ENZYMES if mode == "core" else STANDARD_CLONING_ENZYMES
    results = []
    try:
        from Bio import Restriction
        pool = (
            list(Restriction.CommOnly)
            if mode == "all"
            else [getattr(Restriction, n) for n in target_names if hasattr(Restriction, n)]
        )
        batch = Restriction.RestrictionBatch(pool)
        hits = batch.search(Seq(clean), linear=not circular)
        for enz, cuts in hits.items():
            if not cuts:
                continue
            name = str(enz)
            site = str(enz.site)
            fst5 = int(getattr(enz, "fst5", 0) or 0)
            ov = _format_overhang(enz.overhang())
            is_unique = len(cuts) == 1
            is_core = name in core_set
            is_std = name in std_set
            for c1 in cuts:
                pos = (c1 - 1) % len(clean)
                start = max(0, pos - max(0, fst5))
                end = min(len(clean), start + len(site))
                in_ins = bool(insert_span and insert_span[0] <= pos <= insert_span[1])
                results.append({
                    "name": name, "site": site, "pos": pos, "start": start, "end": end,
                    "overhang": ov, "unique": is_unique, "core": is_core, "standard": is_std,
                    "common": is_std, "in_insert": in_ins,
                })
    except Exception:
        from .parser import find_all
        items = (
            _FALLBACK_ENZYMES
            if mode == "all"
            else {k: v for k, v in _FALLBACK_ENZYMES.items() if k in set(target_names)}
        )
        for name, (site, cut, ov) in items.items():
            hits = find_all(clean, site, circular, False)
            is_unique = len(hits) == 1
            is_core = name in core_set
            is_std = name in std_set
            for h, _ in hits:
                pos = (h + cut) % len(clean)
                in_ins = bool(insert_span and insert_span[0] <= pos <= insert_span[1])
                results.append({
                    "name": name, "site": site, "pos": pos, "start": h, "end": h + len(site),
                    "overhang": ov, "unique": is_unique, "core": is_core, "standard": is_std,
                    "common": is_std, "in_insert": in_ins,
                })
    return sorted(results, key=lambda r: (r["pos"], r["name"]))
