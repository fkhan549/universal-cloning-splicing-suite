"""Tool A: construct and primer checks. Every check returns dicts: {check, status, msg} in plain English."""
from Bio.Seq import Seq

from .parser import ENZYMES, _anneal, _clean_seq, case_blocks, find_all, revcomp

PASS, WARN, FAIL = "pass", "warning", "fail"


def _row(check, status, msg):
    return dict(check=check, status=status, msg=msg)


def tm_quikchange(p, mismatches=0):
    """Melting temperature (C) and GC% using the QuikChange formula with a mismatch penalty."""
    n = len(p)
    gc = 100 * (p.count("G") + p.count("C")) / n
    return 81.5 + 0.41 * gc - 675 / n - 100 * mismatches / n, gc


def _stem(p, k):
    return any(revcomp(p[i:i + k]) in p[i + k:] for i in range(len(p) - k))


def parse_primers(text):
    out = {}
    for n, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, seq = (line.split(",", 1) if "," in line else (f"primer{n}", line))
        out[name.strip()] = _clean_seq(seq)
    return out


def audit_primers(primers, template, enzymes=(), method=None):
    """Check 1: where each primer binds, what its tail carries."""
    if isinstance(enzymes, dict):
        method = method or enzymes.get("method")
        enzymes = enzymes.get("enzymes", ())
    enzymes = tuple(enzymes or ())
    rows, t = [], _clean_seq(template)
    for name, p in primers.items():
        a, b = _anneal(p, t), _anneal(p, revcomp(t))
        hit = max((x for x in (a, b) if x), default=None, key=lambda x: x[0])
        if not hit:
            rows.append(_row(f"{name}: binding", FAIL,
                             "This primer does not bind your template. Its last 15 or more bases (the 3' end) must match the template on one strand. Check the sequence and that it is written 5' to 3'."))
            continue
        n, strand = hit[0], "forward" if hit is a else "reverse"
        tail, foot = p[:len(p) - n], p[len(p) - n:]
        tm, gc = tm_quikchange(foot)
        sites = [e for e, (s, _) in ENZYMES.items() if s in p[:len(tail) + 6]]
        msg = (f"This is a {strand} primer. The part that binds your template is {n} bases long "
               f"(melting temperature about {tm:.0f} C, GC {gc:.0f}%), and it has a {len(tail)}-base tail on its 5' end.")
        msg += f" The tail contains a site for: {', '.join(sites)}." if sites else " The tail contains no restriction enzyme site."
        st = PASS
        if n < 18 or tm < 55:
            st, msg = WARN, msg + " The binding part is short or melts at a low temperature, so it may bind poorly. Aim for 18 or more bases and 55 C or higher."
        if enzymes and not any(e in sites for e in enzymes):
            st, msg = WARN, msg + f" None of the enzymes you plan to use ({', '.join(enzymes)}) appear in this tail."
        if foot[-1] not in "GC":
            st, msg = (WARN if st == PASS else st), msg + " The last base is not G or C. A G or C at the 3' end helps the polymerase start copying."
        rows.append(_row(f"{name}: binding and tail", st, msg))
        if method in ("Directional", "Single enzyme"):
            for e in sites:
                pos = p.find(ENZYMES[e][0])
                if pos < 3 and tail:
                    rows.append(_row(f"{name}: extra bases", WARN,
                                     f"Only {pos} base(s) sit before the {e} site at the 5' end. Add 3 to 6 extra bases so the enzyme can cut properly."))
    return rows


def check_cloning(c, meta):
    """Check 2: insert direction, junctions, enzyme sites inside the insert."""
    if not meta:
        return [_row("Cloning junctions", WARN, "You loaded a finished plasmid, so there is no cloning step to check. Build the construct from a vector and insert in the Workspace to audit the junctions.")]
    rows = [_row("Cloning method", PASS, f"{meta['method']} using {', '.join(meta['enzymes'])}.")]
    for e in meta["enzymes"]:
        n = len(find_all(meta["template"], ENZYMES[e][0], False, False))
        if n and meta["method"] == "In-Fusion":
            rows.append(_row(f"{e} sites inside the insert", WARN,
                             f"Your insert contains {n} {e} site(s) inside it. This is fine for In-Fusion because the insert is never cut with an enzyme. It would be a problem for restriction cloning, and {e} cannot be used for a clean diagnostic digest of this construct."))
        elif n:
            rows.append(_row(f"{e} sites inside the insert", FAIL,
                             f"Your insert contains {n} {e} site(s) inside it, so the enzyme would cut your insert into pieces. Choose a different enzyme or use In-Fusion cloning."))
    exp = meta["expected_insert"]
    if c.seq.count(exp) == 1:
        rows.append(_row("Insert direction and completeness", PASS, f"All {len(exp)} bases of your insert are present once, unbroken, and read in the correct direction."))
    elif revcomp(exp) in c.seq:
        rows.append(_row("Insert direction and completeness", FAIL, "Your insert went in backwards. Swap which primer carries which tail, or flip the insert."))
    else:
        rows.append(_row("Insert direction and completeness", FAIL, "The insert in the construct does not match the expected insert. Bases may have been lost, repeated or changed where the pieces join."))
    if "overlaps" in meta:
        rows.append(_row("Vector overlaps", PASS, f"The overlaps with the vector are {meta['overlaps'][0]} and {meta['overlaps'][1]} bases long. In-Fusion needs at least 15 on each side."))
    return rows


def check_frame(c, meta, frame="Auto"):
    """Check 3: read the insert like a protein recipe and look for early stop codons."""
    if not meta:
        return [_row("Reading frame", WARN, "The position of the insert is not known, so the reading frame cannot be checked. Build the construct from a vector and insert in the Workspace.")]
    a, b = meta["insert_start"], meta["insert_end"]
    cds = next((f for f in c.features if f["type"] == "CDS" and f["strand"] == 1 and f["start"] <= a < f["end"]), None)
    ndei = False
    if cds:
        start, how = cds["start"], "the start of the annotated coding sequence"
    elif frame in ("+0", "+1", "+2"):
        start, how = a + int(frame[1]), f"the reading frame you chose ({frame} from the start of the insert)"
    else:
        up = next((p for p, _ in find_all(c.seq, "CATATG", c.circular, False) if abs(p + 3 - a) < 30), None)
        if up is None:
            return [_row("Reading frame", WARN, "No reading frame could be worked out: no coding sequence is annotated and there is no ATG inside an NdeI site next to the insert. Choose +0, +1 or +2 in the Reading frame box.")]
        start, how, ndei = up + 3, "the ATG inside the NdeI cut site", True
    prot = str(Seq(c.seq[start:start + 3 * ((len(c.seq) - start) // 3)]).translate())
    stop = prot.find("*")
    if stop < 0 or start + 3 * stop >= b:
        return [_row("Reading frame", PASS, f"Reading from {how}, the protein begins {prot[:25]} and no stop codon appears before the end of your insert.")]
    introns = any(k == "intron" for _, _, k in case_blocks(c.raw))
    where = "the ATG inside your NdeI cut site (CATATG)" if ndei else how
    msg = (f'Tool A tried to read your inserted DNA as a continuous protein recipe starting at {where}, '
           f'and hit a genetic "period" (a stop codon) at amino acid {stop + 1}. ')
    if introns:
        msg += (f"Why this happens (and why it is fine): your {meta.get('insert_name', 'insert file')} contains non-coding intron "
                "sequence (shown in lowercase) upstream of the exon, not spliced mRNA/cDNA. Introns naturally contain stop codons "
                "because the cell cuts them out before translating the protein.")
        return [_row("Reading frame", WARN, msg)]
    msg += "Your insert has no lowercase intron sequence, so this stop would cut your protein short. Check that the primer tails keep the insert in frame with the start codon."
    return [_row("Reading frame", FAIL, msg)]


def _best_hit(p, seq):
    best = None
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        for i in range(len(s) - len(p) + 1):
            mm = sum(x != y for x, y in zip(p, s[i:i + len(p)]))
            if best is None or mm < best[0]:
                best = (mm, strand, i)
    return best


def check_mutagenesis(c, mut_primers, variants):
    """Check 4: do the mutagenesis primers make the change you want, and will they work?"""
    rows, placed = [], {}
    for name, p in mut_primers.items():
        mm, strand, i = _best_hit(p, c.seq)
        if mm == 0:
            rows.append(_row(f"{name}: change", FAIL, "This primer matches the construct exactly, so it would not change anything. A mutagenesis primer needs at least one different base at the spot you want to change."))
            continue
        if mm > max(4, len(p) // 8):
            rows.append(_row(f"{name}: placement", WARN, f"Even the best match differs from the construct at {mm} positions. Check that this primer belongs to this construct."))
            continue
        ref = c.seq if strand == "+" else revcomp(c.seq)
        idx = [k for k in range(len(p)) if p[k] != ref[i + k]]
        left, right = idx[0], len(p) - idx[-1] - 1
        tm, gc = tm_quikchange(p, mm)
        pos = [i + k if strand == "+" else len(c.seq) - 1 - (i + k) for k in idx]
        hitv = next((v.id for v in variants if v.pos in pos), None)
        st = PASS
        notes = [f"{mm} base(s) differ from the construct (primer position {', '.join(str(k + 1) for k in idx)})",
                 f"{left} matching bases before the change and {right} after it",
                 f"melting temperature about {tm:.1f} C, GC {gc:.0f}%"]
        warn = []
        if min(left, right) < 10:
            warn.append("there are fewer than 10 matching bases on one side of the change, so the primer may not bind well")
        if tm < 78:
            warn.append("the melting temperature is below the 78 C target")
        if gc < 40:
            warn.append("the GC content is below 40%")
        if p[-1] not in "GC":
            warn.append("the 3' end is not G or C")
        if _stem(p, 5):
            warn.append("the primer could fold back on itself (hairpin)")
        if revcomp(p[-4:]) in p:
            warn.append("the 3' end could stick to another copy of the same primer (primer dimer)")
        if variants:
            notes.append(f"the change matches variant {hitv}" if hitv else "this change is not one of your listed variants")
            if not hitv:
                warn.append("it does not match any variant in your list")
        if warn:
            st = WARN
        msg = "; ".join(notes) + "." + (" Watch out: " + "; ".join(warn) + "." if warn else "")
        rows.append(_row(f"{name}: quality", st, msg[0].upper() + msg[1:]))
        placed[name] = (strand, p)
    names = list(placed)
    for x in range(0, len(names) - 1, 2):
        a, b = placed[names[x]], placed[names[x + 1]]
        ok = a[0] != b[0] and revcomp(a[1]) == b[1]
        rows.append(_row(f"{names[x]} and {names[x + 1]}: pairing", PASS if ok else WARN,
                         "The forward and reverse primers are exact reverse complements of each other, as QuikChange needs." if ok else
                         "These two primers are not exact reverse complements. That is fine for some designs but not for QuikChange."))
    return rows
