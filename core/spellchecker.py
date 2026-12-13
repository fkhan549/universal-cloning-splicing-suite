"""Tool A: construct & primer diagnostics. Every check returns dicts: {check, status, msg}."""
import re
from Bio.Seq import Seq

from .parser import ENZYMES, SeqError, _anneal, _clean_seq, case_blocks, find_all, revcomp

PASS, WARN, FAIL = "pass", "warning", "fail"


def _row(check, status, msg):
    return dict(check=check, status=status, msg=msg)


def tm_quikchange(p, mismatches=0):
    n = len(p)
    gc = 100 * (p.count("G") + p.count("C")) / n
    return 81.5 + 0.41 * gc - 675 / n - 100 * mismatches / n, gc


def _stem(p, k):
    """A k-mer whose reverse complement also occurs later in the primer (hairpin / self-dimer)."""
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


def audit_primers(primers, template, enzymes=()):
    """1. Primer binding & overhang audit."""
    rows, t = [], _clean_seq(template)
    for name, p in primers.items():
        a, b = _anneal(p, t), _anneal(p, revcomp(t))
        hit = max((x for x in (a, b) if x), default=None, key=lambda x: x[0])
        if not hit:
            rows.append(_row(f"{name}: binding", FAIL, "No 3' end of >=15 nt matches the template on either strand."))
            continue
        n, strand = hit[0], "forward" if hit is a else "reverse"
        tail, foot = p[:len(p) - n], p[len(p) - n:]
        tm, gc = tm_quikchange(foot)
        sites = [e for e, (s, _) in ENZYMES.items() if s in p[:len(tail) + 6]]
        msg = f"{strand} primer; {n} nt footprint (Tm≈{tm:.0f}°C, GC {gc:.0f}%), {len(tail)} nt 5' tail"
        msg += f"; sites in tail: {', '.join(sites)}" if sites else "; no restriction site in the tail"
        st = PASS
        if n < 18 or tm < 55:
            st, msg = WARN, msg + ". Short or low-Tm footprint."
        if enzymes and not any(e in sites for e in enzymes):
            st, msg = WARN, msg + f". None of the intended enzymes ({', '.join(enzymes)}) found in the tail."
        msg += "."
        if foot[-1] not in "GC":
            st, msg = (WARN if st == PASS else st), msg + " 3' end is not G/C."
        rows.append(_row(f"{name}: binding & overhang", st, msg))
        for site_e in sites:
            pos = p.find(ENZYMES[site_e][0])
            if pos < 3 and tail and site_e not in ("NdeI",):
                rows.append(_row(f"{name}: clamp", WARN, f"Only {pos} base(s) before the {site_e} site; add 3-6 clamp bases for digestion."))
    return rows


def check_cloning(c, meta):
    """2. Insert orientation, junction integrity, internal sites."""
    if not meta:
        return [_row("Cloning junctions", WARN, "No in-silico cloning was run (Path 1 file loaded), so junctions can't be audited.")]
    rows = [_row("Method", PASS, f"{meta['method']} with {', '.join(meta['enzymes'])}.")]
    tmpl = meta["template"]
    for e in meta["enzymes"]:
        n = len(find_all(tmpl, ENZYMES[e][0], False, False))
        if n:
            st = WARN if meta["method"] == "In-Fusion" else FAIL
            rows.append(_row(f"Internal {e} sites", st,
                             f"The insert contains {n} internal {e} site(s). "
                             + ("In-Fusion does not digest the insert, so cloning works, but avoid using {0} for diagnostic digests.".format(e)
                                if st == WARN else "A digest would cut the insert; choose another enzyme or use In-Fusion.")))
    exp = meta["expected_insert"]
    if c.seq.count(exp) == 1:
        rows.append(_row("Insert orientation & integrity", PASS, f"All {len(exp)} insert bases are present once, contiguous, in the 5'→3' sense direction."))
    elif revcomp(exp) in c.seq:
        rows.append(_row("Insert orientation & integrity", FAIL, "Insert is in the REVERSE orientation."))
    else:
        rows.append(_row("Insert orientation & integrity", FAIL, "Insert is not contiguous in the construct: bases deleted, duplicated or altered at a junction."))
    if "overlaps" in meta:
        rows.append(_row("Homology overlaps", PASS, f"{meta['overlaps'][0]} bp and {meta['overlaps'][1]} bp vector overlaps (>=15 bp needed)."))
    return rows


def check_frame(c, meta, frame="Auto"):
    """3. Translate across the junction; flag premature stops."""
    if not meta:
        return [_row("Reading frame", WARN, "No insert region known (load via Path 2).")]
    a, b = meta["insert_start"], meta["insert_end"]
    cds = next((f for f in c.features if f["type"] == "CDS" and f["strand"] == 1 and f["start"] <= a < f["end"]), None)
    if cds:
        start, how = cds["start"], "annotated CDS"
    elif frame in ("+0", "+1", "+2"):
        start, how = a + int(frame[1]), f"user frame {frame} from insert start"
    else:
        up = next((p for p, _ in find_all(c.seq, "CATATG", c.circular, False) if abs(p + 3 - a) < 30), None)
        if up is None:
            return [_row("Reading frame", WARN, "N/A (no frame specified; no CDS annotated and no NdeI ATG at the 5' junction).")]
        start, how = up + 3, "ATG of the NdeI site"
    prot = str(Seq(c.seq[start:start + 3 * ((len(c.seq) - start) // 3)]).translate())
    stop = prot.find("*")
    first = f"Protein from {how}: {prot[:25]}{'...' if len(prot) > 25 else ''}. "
    if stop < 0 or start + 3 * stop >= b:
        return [_row("Reading frame", PASS, first + "No stop codon before the end of the insert.")]
    introns = any(k == "intron" for _, _, k in case_blocks(c.raw))
    msg = first + f"Stop codon at codon {stop + 1} (construct position {start + 3 * stop + 1})."
    return [_row("Reading frame", WARN if introns else FAIL,
                 msg + (" The insert has intron (lowercase) sequence, so a stop is expected for a genomic fragment." if introns
                        else " This will truncate the protein - check the frame of your tails."))]


def _best_hit(p, seq):
    best = None
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        for i in range(len(s) - len(p) + 1):
            mm = sum(x != y for x, y in zip(p, s[i:i + len(p)]))
            if best is None or mm < best[0]:
                best = (mm, strand, i)
    return best


def check_mutagenesis(c, mut_primers, variants):
    """4. QuikChange primer sanity check."""
    rows, placed = [], {}
    for name, p in mut_primers.items():
        mm, strand, i = _best_hit(p, c.seq)
        if mm == 0 or mm > max(4, len(p) // 8):
            rows.append(_row(f"{name}: placement", FAIL if mm else WARN,
                             "Primer matches the construct perfectly - it carries no mutation." if mm == 0
                             else f"Best alignment still has {mm} mismatches; is this the right construct?"))
            continue
        ref = c.seq if strand == "+" else revcomp(c.seq)
        idx = [k for k in range(len(p)) if p[k] != ref[i + k]]
        left, right = idx[0], len(p) - idx[-1] - 1
        tm, gc = tm_quikchange(p, mm)
        L = len(c.seq)
        pos = [i + k if strand == "+" else L - 1 - (i + k) for k in idx]
        hitv = next((v.id for v in variants if v.pos in pos), None)
        st, notes = PASS, [f"{mm} mismatch(es) at primer pos {', '.join(str(k + 1) for k in idx)}",
                           f"flanks {left}/{right} nt", f"Tm≈{tm:.1f}°C", f"GC {gc:.0f}%"]
        if min(left, right) < 10:
            st = WARN; notes.append("<10 nt homology on one side")
        if tm < 78:
            st = WARN; notes.append("Tm below 78°C target")
        if gc < 40:
            st = WARN; notes.append("GC <40%")
        if p[-1] not in "GC":
            st = WARN; notes.append("no 3' G/C clamp")
        if _stem(p, 5):
            st = WARN; notes.append("possible hairpin")
        if revcomp(p[-4:]) in p:
            st = WARN; notes.append("3' self-dimer risk")
        notes.append(f"matches variant {hitv}" if hitv else ("does not match any listed variant" if variants else ""))
        rows.append(_row(f"{name}: sanity", st, "; ".join(n for n in notes if n) + "."))
        placed[name] = (strand, i, len(p), p)
    names = list(placed)
    for x in range(0, len(names) - 1, 2):
        a, b = placed[names[x]], placed[names[x + 1]]
        ok = a[0] != b[0] and revcomp(a[3]) == b[3]
        rows.append(_row(f"{names[x]} / {names[x + 1]} pairing", PASS if ok else WARN,
                         "Fully complementary pair (QuikChange-style)." if ok else
                         "Not an exact reverse-complement pair; fine for non-overlapping designs, wrong for QuikChange."))
    return rows
