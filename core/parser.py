"""Shared sequence + variant engine (used by Tools A, B and C)."""
import io
import re
from dataclasses import dataclass, field

from Bio import SeqIO
from Bio.Seq import Seq

FORMAT_BY_EXT = {".xdna": "xdna", ".gb": "genbank", ".gbk": "genbank", ".dna": "snapgene",
                 ".fasta": "fasta", ".fa": "fasta", ".seqs": "fasta", ".ab1": "abi"}
BINARY_FORMATS = {"xdna", "snapgene", "abi"}

# name: (recognition site, cut offset on top strand after 5' end of site)
ENZYMES = {"BglII": ("AGATCT", 1), "NdeI": ("CATATG", 2), "MluI": ("ACGCGT", 1), "EcoRI": ("GAATTC", 1), "BamHI": ("GGATCC", 1),
           "HindIII": ("AAGCTT", 1), "XhoI": ("CTCGAG", 1), "SalI": ("GTCGAC", 1),
           "XbaI": ("TCTAGA", 1), "NheI": ("GCTAGC", 1), "NotI": ("GCGGCCGC", 2),
           "AscI": ("GGCGCGCC", 2), "KpnI": ("GGTACC", 5), "PacI": ("TTAATTAA", 5)}


class SeqError(ValueError):
    """Friendly error message meant to be shown to the user."""


@dataclass
class SeqEntry:
    id: str
    seq: str                      # UPPERCASE, used for all matching
    raw: str                      # original case (exon/intron hint)
    circular: bool = False
    features: list = field(default_factory=list)   # dicts: type,label,start,end,strand
    quality: list = None          # Phred scores for .ab1


@dataclass
class Variant:
    id: str
    pos: int                      # 0-based on the forward strand of the construct
    ref: str                      # forward-strand bases ('' = insertion)
    alt: str                      # forward-strand bases ('' = deletion)
    found_on: str = "+"


def revcomp(s):
    return str(Seq(s).reverse_complement())


def load_sequences(filename, data):
    ext = "." + filename.lower().rsplit(".", 1)[-1]
    fmt = FORMAT_BY_EXT.get(ext)
    if not fmt:
        raise SeqError(f"Unsupported file type '{ext}'. Supported: {', '.join(FORMAT_BY_EXT)}")
    handle = io.BytesIO(data) if fmt in BINARY_FORMATS else io.StringIO(data.decode("utf-8", "replace"))
    try:
        records = list(SeqIO.parse(handle, fmt))
    except Exception as e:  # Biopython raises many error types
        raise SeqError(f"Could not read {filename} as {fmt}: {e}")
    if not records:
        raise SeqError(f"No sequences found in {filename}.")
    out = []
    for r in records:
        feats = []
        for f in r.features:
            q = f.qualifiers
            label = next((q[k][0] for k in ("label", "gene", "product", "note") if k in q), f.type)
            feats.append(dict(type=f.type, label=str(label), start=int(f.location.start),
                              end=int(f.location.end), strand=f.location.strand or 1))
        raw = str(r.seq)
        topo = str(r.annotations.get("topology", "")).lower()
        out.append(SeqEntry(r.id, raw.upper(), raw, topo == "circular", feats,
                            list(r.letter_annotations.get("phred_quality", [])) or None))
    return out


def case_blocks(raw, min_len=10):
    """UPPERCASE runs = putative exon, lowercase = intron (hint only)."""
    return [(m.start(), m.end(), "exon" if m.group()[0].isupper() else "intron")
            for m in re.finditer(r"[A-Z]+|[a-z]+", raw) if len(m.group()) >= min_len]


def find_all(seq, motif, circular=False, both_strands=True):
    """Return [(0-based start on forward strand, '+'/'-')] for every motif hit."""
    seq, motif = seq.upper(), motif.upper()
    hay = seq + seq[:len(motif) - 1] if circular else seq
    hits = [(m.start(), "+") for m in re.finditer(f"(?={re.escape(motif)})", hay) if m.start() < len(seq)]
    rc = revcomp(motif)
    if both_strands and rc != motif:
        hits += [(m.start(), "-") for m in re.finditer(f"(?={re.escape(rc)})", hay) if m.start() < len(seq)]
    return sorted(hits)


# ---------------- In silico cloning ----------------
def assemble_construct(vector, insert_raw, enzyme, name="construct"):
    """Insert a fragment into a vector that has ONE site for `enzyme`.
    Returns (SeqEntry, report) where report is a list of (level, message)."""
    if enzyme not in ENZYMES:
        raise SeqError(f"Unknown enzyme {enzyme}.")
    site, cut = ENZYMES[enzyme]
    rep = []
    vsites = find_all(vector.seq, site, vector.circular, both_strands=False)
    if len(vsites) != 1:
        raise SeqError(f"Vector has {len(vsites)} {enzyme} sites ({site}); need exactly 1 to clone.")
    vcut = vsites[0][0] + cut
    ins = re.sub(r"\s+", "", insert_raw)
    isites = [p for p, _ in find_all(ins, site, False, both_strands=False)]
    if len(isites) == 0:
        frag = ins
        rep.append(("warning", f"Insert has no {enzyme} sites; placing it directly at the vector cut point. "
                               "(Real cloning needs primer tails - Tool A will check these.)"))
    elif len(isites) == 2:
        frag = ins[isites[0] + cut: isites[1] + cut]
        rep.append(("pass", f"Insert digested with {enzyme}; external bases trimmed."))
    else:
        raise SeqError(f"Insert has {len(isites)} {enzyme} sites; expected 0 (raw) or 2 (tailed ends). "
                       "Internal sites would cut the insert.")
    rep.append(("pass", f"Insert placed in 5'→3' orientation as supplied ({len(frag)} bp)."))
    raw = vector.raw[:vcut] + frag + vector.raw[vcut:]
    feats = []
    for f in vector.features:
        f = dict(f)
        if f["start"] >= vcut:
            f["start"] += len(frag); f["end"] += len(frag)
        elif f["end"] > vcut:
            f["end"] += len(frag)
        feats.append(f)
    feats.append(dict(type="misc_feature", label="insert", start=vcut, end=vcut + len(frag), strand=1))
    meta = dict(insert_start=vcut, insert_end=vcut + len(frag), orientation="Forward (as supplied)",
                sites=[(enzyme, vcut)], method="Single enzyme", enzymes=(enzyme,), template=_clean_seq(ins),
                primers={}, expected_insert=_clean_seq(frag))
    return SeqEntry(name, raw.upper(), raw, vector.circular, feats), rep, meta


# ---------------- PCR tails + directional two-enzyme cloning ----------------
def _clean_seq(x):
    return re.sub(r"[^A-Za-z]", "", x or "").upper()


def _anneal(primer, template, min_len=15):
    for n in range(len(primer), min_len - 1, -1):
        i = template.find(primer[-n:])
        if i >= 0:
            return n, i
    return None


def simulate_pcr(template, fwd, rev):
    """Fwd/rev primers (5'->3', tails allowed). Returns (amplicon, info)."""
    t, f, r = _clean_seq(template), _clean_seq(fwd), _clean_seq(rev)
    a, b = _anneal(f, t), _anneal(r, revcomp(t))
    if not a:
        raise SeqError("Forward primer: no 3' end of >=15 nt matches the insert/template.")
    if not b:
        raise SeqError("Reverse primer: no 3' end of >=15 nt matches the insert/template (check orientation).")
    (nf, pf), (nr, j) = a, b
    end = len(t) - j - nr
    if pf + nf > end:
        raise SeqError("Primers overlap or point away from each other on the template.")
    amp = f + t[pf + nf:end] + revcomp(r)
    traw = re.sub(r"[^A-Za-z]", "", template)
    amp_raw = f + traw[pf + nf:end] + revcomp(r)
    return amp, dict(fwd_tail=len(f) - nf, rev_tail=len(r) - nr, fwd_len=len(f), rev_len=len(r), amp_raw=amp_raw)


def assemble_directional(vector, insert_raw, e5, e3, fwd=None, rev=None, name="construct"):
    """Remove the vector stuffer between e5 and e3 and ligate the digested insert directionally."""
    if e5 == e3:
        raise SeqError("Choose two different enzymes for directional cloning.")
    (s5, c5), (s3, c3) = ENZYMES[e5], ENZYMES[e3]
    rep = []
    v5 = find_all(vector.seq, s5, vector.circular, False)
    v3 = find_all(vector.seq, s3, vector.circular, False)
    if len(v5) != 1 or len(v3) != 1:
        raise SeqError(f"Vector needs exactly one site per enzyme; found {e5}: {len(v5)}, {e3}: {len(v3)}.")
    p5, p3 = v5[0][0] + c5, v3[0][0] + c3
    if p5 >= p3:
        raise SeqError(f"In this vector {e3} cuts before {e5}. Swap the enzymes (or reorient the vector).")
    rep.append(("pass", f"Vector cut with {e5} + {e3}; {p3 - p5} bp stuffer removed."))
    ins = _clean_seq(insert_raw)
    info = None
    if _clean_seq(fwd) and _clean_seq(rev):
        amp, info = simulate_pcr(ins, fwd, rev)
        rep.append(("pass", f"PCR simulated: {len(amp)} bp product (5' tail {info['fwd_tail']} nt, 3' tail {info['rev_tail']} nt)."))
    else:
        amp = ins
        rep.append(("info", "No primers given - using the insert exactly as supplied."))
    a5, a3 = find_all(amp, s5, False, False), find_all(amp, s3, False, False)
    if len(a5) != 1 or len(a3) != 1:
        raise SeqError(f"Insert/amplicon has {len(a5)} {e5} site(s) and {len(a3)} {e3} site(s); need exactly 1 each "
                       "(none = missing primer tail, 2+ = internal site that would cut the insert).")
    i5, i3 = a5[0][0] + c5, a3[0][0] + c3
    if i5 >= i3:
        raise SeqError(f"Insert has {e3} before {e5}: it would clone backwards. Check primer orientation.")
    if a5[0][0] < 3 or len(amp) - (a3[0][0] + len(s3)) < 3:
        rep.append(("warning", "Fewer than 3 clamp bases outside a restriction site; enzymes cut poorly near DNA ends."))
    frag = amp[i5:i3]
    rep.append(("pass", f"Insert digested; {len(frag)} bp ligated 5'→3' (directional, no flip possible)."))
    frag_raw = info["amp_raw"][i5:i3] if info else re.sub(r"\s+", "", insert_raw)[i5:i3]
    raw = vector.raw[:p5] + frag_raw + vector.raw[p3:]
    shift, feats, dropped = len(frag) - (p3 - p5), [], []
    for f in vector.features:
        f = dict(f)
        if f["end"] <= p5:
            feats.append(f)
        elif f["start"] >= p3:
            f["start"] += shift; f["end"] += shift; feats.append(f)
        else:
            dropped.append(f["label"])
    if dropped:
        rep.append(("warning", "Features removed with the stuffer: " + ", ".join(dropped)))
    end = p5 + len(frag)
    feats.append(dict(type="misc_feature", label="insert", start=p5, end=end, strand=1))
    if info:
        feats.append(dict(type="primer_bind", label="Fwd primer", start=p5 - i5 if p5 - i5 > p5 else p5,
                          end=min(end, p5 + info["fwd_len"] - i5), strand=1))
        feats.append(dict(type="primer_bind", label="Rev primer", start=max(p5, end - (info["rev_len"] - (len(amp) - i3))),
                          end=end, strand=-1))
    meta = dict(insert_start=p5, insert_end=end, orientation="Forward (directional)",
                sites=[(e5, p5), (e3, end)], amplicon=len(amp), method="Directional", enzymes=(e5, e3),
                template=ins, primers={"Fwd": _clean_seq(fwd), "Rev": _clean_seq(rev)} if info else {},
                expected_insert=amp[max(info["fwd_tail"] if info else 0, i5):
                                    min(len(amp) - (info["rev_tail"] if info else 0), i3)])
    return SeqEntry(name, raw.upper(), raw, vector.circular, feats), rep, meta


# ---------------- In-Fusion / homology-overlap cloning ----------------
def _suggest(vector, amp, k=15):
    """Which single-cutter enzymes would give vector ends that match the amplicon's tails?"""
    out = {"5'": [], "3'": []}
    for n, (site, c) in ENZYMES.items():
        h = find_all(vector.seq, site, vector.circular, False)
        if len(h) != 1:
            continue
        cut = h[0][0] + c
        if any(amp[:j] == vector.seq[cut - j:cut] for j in range(k, 61)):
            out["5'"].append(n)
        if any(amp[-j:] == vector.seq[cut:cut + j] for j in range(k, 61)):
            out["3'"].append(n)
    return out


def assemble_infusion(vector, insert_raw, e5, e3, fwd, rev, name="construct", min_overlap=15):
    """Vector cut with e5 + e3; tailed PCR product joined by homology (the insert is NOT digested)."""
    if not (_clean_seq(fwd) and _clean_seq(rev)):
        raise SeqError("In-Fusion mode needs both tailed primers (5' tails = vector overlaps).")
    if e5 == e3:
        raise SeqError("Choose two different enzymes for the vector digest.")
    (s5, c5), (s3, c3) = ENZYMES[e5], ENZYMES[e3]
    v5, v3 = find_all(vector.seq, s5, vector.circular, False), find_all(vector.seq, s3, vector.circular, False)
    if len(v5) != 1 or len(v3) != 1:
        raise SeqError(f"Vector needs exactly one site per enzyme; found {e5}: {len(v5)}, {e3}: {len(v3)}.")
    p5, p3 = v5[0][0] + c5, v3[0][0] + c3
    if p5 >= p3:
        raise SeqError(f"In this vector {e3} cuts before {e5}. Swap the enzymes.")
    rep = [("pass", f"Vector cut with {e5} + {e3}; {p3 - p5} bp stuffer removed.")]
    amp, info = simulate_pcr(insert_raw, fwd, rev)
    rep.append(("pass", f"PCR simulated: {len(amp)} bp product (5' tail {info['fwd_tail']} nt, 3' tail {info['rev_tail']} nt)."))
    left, right = vector.seq[:p5], vector.seq[p3:]
    lim = min(len(amp), 80)
    k1 = next((k for k in range(min(lim, len(left)), min_overlap - 1, -1) if amp[:k] == left[-k:]), 0)
    k2 = next((k for k in range(min(lim, len(right)), min_overlap - 1, -1) if amp[-k:] == right[:k]), 0)
    if not (k1 and k2):
        sug, msgs = _suggest(vector, amp, min_overlap), []
        ok5, ok3 = ", ".join(sug["5'"]), ", ".join(sug["3'"])
        if not k1:
            msgs.append(f"The 5' tail has no >={min_overlap} nt match to the {e5}-cut vector end."
                        + (f" It WOULD match an end cut by: {ok5}." if ok5 else ""))
        if not k2:
            msgs.append(f"The 3' tail has no >={min_overlap} nt match to the {e3}-cut vector end."
                        + (f" It WOULD match an end cut by: {ok3}." if ok3 else ""))
        raise SeqError(" ".join(msgs))
    rep.append(("pass", f"Homology verified: {k1} bp at the {e5} end and {k2} bp at the {e3} end."))
    mid = amp[k1:len(amp) - k2]
    raw = vector.raw[:p5] + info["amp_raw"][k1:len(amp) - k2] + vector.raw[p3:]
    q = p5 + len(mid)
    shift, feats, dropped = len(mid) - (p3 - p5), [], []
    for f in vector.features:
        f = dict(f)
        if f["end"] <= p5:
            feats.append(f)
        elif f["start"] >= p3:
            f["start"] += shift; f["end"] += shift; feats.append(f)
        else:
            dropped.append(f["label"])
    if dropped:
        rep.append(("warning", "Features removed with the stuffer: " + ", ".join(dropped)))
    t0, t1 = info["fwd_tail"], len(amp) - info["rev_tail"]
    istart, iend = p5 - k1 + t0, p5 + len(mid) + k2 - info["rev_tail"]
    feats += [dict(type="misc_feature", label="insert", start=istart, end=iend, strand=1),
              dict(type="primer_bind", label="Fwd primer", start=p5 - k1, end=p5 - k1 + info["fwd_len"], strand=1),
              dict(type="primer_bind", label="Rev primer", start=q + k2 - info["rev_len"], end=q + k2, strand=-1)]
    internal = {}
    tmpl = amp[t0:t1]
    for n, (site, c) in ENZYMES.items():
        hits = [p for p, _ in find_all(tmpl, site, False, False)]
        if hits:
            internal[n] = hits
    for e in (e5, e3):
        if e in internal:
            rep.append(("warning", f"Insert has {len(internal[e])} internal {e} site(s) (template pos {internal[e][0] + 1}). "
                                   "Harmless here because In-Fusion does not digest the insert, but it would cut the insert "
                                   "in a restriction-cloning strategy or a diagnostic digest."))
    product = (left + mid + right)
    for e, b in ((e5, p5), (e3, q)):
        site = ENZYMES[e][0]
        if any(b - len(site) < h <= b for h, _ in find_all(product, site, True, False)):
            rep.append(("info", f"{e} site is regenerated at the junction."))
        else:
            rep.append(("info", f"{e} site is NOT regenerated at the junction."))
    meta = dict(insert_start=istart, insert_end=iend, orientation="Forward (primer-defined)",
                sites=[(e5, p5), (e3, q)], amplicon=len(amp), method="In-Fusion", enzymes=(e5, e3), template=_clean_seq(insert_raw),
                primers={"Fwd": _clean_seq(fwd), "Rev": _clean_seq(rev)}, overlaps=(k1, k2),
                internal_sites=internal, expected_insert=tmpl)
    return SeqEntry(name, raw.upper(), raw, vector.circular, feats), rep, meta


# ---------------- Variant parsing ----------------
CONTEXT_RE = re.compile(r"([ACGTacgt]*)\(([ACGTacgt-]+)[/>-]([ACGTacgt-]+)\)([ACGTacgt]*)")
LOCAL_RE = re.compile(r"^\s*(\d+)\s*([ACGTacgt-]+)\s*>\s*([ACGTacgt-]+)\s*$")
INLINE_RE = re.compile(r"\(([^:()]+):([ACGTacgt-]+)[>/]([ACGTacgt-]+)\)")


def _clean(b):
    return "" if b == "-" else b.upper()


def locate_context_variant(vid, text, entry):
    t = text.strip().replace("[", "(").replace("]", ")")
    m = CONTEXT_RE.search(t)
    if not m:
        raise SeqError(f"{vid}: could not read '{text}'. Use e.g. AAGTC(G-T)CCATG or AAGTC(G>T)CCATG.")
    left, ref, alt, right = m.group(1).upper(), _clean(m.group(2)), _clean(m.group(3)), m.group(4).upper()
    if len(left) + len(right) < 12:
        raise SeqError(f"{vid}: need at least 12 bp of flanking sequence (you gave {len(left) + len(right)}).")
    wt = left + ref + right
    hits = find_all(entry.seq, wt, entry.circular)
    if not hits:
        raise SeqError(f"{vid}: flanking sequence not found on either strand of the construct.")
    if len(hits) > 1:
        raise SeqError(f"{vid}: flanking sequence matches {len(hits)} places - provide a longer context.")
    start, strand = hits[0]
    if strand == "+":
        return Variant(vid, start + len(left), ref, alt, "+")
    return Variant(vid, start + len(right), revcomp(ref) if ref else "", revcomp(alt) if alt else "", "-")


def parse_local_variant(vid, coord, entry):
    m = LOCAL_RE.match(coord)
    ref, alt = _clean(m.group(2)), _clean(m.group(3))
    pos = int(m.group(1)) - 1
    if not 0 <= pos < len(entry.seq):
        raise SeqError(f"{vid}: position {m.group(1)} is outside the {len(entry.seq)} bp sequence.")
    if entry.seq[pos:pos + len(ref)] != ref:
        raise SeqError(f"{vid}: base at {m.group(1)} is '{entry.seq[pos:pos + len(ref)]}', not '{ref}'.")
    return Variant(vid, pos, ref, alt)


def parse_inline_fasta(raw):
    """'...ccc(CM1:G>T)aaa...' -> (wild-type sequence, [Variant, ...])."""
    wt, variants, last = [], [], 0
    for m in INLINE_RE.finditer(raw):
        wt.append(raw[last:m.start()])
        pos = sum(len(x) for x in wt)
        ref, alt = _clean(m.group(2)), _clean(m.group(3))
        variants.append(Variant(m.group(1).strip(), pos, ref, alt))
        wt.append(ref)
        last = m.end()
    wt.append(raw[last:])
    return "".join(wt), variants


def parse_variant_text(text, entry):
    """One variant per line: 'id,context' or 'id,415G>T'. Returns (variants, errors)."""
    variants, errors = [], []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.lower().startswith(("variant_id", "#")):
            continue
        if "," not in line:
            errors.append(f"Line '{line[:40]}': expected 'variant_id,sequence_context'.")
            continue
        vid, rest = (s.strip() for s in line.split(",", 1))
        try:
            variants.append(parse_local_variant(vid, rest, entry) if LOCAL_RE.match(rest)
                            else locate_context_variant(vid, rest, entry))
        except SeqError as e:
            errors.append(str(e))
    return variants, errors
