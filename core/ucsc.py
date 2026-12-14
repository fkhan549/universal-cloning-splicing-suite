"""UCSC Genome Browser REST API client and In-Fusion primer tail builder."""
import json
import ssl
import urllib.error
import urllib.parse
import urllib.request

import streamlit as st

from .parser import ENZYMES, _clean_seq, revcomp
from .spellchecker import tm_quikchange

_BASE = "https://api.genome.ucsc.edu"
_REPEAT_CLASSES = {"LINE", "SINE", "LTR", "Simple_repeat"}
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _ssl_context() -> ssl.SSLContext:
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


def _get_json(endpoint: str, params: dict) -> dict:
    url = f"{_BASE}/{endpoint}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": "CURE-RNA-Lab/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15, context=_ssl_context()) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        raise ValueError(f"UCSC API returned HTTP {err.code} for {endpoint}.") from err
    except (ssl.SSLError, urllib.error.URLError) as err:
        if isinstance(err, ssl.SSLError) or isinstance(getattr(err, "reason", None), ssl.SSLError):
            try:
                unverified = ssl._create_unverified_context()
                with urllib.request.urlopen(req, timeout=15, context=unverified) as resp:
                    return json.loads(resp.read().decode("utf-8"))
            except urllib.error.HTTPError as http_err:
                raise ValueError(f"UCSC API returned HTTP {http_err.code} for {endpoint}.") from http_err
            except urllib.error.URLError as url_err:
                raise ValueError(f"Could not reach UCSC Genome Browser API: {url_err.reason}") from url_err
        raise ValueError(f"Could not reach UCSC Genome Browser API: {getattr(err, 'reason', err)}") from err


def _revcomp_case(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _parse_int_list(val) -> list[int]:
    if isinstance(val, list):
        return [int(x) for x in val]
    return [int(x) for x in str(val).split(",") if x.strip()]


@st.cache_data(ttl=3600, show_spinner=False)
def search_gene_locus(genome: str, gene: str) -> dict:
    """Find genomic coordinates for a gene symbol on hg19 or hg38."""
    data = _get_json("search", {"search": gene.strip(), "genome": genome})
    target = gene.strip().upper()
    for group in data.get("positionMatches", []):
        for match in group.get("matches", []):
            pos = match.get("position", "")
            name = (match.get("posName") or "").split()[0].upper()
            if ":" in pos and "-" in pos and (name == target or target in name):
                chrom, span = pos.split(":", 1)
                start_s, end_s = span.split("-", 1)
                return {
                    "chrom": chrom,
                    "start": max(0, int(start_s.replace(",", "")) - 1),
                    "end": int(end_s.replace(",", "")),
                }
    raise ValueError(f"Gene '{gene}' was not found in {genome} on UCSC.")


@st.cache_data(ttl=3600, show_spinner=False)
def fetch_transcript_exons(genome: str, gene: str) -> dict:
    """Fetch canonical transcript exon coordinates and strand via ncbiRefSeq (fallback: knownGene)."""
    locus = search_gene_locus(genome, gene)
    target = gene.strip().upper()
    for track in ("ncbiRefSeq", "knownGene"):
        data = _get_json(
            "getData/track",
            {
                "genome": genome,
                "track": track,
                "chrom": locus["chrom"],
                "start": locus["start"],
                "end": locus["end"],
            },
        )
        items = data.get(track) or []
        if not items:
            continue
        exact = [it for it in items if str(it.get("name2", "")).upper() == target]
        pool = exact or items
        best = max(pool, key=lambda it: int(it.get("exonCount", 0)))
        starts = _parse_int_list(best.get("exonStarts", []))
        ends = _parse_int_list(best.get("exonEnds", []))
        strand = best.get("strand", "+")
        exons = list(zip(starts, ends))
        if strand == "-":
            exons = list(reversed(exons))
        if exons:
            return {
                "genome": genome,
                "gene": target,
                "track": track,
                "transcript": best.get("name", target),
                "chrom": best.get("chrom", locus["chrom"]),
                "strand": strand,
                "exons": exons,
            }
    raise ValueError(f"No exon annotations found for '{gene}' in {genome}.")


@st.cache_data(ttl=3600, show_spinner=False)
def fetch_sequence(genome: str, chrom: str, start: int, end: int) -> str:
    """Fetch DNA sequence from UCSC /getData/sequence."""
    data = _get_json("getData/sequence", {"genome": genome, "chrom": chrom, "start": start, "end": end})
    dna = data.get("dna", "")
    if not dna:
        raise ValueError(f"UCSC returned no DNA for {chrom}:{start}-{end} ({genome}).")
    return dna


@st.cache_data(ttl=3600, show_spinner=False)
def fetch_repeats(genome: str, chrom: str, start: int, end: int) -> list[dict]:
    """Fetch RepeatMasker annotations filtered to LINE, SINE, LTR, and Simple_repeat."""
    data = _get_json(
        "getData/track",
        {"genome": genome, "track": "rmsk", "chrom": chrom, "start": start, "end": end},
    )
    out = []
    for item in data.get("rmsk", []):
        rclass = item.get("repClass", "")
        if rclass in _REPEAT_CLASSES:
            out.append({
                "name": item.get("repName", rclass),
                "class": rclass,
                "start": int(item.get("genoStart", start)),
                "end": int(item.get("genoEnd", end)),
                "strand": item.get("strand", "+"),
            })
    return out


@st.cache_data(ttl=3600, show_spinner=False)
def fetch_exon_region(genome: str, gene: str, exon_num: int, flank_bp: int = 200) -> dict:
    """Fetch an exon + flanking introns with UPPERCASE exon and lowercase introns."""
    tx = fetch_transcript_exons(genome, gene)
    exons = tx["exons"]
    if not 1 <= exon_num <= len(exons):
        raise ValueError(f"{tx['gene']} has {len(exons)} exons; exon {exon_num} is out of range.")
    ex_start, ex_end = exons[exon_num - 1]
    reg_start = max(0, ex_start - flank_bp)
    reg_end = ex_end + flank_bp
    dna = fetch_sequence(genome, tx["chrom"], reg_start, reg_end).lower()

    rel_ex_start = ex_start - reg_start
    rel_ex_end = ex_end - reg_start
    raw_plus = dna[:rel_ex_start] + dna[rel_ex_start:rel_ex_end].upper() + dna[rel_ex_end:]
    raw_seq = _revcomp_case(raw_plus) if tx["strand"] == "-" else raw_plus

    repeats = []
    for r in fetch_repeats(genome, tx["chrom"], reg_start, reg_end):
        rs = max(0, r["start"] - reg_start)
        re_ = min(reg_end - reg_start, r["end"] - reg_start)
        if tx["strand"] == "-":
            total = reg_end - reg_start
            rs, re_ = total - re_, total - rs
        if re_ > rs:
            repeats.append({
                "name": r["name"],
                "class": r["class"],
                "start": rs,
                "end": re_,
            })

    return {
        "genome": genome,
        "gene": tx["gene"],
        "transcript": tx["transcript"],
        "track": tx["track"],
        "chrom": tx["chrom"],
        "start": reg_start,
        "end": reg_end,
        "strand": tx["strand"],
        "exon_num": exon_num,
        "exon_count": len(exons),
        "flank_bp": flank_bp,
        "exon_bp": ex_end - ex_start,
        "total_bp": len(raw_seq),
        "raw_seq": raw_seq,
        "seq": raw_seq.upper(),
        "repeats": repeats,
    }


def _pick_footprint(tmpl: str, target_tm: float = 60.0) -> str:
    """Pick an 18-26 bp 5' template footprint near target_tm, preferring a 3' G/C clamp."""
    best = None
    for length in range(18, min(27, len(tmpl) + 1)):
        foot = tmpl[:length]
        tm, _ = tm_quikchange(foot)
        clamp = 0 if foot[-1] in "GC" else 1
        score = (clamp, abs(tm - target_tm), length)
        if best is None or score < best[0]:
            best = (score, foot)
    return best[1] if best else tmpl[:20]


def design_infusion_primers(
    seq: str,
    vector=None,
    e5: str = "NdeI",
    e3: str = "BglII",
    target_tm: float = 60.0,
    fwd_range: tuple[int, int] | None = None,
    rev_range: tuple[int, int] | None = None,
) -> tuple[dict, dict]:
    """Build 3-part Forward and Reverse In-Fusion primers (Vector Tail + RE Site + Template Footprint)."""
    clean = _clean_seq(seq)
    site5, _ = ENZYMES[e5]
    site3, _ = ENZYMES[e3]

    if vector is not None:
        vseq = vector.seq
        p5 = vseq.find(site5)
        p3 = vseq.find(site3)
        tail5 = vseq[max(0, p5 - 15):p5] if p5 >= 0 else "CCAATAGAAACTGGG"
        tail3_end = p3 + len(site3)
        tail3 = revcomp(vseq[tail3_end:tail3_end + 15]) if p3 >= 0 else "TGTCTCCACATGCCC"
    else:
        tail5 = "CCAATAGAAACTGGG"
        tail3 = "TGTCTCCACATGCCC"

    if fwd_range:
        a, b = max(1, int(fwd_range[0])), min(len(clean), int(fwd_range[1]))
        fwd_foot = clean[a - 1:b]
    else:
        fwd_foot = _pick_footprint(clean, target_tm)
        fwd_range = (1, len(fwd_foot))

    if rev_range:
        a, b = max(1, int(rev_range[0])), min(len(clean), int(rev_range[1]))
        rev_foot = revcomp(clean[a - 1:b])
    else:
        rev_foot = _pick_footprint(revcomp(clean), target_tm)
        rev_range = (max(1, len(clean) - len(rev_foot) + 1), len(clean))

    def _build(label: str, tail: str, site: str, foot: str, rng: tuple[int, int]) -> dict:
        full = tail + site + foot
        foot_tm, _ = tm_quikchange(foot)
        full_tm, gc = tm_quikchange(full)
        gc_clamp = foot[-1] in "GC"
        ok = foot_tm >= 55.0 and gc_clamp and 35.0 <= gc <= 65.0
        return {
            "label": label,
            "tail": tail,
            "site": site,
            "footprint": foot,
            "range": rng,
            "seq": full,
            "length": len(full),
            "foot_tm": foot_tm,
            "full_tm": full_tm,
            "gc": gc,
            "gc_clamp": gc_clamp,
            "status": "PASS" if ok else "WARN",
        }

    return (
        _build("Forward Primer", tail5, site5, fwd_foot, fwd_range),
        _build("Reverse Primer", tail3, site3, rev_foot, rev_range),
    )
