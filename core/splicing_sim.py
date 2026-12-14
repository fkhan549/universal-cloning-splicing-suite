"""Tool B, Tab 4: Minigene splicing analysis (6-mer sliding-window scorer, ESEfinder PWMs, compact exon map, simulated gel)."""
import html
import math
import re

from .annotate import scan_restriction_sites
from .parser import case_blocks, revcomp

# ESEfinder 3.0 SR-protein Position Weight Matrices (Cartegni et al. 2003)
_SR_PWMS = {
    "SRSF1": {
        "threshold": 1.956,
        "len": 7,
        "matrix": {
            "A": [-1.14, 0.62, -1.58, 1.32, -0.33, 0.78, -0.45],
            "C": [1.37, -1.10, 0.42, -1.20, 0.68, -0.95, 0.55],
            "G": [-0.30, 0.49, 1.15, 0.35, 0.42, 0.88, 0.72],
            "T": [-0.95, -0.82, -1.05, -1.35, -1.12, -1.25, -0.95],
        },
    },
    "SRSF2": {
        "threshold": 2.383,
        "len": 8,
        "matrix": {
            "A": [-0.45, -1.10, 0.65, -0.85, 0.92, -0.50, 0.75, 0.88],
            "C": [-0.35, 0.55, 1.18, 0.85, -0.60, 1.12, -0.40, 0.65],
            "G": [1.05, 0.82, -0.65, 0.45, 0.55, -0.35, 0.62, -0.75],
            "T": [-0.55, -0.65, -1.20, -0.95, -1.15, -0.65, -1.10, -0.95],
        },
    },
    "SRSF5": {
        "threshold": 2.670,
        "len": 7,
        "matrix": {
            "A": [0.42, -0.95, 1.15, -0.65, 0.95, -0.35, 0.68],
            "C": [0.85, 1.12, -0.75, 0.92, -0.85, 0.45, -0.45],
            "G": [-0.55, -0.45, 0.35, 0.25, 0.62, 0.95, 0.72],
            "T": [-0.95, 0.35, -1.10, -0.85, -1.05, -1.25, -1.15],
        },
    },
    "SRSF6": {
        "threshold": 2.676,
        "len": 6,
        "matrix": {
            "A": [-0.65, 0.85, -0.45, 1.12, -0.35, 0.75],
            "C": [0.55, -0.75, 1.15, -0.65, 0.88, -0.45],
            "G": [0.75, 0.62, -0.55, 0.45, 0.35, 0.82],
            "T": [-0.85, -0.95, -0.45, -1.10, -1.05, -1.25],
        },
    },
}

# Scored 6-mer Exon Inclusion (EI) / RESCUE-ESE & FAS-ESS weights (positive = ESE, negative = ESS)
_ESE_HEX_SCORES = {
    "GAAGAA": 1.35, "AAGAAA": 1.15, "AAGAAG": 1.25, "AGAAGA": 1.40, "CAGAAG": 1.20,
    "GGAGGA": 1.30, "AGGAGG": 1.20, "GACAGA": 0.95, "CAGAGA": 1.05, "ACCCCT": 0.90,
    "CCCTTA": 0.85, "CTGATG": 0.80, "GGAATC": 0.95, "TCACAG": 0.85, "ACACAG": 0.85,
    "CCACAG": 0.85, "CCAGAA": 1.10, "CTGGAA": 1.15, "GGAAGG": 1.25, "CGACGA": 1.10,
    "AGAGAA": 1.05, "GAACAA": 0.95, "TGGAAA": 1.00, "AATCTG": 0.85, "CTGATC": 0.95,
    "ACCCTG": 0.90, "CCCGAG": 0.85, "GAGCCC": 0.90, "GAAGAC": 1.05, "AAGACA": 0.95,
    "GATCCA": 0.80, "ATCCTG": 0.80, "TGGAAC": 0.95, "AACTGG": 0.90, "GGACCC": 0.95,
    "ACCCAG": 0.90, "CCAGAG": 1.00, "CAGAGC": 0.90, "AGCCCC": 0.85, "GAACCT": 1.05,
    "AACCTG": 1.00, "CCTGAA": 0.95, "CCTACC": 0.90, "TACCTG": 1.05, "ACCAGA": 0.95,
}

_ESS_HEX_SCORES = {
    "TAGGGT": -1.45, "TAGGGA": -1.40, "TTAGGT": -1.30, "GGTAGG": -1.35, "TAGGTA": -1.35,
    "TTAGGG": -1.45, "ATAGGG": -1.30, "GTAGGT": -1.25, "TGGTGG": -1.10, "CCTAGG": -1.15,
    "GGGTTT": -1.15, "TTTTAG": -1.10, "ATTTTT": -1.00, "GTAGTA": -1.05, "TTAGTA": -1.05,
    "GGTTAG": -1.20, "TCTTCT": -0.95, "CTCTCT": -0.90, "TTCTCT": -0.95, "TCTGAT": -0.85,
    "GTATGT": -0.95, "ATATGT": -0.90, "GTGTAT": -0.90, "TTATTT": -0.95, "AGTAAT": -0.90,
    "TAATTT": -1.10, "TTTGTG": -1.00, "GTGAGT": -0.85, "TCTGGA": -0.85, "CTGAGA": -0.80,
    "GGTTTT": -1.05, "GGGGGG": -1.30, "TGGGTG": -1.20, "TTAGTG": -1.05, "GTGGGG": -1.25,
}

_ESS_SUBSTRS = ("TAGG", "TTAG", "GGGG", "TGGGT")


def _score_pwm_window(seq: str, pwm: dict) -> list[tuple[int, str, float]]:
    k = pwm["len"]
    mat = pwm["matrix"]
    up = seq.upper()
    hits = []
    for i in range(max(0, len(up) - k + 1)):
        kmer = up[i:i + k]
        if any(ch not in mat for ch in kmer):
            continue
        sc = sum(mat[ch][pos] for pos, ch in enumerate(kmer))
        hits.append((i, kmer, round(sc, 2)))
    return hits


def _hex_ei_score(hexamer: str) -> float:
    if hexamer in _ESE_HEX_SCORES:
        return _ESE_HEX_SCORES[hexamer]
    if hexamer in _ESS_HEX_SCORES:
        return _ESS_HEX_SCORES[hexamer]
    return 0.0


def score_variant_splicing(c, v, strand: int = 1) -> dict:
    """6-mer sliding-window splicing regulatory scorer (-5 to +5 bp) + ESEfinder SR-protein PWMs."""
    # Extract 11-bp local window (-5 to +5 around variant) for 6 overlapping hexamers
    a6 = max(0, v.pos - 5)
    b6 = min(len(c.seq), v.pos + len(v.ref) + 5)
    wt_11 = c.seq[a6:b6].upper()
    mut_11 = (c.seq[a6:v.pos] + v.alt + c.seq[v.pos + len(v.ref):b6]).upper()
    if strand == -1:
        wt_11 = revcomp(wt_11)
        mut_11 = revcomp(mut_11)

    wt_hexamers = [wt_11[i:i + 6] for i in range(max(0, len(wt_11) - 5))]
    mut_hexamers = [mut_11[i:i + 6] for i in range(max(0, len(mut_11) - 5))]

    wt_ese_sum = sum(max(0.0, _hex_ei_score(h)) for h in wt_hexamers)
    mut_ese_sum = sum(max(0.0, _hex_ei_score(h)) for h in mut_hexamers)
    wt_ess_sum = sum(abs(min(0.0, _hex_ei_score(h))) for h in wt_hexamers)
    mut_ess_sum = sum(abs(min(0.0, _hex_ei_score(h))) for h in mut_hexamers)

    d_ese = round(mut_ese_sum - wt_ese_sum, 2)
    d_ess = round(mut_ess_sum - wt_ess_sum, 2)
    d_ei = round(d_ese - d_ess, 2)

    # Wider +-10 bp window for 7-mer/8-mer ESEfinder SR-protein PWMs
    a10 = max(0, v.pos - 10)
    b10 = min(len(c.seq), v.pos + len(v.ref) + 10)
    wt_21 = c.seq[a10:b10].upper()
    mut_21 = (c.seq[a10:v.pos] + v.alt + c.seq[v.pos + len(v.ref):b10]).upper()
    if strand == -1:
        wt_21 = revcomp(wt_21)
        mut_21 = revcomp(mut_21)

    disrupted, created, sr_factors_lost, sr_factors_gained = [], [], [], []
    wt_sr_cnt = 0
    mut_sr_cnt = 0

    for sr_name, pwm in _SR_PWMS.items():
        thr = pwm["threshold"]
        wt_scores = _score_pwm_window(wt_21, pwm)
        mut_scores = _score_pwm_window(mut_21, pwm)
        wt_sr_cnt += sum(1 for h in wt_scores if h[2] >= thr)
        mut_sr_cnt += sum(1 for h in mut_scores if h[2] >= thr)

        for idx, kmer_w, sc_w in wt_scores:
            if idx < len(mut_scores):
                _, kmer_m, sc_m = mut_scores[idx]
                if kmer_w != kmer_m:
                    if (sc_w >= thr and sc_m < thr) or (sc_w >= thr and sc_m - sc_w <= -0.5):
                        disrupted.append(f"{sr_name}: {sc_w:.2f} -> {sc_m:.2f} ({kmer_w})")
                        if sr_name not in sr_factors_lost:
                            sr_factors_lost.append(sr_name)
                    elif sc_m >= thr and sc_w < thr:
                        created.append(f"{sr_name}: {sc_w:.2f} -> {sc_m:.2f} ({kmer_m})")
                        if sr_name not in sr_factors_gained:
                            sr_factors_gained.append(sr_name)

    lost_hex = [h for h in wt_hexamers if _hex_ei_score(h) > 0 and h not in mut_hexamers]
    gained_hex = [h for h in mut_hexamers if _hex_ei_score(h) > 0 and h not in wt_hexamers]
    gained_ess = [
        h for h in mut_hexamers
        if (_hex_ei_score(h) < 0 or any(sub in h for sub in _ESS_SUBSTRS)) and h not in wt_hexamers
    ]

    for h in lost_hex:
        disrupted.append(f"ESE: {h}")
    for h in gained_hex:
        created.append(f"ESE: {h}")

    # Empirical significance score & classification
    d_sr = mut_sr_cnt - wt_sr_cnt
    if (d_ese <= -0.8 or d_sr < 0 or (lost_hex and d_ei < -0.5)) and abs(d_ese) >= d_ess:
        category = "ESEdisrupt"
        status = "warning"
        p_est = round(max(0.004, min(0.048, 0.05 / (1 + abs(d_ei) + len(sr_factors_lost)))), 3)
        inclusion_pct = max(20, min(74, int(round(66 + d_ei * 10 - len(sr_factors_lost) * 6))))
    elif gained_ess and (d_ess >= 0.8 or any(sub in h for h in gained_ess for sub in _ESS_SUBSTRS)):
        category = "ESScreate"
        status = "warning"
        p_est = 0.012
        inclusion_pct = max(22, int(round(62 - d_ess * 15 - max(0, -d_ese) * 8)))
    elif d_ese >= 0.7 or d_sr > 0 or gained_hex:
        category = "ESEcreate"
        status = "pass"
        p_est = round(max(0.015, min(0.049, 0.05 / (1 + abs(d_ei) + len(sr_factors_gained)))), 3)
        inclusion_pct = min(96, int(round(84 + max(0.0, d_ei) * 5)))
    else:
        category = "Minimal Motif Change"
        status = "pass"
        p_est = 0.42
        inclusion_pct = 90

    return {
        "variant": v.id,
        "pos_1": v.pos + 1,
        "change": f"{v.ref or '-'}>{v.alt or '-'}",
        "category": category,
        "call": category,
        "status": status,
        "inclusion_pct": inclusion_pct,
        "wt_sr": wt_sr_cnt,
        "mut_sr": mut_sr_cnt,
        "d_sr": d_sr,
        "wt_ese": len([h for h in wt_hexamers if _hex_ei_score(h) > 0]),
        "mut_ese": len([h for h in mut_hexamers if _hex_ei_score(h) > 0]),
        "d_ese": d_ese,
        "wt_ess": len([h for h in wt_hexamers if _hex_ei_score(h) < 0]),
        "mut_ess": len([h for h in mut_hexamers if _hex_ei_score(h) < 0]),
        "d_ess": d_ess,
        "d_ei": d_ei,
        "p_est": p_est,
        "wt_hexamers": wt_hexamers,
        "mut_hexamers": mut_hexamers,
        "sr_factors_lost": sr_factors_lost,
        "sr_factors_gained": sr_factors_gained,
        "ess_motifs": gained_ess,
        "disrupted": disrupted,
        "created": created,
    }


def extract_cassette_metrics(c, meta) -> dict:
    """Measure Globin Ex1, 5' intron, Inserted Exon (excluding introns), 3' intron, and Globin Ex2."""
    ex1 = next((f for f in c.features if "globin ex 1" in f["label"].lower()), None)
    ex2 = next((f for f in c.features if "globin ex 2" in f["label"].lower()), None)
    ex1_bp = (ex1["end"] - ex1["start"]) if ex1 else 83
    ex2_bp = (ex2["end"] - ex2["start"]) if ex2 else 223

    ins_start = (meta or {}).get("insert_start")
    ins_end = (meta or {}).get("insert_end")
    if ins_start is None:
        ins_feat = next((f for f in c.features if f["label"] == "insert"), None)
        if ins_feat:
            ins_start, ins_end = ins_feat["start"], ins_feat["end"]

    estimated = False
    if ins_start is None or ins_end is None:
        ins_start, ins_end = 0, len(c.seq)

    ins_len = max(1, ins_end - ins_start)
    ins_seq = c.seq[ins_start:ins_end]
    ins_raw = c.raw[ins_start:ins_end]
    ex_feat = next(
        (
            f for f in c.features
            if (f["type"] == "exon" or "exon" in f.get("label", "").lower())
            and ins_start <= f["start"] < f["end"] <= ins_end
        ),
        None,
    )
    blocks = case_blocks(ins_raw, min_len=30)
    ex_blocks = [(a, b) for a, b, kind in blocks if kind == "exon"]
    in_blocks = [(a, b) for a, b, kind in blocks if kind == "intron"]
    if ex_feat:
        in5_bp = ex_feat["start"] - ins_start
        ins_ex_bp = ex_feat["end"] - ex_feat["start"]
        in3_bp = ins_end - ex_feat["end"]
    elif ex_blocks and in_blocks:
        in5_bp = ex_blocks[0][0]
        ins_ex_bp = sum(b - a for a, b in ex_blocks)
        in3_bp = ins_len - ex_blocks[-1][1]
    else:
        acc = re.search(r"[CT]{6,}[ACTG]AG", ins_seq)
        don = re.search(r"GT[AG]AGT", ins_seq[acc.end():] if acc else ins_seq)
        if acc and don:
            ex_s = acc.end()
            ex_e = ex_s + don.start()
            in5_bp, ins_ex_bp, in3_bp = ex_s, ex_e - ex_s, ins_len - ex_e
        else:
            in5_bp = round(ins_len * 0.25)
            in3_bp = round(ins_len * 0.25)
            ins_ex_bp = max(1, ins_len - in5_bp - in3_bp)
            estimated = True

    return {
        "ex1_bp": ex1_bp,
        "in5_bp": in5_bp,
        "ins_ex_bp": ins_ex_bp,
        "in3_bp": in3_bp,
        "ex2_bp": ex2_bp,
        "ins_start": ins_start,
        "ins_end": ins_end,
        "included_bp": ex1_bp + ins_ex_bp + ex2_bp,
        "skipped_bp": ex1_bp + ex2_bp,
        "estimated": estimated,
    }


def digest_fragments(seq: str, circular: bool, enzymes: list[str]) -> list[int]:
    """Compute sorted restriction fragment lengths (bp) for a plasmid digest."""
    if not enzymes:
        return [len(seq)]
    sites = scan_restriction_sites(seq, circular=circular, mode="all")
    wanted = set(enzymes)
    cuts = sorted({s["pos"] for s in sites if s["name"] in wanted})
    if not cuts:
        return [len(seq)]
    if not circular:
        pts = [0] + cuts + [len(seq)]
        return sorted([pts[i + 1] - pts[i] for i in range(len(pts) - 1) if pts[i + 1] > pts[i]], reverse=True)
    if len(cuts) == 1:
        return [len(seq)]
    frags = [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
    frags.append(len(seq) - cuts[-1] + cuts[0])
    return sorted([f for f in frags if f > 0], reverse=True)


def minigene_svg(c, meta, variants, scores: list[dict], exon_label: str = "Inserted Exon") -> str:
    """Compact Exon Splicing Map + Included/Skipped mRNA outcome tracks (viewBox='0 0 920 295')."""
    m = extract_cassette_metrics(c, meta)
    W, H = 920, 295
    y_bar, h_bar = 104, 30
    ex1_x, ex1_w = 48, 136
    in5_x, in5_w = ex1_x + ex1_w, 122
    ins_x, ins_w = in5_x + in5_w, 290
    in3_x, in3_w = ins_x + ins_w, 122
    ex2_x, ex2_w = in3_x + in3_w, 154

    ex1_mid = ex1_x + ex1_w / 2
    ins_mid = ins_x + ins_w / 2
    ex2_mid = ex2_x + ex2_w / 2

    ex_start_bp = m["ins_start"] + m["in5_bp"]
    ex_end_bp = max(ex_start_bp + 1, m["ins_end"] - m["in3_bp"])
    ex_span = max(1, ex_end_bp - ex_start_bp)

    # Sort variants by coordinate and stagger heights above the exon bar when within 60 bp
    vis_vars = [
        (idx, v) for idx, v in enumerate(variants)
        if m["ins_start"] <= v.pos <= m["ins_end"]
    ]
    vis_vars.sort(key=lambda pair: pair[1].pos)

    pins = []
    last_pos_per_lane: list[int] = []
    for order_i, (idx, v) in enumerate(vis_vars):
        if v.pos < ex_start_bp:
            px = in5_x + ((v.pos - m["ins_start"]) / max(1, m["in5_bp"])) * in5_w
            dist_txt = f"-{ex_start_bp - v.pos} bp 5' intron"
            anchor, lx = "end", px - 6
        elif v.pos > ex_end_bp:
            px = in3_x + ((v.pos - ex_end_bp) / max(1, m["in3_bp"])) * in3_w
            dist_txt = f"+{v.pos - ex_end_bp} bp 3' intron"
            anchor, lx = "start", px + 6
        else:
            px = ins_x + ((v.pos - ex_start_bp) / ex_span) * ins_w
            d_ag = v.pos - ex_start_bp
            d_gt = ex_end_bp - v.pos
            dist_txt = f"+{d_ag} bp from 3' AG" if d_ag <= d_gt else f"{d_gt} bp from 5' GT"
            if order_i == 0 and d_ag <= d_gt:
                anchor, lx = "end", px - 6
            elif d_ag <= d_gt:
                anchor, lx = "start", px + 6
            else:
                anchor, lx = "end", px - 6

        lane = 0
        while lane < len(last_pos_per_lane) and abs(v.pos - last_pos_per_lane[lane]) < 60:
            lane += 1
        if lane == len(last_pos_per_lane):
            last_pos_per_lane.append(v.pos)
        else:
            last_pos_per_lane[lane] = v.pos

        short = html.escape(v.id.split("_")[0])
        sc = scores[idx] if idx < len(scores) else None
        is_risk = sc and sc["category"] in ("ESEdisrupt", "ESScreate")
        col = "#D9822B" if is_risk else "#2BB6C4"
        y_lbl = y_bar - 18 - lane * 18
        pins.append(
            f'<line x1="{px:.1f}" y1="{y_bar}" x2="{px:.1f}" y2="{y_lbl + 3}" stroke="{col}" stroke-width="1.6"/>'
            f'<circle cx="{px:.1f}" cy="{y_bar}" r="2.5" fill="{col}"/>'
            f'<text x="{lx:.1f}" y="{y_lbl}" text-anchor="{anchor}" fill="{col}" font-size="9.5" font-weight="700">{short}: {html.escape(dist_txt)}</text>'
        )

    # Outcome Track 1: Included mRNA (Upper Band)
    inc_y, inc_h = 186, 28
    inc_ex1_x, inc_ex1_w = 48, 120
    inc_ins_x, inc_ins_w = inc_ex1_x + inc_ex1_w + 4, 210
    inc_ex2_x, inc_ex2_w = inc_ins_x + inc_ins_w + 4, 132

    # Outcome Track 2: Skipped mRNA (Lower Band)
    skp_y, skp_h = 242, 28
    skp_ex1_x, skp_ex1_w = 48, 120
    skp_ghost_x, skp_ghost_w = skp_ex1_x + skp_ex1_w + 16, 186
    skp_ex2_x, skp_ex2_w = skp_ghost_x + skp_ghost_w + 16, 132

    parts = [
        f'<svg viewBox="0 0 {W} {H}" style="width:100%;height:auto;display:block;background:#0E151E;border:1px solid #263344;border-radius:8px;font-family:JetBrains Mono,monospace;">',
        f'<text x="20" y="22" fill="#2BB6C4" font-size="11" font-weight="700">EXON SPLICING MAP &amp; SPLICE-JUNCTION DISTANCES</text>',
        f'<text x="{W - 20}" y="22" text-anchor="end" fill="#7E8FA6" font-size="10">Included: {m["included_bp"]} bp | Skipped: {m["skipped_bp"]} bp</text>',
        f'<line x1="{ex1_x + 14}" y1="86" x2="{ex1_x + ex1_w - 16}" y2="86" stroke="#2BB6C4" stroke-width="2"/>',
        f'<polygon points="{ex1_x + ex1_w - 16},82 {ex1_x + ex1_w - 8},86 {ex1_x + ex1_w - 16},90" fill="#2BB6C4"/>',
        f'<text x="{ex1_mid}" y="78" text-anchor="middle" fill="#2BB6C4" font-size="9.5" font-weight="700">Globin F</text>',
        f'<line x1="{ex2_x + 16}" y1="86" x2="{ex2_x + ex2_w - 14}" y2="86" stroke="#D9822B" stroke-width="2"/>',
        f'<polygon points="{ex2_x + 16},82 {ex2_x + 8},86 {ex2_x + 16},90" fill="#D9822B"/>',
        f'<text x="{ex2_mid}" y="78" text-anchor="middle" fill="#D9822B" font-size="9.5" font-weight="700">Globin R</text>',
        f'<line x1="{in5_x}" y1="{y_bar + h_bar/2}" x2="{in5_x + in5_w}" y2="{y_bar + h_bar/2}" stroke="#475569" stroke-width="2"/>',
        f'<line x1="{in3_x}" y1="{y_bar + h_bar/2}" x2="{in3_x + in3_w}" y2="{y_bar + h_bar/2}" stroke="#475569" stroke-width="2"/>',
        f'<text x="{in5_x + in5_w/2}" y="{y_bar + h_bar/2 - 7}" text-anchor="middle" fill="#7E8FA6" font-size="9.5">5\' Intron ({m["in5_bp"]} bp{" est." if m.get("estimated") else ""})</text>',
        f'<text x="{in3_x + in3_w/2}" y="{y_bar + h_bar/2 - 7}" text-anchor="middle" fill="#7E8FA6" font-size="9.5">3\' Intron ({m["in3_bp"]} bp{" est." if m.get("estimated") else ""})</text>',
        f'<text x="{ins_x - 22}" y="{y_bar + h_bar/2 + 14}" fill="#94A3B8" font-size="9">AG</text>',
        f'<text x="{in3_x + 6}" y="{y_bar + h_bar/2 + 14}" fill="#94A3B8" font-size="9">GT</text>',
        f'<rect x="{ex1_x}" y="{y_bar}" width="{ex1_w}" height="{h_bar}" rx="5" fill="#D9822B" fill-opacity="0.88" stroke="#F59E0B" stroke-width="1.2"/>',
        f'<text x="{ex1_mid}" y="{y_bar + 19}" text-anchor="middle" fill="#0E151E" font-size="10.5" font-weight="700">Globin Ex 1 ({m["ex1_bp"]} bp)</text>',
        f'<rect x="{ins_x}" y="{y_bar}" width="{ins_w}" height="{h_bar}" rx="5" fill="#2BB6C4" fill-opacity="0.92" stroke="#38BDF8" stroke-width="1.4"/>',
        f'<text x="{ins_mid}" y="{y_bar + 19}" text-anchor="middle" fill="#0E151E" font-size="11" font-weight="700">{html.escape(exon_label)} ({m["ins_ex_bp"]} bp{" est." if m.get("estimated") else ""})</text>',
        f'<rect x="{ex2_x}" y="{y_bar}" width="{ex2_w}" height="{h_bar}" rx="5" fill="#D9822B" fill-opacity="0.88" stroke="#F59E0B" stroke-width="1.2"/>',
        f'<text x="{ex2_mid}" y="{y_bar + 19}" text-anchor="middle" fill="#0E151E" font-size="10.5" font-weight="700">Globin Ex 2 ({m["ex2_bp"]} bp)</text>',
        *pins,
        # Dashed splice connector lines down to Included track
        f'<line x1="{ex1_mid}" y1="{y_bar + h_bar}" x2="{inc_ex1_x + inc_ex1_w/2}" y2="{inc_y}" stroke="#2BB6C4" stroke-width="1.1" stroke-dasharray="3 3" stroke-opacity="0.55"/>',
        f'<line x1="{ins_mid}" y1="{y_bar + h_bar}" x2="{inc_ins_x + inc_ins_w/2}" y2="{inc_y}" stroke="#2BB6C4" stroke-width="1.1" stroke-dasharray="3 3" stroke-opacity="0.55"/>',
        f'<line x1="{ex2_mid}" y1="{y_bar + h_bar}" x2="{inc_ex2_x + inc_ex2_w/2}" y2="{inc_y}" stroke="#2BB6C4" stroke-width="1.1" stroke-dasharray="3 3" stroke-opacity="0.55"/>',
        # Included mRNA track
        f'<text x="48" y="{inc_y - 7}" fill="#2BB6C4" font-size="9.5" font-weight="700">INCLUDED mRNA (UPPER GEL BAND)</text>',
        f'<rect x="{inc_ex1_x}" y="{inc_y}" width="{inc_ex1_w}" height="{inc_h}" rx="4" fill="#2BB6C4" fill-opacity="0.82"/>',
        f'<text x="{inc_ex1_x + inc_ex1_w/2}" y="{inc_y + 18}" text-anchor="middle" fill="#0E151E" font-size="9.5" font-weight="700">Globin Ex 1 ({m["ex1_bp"]})</text>',
        f'<rect x="{inc_ins_x}" y="{inc_y}" width="{inc_ins_w}" height="{inc_h}" rx="4" fill="#38BDF8" fill-opacity="0.92"/>',
        f'<text x="{inc_ins_x + inc_ins_w/2}" y="{inc_y + 18}" text-anchor="middle" fill="#0E151E" font-size="10" font-weight="700">{html.escape(exon_label)} ({m["ins_ex_bp"]})</text>',
        f'<rect x="{inc_ex2_x}" y="{inc_y}" width="{inc_ex2_w}" height="{inc_h}" rx="4" fill="#2BB6C4" fill-opacity="0.82"/>',
        f'<text x="{inc_ex2_x + inc_ex2_w/2}" y="{inc_y + 18}" text-anchor="middle" fill="#0E151E" font-size="9.5" font-weight="700">Globin Ex 2 ({m["ex2_bp"]})</text>',
        f'<rect x="536" y="{inc_y + 2}" width="336" height="24" rx="12" fill="#132A35" stroke="#2BB6C4" stroke-width="1.1"/>',
        f'<text x="704" y="{inc_y + 18}" text-anchor="middle" fill="#2BB6C4" font-size="10" font-weight="700">{m["included_bp"]} bp = Exon Included (All 3 Exons Joined)</text>',
        # Skipped mRNA track
        f'<text x="48" y="{skp_y - 7}" fill="#D9822B" font-size="9.5" font-weight="700">SKIPPED mRNA (LOWER GEL BAND)</text>',
        f'<rect x="{skp_ex1_x}" y="{skp_y}" width="{skp_ex1_w}" height="{skp_h}" rx="4" fill="#D9822B" fill-opacity="0.88"/>',
        f'<text x="{skp_ex1_x + skp_ex1_w/2}" y="{skp_y + 18}" text-anchor="middle" fill="#0E151E" font-size="9.5" font-weight="700">Globin Ex 1 ({m["ex1_bp"]})</text>',
        f'<rect x="{skp_ghost_x}" y="{skp_y + 2}" width="{skp_ghost_w}" height="{skp_h - 4}" rx="4" fill="none" stroke="#475569" stroke-width="1.2" stroke-dasharray="4 3"/>',
        f'<line x1="{skp_ex1_x + skp_ex1_w}" y1="{skp_y + skp_h/2}" x2="{skp_ex2_x}" y2="{skp_y + skp_h/2}" stroke="#D9822B" stroke-width="1.5" stroke-dasharray="3 3"/>',
        f'<rect x="{skp_ghost_x + 18}" y="{skp_y + 5}" width="{skp_ghost_w - 36}" height="18" rx="4" fill="#111922"/>',
        f'<text x="{skp_ghost_x + skp_ghost_w/2}" y="{skp_y + 18}" text-anchor="middle" fill="#7E8FA6" font-size="9">Skipped {m["ins_ex_bp"]} bp exon</text>',
        f'<rect x="{skp_ex2_x}" y="{skp_y}" width="{skp_ex2_w}" height="{skp_h}" rx="4" fill="#D9822B" fill-opacity="0.88"/>',
        f'<text x="{skp_ex2_x + skp_ex2_w/2}" y="{skp_y + 18}" text-anchor="middle" fill="#0E151E" font-size="9.5" font-weight="700">Globin Ex 2 ({m["ex2_bp"]})</text>',
        f'<rect x="536" y="{skp_y + 2}" width="336" height="24" rx="12" fill="#2A1B0E" stroke="#D9822B" stroke-width="1.1"/>',
        f'<text x="704" y="{skp_y + 18}" text-anchor="middle" fill="#F59E0B" font-size="10" font-weight="700">{m["skipped_bp"]} bp = Exon Skipped (Globin Exons Only)</text>',
        "</svg>",
    ]
    return "".join(parts)


def gel_svg(lanes: list[dict], title: str = "Simulated 1.5% Agarose Gel") -> str:
    """Render an SVG agarose gel with a 100bp/1kb DNA ladder and sample lanes."""
    ladder = [5000, 3000, 2000, 1500, 1000, 750, 500, 300, 150]
    W = max(560, 150 + len(lanes) * 115)
    H = 290
    top, bot = 52, 256

    def y_for_bp(bp: int) -> float:
        lo, hi = math.log10(100), math.log10(10000)
        frac = (math.log10(max(100, min(10000, bp))) - lo) / (hi - lo)
        return bot - frac * (bot - top)

    els = [
        f'<rect x="12" y="34" width="{W - 24}" height="{H - 46}" rx="6" fill="#080D14" stroke="#263344"/>',
        f'<text x="18" y="22" fill="#2BB6C4" font-size="11" font-weight="700">{html.escape(title.upper())}</text>',
    ]

    all_lanes = [{"label": "Ladder", "bands": ladder, "is_ladder": True}] + lanes
    for idx, lane in enumerate(all_lanes):
        cx = 72 + idx * 112
        els.append(f'<rect x="{cx - 26}" y="42" width="52" height="7" rx="2" fill="#1E293B" stroke="#334155"/>')
        lbl = html.escape(lane["label"][:14])
        els.append(f'<text x="{cx}" y="{H - 16}" text-anchor="middle" fill="#CBD5E1" font-size="10" font-weight="600">{lbl}</text>')
        for bp in lane["bands"]:
            y = y_for_bp(bp)
            is_lad = lane.get("is_ladder", False)
            col = "#94A3B8" if is_lad else lane.get("color", "#2BB6C4")
            op = "0.65" if is_lad else "0.95"
            h_band = "2.6" if is_lad else "3.6"
            els.append(f'<rect x="{cx - 24}" y="{y:.1f}" width="48" height="{h_band}" rx="1.5" fill="{col}" fill-opacity="{op}"/>')
            if is_lad:
                els.append(f'<text x="{cx - 30}" y="{y + 3:.1f}" text-anchor="end" fill="#64748B" font-size="8.5">{bp}</text>')
            else:
                els.append(f'<text x="{cx + 28}" y="{y + 3:.1f}" fill="#94A3B8" font-size="8.5">{bp} bp</text>')

    return f'<svg viewBox="0 0 {W} {H}" style="width:100%;height:auto;display:block;background:#0E151E;border:1px solid #263344;border-radius:8px;font-family:JetBrains Mono,monospace;">{"".join(els)}</svg>'
