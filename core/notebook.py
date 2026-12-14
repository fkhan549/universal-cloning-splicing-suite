"""Interactive 2-page flip-book Lab Notebook covering the full Toxic RNA CURE wet-lab manual."""
from datetime import datetime

import streamlit as st

SPREADS = [
    (1, "1. Table of Contents & Lab Reference", "Pages 1–2", "toc"),
    (2, "2. Rationale & Construct Design", "Pages 3–4", "s1_done"),
    (3, "3. Cloning Primers & Gradient PCR", "Pages 5–6", "s2_done"),
    (4, "4. Vector Digest, In-Fusion & Transformation", "Pages 7–8", "s3_done"),
    (5, "5. Miniprep, Fingerprinting & Maxiprep", "Pages 9–10", "s5m_done"),
    (6, "6. Two-Step Overlap Extension Mutagenesis", "Pages 11–12", "s4_done"),
    (7, "7. Transfection, RNA/cDNA & RT-PCR", "Pages 13–14", "s5_done"),
]


def _nb(ss) -> dict:
    return ss.setdefault("nb_data", {})


def _get(d: dict, key: str, default):
    return d.get(key, default)


def _page_header(title: str, page_num: int):
    st.markdown(
        f'<div class="nb-page-hdr"><strong>{title.upper()}</strong><span>Page {page_num} of 14</span></div>',
        unsafe_allow_html=True,
    )


def _proto_box(html_body: str):
    st.markdown(f'<div class="nb-proto">{html_body}</div>', unsafe_allow_html=True)


def _ext(label: str, url: str) -> str:
    return f'<a class="nb-ext" href="{url}" target="_blank" rel="noopener noreferrer">{label}</a>'


def _gated_checkbox(d: dict, key: str, label: str, missing: list[str]):
    if missing:
        if d.get(key):
            d[key] = False
        st.checkbox(label, value=False, disabled=True, key=f"nb_chk_{key}")
        st.markdown(
            f'<div class="nb-gate-locked">Complete required fields to unlock: {", ".join(missing)}</div>',
            unsafe_allow_html=True,
        )
    else:
        val = st.checkbox(label, value=bool(d.get(key, False)), key=f"nb_chk_{key}")
        if val != d.get(key):
            d[key] = val
            d[f"{key}_ts"] = datetime.now().strftime("%Y-%m-%d %H:%M") if val else ""
        if d.get(key) and d.get(f"{key}_ts"):
            st.caption(f"Signed off: {d[f'{key}_ts']}")


def export_notebook_markdown(ss, profile_name: str) -> str:
    d = _nb(ss)
    lines = [
        f"# CURE RNA Lab — Electronic Lab Notebook ({profile_name})",
        f"Exported: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        "",
        "## Spread 2 (Pages 3–4): Rationale & Construct Design",
        f"- Target Gene / Exon: {d.get('s1_gene', '')}",
        f"- Variant IDs: {d.get('s1_variants', '')}",
        f"- UCSC Flanking Coordinates: {d.get('s1_coords', '')}",
        f"- 1. Question / Purpose: {d.get('s1_question', '')}",
        f"- 2. Rationale: {d.get('s1_rationale', '')}",
        f"- 3. Experimental Plan & Controls: {d.get('s1_plan', '')}",
        f"- Stage Complete: {'Yes' if d.get('s1_done') else 'No'} ({d.get('s1_done_ts', '')})",
        "",
        "## Spread 3 (Pages 5–6): Cloning Primers & Gradient PCR Optimization",
        f"- Forward Primer: {d.get('s2_fwd', '')}",
        f"- Reverse Primer: {d.get('s2_rev', '')}",
        f"- Polymerase: {d.get('s2_pol', 'Titanium Taq')} | Annealing Temp: {d.get('s2_ta', 55.0)} C | Amplicon: {d.get('s2_kb', 0.75)} kb",
        f"- NTC Gel Verified: {'Yes' if d.get('s2_ntc') else 'No'}",
        f"- Stage Complete: {'Yes' if d.get('s2_done') else 'No'} ({d.get('s2_done_ts', '')})",
        "",
        "## Spread 4 (Pages 7–8): Vector Digest, In-Fusion Cloning & Transformation",
        f"- Vector (bp / ng/uL): {d.get('s3_vec_bp', 6794)} bp / {d.get('s3_vec_conc', 0)} ng/uL",
        f"- Insert (bp / ng/uL): {d.get('s3_ins_bp', 713)} bp / {d.get('s3_ins_conc', 0)} ng/uL",
        f"- Vector Digest Gel Verified: {'Yes' if d.get('s3_dig_ok') else 'No'} | Phusion Insert Gel Extracted: {'Yes' if d.get('s3_ins_ok') else 'No'}",
        f"- Transformation Notes: {d.get('s3_trans_notes', '')}",
        f"- Stage Complete: {'Yes' if d.get('s3_done') else 'No'} ({d.get('s3_done_ts', '')})",
        "",
        "## Spread 5 (Pages 9–10): Miniprep, Fingerprinting & Qiagen Maxiprep",
        f"- Colonies (Test vs (-) Lig): {d.get('s3_col_test', 0)} vs {d.get('s3_col_neg', 0)}",
        f"- Zyppy Miniprep (ng/uL | A260/A280): {d.get('s5m_mini_conc', 0)} ng/uL | {d.get('s5m_a260_280', 0)}",
        f"- Diagnostic Digest Bands: {d.get('s3_digest', '')}",
        f"- pGLO F / pGLO R Sequencing Status: {d.get('s3_seq_status', '')}",
        f"- 2 mL Starter Culture: {'Yes' if d.get('s5m_starter') else 'No'} | 200 mL Maxiprep Culture: {'Yes' if d.get('s5m_maxi_cult') else 'No'}",
        f"- Final Qiagen Maxiprep (ng/uL): {d.get('s5m_maxi_conc', 0)}",
        f"- Stage Complete: {'Yes' if d.get('s5m_done') else 'No'} ({d.get('s5m_done_ts', '')})",
        "",
        "## Spread 6 (Pages 11–12): Two-Step Overlap Extension Mutagenesis",
        f"- Method: {d.get('s4_method', 'Overlap Extension (PCR #1 + #2)')} | Annealing Temp: {d.get('s4_ta', 60.0)} C",
        f"- PCR #1 / #2 Notes: {d.get('s4_notes', '')}",
        f"- Stage Complete: {'Yes' if d.get('s4_done') else 'No'} ({d.get('s4_done_ts', '')})",
        "",
        "## Spread 7 (Pages 13–14): Mammalian Transfection & Minigene RT-PCR Assay",
        f"- Cell Line: {d.get('s5_cell', 'HeLa')} | Confluence: {d.get('s5_confl', '90-95%')} | DNA: {d.get('s5_dna_ug', 2.5)} ug",
        f"- Purified RNA Yield (ng/uL): {d.get('s5_rna_conc', 0)} | (-) RT Control Verified: {'Yes' if d.get('s5_neg_rt') else 'No'}",
        f"- Endpoint RT-PCR Primers: {d.get('s5_primers', 'pGLO F / pGLO R')} | Observed Bands: {d.get('s5_bands', '')}",
        f"- 4. What You Actually Did: {d.get('s5_did', '')}",
        f"- 5. Results & Observations: {d.get('s5_results', '')}",
        f"- 6. Interpretation: {d.get('s5_interp', '')}",
        f"- 7. Next Step — and Why: {d.get('s5_next', '')}",
        f"- Stage Complete: {'Yes' if d.get('s5_done') else 'No'} ({d.get('s5_done_ts', '')})",
    ]
    return "\n".join(lines)


def render_notebook(ss, pages: dict):
    d = _nb(ss)
    cur = int(ss.get("nb_spread", 1))
    cur = max(1, min(7, cur))
    ss.nb_spread = cur
    ss.setdefault("notebook_flip_dir", "next")
    ss.setdefault("notebook_turn_id", 0)
    ss.setdefault("notebook_just_turned", False)

    def _turn_to(target: int):
        if target != cur:
            ss.notebook_flip_dir = "next" if target > cur else "prev"
            ss.notebook_turn_id = int(ss.get("notebook_turn_id", 0)) + 1
            ss.notebook_just_turned = True
            ss.nb_spread = target
            st.rerun()

    st.title("Lab Notebook", anchor=False)
    st.caption("Full wet-lab bench manual, calculators, and electronic scientific record for the Toxic RNA CURE workflow.")

    # Compact Header Bar above the book: Quick-Return Table of Contents + Breadcrumb + Page X-Y of 14
    _, cur_title, cur_pages, _ = SPREADS[cur - 1]
    if cur > 1:
        hb1, hb2 = st.columns([4.2, 1.3])
        hb1.markdown(
            f'<div class="nb-topbar"><span class="nb-topbar-title">{cur_title}</span>'
            f'<span class="nb-topbar-pages">{cur_pages} of 14</span></div>',
            unsafe_allow_html=True,
        )
        if hb2.button("Table of Contents", key="nb_back_toc", use_container_width=True):
            _turn_to(1)
    else:
        st.markdown(
            f'<div class="nb-topbar"><span class="nb-topbar-title">{cur_title}</span>'
            f'<span class="nb-topbar-pages">{cur_pages} of 14</span></div>',
            unsafe_allow_html=True,
        )

    # Open 2-Page Physical Lab Book Spread inside dedicated st.empty() stage
    flip_dir = ss.get("notebook_flip_dir", "next")
    turn_id = int(ss.get("notebook_turn_id", 0))
    parity = turn_id % 2
    just_turned = bool(ss.get("notebook_just_turned", False))
    stage_slot = st.empty()
    with stage_slot.container():
        left_p, spine_col, right_p = st.columns([1.0, 0.035, 1.0])
        with spine_col:
            leaf_html = (
                f'<div class="nb-turn-leaf flip-{flip_dir} parity-{parity}"></div>'
                if just_turned else ""
            )
            stage_cls = f"notebook-spread-stage flip-{flip_dir} parity-{parity}" if just_turned else "notebook-spread-stage"
            st.markdown(f'<div class="nb-spine {stage_cls}"></div>{leaf_html}', unsafe_allow_html=True)

    reg = ss.get("ucsc_region")
    c = ss.get("construct")
    vs = ss.get("variants") or []

    if cur == 1:
        done_count = sum(1 for _, _, _, k in SPREADS[1:] if d.get(k))
        with left_p:
            _page_header(f"Table of Contents · {done_count} of 6 Chapters Complete", 1)
            for sp_num, sp_title, sp_pages, done_key in SPREADS[1:]:
                is_done = bool(d.get(done_key))
                badge_cls = "done" if is_done else "todo"
                badge_txt = "COMPLETE" if is_done else "PENDING"
                tc1, tc2 = st.columns([3.3, 1.2])
                tc1.markdown(
                    f'<div class="nb-toc-card">'
                    f'<div><div class="nb-toc-title">{sp_title}</div>'
                    f'<div class="nb-toc-sub">{sp_pages} of 14</div></div>'
                    f'<span class="nb-toc-badge {badge_cls}">{badge_txt}</span></div>',
                    unsafe_allow_html=True,
                )
                if tc2.button("Open Chapter ->", key=f"nb_toc_open_{sp_num}", use_container_width=True):
                    _turn_to(sp_num)
        with right_p:
            _page_header("CURE Reference & Safety Checklist", 2)
            _proto_box(
                "<h4>ABC Scientific Dimensions (p. 2)</h4>"
                "<ul>"
                "<li><b>Autonomy:</b> Own your exon target, variant hypothesis, primer design, and experimental controls.</li>"
                "<li><b>Belonging:</b> Collaborate across lab benches, share sequencing/gel data, and build scientific community.</li>"
                "<li><b>Competency:</b> Master molecular cloning, aseptic technique, PCR optimization, and RNA splicing analysis.</li>"
                "</ul>"
            )
            _proto_box(
                "<h4>Biosafety, UV &amp; Chemical Rules (pp. 4–5, 15, 25)</h4>"
                "<ul>"
                "<li><b>PPE &amp; Aseptic Technique:</b> Wear gloves and lab coat at all times; dispose of E. coli cultures and tips in biohazard/bleach waste.</li>"
                "<li><b>UV &amp; Gel Stains (EtBr / SYBR Safe):</b> Wear UV face shield/visor and gloves; use <b>LONG-wavelength UV</b> when excising gel bands to prevent DNA mutations.</li>"
                "<li><b>Tri-Reagent LS (Phenol/Guanidine):</b> Handle strictly in a chemical fume hood with gloves and eye protection.</li>"
                "</ul>"
            )
            _proto_box(
                "<h4>7-Part Scientific Record Checklist (pp. 6–8)</h4>"
                "<ol>"
                "<li><b>Question / Purpose:</b> What are you trying to learn?</li>"
                "<li><b>Rationale:</b> Why does this variant/exon matter?</li>"
                "<li><b>Experimental Plan &amp; Controls:</b> Include WT, Mutant, NTC, (-) Lig, and (-) RT controls.</li>"
                "<li><b>What You Actually Did:</b> Log real-time deviations, temperatures, and reagent lots.</li>"
                "<li><b>Results &amp; Observations:</b> Record raw gel bands, colony counts, Nanodrop, and traces.</li>"
                "<li><b>Interpretation:</b> State what can and cannot be concluded from your controls.</li>"
                "<li><b>Next Step — and Why:</b> Define the immediate follow-up experiment.</li>"
                "</ol>"
            )

    elif cur == 2:
        default_gene = f"{reg['gene']} Exon {reg['exon_num']} ({reg['genome']})" if reg else (c.id if c else "BRCA1 Exon 16 (hg19)")
        default_vars = ", ".join(v.id for v in vs) if vs else "M1_CM043834, M2_CM064999, M3_CM990289"
        default_coords = (
            f"{reg['chrom']}:{reg['start'] + 1:,}-{reg['end']:,} ({reg['flank_bp']} bp flanks, {reg['strand']} strand)"
            if reg else "chr17:41,222,745-41,223,457 (250-500 bp flanking introns)"
        )
        with left_p:
            _page_header("Spread 2 · Protocol & Scientific Rationale (pp. 2–11)", 3)
            _proto_box(
                "<h4>Scientific Logic Framework (p. 3)</h4>"
                "<b>Observation -> Question -> Hypothesis -> Experiment -> Interpretation / Impact</b><br>"
                "Before starting any bench work, construct your logical argument across the 5 core questions:"
                "<ol>"
                "<li><b>What is known?</b> Gene, disease, molecular process, and existing literature on the variant.</li>"
                "<li><b>What is not known?</b> Does this coding/splice-region variant alter pre-mRNA exon recognition?</li>"
                "<li><b>Why does it matter?</b> ~26% of disease-causing missense/nonsense variants disrupt splicing regulatory elements (Sterne-Weiler et al. 2011).</li>"
                "<li><b>What are you going to test?</b> Hypothesis comparing Wild-Type vs. Mutant splicing reporters.</li>"
                "<li><b>How will your experiment address it?</b> Clone exon + flanks into <code>pACT7_SC14Mlu</code>, mutagenize, transfect, and measure inclusion by RT-PCR.</li>"
                "</ol>"
            )
            _proto_box(
                "<h4>UCSC Genome Browser Exon Extraction Rules (pp. 11–12)</h4>"
                "<ul>"
                f"<li>Locate your target exon in {_ext('UCSC Genome Browser (hg19)', 'https://genome.ucsc.edu/cgi-bin/hgGateway')} (or <code>hg38</code>).</li>"
                "<li>Expand the genomic window by <b>250–500 bp</b> of flanking intronic sequence on both the 5' and 3' ends.</li>"
                "<li>Verify gene strand polarity (<code>+</code> vs. <code>-</code> strand): minus-strand genes must be reverse-complemented into <code>5' -> 3'</code> sense pre-mRNA.</li>"
                f"<li>Keep exon bases in <b>UPPERCASE</b> and flanking introns in <b>lowercase</b>, and validate primers with {_ext('UCSC In-Silico PCR', 'https://genome.ucsc.edu/cgi-bin/hgPcr')} &amp; {_ext('UCSC BLAT', 'https://genome.ucsc.edu/cgi-bin/hgBlat')}.</li>"
                "</ul>"
                '<div class="nb-warn">Rule (p. 6): Do not start an experiment before thinking through what you intend to do and recording your plan.</div>'
            )
        with right_p:
            _page_header("Spread 2 · Construct Plan & Scientific Record", 4)
            d["s1_gene"] = st.text_input("Target Gene / Exon", value=_get(d, "s1_gene", default_gene), key="nb_s1_gene")
            d["s1_variants"] = st.text_input("Variant IDs (e.g., CM043834)", value=_get(d, "s1_variants", default_vars), key="nb_s1_vars")
            d["s1_coords"] = st.text_input("UCSC Flanking Coordinates (250–500 bp introns)", value=_get(d, "s1_coords", default_coords), key="nb_s1_coords")
            j1, j2 = st.columns(2)
            if j1.button("Open UCSC Workshop ->", key="nb_j_ucsc", use_container_width=True):
                st.switch_page(pages["b"])
            if j2.button("Open Sequence Workspace ->", key="nb_j_ws", use_container_width=True):
                st.switch_page(pages["workspace"])
            d["s1_question"] = st.text_area("1. Question / Purpose (What are you trying to learn?)", value=_get(d, "s1_question", ""), height=90, key="nb_s1_q")
            d["s1_rationale"] = st.text_area("2. Rationale (Why does this variant/exon matter?)", value=_get(d, "s1_rationale", ""), height=90, key="nb_s1_r")
            d["s1_plan"] = st.text_area("3. Experimental Plan & Controls (WT vs. Mutant, negative controls)", value=_get(d, "s1_plan", ""), height=90, key="nb_s1_p")
            missing = [lbl for lbl, val in [("Target Gene/Exon", d["s1_gene"]), ("Question/Purpose", d["s1_question"]), ("Experimental Plan", d["s1_plan"])] if not str(val).strip()]
            _gated_checkbox(d, "s1_done", "Mark Spread 2 (Rationale & Construct Design) Complete", missing)

    elif cur == 3:
        with left_p:
            _page_header("Spread 3 · Gradient PCR Wet-Lab Protocol (pp. 11–15)", 5)
            _proto_box(
                "<h4>1. Cloning Primer Architecture (p. 11)</h4>"
                "<ul>"
                "<li><b>5' Vector Overlap (15 bp):</b> Homologous to <code>pACT7_SC14Mlu</code> cut ends (Fwd: <code>CCAATAGAAACTGGG</code>, Rev: <code>TGTCTCCACATGCCC</code>).</li>"
                "<li><b>Restriction Site:</b> <code>NdeI (CATATG)</code> on Forward primer; <code>BglII (AGATCT)</code> on Reverse primer.</li>"
                "<li><b>Gene-Specific Footprint:</b> Anneals to flanking introns (~50–55% GC, avoid SINE/LINE repeats).</li>"
                "</ul>"
            )
            _proto_box(
                "<h4>2. Standard 25 uL Pilot PCR &amp; 12.5x Master Mix (p. 14)</h4>"
                "<ul>"
                f"<li><b>2.5 uL</b> 10X Taq Buffer &nbsp;|&nbsp; <b>0.5 uL</b> 10 mM dNTPs &nbsp;|&nbsp; <b>0.5 uL</b> {_ext('Titanium Taq DNA Polymerase (Takara Bio)', 'https://www.takarabio.com/products/pcr/taq-polymerases/titanium-taq-dna-polymerase')} (1 U/uL)</li>"
                "<li><b>0.5 uL</b> 10 uM Fwd Primer &nbsp;|&nbsp; <b>0.5 uL</b> 10 uM Rev Primer &nbsp;|&nbsp; <b>15.5 uL</b> ddH2O (20 uL mix/tube)</li>"
                "<li>Add <b>5 uL</b> genomic DNA template (5 ng/uL) or <b>5 uL ddH2O</b> for mandatory No-Template Control (NTC) at each temperature.</li>"
                "</ul>"
                "<h4>3. Gradient Program &amp; 1.0% TAE Gel Check (pp. 13–15)</h4>"
                "<ul>"
                "<li><b>95 C 1 min</b> -> 25–35 cycles of [<b>95 C 30s</b> | <b>50–65 C gradient 30s</b> | <b>75 C 30–60s</b> (1 min/kb rule)] -> <b>75 C 1 min</b>.</li>"
                "<li>Run on <b>1.0% agarose in 1X TAE</b> with DNA ladder (expect 0.6–1.5 kb band).</li>"
                "</ul>"
                '<div class="nb-warn">Safety: Wear gloves &amp; UV visor; use LONG-wavelength UV when excising bands to avoid DNA mutations.</div>'
            )
        with right_p:
            _page_header("Spread 3 · Master Mix Calculator & Bench Log", 6)
            d["s2_fwd"] = st.text_input("Forward Cloning Primer (15 bp overlap + NdeI + footprint)", value=_get(d, "s2_fwd", ss.get("fwd", "")), key="nb_s2_fwd")
            d["s2_rev"] = st.text_input("Reverse Cloning Primer (15 bp overlap + BglII + footprint)", value=_get(d, "s2_rev", ss.get("rev", "")), key="nb_s2_rev")
            p1, p2, p3 = st.columns(3)
            pols = ["Phusion HF", "Titanium Taq"]
            d["s2_pol"] = p1.selectbox("Polymerase", pols, index=pols.index(_get(d, "s2_pol", "Titanium Taq")), key="nb_s2_pol")
            d["s2_ta"] = float(p2.number_input("Optimized Ta (C)", 48.0, 72.0, float(_get(d, "s2_ta", 55.0)), 0.5, key="nb_s2_ta"))
            d["s2_kb"] = float(p3.number_input("Amplicon (kb)", 0.2, 5.0, float(_get(d, "s2_kb", 0.75)), 0.05, key="nb_s2_kb"))
            ext_sec = max(20, round(d["s2_kb"] * (30 if d["s2_pol"] == "Phusion HF" else 60)))
            st.caption(f"Extension time (1 min/kb Taq, 30 s/kb Phusion): **{ext_sec} sec** · 30 cycles")

            n_rxn = int(st.number_input("Master Mix Reactions (incl. NTC; +0.5x overage auto-added)", 1, 15, int(_get(d, "s2_nrxn", 12)), 1, key="nb_s2_nrxn"))
            d["s2_nrxn"] = n_rxn
            mult = n_rxn + 0.5
            if d["s2_pol"] == "Phusion HF":
                rows = [
                    ("2x Phusion HF Master Mix", 12.5, round(12.5 * mult, 2)),
                    ("10 uM Forward Primer", 0.5, round(0.5 * mult, 2)),
                    ("10 uM Reverse Primer", 0.5, round(0.5 * mult, 2)),
                    ("ddH2O", 6.5, round(6.5 * mult, 2)),
                ]
            else:
                rows = [
                    ("10x Titanium Taq Buffer", 2.5, round(2.5 * mult, 2)),
                    ("10 mM dNTPs", 0.5, round(0.5 * mult, 2)),
                    ("10 uM Forward Primer", 0.5, round(0.5 * mult, 2)),
                    ("10 uM Reverse Primer", 0.5, round(0.5 * mult, 2)),
                    ("Titanium Taq (1 U/uL)", 0.5, round(0.5 * mult, 2)),
                    ("ddH2O", 15.5, round(15.5 * mult, 2)),
                ]
            table_lines = "\n".join(f"{name:<24} | 1x: {x1:>5.2f} uL | {mult:.1f}x: {xm:>6.2f} uL" for name, x1, xm in rows)
            st.markdown(
                f'<div class="nb-calc-box"><b>{mult:.1f}x Master Mix (+0.5x pipetting overage)</b><pre style="margin:6px 0 0 0;">{table_lines}\nAliquot 20 uL mix + 5 uL template (or ddH2O NTC) per tube.</pre></div>',
                unsafe_allow_html=True,
            )
            d["s2_ntc"] = st.checkbox("0.6–1.5 kb band verified on 1.0% agarose gel & No-Template Control (ddH2O) clean", value=bool(_get(d, "s2_ntc", False)), key="nb_s2_ntc")
            if st.button("Verify in Primer Check ->", key="nb_j_pc", use_container_width=True):
                st.switch_page(pages["a"])
            missing = []
            if not str(d["s2_fwd"]).strip() or not str(d["s2_rev"]).strip():
                missing.append("Fwd & Rev primers")
            if not d["s2_ntc"]:
                missing.append("NTC gel verification")
            _gated_checkbox(d, "s2_done", "Mark Spread 3 (Cloning Primers & Gradient PCR) Complete", missing)

    elif cur == 4:
        with left_p:
            _page_header("Spread 4 · Vector Digest, In-Fusion & Transformation (pp. 16–19)", 7)
            _proto_box(
                "<h4>1. Vector Double Digest (50 uL, 37 C 1 hr or O/N) (p. 16)</h4>"
                "<ul>"
                f"<li><b>1.0 ug</b> <code>pACT7_SC14Mlu</code> + <b>5 uL</b> 10X NEB Buffer 3.1 + <b>1 uL</b> NdeI (10 U/uL) + <b>1 uL</b> BglII (10 U/uL) + <b>42 uL</b> ddH2O (verify buffer/methylation via {_ext('NEB Double Digest Finder', 'https://nebcloner.neb.com/#!/redigest')} &amp; {_ext('NEB Dam/Dcm &amp; CpG Methylation Chart', 'https://www.neb.com/en-us/tools-and-resources/selection-charts/dam-dcm-and-cpg-methylation')}).</li>"
                "<li>Run on 1% TAE gel -> expect <b>6,794 bp</b> backbone + <b>284 bp</b> stuffer (run uncut control).</li>"
                f"<li>{_ext('NucleoSpin Gel and PCR Clean-up Kit (Macherey-Nagel)', 'https://www.mn-net.com/NucleoSpin-Gel-and-PCR-Clean-up-Mini-kit-for-gel-extraction-or-PCR-clean-up-740609.50')}: wash &amp; dry silica membrane <b>twice</b>, chem-wipe ethanol from rim, spin 30s extra, elute in <b>30 uL</b> ddH2O, Nanodrop 1 uL.</li>"
                "</ul>"
                "<h4>2. High-Fidelity Phusion Insert PCR (25 uL, 30 cycles) (p. 17)</h4>"
                "<ul>"
                f"<li><b>12.5 uL</b> 2X {_ext('Phusion High-Fidelity PCR Master Mix with HF Buffer (NEB)', 'https://www.neb.com/en-us/products/m0531-phusion-high-fidelity-pcr-master-mix-with-hf-buffer')} + <b>5 uL</b> gDNA (5 ng/uL) + <b>0.5 uL</b> each 10 uM primer + <b>6.5 uL</b> ddH2O (+ NTC).</li>"
                "<li>Gel extract on 1% TAE gel, spin-column purify, elute in <b>15 uL</b> ddH2O, Nanodrop 1 uL.</li>"
                "</ul>"
            )
            _proto_box(
                "<h4>3. 1:2 In-Fusion Ligation &amp; Mix &amp; Go Transformation (pp. 18–19)</h4>"
                "<ul>"
                f"<li><b>10 uL Reaction (50 C, 15 min -> ice):</b> <b>2 uL</b> 5X {_ext('In-Fusion Snap Assembly / HD Cloning Kit (Takara Bio)', 'https://www.takarabio.com/products/cloning/in-fusion-cloning')} + <b>100 ng</b> vector + <b>1:2 molar ratio</b> insert (&lt;50 ng if &lt;0.5 kb; {_ext('Takara In-Fusion Molar Ratio Calculator', 'https://www.takarabio.com/learning-centers/cloning/in-fusion-cloning-tools/in-fusion-molar-ratio-calculator')}) + ddH2O to 10 uL.</li>"
                "<li><b>(-) Lig Control:</b> 200 ng linearized vector + 2 uL 5X Premix + ddH2O (no insert).</li>"
                "<li>Thaw Mix &amp; Go E. coli on ice, add <b>2 uL</b> In-Fusion reaction, plate on <b>LB + 75 ug/mL Amp</b>, incubate 37 C overnight.</li>"
                "</ul>"
            )
        with right_p:
            _page_header("Spread 4 · 1:2 In-Fusion Calculator & Transformation Log", 8)
            c1, c2 = st.columns(2)
            d["s3_vec_bp"] = int(c1.number_input("Linearized Vector (bp)", 1000, 20000, int(_get(d, "s3_vec_bp", 6794)), 10, key="nb_s3_vbp"))
            d["s3_ins_bp"] = int(c2.number_input("Purified Insert (bp)", 100, 5000, int(_get(d, "s3_ins_bp", 713)), 10, key="nb_s3_ibp"))
            c3, c4 = st.columns(2)
            d["s3_vec_conc"] = float(c3.number_input("Vector Nanodrop (ng/uL)", 0.0, 2000.0, float(_get(d, "s3_vec_conc", 50.0)), 1.0, key="nb_s3_vc"))
            d["s3_ins_conc"] = float(c4.number_input("Insert Nanodrop (ng/uL)", 0.0, 2000.0, float(_get(d, "s3_ins_conc", 25.0)), 1.0, key="nb_s3_ic"))

            vec_ng = 100.0
            raw_ins_ng = vec_ng * 2.0 * (d["s3_ins_bp"] / max(1, d["s3_vec_bp"]))
            ins_ng = min(50.0, raw_ins_ng) if d["s3_ins_bp"] < 500 else raw_ins_ng
            vec_ul = vec_ng / max(0.1, d["s3_vec_conc"]) if d["s3_vec_conc"] > 0 else 0.0
            ins_ul = ins_ng / max(0.1, d["s3_ins_conc"]) if d["s3_ins_conc"] > 0 else 0.0
            h2o_ul = max(0.0, 10.0 - 2.0 - vec_ul - ins_ul)
            st.markdown(
                f'<div class="nb-calc-box"><b>1:2 Vector:Insert In-Fusion Mix (10 uL @ 50 C, 15 min)</b><br>'
                f'5X In-Fusion HD Premix: 2.00 uL<br>'
                f'Linearized Vector (100 ng): {vec_ul:.2f} uL<br>'
                f'Purified Insert ({ins_ng:.1f} ng): {ins_ul:.2f} uL<br>'
                f'ddH2O to 10 uL: {h2o_ul:.2f} uL</div>',
                unsafe_allow_html=True,
            )
            d["s3_dig_ok"] = st.checkbox("Vector digest gel verified (6,794 bp backbone + 284 bp stuffer)", value=bool(_get(d, "s3_dig_ok", False)), key="nb_s3_dig_ok")
            d["s3_ins_ok"] = st.checkbox("Phusion insert PCR gel-extracted & double-washed (15 uL elution)", value=bool(_get(d, "s3_ins_ok", False)), key="nb_s3_ins_ok")
            d["s3_trans_notes"] = st.text_area("Transformation & Plate Notes (LB + 75 ug/mL Amp, 37 C O/N)", value=_get(d, "s3_trans_notes", ""), height=95, key="nb_s3_tnotes")
            missing = []
            if d["s3_vec_conc"] <= 0 or d["s3_ins_conc"] <= 0:
                missing.append("Vector & Insert Nanodrop > 0")
            if not d["s3_dig_ok"] or not d["s3_ins_ok"]:
                missing.append("Digest & Insert gel checkboxes")
            _gated_checkbox(d, "s3_done", "Mark Spread 4 (Digest, In-Fusion & Transformation) Complete", missing)

    elif cur == 5:
        with left_p:
            _page_header("Spread 5 · Miniprep, Fingerprinting & Maxiprep (pp. 20–22)", 9)
            _proto_box(
                "<h4>1. Colony Picking &amp; Master Plate (p. 20)</h4>"
                "<ul>"
                "<li>Touch <b>3–5 isolated colonies</b> with a sterile tip to an <b>LB + 75 ug/mL Amp</b> grid master plate (#1–#5), then drop tip into <b>3 mL LB/Amp</b> in 14 mL snap-cap tubes (37 C shaking O/N).</li>"
                "</ul>"
                f"<h4>2. {_ext('Zyppy Plasmid Miniprep Kit (Zymo Research)', 'https://www.zymoresearch.com/products/zyppy-plasmid-miniprep-kit')} — Steps 1–11 (pp. 20–21)</h4>"
                "<ul>"
                "<li>Pellet <b>600 uL–3 mL</b> culture (30s max speed), resuspend in <b>600 uL TE/ddH2O</b>.</li>"
                "<li>Add <b>100 uL 7X Lysis Buffer (Blue)</b>, invert 4–6x -> <b>clear blue</b> (no vortex, &lt;=2 min).</li>"
                "<li>Add <b>350 uL cold Neutralization Buffer (Yellow)</b>, invert until completely <b>yellow with precipitate</b>.</li>"
                "<li>Spin <b>11,000–16,000 x g for 2–4 min</b>; transfer supernatant to <b>Zymo-Spin IIN</b> column, spin <b>15s</b>.</li>"
                "<li>Add <b>200 uL Endo-Wash</b> (spin <b>30s</b>), then <b>400 uL Zyppy Wash</b> (spin <b>1 min</b>).</li>"
                "<li>Transfer to clean 1.5 mL tube, add <b>30 uL Zyppy Elution Buffer</b>, wait 1 min, spin <b>30s</b> -> Nanodrop.</li>"
                "</ul>"
                "<h4>3. Diagnostic Digest &amp; Sequencing (p. 21)</h4>"
                "<ul>"
                "<li>Fingerprint with <code>NdeI + BglII</code> on 1% agarose gel; Sanger-verify with <code>pGLO F</code> (<code>GGTTCGGCTTCTGGCGTGTGACCG</code>) &amp; <code>pGLO R</code> (<code>GGCCCACAAGTATCACTAAGCTCGC</code>).</li>"
                "</ul>"
                "<h4>4. 200 mL Qiagen Maxiprep Protocol (p. 22)</h4>"
                "<ul>"
                f"<li>Inoculate <b>2 mL starter culture</b> (LB/Amp, 2 hr) from confirmed master-plate clone -> transfer to <b>200 mL LB/Amp</b> in a <b>500 mL Erlenmeyer flask</b> (37 C shaking O/N) -> purify via {_ext('QIAGEN Plasmid Maxi Kit', 'https://www.qiagen.com/us/products/discovery-and-translational-research/dna-rna-purification/dna-purification/plasmid-dna/qiagen-plasmid-kits')}.</li>"
                "</ul>"
            )
        with right_p:
            _page_header("Spread 5 · Miniprep, Digest & Maxiprep QC Log", 10)
            t1, t2 = st.columns(2)
            d["s3_col_test"] = int(t1.number_input("Test Plate Colonies (LB+Amp)", 0, 5000, int(_get(d, "s3_col_test", 0)), 1, key="nb_s3_ct"))
            d["s3_col_neg"] = int(t2.number_input("(-) Lig Control Colonies", 0, 5000, int(_get(d, "s3_col_neg", 0)), 1, key="nb_s3_cn"))
            if d["s3_col_test"] > d["s3_col_neg"]:
                st.success("Test colony count exceeds (-) Lig control. Ready to pick 3–5 colonies for miniprep.")
            elif d["s3_col_test"] > 0 or d["s3_col_neg"] > 0:
                st.warning("(-) Lig background >= test colonies; verify vector digest completeness.")
            m1, m2 = st.columns(2)
            d["s5m_mini_conc"] = float(m1.number_input("Zyppy Miniprep (ng/uL)", 0.0, 2000.0, float(_get(d, "s5m_mini_conc", 0.0)), 5.0, key="nb_s5m_mc"))
            d["s5m_a260_280"] = float(m2.number_input("Miniprep A260/A280", 0.0, 3.0, float(_get(d, "s5m_a260_280", 1.85)), 0.05, key="nb_s5m_a260"))
            d["s3_digest"] = st.text_input("Diagnostic Digest Bands Observed (bp)", value=_get(d, "s3_digest", ""), key="nb_s3_dig")
            d["s3_seq_status"] = st.selectbox(
                "pGLO F / pGLO R Sanger Sequencing Status",
                ["Pending", "Verified (100% Match)", "Failed / Repeat"],
                index=["Pending", "Verified (100% Match)", "Failed / Repeat"].index(_get(d, "s3_seq_status", "Pending")),
                key="nb_s3_seq",
            )
            d["s5m_starter"] = st.checkbox("2 mL Starter Culture (LB/Amp, 2 hr) inoculated from confirmed master-plate clone", value=bool(_get(d, "s5m_starter", False)), key="nb_s5m_st")
            d["s5m_maxi_cult"] = st.checkbox("200 mL LB/Amp Culture (500 mL flask, 37 C O/N) & Qiagen Maxiprep purified", value=bool(_get(d, "s5m_maxi_cult", False)), key="nb_s5m_mcult")
            d["s5m_maxi_conc"] = float(st.number_input("Final Maxiprep Concentration (ng/uL)", 0.0, 10000.0, float(_get(d, "s5m_maxi_conc", 0.0)), 25.0, key="nb_s5m_mconc"))
            if st.button("Simulate Digest in Workspace ->", key="nb_j_dig", use_container_width=True):
                st.switch_page(pages["workspace"])
            missing = []
            if d["s3_col_test"] <= d["s3_col_neg"]:
                missing.append("Test colonies > (-) Lig")
            if d["s5m_mini_conc"] <= 0:
                missing.append("Zyppy Miniprep Nanodrop > 0")
            if d["s3_seq_status"] != "Verified (100% Match)":
                missing.append("pGLO F/R sequencing verified")
            _gated_checkbox(d, "s5m_done", "Mark Spread 5 (Miniprep, Fingerprinting & Maxiprep) Complete", missing)

    elif cur == 6:
        with left_p:
            _page_header("Spread 6 · Two-Step Overlap Extension Mutagenesis (pp. 23–24)", 11)
            _proto_box(
                "<h4>Step 1: PCR #1 — Mutant Fragment Generation (25 uL)</h4>"
                "<ul>"
                "<li><b>Fragment AB:</b> Fwd WT flanking primer + Rev mutant primer.</li>"
                "<li><b>Fragment CD:</b> Fwd mutant primer + Rev WT flanking primer.</li>"
                "<li><b>Reaction:</b> <b>12.5 uL</b> 2X Phusion Master Mix + <b>0.5 uL</b> each primer (10 uM) + <b>5 uL</b> WT plasmid (~5 ng/uL) + <b>6.5 uL</b> ddH2O.</li>"
                "<li>Run on 1% agarose gel, then gel-extract and column-purify both fragments.</li>"
                "</ul>"
                "<h4>Step 2: PCR #2 — Full-Length Overlap Extension (25 uL)</h4>"
                "<ul>"
                "<li>Combine purified <b>Fragment AB + Fragment CD</b> (~20–30 ng/uL each) + <b>0.5 uL</b> each WT flanking primer + <b>12.5 uL</b> 2X Phusion Master Mix (ddH2O to 25 uL).</li>"
                "<li><b>Cycling:</b> 95 C 1 min -> 30x [<b>95 C 30s</b> | <b>Ta C 30s + 15s/kb</b> | <b>72 C 30s</b>] -> 72 C 1 min.</li>"
                f"<li>Gel-purify full-length <b>Fragment AD</b>, In-Fusion clone into <code>pACT7_SC14Mlu</code>, transform, miniprep, digest-check, sequence-verify, and {_ext('ZymoPURE II Plasmid Midiprep Kit (Zymo Research)', 'https://www.zymoresearch.com/products/zymopure-ii-plasmid-midiprep-kit')}.</li>"
                "</ul>"
            )
        with right_p:
            _page_header("Spread 6 · Mutagenesis Bench Log & Mutant QC", 12)
            if st.button("Design Mutagenesis Primers ->", key="nb_j_mut", use_container_width=True):
                st.switch_page(pages["b"])
            methods = ["Overlap Extension (PCR #1 + #2)", "QuikChange (Complementary Primers)"]
            d["s4_method"] = st.selectbox("Mutagenesis Strategy", methods, index=methods.index(_get(d, "s4_method", methods[0])), key="nb_s4_meth")
            d["s4_ta"] = float(st.number_input("Optimized Mutagenesis Ta (C)", 48.0, 75.0, float(_get(d, "s4_ta", 60.0)), 0.5, key="nb_s4_ta"))
            d["s4_pcr1"] = st.checkbox("PCR #1 (AB & CD fragments) gel-extracted & purified", value=bool(_get(d, "s4_pcr1", False)), key="nb_s4_p1")
            d["s4_pcr2"] = st.checkbox("PCR #2 (Full-length AD) gel-purified & In-Fusion cloned", value=bool(_get(d, "s4_pcr2", False)), key="nb_s4_p2")
            d["s4_notes"] = st.text_area("PCR #1 / PCR #2 or QuikChange Notes", value=_get(d, "s4_notes", ""), height=80, key="nb_s4_notes")

            mut_list = ss.get("mutants") or []
            var_ids = [vid for vid, _ in mut_list] or [v.id for v in vs]
            if not var_ids:
                st.info("No mutants generated yet. Use Designer -> 2. Mutagenesis primers to generate mutant plasmids.")
            mut_records = d.setdefault("s4_mut_records", {})
            any_verified = False
            for vid in var_ids:
                rec = mut_records.setdefault(vid, {"yield": 0.0, "seq_ok": False})
                mc1, mc2 = st.columns([1.2, 1.0])
                rec["yield"] = float(mc1.number_input(f"{vid} Miniprep (ng/uL)", 0.0, 2000.0, float(rec.get("yield", 0.0)), 5.0, key=f"nb_mut_y_{vid}"))
                rec["seq_ok"] = mc2.checkbox("Seq Verified", value=bool(rec.get("seq_ok", False)), key=f"nb_mut_s_{vid}")
                if rec["seq_ok"]:
                    any_verified = True
            missing = []
            if not var_ids:
                missing.append("At least 1 mutant designed")
            elif not any_verified:
                missing.append("At least 1 mutant sequence-verified")
            _gated_checkbox(d, "s4_done", "Mark Spread 6 (Site-Directed Mutagenesis) Complete", missing)

    elif cur == 7:
        with left_p:
            _page_header("Spread 7 · Transfection, RNA/cDNA & RT-PCR (pp. 25–27)", 13)
            _proto_box(
                f"<h4>1. {_ext('Lipofectamine 2000 Transfection Reagent &amp; Protocol (Thermo Fisher)', 'https://www.thermofisher.com/us/en/home/references/protocols/cell-culture/transfection-protocol/lipofectamine-2000.html')} (6-well, HeLa / HEK293, 90–95% confluent)</h4>"
                "<ul>"
                "<li><b>Tube A:</b> 250 uL Opti-MEM + <b>5 uL</b> Lipofectamine 2000 (2 uL/ug DNA), mix gently, <b>5 min RT</b>.</li>"
                "<li><b>Tube B:</b> <b>2.5 ug</b> plasmid DNA in 250 uL Opti-MEM.</li>"
                "<li>Combine A + B (500 uL total), incubate <b>30 min RT</b>. Replace well media with 1.5 mL serum-free DMEM, add 500 uL complexes, incubate <b>37 C CO2 5 hr</b>, then replace with 2 mL complete media (10% FCS) for <b>12–48 hr</b>.</li>"
                "</ul>"
                "<h4>2. Tri-Reagent RNA Harvest &amp; Two-Step cDNA Synthesis</h4>"
                "<ul>"
                f"<li>Harvest with <b>750 uL</b> Tri-Reagent LS + {_ext('Direct-zol RNA Miniprep Kit (Zymo Research)', 'https://www.zymoresearch.com/products/direct-zol-rna-miniprep-kits')}.</li>"
                "<li><b>Anneal:</b> 500 ng RNA + 2 uL random primers (15.7 uL total, <b>65 C 10 min</b>).</li>"
                "<li><b>RT Mix (+4.3 uL):</b> 2 uL 10X RT buffer + 0.8 uL 10 mM dNTPs + 1 uL MultiScribe RT + 0.5 uL SUPERase Inhibitor (<b>25 C 10m -> 37 C 120m -> 85 C 5m</b>). Dilute cDNA <b>1:100</b>.</li>"
                "</ul>"
                "<h4>3. Endpoint RT-PCR (20 uL) &amp; (-) RT Control</h4>"
                "<ul>"
                "<li><b>10 uL</b> 1:100 cDNA + <b>2 uL</b> 10X TiTaq Buffer + <b>0.8 uL</b> 10 mM dNTPs + <b>0.6 uL</b> Fwd + <b>0.6 uL</b> Rev (<code>pGLO F/R</code> or <code>Globin F/R</code>) + <b>0.5 uL</b> TiTaq + <b>5.8 uL</b> ddH2O (+ mandatory <b>(-) RT</b> RNA-only control).</li>"
                "<li>Run on 1–2% agarose gel to quantify Included vs. Skipped isoforms.</li>"
                "</ul>"
            )
        with right_p:
            _page_header("Spread 7 · Assay Data, Reflection & Export", 14)
            c1, c2, c3 = st.columns(3)
            cells = ["HeLa", "HEK293"]
            d["s5_cell"] = c1.selectbox("Cell Line", cells, index=cells.index(_get(d, "s5_cell", "HeLa")), key="nb_s5_cell")
            d["s5_confl"] = c2.text_input("Confluence", value=_get(d, "s5_confl", "90-95%"), key="nb_s5_conf")
            d["s5_dna_ug"] = float(c3.number_input("DNA (ug)", 0.5, 10.0, float(_get(d, "s5_dna_ug", 2.5)), 0.5, key="nb_s5_dna"))
            r1, r2 = st.columns(2)
            d["s5_rna_conc"] = float(r1.number_input("Purified RNA Yield (ng/uL)", 0.0, 5000.0, float(_get(d, "s5_rna_conc", 0.0)), 10.0, key="nb_s5_rna"))
            d["s5_primers"] = r2.selectbox("Endpoint RT-PCR Primers", ["pGLO F / pGLO R", "Globin F / Globin R"],
                                           index=["pGLO F / pGLO R", "Globin F / Globin R"].index(_get(d, "s5_primers", "pGLO F / pGLO R")), key="nb_s5_pr")
            d["s5_neg_rt"] = st.checkbox("cDNA Synthesis (500 ng RNA) & (-) RT Negative Control Verified Clean", value=bool(_get(d, "s5_neg_rt", False)), key="nb_s5_nrt")
            d["s5_bands"] = st.text_input("Observed RT-PCR Gel Bands (Included vs. Skipped bp)", value=_get(d, "s5_bands", ""), key="nb_s5_bands")
            if st.button("Compare in Splicing Analysis ->", key="nb_j_spl", use_container_width=True):
                st.switch_page(pages["b"])
            d["s5_did"] = st.text_area("4. What You Actually Did (deviations, reagent lots)", value=_get(d, "s5_did", ""), height=60, key="nb_s5_did")
            d["s5_results"] = st.text_area("5. Results & Observations (gel bands, WT vs. mutant shifts)", value=_get(d, "s5_results", ""), height=60, key="nb_s5_res")
            d["s5_interp"] = st.text_area("6. Interpretation (what can and cannot be concluded)", value=_get(d, "s5_interp", ""), height=60, key="nb_s5_int")
            d["s5_next"] = st.text_area("7. Next Step — and Why", value=_get(d, "s5_next", ""), height=60, key="nb_s5_nxt")
            missing = []
            if d["s5_rna_conc"] <= 0:
                missing.append("Purified RNA yield")
            if not d["s5_neg_rt"]:
                missing.append("(-) RT control verified")
            if not str(d["s5_results"]).strip():
                missing.append("Results & Observations")
            _gated_checkbox(d, "s5_done", "Mark Spread 7 (Transfection & RT-PCR) Complete", missing)

            md_text = export_notebook_markdown(ss, ss.get("active_profile", "Default Workspace"))
            e1, e2 = st.columns(2)
            e1.download_button("Export Notebook (.md)", md_text.encode("utf-8"), "cure_lab_notebook.md", "text/markdown", use_container_width=True)
            e2.download_button("Export Notebook (.txt)", md_text.encode("utf-8"), "cure_lab_notebook.txt", "text/plain", use_container_width=True)

    # Clear turn flag after rendering the spread
    ss.notebook_just_turned = False

    # Bottom Flip-Book Page Turn Controls
    f1, f2, f3 = st.columns([1.2, 2.6, 1.2])
    if f1.button("<- Previous Spread", disabled=cur <= 1, key="nb_prev", use_container_width=True):
        _turn_to(cur - 1)
    f2.markdown(f'<div style="text-align:center;font-family:JetBrains Mono,monospace;font-size:.8rem;color:#7E8FA6;padding-top:6px;">Pages {cur * 2 - 1}–{cur * 2} of 14</div>', unsafe_allow_html=True)
    if f3.button("Next Spread ->", disabled=cur >= 7, key="nb_next", use_container_width=True):
        _turn_to(cur + 1)
