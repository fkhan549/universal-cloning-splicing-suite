"""Home page and tool switcher (HUD layout). Run with:  streamlit run app.py"""
from pathlib import Path
import urllib.parse

import pandas as pd
import streamlit as st

from core import annotate, map_component, mutagenesis, ncbi, notebook, parser, profiles, sanger_qc, spellchecker, splicing_sim, splicing_track, theme, ucsc, ui

_ASSETS = Path(__file__).resolve().parent / "assets"
_favicon_path = _ASSETS / "CURElogo.svg"
_page_icon = (
    f"data:image/svg+xml,{urllib.parse.quote(_favicon_path.read_text(encoding='utf-8'))}"
    if _favicon_path.is_file()
    else None
)
_FALLBACK_LOGO_SVG = (
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="-2 -4 160 66" width="160" height="66" '
    'style="overflow:visible;display:block;">'
    '<path d="M 41.4 16.6 A 19 19 0 0 1 41.4 43.4" fill="none" stroke="#3B4D6B" stroke-width="7.5" stroke-linecap="round"/>'
    '<path d="M 41.4 43.4 A 19 19 0 1 1 41.4 16.6" fill="none" stroke="#1FB6C1" stroke-width="8.5" stroke-linecap="round"/>'
    '<line x1="37.4" y1="20.6" x2="45.4" y2="12.6" stroke="#D9822B" stroke-width="3.5" stroke-linecap="round"/>'
    '<line x1="37.4" y1="39.4" x2="45.4" y2="47.4" stroke="#D9822B" stroke-width="3.5" stroke-linecap="round"/>'
    '<text x="58" y="36.5" fill="#F1F5F9" font-family="Inter, SF Pro Display, system-ui, sans-serif" '
    'font-weight="800" font-size="25" letter-spacing="1.5">URE</text>'
    '<text x="59.5" y="49" fill="#1FB6C1" font-family="JetBrains Mono, monospace" '
    'font-weight="700" font-size="8.5" letter-spacing="3.2">RNA LAB</text></svg>'
)
_logo_path = _ASSETS / "cure_logo.svg"
_logo_svg = _logo_path.read_text(encoding="utf-8") if _logo_path.is_file() else _FALLBACK_LOGO_SVG
_logo_uri = f"data:image/svg+xml;utf8,{urllib.parse.quote(_logo_svg)}"
st.set_page_config(page_title="CURE", page_icon=_page_icon, layout="wide")

SAMPLE_VARIANTS = "\n".join([
    "M1_CM043834,TCCATGGTGGTGTCTGGCCTGACCCCAGAA(G-T)AATTTgtgagtgtatccatatgtatctccc,HGMD CM043834 in BRCA1 exon 16. ESE impact is scored in the Splicing tab (Step 5).",
    "M2_CM064999,GGAATCAGCCTCTTCTCTGATGACCCTGAA(T-C)CTGATCCTTCTGAAGACAGAGCCCCAGAGT,HGMD CM064999 in BRCA1 exon 16. ESE impact is scored in the Splicing tab (Step 5).",
    "M3_CM990289,tcccattcctttcagAGGGAACCCCTTACC(T-C)GGAATCTGGAATCAGCCTCTTCTCTGATGA,HGMD CM990289 in BRCA1 exon 16. ESE impact is scored in the Splicing tab (Step 5).",
])
LAB_FWD = "CCAATAGAAACTGGGCATATGTCTTAACAGAGACCAGAACTTTGTA"
LAB_REV = "TGTCTCCACATGCCCAGATCTGCCTTCTGGGGAATAAAACTATAC"

for k, d in {"construct": None, "meta": None, "variants": [], "report": [], "errors": [], "fetched": {},
             "preset": "Slate Cyan", "mut_result": None, "mutants": [], "ucsc_region": None,
             "ucsc_fwd_range": None, "ucsc_rev_range": None,
             "sc_mp": "", "sc_cl": "", "sc_sent_notice": False, "sc_autorun": False,
             "active_profile": profiles.DEFAULT_PROFILE, "profile_loaded": False,
             "nb_spread": 1, "nb_data": {}}.items():
    st.session_state.setdefault(k, d)
for k, v in zip(("bg", "ac", "tx"), theme.PRESETS["Slate Cyan"]):
    st.session_state.setdefault(k, v)
if not st.session_state.profile_loaded:
    profiles.load_profile(st.session_state.active_profile, st.session_state)
    st.session_state.profile_loaded = True


def apply_preset():
    for k, v in zip(("bg", "ac", "tx"), theme.PRESETS[st.session_state.preset]):
        st.session_state[k] = v


def colors():
    return dict(bg=st.session_state.bg, ac=st.session_state.ac, tx=st.session_state.tx)


def hud(label):
    st.markdown(f'<div class="hud">{label.upper()}</div>', unsafe_allow_html=True)


def get_entry(upload, role):
    if upload:
        return parser.load_sequences(upload.name, upload.getvalue())[0]
    return st.session_state.fetched.get(role)


def set_sample():
    st.session_state.vtext = SAMPLE_VARIANTS


def set_lab_primers():
    st.session_state.fwd, st.session_state.rev = LAB_FWD, LAB_REV


def fail_card(msg, check="Problem"):
    ui.show_cards([dict(check=check, status="fail", msg=msg)])


# ---------------- Home ----------------
def home():
    st.markdown(
        f'<div class="cure-hero-logo"><img src="{_logo_uri}" alt="CURE RNA Lab" /></div>',
        unsafe_allow_html=True,
    )
    st.caption("Cloning, QC & Splicing Suite — Plan, check, and analyze cloning constructs, primers, and splicing variants.")
    cards = [("Sequence Workspace", "Load plasmids, assemble constructs in silico, and map variants.", "workspace"),
             ("Primer Check", "Check primers, cloning junctions, insert orientation, and reading frame before ordering.", "a"),
             ("Designer", "Fetch UCSC exons, design cloning/mutagenesis primers, and model minigene splicing.", "b"),
             ("Lab Notebook", "Flip through experimental spreads, log optimized PCR and cloning parameters, and jump directly to design tools.", "c")]
    for col, (title, text, key) in zip(st.columns(4), cards):
        with col:
            if st.button(f"**{title}**\n{text}\n\n*Open →*", key=f"card_{key}", use_container_width=True):
                st.switch_page(PAGES[key])


# ---------------- Workspace ----------------
def inputs_form():
    ss = st.session_state
    try:
        if st.toggle("Import from NCBI by accession (needs internet)", key="ncbi_on"):
            c1, c2, c3 = st.columns(3)
            email = c1.text_input("Your email (NCBI requires one)")
            acc = c2.text_input("Accession, for example NM_007294")
            role = c3.selectbox("Use the record as", ["construct", "vector", "insert"])
            if st.button("Fetch from NCBI"):
                ss.fetched[role] = parser.load_sequences("ncbi.gb", ncbi.fetch_genbank(acc, email))[0]
                st.success(f"Fetched {acc} and set it as the {role}.")
        path = st.radio("Where does your construct come from?",
                        ["Path 1: a finished plasmid file", "Path 2: a vector plus an insert (build it here)"])
        types = ["xdna", "gb", "gbk", "dna", "fasta", "fa"]
        if path.startswith("Path 1"):
            e = get_entry(st.file_uploader("Plasmid file", type=types), "construct")
            if e and (ss.construct is None or ss.construct.id != e.id):
                ss.construct, ss.meta, ss.variants, ss.report, ss.errors = e, None, [], [], []
                st.rerun()
        else:
            sample_dir = Path(__file__).resolve().parent / "sample_data"
            vec_file = st.file_uploader("Vector backbone", type=types, key="vec")
            vec_sample = sample_dir / "pACT7_SC14Mlu.xdna"
            if vec_sample.is_file() and st.button("Load sample vector (pACT7_SC14Mlu.xdna)", key="load_sample_vec"):
                ss.fetched["vector"] = parser.load_sequences(vec_sample.name, vec_sample.read_bytes())[0]
            vec = get_entry(vec_file, "vector")

            inf = st.file_uploader("Insert or PCR template", type=types + ["txt"], key="ins")
            ins_sample = sample_dir / "BRCA1_insert.fasta"
            if ins_sample.is_file() and st.button("Load sample insert (BRCA1_insert.fasta)", key="load_sample_ins"):
                ss.fetched["insert"] = parser.load_sequences(ins_sample.name, ins_sample.read_bytes())[0]
            ins_paste = st.text_area("Or paste insert sequence (uppercase exons / lowercase introns)", key="ins_text", height=90)
            ins = get_entry(inf, "insert")
            if not inf and ins_paste.strip():
                raw_txt = ins_paste.strip()
                if not raw_txt.startswith(">"):
                    raw_txt = f">pasted_insert\n{raw_txt}"
                ins = parser.load_sequences("pasted_insert.fasta", raw_txt.encode())[0]

            mode = st.radio("Cloning method", ["In-Fusion / Homology Overlap", "Directional (two enzymes)", "Single enzyme"], horizontal=True)
            infusion, direct = mode.startswith("In-Fusion"), mode.startswith("Dir")
            names = list(parser.ENZYMES)
            c1, c2 = st.columns(2)
            e5 = c1.selectbox("5' enzyme (cuts the vector)", names, index=names.index("NdeI" if infusion or direct else "MluI"), key=f"e5_{mode}")
            e3 = c2.selectbox("3' enzyme (cuts the vector)", names, index=names.index("BglII" if infusion else "BamHI"),
                              disabled=not (infusion or direct), key=f"e3_{mode}")
            if infusion:
                st.caption("With In-Fusion the vector is cut but your PCR product is not. Enzyme sites inside the insert are therefore allowed (you will see a note). "
                           "The 5' tail of each primer must copy the end of the cut vector.")
            st.button("Load lab In-Fusion primers", on_click=set_lab_primers)
            fwd = st.text_input("Forward primer, 5' to 3' (include the tail)", key="fwd")
            rev = st.text_input("Reverse primer, 5' to 3' (include the tail)", key="rev")
            if st.button("Assemble construct", type="primary", disabled=not (vec and ins)):
                nm = f"{vec.id[:20]}+{ins.id[:20]}"
                if infusion:
                    res = parser.assemble_infusion(vec, ins.raw, e5, e3, fwd, rev, nm)
                elif direct:
                    res = parser.assemble_directional(vec, ins.raw, e5, e3, fwd, rev, nm)
                else:
                    res = parser.assemble_construct(vec, ins.raw, e5, nm)
                res[2]["insert_name"] = inf.name if inf else ins.id
                ss.construct, ss.report, ss.meta = res
                ss.variants, ss.errors = [], []
                st.rerun()
    except parser.SeqError as err:
        ss.errors = [str(err)]
        fail_card(str(err))
    if ss.construct:
        st.divider()
        st.selectbox("Reading frame for variant effects (bases after the insert start where the first codon begins)",
                     ["Unknown", "+0", "+1", "+2"], key="frame")
        st.button("Load sample (BRCA1 exon 16 variants M1, M2, M3)", on_click=set_sample)
        text = st.text_area("Variants, one per line: name,DNA around the change,optional note   (or name,415G>T)", key="vtext", height=110)
        up = st.file_uploader("Or upload a variants file (.csv)", type=["csv", "txt"])
        if up:
            text = up.getvalue().decode()
        if st.button("Find variants in the construct"):
            ss.variants, ss.errors = parser.parse_variant_text(text, ss.construct)
            st.rerun()


def variant_rows(c, vs, meta):
    fr = st.session_state.get("frame", "Unknown")
    frame = None if fr == "Unknown" else int(fr[1])
    ins = (meta or {}).get("insert_start")
    return [dict(id=v.id, position=v.pos + 1, change=f"{v.ref or '-'} > {v.alt or '-'}", strand=v.found_on,
                 effect=annotate.classify(c, v, frame, ins), note=v.note) for v in vs]


def variant_table(rows, full=True):
    heads = [("Variant", "The name you gave this variant."),
             ("Position", "Where the change sits, counting from 1 at the start of the construct."),
             ("Change", "The original base, then the new base. A dash means a base is missing (insertion or deletion).")]
    if full:
        heads += [("Effect", "What the change does to the protein: silent (same amino acid), missense (different amino acid) or nonsense (stop codon). "
                             "Needs a reading frame."),
                  ("Note", "Your own note for this variant.")]
    ui.show_table(heads, [[r["id"], f"{r['position']:,}", r["change"]] + ([r["effect"], r["note"]] if full else []) for r in rows])


def qc_rows(c, meta, ss):
    rows = [dict(check="Problem", status="fail", msg=e) for e in ss.errors]
    rows.append(dict(check="Construct", status="pass", msg=f"{c.id} is loaded ({len(c.seq):,} bases).") if c else
                dict(check="Construct", status="warning", msg="No construct yet. Load a plasmid, or build one from a vector and insert, in the Inputs panel on the left."))
    for lv, m in ss.report:
        rows.append(dict(check="Cloning step", status="pass" if lv in ("pass", "info") else lv, msg=m))
    if c:
        rows.append(dict(check="Variants", status="pass", msg=f"{len(ss.variants)} variant(s) were each found exactly once in the construct.") if ss.variants else
                    dict(check="Variants", status="warning", msg="No variants located yet. Open the Inputs panel and press Find variants in the construct."))
        if ss.variants and ss.get("frame", "Unknown") == "Unknown":
            rows.append(dict(check="Variant effects", status="warning", msg="Choose a reading frame in the Inputs panel to see whether each variant is silent, missense or nonsense."))
    return ui.order_rows(rows)


def workspace():
    ss, col = st.session_state, colors()
    c, meta, vs = ss.construct, ss.meta, ss.variants
    left, right = st.columns([1.35, 1.3])
    with left, st.container(border=True):
        hud("Plasmid map")
        if c:
            map_component.render_map(c, vs, meta, col, height=680)
        else:
            st.info("Open the Inputs panel below to load a construct.")
        with st.expander("Inputs & Variants", expanded=c is None):
            inputs_form()
    with right:
        t1, t2 = st.columns(2)
        with t1, st.container(border=True):
            hud("Construct & variant map")
            if c:
                ins_len = (meta["insert_end"] - meta["insert_start"]) if meta else 0
                seq = c.seq[meta["insert_start"]:meta["insert_end"]] if meta else c.seq
                gc = 100 * sum(seq.count(x) for x in "GC") / max(len(seq), 1)
                m1, m2 = st.columns(2)
                m1.metric("Total bp", f"{len(c.seq):,}")
                m2.metric("Insert bp", f"{ins_len:,}" if meta else "-")
                m1.metric("Direction", "Forward" if meta else "-")
                m2.metric("GC %", f"{gc:.1f}")
                if vs:
                    variant_table(variant_rows(c, vs, meta), full=False)
            else:
                st.caption("No construct loaded.")
        with t2, st.container(border=True):
            hud("QC & system status")
            rows = qc_rows(c, meta, ss)
            n, ok = len(rows), sum(r["status"] == "pass" for r in rows)
            fails, warns = sum(r["status"] == "fail" for r in rows), sum(r["status"] == "warning" for r in rows)
            st.progress(ok / n, text=f"{ok} of {n} checks passed")
            st.caption(f"{fails} error(s), {warns} warning(s)")
            ui.show_cards(rows[:3])
            if n > 3:
                with st.expander(f"Show all {n} checks", expanded=False):
                    ui.show_cards(rows)
        with st.container(border=True):
            hud("Sequence & motif telemetry")
            tabs = st.tabs(["Features", "Variants", "Enzyme sites", "Splicing motifs"])
            if c:
                with tabs[0]:
                    ui.feature_table(c.features)
                with tabs[1]:
                    if vs:
                        variant_table(variant_rows(c, vs, meta))
                    else:
                        st.caption("No variants located yet.")
                with tabs[2]:
                    ins_span = (
                        (meta["insert_start"], meta["insert_end"])
                        if meta and "insert_start" in meta and "insert_end" in meta
                        else next(((f["start"], f["end"]) for f in c.features if f.get("label") == "insert"), None)
                    )
                    ec1, ec2 = st.columns([2.2, 1.0])
                    enz_set = ec1.radio(
                        "Enzyme library",
                        ["Standard Cloning (~70)", "Core MCS (25)", "All Commercial NEB"],
                        horizontal=True,
                        key="enz_table_mode",
                    )
                    ins_only = ec2.checkbox("Insert only", value=False, disabled=ins_span is None, key="enz_ins_only")
                    enz_mode = "standard" if enz_set.startswith("Standard") else ("core" if enz_set.startswith("Core") else "all")
                    scanned = annotate.scan_restriction_sites(
                        c.seq,
                        c.circular,
                        mode=enz_mode,
                        insert_span=ins_span,
                    )
                    if ins_only and ins_span is not None:
                        scanned = [s for s in scanned if s["in_insert"]]
                    ui.show_table(
                        [
                            ("Enzyme", "The commercial restriction enzyme that recognizes this DNA motif."),
                            ("Recognition Site", "The 5' to 3' DNA sequence recognized by the enzyme."),
                            ("Cut Position", "The 1-based top-strand cut coordinate in the construct."),
                            ("Overhang", "Type of DNA end left after cleavage: 5' overhang, 3' overhang, or Blunt."),
                            ("Region", "Whether the site sits inside your cloned insert or the vector backbone."),
                            ("Frequency", "Unique (cuts once in the construct) or Multiple."),
                        ],
                        [
                            [
                                s["name"],
                                s["site"],
                                f"{s['pos'] + 1:,}",
                                s["overhang"],
                                "Insert" if s["in_insert"] else "Vector",
                                "Unique" if s["unique"] else "Multiple",
                            ]
                            for s in scanned
                        ],
                    )
            with tabs[3]:
                st.caption("Splicing motif curves arrive in a later step.")


# ---------------- Tool A (Primer Check) ----------------
def spellcheck():
    ss = st.session_state
    c, meta = ss.construct, ss.meta
    st.title("Primer Check")
    st.caption("Check your primers, junctions, insert direction and reading frame before you order oligos.")
    if ss.pop("sc_sent_notice", False):
        st.success("Loaded generated mutagenesis primers into Primer Check.")
    if not c:
        st.info("Load or build a construct in the Sequence Workspace first.")
        return
    left, right = st.columns([1, 1.6])
    with left, st.container(border=True):
        hud("Inputs")
        st.write(f"Construct: **{c.id}** ({len(c.seq):,} bases)")
        st.selectbox("Reading frame", ["Auto", "+0", "+1", "+2"], key="sc_frame",
                     help="Auto uses an annotated coding sequence, or else the ATG inside an NdeI site next to the insert.")
        cl = st.text_area("Extra cloning primers (name,sequence on each line). Primers used in the Workspace are included automatically.", key="sc_cl", height=80)
        mp = st.text_area("Mutagenesis primers (name,sequence on each line; list forward, then reverse)", key="sc_mp", height=110)
        run = st.button("Run checks", type="primary")
    with right:
        autorun = ss.pop("sc_autorun", False)
        if not (run or autorun):
            st.info("Press Run checks.")
            return
        primers = dict((meta or {}).get("primers", {}))
        primers.update(spellchecker.parse_primers(cl))
        tmpl = (meta or {}).get("template", c.seq)
        groups = {
            "1. Primer binding and tails": spellchecker.audit_primers(primers, tmpl, (meta or {}).get("enzymes", ()), (meta or {}).get("method"))
            if primers else [dict(check="Primers", status="warning", msg="No cloning primers were given.")],
            "2. Insert direction and junctions": spellchecker.check_cloning(c, meta),
            "3. Reading frame and early stops": spellchecker.check_frame(c, meta, ss.sc_frame),
        }
        mprimers = spellchecker.parse_primers(mp)
        groups["4. Mutagenesis primers"] = (spellchecker.check_mutagenesis(c, mprimers, ss.variants) if mprimers
                                            else [dict(check="Mutagenesis primers", status="warning", msg="None pasted yet.")])
        allr = [r for v in groups.values() for r in v]
        ok = sum(r["status"] == "pass" for r in allr)
        with st.container(border=True):
            hud("Summary")
            st.progress(ok / len(allr), text=f"{ok} of {len(allr)} checks passed")
            st.caption(f"{sum(r['status'] == 'fail' for r in allr)} error(s), {sum(r['status'] == 'warning' for r in allr)} warning(s)")
        for title, rs in groups.items():
            with st.container(border=True):
                hud(title)
                ui.show_cards(rs)


def _primer_audit_card(p):
    badge_color = "#22C55E" if p["status"] == "PASS" else "#F59E0B"
    clamp_txt = "Yes" if p["gc_clamp"] else "No"
    rng_txt = f" (bp {p['range'][0]}–{p['range'][1]})" if p.get("range") else ""
    st.markdown(
        f'<div style="border:1px solid #24324A;border-radius:8px;padding:14px;background:#0B111E;">'
        f'<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;">'
        f'<strong>{ui.esc(p["label"])}{ui.esc(rng_txt)}</strong>'
        f'<span style="font-family:JetBrains Mono,monospace;font-size:11px;font-weight:700;color:{badge_color};'
        f'border:1px solid {badge_color};border-radius:4px;padding:2px 8px;">{p["status"]}</span></div>'
        f'<div style="font-family:JetBrains Mono,monospace;font-size:12px;word-break:break-all;'
        f'padding:8px 10px;border-radius:6px;background:#131C2E;border:1px solid #24324A;margin-bottom:10px;">'
        f'<span style="color:#D9822B;">{ui.esc(p["tail"])}</span>'
        f'<span style="color:#A78BFA;font-weight:700;">{ui.esc(p["site"])}</span>'
        f'<span style="color:#1FB6C1;">{ui.esc(p["footprint"])}</span></div>'
        f'<div style="font-size:11px;opacity:.8;margin-bottom:8px;">'
        f'<span style="color:#D9822B;">Vector Homology Tail</span> + '
        f'<span style="color:#A78BFA;">Restriction Site</span> + '
        f'<span style="color:#1FB6C1;">Template Footprint</span></div>'
        f'<div style="font-family:JetBrains Mono,monospace;font-size:12px;display:grid;grid-template-columns:1fr 1fr;gap:4px 12px;">'
        f'<span>Footprint Tm: <b>{p["foot_tm"]:.1f} C</b></span>'
        f'<span>Full Tm: <b>{p["full_tm"]:.1f} C</b></span>'
        f'<span>GC%: <b>{p["gc"]:.1f}%</b></span>'
        f'<span>G/C Clamp: <b>{clamp_txt}</b></span>'
        f'</div></div>',
        unsafe_allow_html=True,
    )


def _ucsc_workshop(ss):
    top_left, top_right = st.columns([1.35, 1.0])
    with top_left, st.container(border=True):
        hud("UCSC Genomic Fetch")
        c1, c2, c3, c4 = st.columns([1.0, 1.2, 0.9, 1.0])
        genome = c1.selectbox("Genome", ["hg19", "hg38"], key="ucsc_genome")
        gene = c2.text_input("Gene", value="BRCA1", key="ucsc_gene")
        exon_num = int(c3.number_input("Exon", min_value=1, max_value=200, value=16, step=1, key="ucsc_exon"))
        flank_bp = int(c4.number_input("Flanking Introns (bp)", min_value=0, max_value=2000, value=200, step=50, key="ucsc_flank"))
        if st.button("Fetch Genomic Region", type="primary", key="ucsc_fetch_btn"):
            try:
                ss.ucsc_region = ucsc.fetch_exon_region(genome, gene, exon_num, flank_bp)
                ss.ucsc_fwd_range = None
                ss.ucsc_rev_range = None
            except Exception as err:
                fail_card(str(err), check="UCSC Fetch")
    with top_right, st.container(border=True):
        hud("Region Metadata")
        reg = ss.ucsc_region
        if reg:
            m1, m2 = st.columns(2)
            m1.write(f"**Assembly:** `{reg['genome']}`")
            m1.write(f"**Gene:** `{reg['gene']}`")
            m1.write(f"**Feature:** `Exon {reg['exon_num']} / {reg['exon_count']}`")
            m2.write(f"**Flanks:** `{reg['flank_bp']} bp`")
            m2.write(f"**Total bp:** `{reg['total_bp']:,} bp`")
            m2.write(f"**Strand:** `{reg['strand']}`")
            st.caption(f"{reg['chrom']}:{reg['start'] + 1:,}-{reg['end']:,} · {len(reg['repeats'])} RepeatMasker element(s) (LINE/SINE/LTR/Simple)")
        else:
            st.info("Choose a genome, gene, and exon, then press Fetch Genomic Region.")

    reg = ss.ucsc_region
    if not reg:
        return

    vec = ss.fetched.get("vector")
    if vec is None:
        vec_sample = Path(__file__).resolve().parent / "sample_data" / "pACT7_SC14Mlu.xdna"
        if vec_sample.is_file():
            vec = parser.load_sequences(vec_sample.name, vec_sample.read_bytes())[0]
    with st.container(border=True):
        hud(f"Interactive Splicing Track & Repeat Annotations ({reg['total_bp']:,} bp)")
        track_val = splicing_track.render_splicing_track(
            reg,
            fwd_range=ss.ucsc_fwd_range,
            rev_range=ss.ucsc_rev_range,
            key=f"ucsc_splicing_track_{reg['gene']}_{reg['exon_num']}_{reg['total_bp']}",
        )
        if isinstance(track_val, dict):
            new_fwd = tuple(track_val["fwd"]) if track_val.get("fwd") else None
            new_rev = tuple(track_val["rev"]) if track_val.get("rev") else None
            if new_fwd != ss.ucsc_fwd_range or new_rev != ss.ucsc_rev_range:
                ss.ucsc_fwd_range = new_fwd
                ss.ucsc_rev_range = new_rev
                st.rerun()

    all_fwd, all_rev = ucsc.design_infusion_primers(
        reg["seq"],
        vector=vec,
        fwd_range=ss.ucsc_fwd_range,
        rev_range=ss.ucsc_rev_range,
    )
    fwd_p = all_fwd if ss.ucsc_fwd_range else None
    rev_p = all_rev if ss.ucsc_rev_range else None

    def _idle_primer_card(title):
        st.markdown(
            f'<div style="border:1px solid #24324A;border-radius:8px;padding:16px;background:#0B111E;">'
            f'<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;">'
            f'<strong>{ui.esc(title)}</strong>'
            f'<span style="font-family:JetBrains Mono,monospace;font-size:11px;color:#64748B;'
            f'border:1px solid #24324A;border-radius:4px;padding:2px 8px;">IDLE</span></div>'
            f'<div style="font-size:12.5px;color:#94A3B8;line-height:1.5;">'
            f"No primer selected yet — drag a candidate region on the track above and click 'Set as Forward Primer' or 'Set as Reverse Primer'."
            f'</div></div>',
            unsafe_allow_html=True,
        )

    with st.container(border=True):
        hdr_c1, hdr_c2 = st.columns([4, 1])
        with hdr_c1:
            hud("In-Fusion Tail Builder & Primer Audit")
        with hdr_c2:
            if (ss.ucsc_fwd_range or ss.ucsc_rev_range) and st.button("Clear Primers", key="ucsc_clear_primers"):
                ss.ucsc_fwd_range = None
                ss.ucsc_rev_range = None
                st.rerun()
        p1, p2 = st.columns(2)
        with p1:
            if fwd_p:
                _primer_audit_card(fwd_p)
            else:
                _idle_primer_card("Forward Primer")
        with p2:
            if rev_p:
                _primer_audit_card(rev_p)
            else:
                _idle_primer_card("Reverse Primer")
        st.write("")
        if st.button("Assemble in Silico & Load into Cloning Workspace", type="primary", use_container_width=True, key="ucsc_assemble_btn"):
            ins_id = f"{reg['gene']}_{reg['genome']}_ex{reg['exon_num']}"
            ins_entry = parser.SeqEntry(ins_id, reg["seq"], reg["raw_seq"], False, [])
            ss.fetched["insert"] = ins_entry
            ss.ins_text = f">{ins_id}\n{reg['raw_seq']}"
            if fwd_p and rev_p:
                ss.fwd = fwd_p["seq"]
                ss.rev = rev_p["seq"]
            if vec is not None and fwd_p and rev_p:
                ss.fetched["vector"] = vec
                try:
                    nm = f"{vec.id[:20]}+{ins_id[:20]}"
                    res = parser.assemble_infusion(vec, reg["raw_seq"], "NdeI", "BglII", fwd_p["seq"], rev_p["seq"], nm)
                    res[2]["insert_name"] = ins_id
                    ss.construct, ss.report, ss.meta = res
                    ss.variants, ss.errors = [], []
                    st.success(f"Assembled {nm} and loaded into Sequence Workspace.")
                except parser.SeqError as err:
                    st.warning(f"Loaded insert and primers into Workspace (assembly note: {err}).")
            else:
                st.success("Loaded fetched insert into Sequence Workspace.")


def _splicing_analysis_tab(ss):
    c = ss.construct
    if not c:
        st.info("Load or assemble a construct in the Sequence Workspace (or UCSC Workshop) first.")
        return
    vs = ss.variants or []
    scores = [splicing_sim.score_variant_splicing(c, v) for v in vs]
    cassette = splicing_sim.extract_cassette_metrics(c, ss.meta)

    with st.container(border=True):
        hud("Exon Splicing Map & Assay Summary")
        reg = ss.get("ucsc_region")
        ex_lbl = (
            f"{reg['gene']} Exon {reg['exon_num']}" if reg
            else ("BRCA1 Exon 16" if "BRCA1" in c.id.upper() else "Inserted Exon")
        )
        strand = 1
        scores = [
            splicing_sim.score_variant_splicing(c, v, strand=(-1 if getattr(v, "found_on", "+") == "-" else strand))
            for v in vs
        ]
        st.markdown(splicing_sim.minigene_svg(c, ss.meta, vs, scores, exon_label=ex_lbl), unsafe_allow_html=True)

        ex_bp = cassette["ins_ex_bp"]
        rem = ex_bp % 3
        if rem != 0:
            fs_badge = f'<span style="color:#D9822B;font-weight:700;">FRAMESHIFT (+{rem} nt) -> Premature Stop / NMD Risk</span>'
        else:
            fs_badge = f'<span style="color:#2BB6C4;font-weight:700;">In-frame deletion (-{ex_bp // 3} aa)</span>'

        a1, a2 = st.columns(2)
        a1.markdown(
            f'<div style="border:1px solid #263344;border-radius:8px;padding:16px 20px;margin-top:12px;margin-bottom:14px;background:#0E151E;font-size:0.90rem;line-height:1.6;overflow-wrap:anywhere;">'
            f'<div style="font-family:JetBrains Mono,monospace;font-size:0.78rem;letter-spacing:0.06em;color:#2BB6C4;font-weight:700;margin-bottom:6px;">SPLICED ISOFORM &amp; FRAMESHIFT IMPACT</div>'
            f'<div><b>Included mRNA ({cassette["included_bp"]} bp RT-PCR band):</b> Globin Ex 1 ({cassette["ex1_bp"]}) + {ui.esc(ex_lbl)} ({ex_bp}) + Globin Ex 2 ({cassette["ex2_bp"]}) — Normal full-length protein reading frame.</div>'
            f'<div style="margin-top:8px;"><b>Skipped mRNA ({cassette["skipped_bp"]} bp RT-PCR band):</b> Globin Ex 1 ({cassette["ex1_bp"]}) + Globin Ex 2 ({cassette["ex2_bp"]}) — {fs_badge}</div>'
            f'</div>',
            unsafe_allow_html=True,
        )
        a2.markdown(
            f'<div style="border:1px solid #263344;border-radius:8px;padding:16px 20px;margin-top:12px;margin-bottom:14px;background:#0E151E;font-size:0.90rem;line-height:1.6;overflow-wrap:anywhere;">'
            f'<div style="font-family:JetBrains Mono,monospace;font-size:0.78rem;letter-spacing:0.06em;color:#2BB6C4;font-weight:700;margin-bottom:6px;">WET-LAB RT-PCR PRIMER &amp; ASSAY REFERENCE</div>'
            f'<div><b>RT-PCR Primer Pair:</b> <code>Globin F</code> (Exon 1) &amp; <code>Globin R</code> (Exon 2)</div>'
            f'<div style="margin-top:8px;"><b>Predicted Band Shift:</b> <code>{cassette["included_bp"]} bp -> {cassette["skipped_bp"]} bp</code> (Δ = {ex_bp} bp)</div>'
            f'<div style="margin-top:8px;color:#7E8FA6;font-size:0.84rem;">Intact exon recognition yields the {cassette["included_bp"]} bp band; variants disrupting ESEs or creating ESSs shift intensity toward {cassette["skipped_bp"]} bp.</div>'
            f'</div>',
            unsafe_allow_html=True,
        )

    with st.container(border=True):
        hud("6-mer Sliding-Window & ESEfinder Motif Analysis (Wild-Type vs. Mutant)")
        if scores:
            heads = [
                ("Variant", "Variant name from Workspace or Mutagenesis."),
                ("Position", "1-based coordinate in the construct."),
                ("Change", "Reference to mutant base."),
                ("Category", "6-mer sliding-window classification (ESEdisrupt, ESEcreate, ESScreate, Minimal Motif Change)."),
                ("Delta EI / p_est", "Net hexamer Exon Inclusion delta and empirical p_est."),
                ("Est. Inclusion", "Predicted exon inclusion percentage."),
            ]
            rows = [
                [
                    s["variant"],
                    f"{s['pos_1']:,}",
                    s["change"],
                    s["category"],
                    f"{s['d_ei']:+.2f} (p={s['p_est']:.3f})",
                    f"{s['inclusion_pct']}%",
                ]
                for s in scores
            ]
            ui.show_table(heads, rows)

            for s in scores:
                cat = s["category"]
                border_col = "#D9822B" if cat in ("ESEdisrupt", "ESScreate") else ("#2BB6C4" if cat == "ESEcreate" else "#22C55E")
                bg_tint = "rgba(217,130,43,0.08)" if cat in ("ESEdisrupt", "ESScreate") else ("rgba(43,182,196,0.08)" if cat == "ESEcreate" else "rgba(34,197,94,0.08)")
                if cat == "ESEdisrupt":
                    factors = ", ".join(s["sr_factors_lost"]) or "SRSF1/SRSF2"
                    mech = f"Weakens binding sites for SR splicing activator proteins ({factors}), making the spliceosome less likely to recognize and include {ex_lbl}."
                elif cat == "ESScreate":
                    ess_str = ", ".join(s["ess_motifs"]) or "hnRNP silencer"
                    mech = f"Creates an hnRNP silencer motif ({ess_str}) that actively represses spliceosome assembly and promotes exon skipping."
                elif cat == "ESEcreate":
                    factors = ", ".join(s["sr_factors_gained"]) or "SR enhancer"
                    mech = f"Creates a new SR-protein enhancer motif ({factors}), altering local enhancer balance and potentially perturbing normal exon definition."
                else:
                    mech = "Leaves core SR-protein enhancer and hnRNP silencer motifs largely intact, so normal exon inclusion is expected."

                wt_6 = " ".join(s["wt_hexamers"][:3]) + (" ..." if len(s["wt_hexamers"]) > 3 else "")
                mut_6 = " ".join(s["mut_hexamers"][:3]) + (" ..." if len(s["mut_hexamers"]) > 3 else "")
                ev_parts = s["disrupted"][:3] + s["created"][:3] + [f"ESS: {m}" for m in s["ess_motifs"][:2]]
                ev_txt = ", ".join(ev_parts) if ev_parts else "No threshold-crossing PWM/hexamer shift"

                st.markdown(
                    f'<div style="border:1px solid #263344;border-left:4px solid {border_col};border-radius:8px;padding:12px 14px;margin:8px 0;background:{bg_tint};">'
                    f'<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:5px;">'
                    f'<strong>{ui.esc(s["variant"])} — {ui.esc(cat)}</strong>'
                    f'<span style="font-family:JetBrains Mono,monospace;font-size:11px;color:{border_col};font-weight:700;">Est. Exon Inclusion: {s["inclusion_pct"]}%</span></div>'
                    f'<div style="font-size:12.5px;color:#CBD5E1;line-height:1.45;margin-bottom:6px;">{ui.esc(mech)}</div>'
                    f'<div style="font-family:JetBrains Mono,monospace;font-size:11px;color:#7E8FA6;">'
                    f'6-mers: {ui.esc(wt_6)} -> {ui.esc(mut_6)} | ΔEI {s["d_ei"]:+.2f} (p={s["p_est"]:.3f}) | {ui.esc(ev_txt)}'
                    f'</div></div>',
                    unsafe_allow_html=True,
                )
        else:
            st.info("No variants loaded yet. Load M1–M3 variants in Sequence Workspace or Designer to compare Wild-Type vs. Mutant ESE/ESS motifs.")

    with st.expander("Simulated Agarose Gel Drawer (Diagnostic Digest & RT-PCR Products)", expanded=True):
        g1, g2 = st.columns(2)
        with g1, st.container(border=True):
            hud("Diagnostic Restriction Digest")
            default_enz = list((ss.meta or {}).get("enzymes", ("NdeI", "BglII")))
            sel_enz = st.multiselect(
                "Digest enzymes",
                list(annotate.STANDARD_CLONING_ENZYMES),
                default=[e for e in default_enz if e in annotate.STANDARD_CLONING_ENZYMES] or ["NdeI", "BglII"],
                key="gel_digest_enzymes",
            )
            wt_frags = splicing_sim.digest_fragments(c.seq, c.circular, sel_enz)
            digest_lanes = [{"label": "WT", "bands": wt_frags, "color": "#2BB6C4"}]
            for vid, mut_entry in (ss.mutants or [])[:3]:
                digest_lanes.append({
                    "label": vid.split("_")[0],
                    "bands": splicing_sim.digest_fragments(mut_entry.seq, mut_entry.circular, sel_enz),
                    "color": "#38BDF8",
                })
            st.markdown(splicing_sim.gel_svg(digest_lanes, title="Diagnostic Plasmid Digest (1.0% Agarose)"), unsafe_allow_html=True)
            band_str = " + ".join(f"{b:,} bp" for b in wt_frags)
            vec_bp = wt_frags[0] if wt_frags else len(c.seq)
            ins_frags = ", ".join(f"{b:,} bp" for b in wt_frags[1:]) or "none (single cut)"
            st.markdown(
                f'<div style="border:1px solid #263344;border-radius:6px;padding:16px 20px;margin-top:12px;margin-bottom:14px;background:#0E151E;font-size:0.90rem;line-height:1.6;overflow-wrap:anywhere;color:#D8E2EE;">'
                f'<div style="font-family:JetBrains Mono,monospace;font-size:0.78rem;letter-spacing:0.06em;color:#2BB6C4;font-weight:700;margin-bottom:6px;">HOW TO READ THIS GEL</div>'
                f'<b>Expected Bands ({", ".join(sel_enz) or "Uncut"}):</b> <code>{band_str}</code> (total {len(c.seq):,} bp) — vector backbone <code>{vec_bp:,} bp</code>, insert/other fragment(s) <code>{ins_frags}</code>.<br>'
                f'This DNA-level digest verifies insert presence and orientation before transfection, and stays identical across WT and point mutants unless a mutation creates or destroys a cut site.'
                f'</div>',
                unsafe_allow_html=True,
            )
        with g2, st.container(border=True):
            hud("RT-PCR Splicing Products")
            inc_bp, skp_bp = cassette["included_bp"], cassette["skipped_bp"]
            rtpcr_lanes = [{"label": "WT", "bands": [inc_bp], "color": "#2BB6C4"}]
            skipping_lanes = []
            for s in scores[:4]:
                is_skip = s["category"] in ("ESEdisrupt", "ESScreate")
                bands = [inc_bp, skp_bp] if is_skip else [inc_bp]
                short_n = s["variant"].split("_")[0]
                if is_skip:
                    skipping_lanes.append(f"{short_n} ({s['category']})")
                rtpcr_lanes.append({
                    "label": short_n,
                    "bands": bands,
                    "color": "#D9822B" if is_skip else "#2BB6C4",
                })
            st.markdown(splicing_sim.gel_svg(rtpcr_lanes, title="RT-PCR Splicing Assay (2.0% Agarose)"), unsafe_allow_html=True)
            skip_summary = (
                f"Mutant lane(s) {', '.join(skipping_lanes)} shift intensity down to the {skp_bp} bp skipped band due to loss of ESE activation or gain of ESS repression."
                if skipping_lanes
                else "Loaded variants preserve exon inclusion at the upper band."
            )
            st.markdown(
                f'<div style="border:1px solid #263344;border-radius:6px;padding:16px 20px;margin-top:12px;margin-bottom:14px;background:#0E151E;font-size:0.90rem;line-height:1.6;overflow-wrap:anywhere;color:#D8E2EE;">'
                f'<div style="font-family:JetBrains Mono,monospace;font-size:0.78rem;letter-spacing:0.06em;color:#2BB6C4;font-weight:700;margin-bottom:6px;">HOW TO READ THIS GEL</div>'
                f'<b>Upper Band ({inc_bp} bp):</b> Exon Included [Globin Ex 1 + {ui.esc(ex_lbl)} + Globin Ex 2] &nbsp;|&nbsp; '
                f'<b>Lower Band ({skp_bp} bp):</b> Exon Skipped [Globin Ex 1 + Globin Ex 2].<br>'
                f'WT shows a clean {inc_bp} bp included band. Partial splicing disruption yields a mixture of both the {inc_bp} bp included band and {skp_bp} bp skipped band in the same lane. {ui.esc(skip_summary)}'
                f'</div>',
                unsafe_allow_html=True,
            )


# ---------------- Tool B (Designer) ----------------
def tool_b():
    ss = st.session_state
    st.title("Designer")
    t_ucsc, t1, t2, t3 = st.tabs([
        "1. UCSC & Cloning Primer Workshop",
        "2. Mutagenesis primers",
        "3. Guide RNA design",
        "4. Splicing analysis",
    ])
    with t_ucsc:
        _ucsc_workshop(ss)
    with t2:
        st.info("Base editor and prime editor guide design is planned for a later step.")
    with t3:
        _splicing_analysis_tab(ss)
    with t1:
        c = ss.construct
        if not c:
            st.info("No construct is loaded yet. Open the Sequence Workspace to load a plasmid or build one from a vector and insert.")
            return
        st.caption(f"Active construct: **{c.id}** ({len(c.seq):,} bases)")
        if not ss.variants and ss.get("vtext", "").strip():
            ss.variants, ss.errors = parser.parse_variant_text(ss.vtext, c)
        if not ss.variants:
            if ss.errors:
                fail_card(ss.errors[0])
            st.info(f"Construct **{c.id}** is loaded, but no variants are parsed yet.")
            b1, b2 = st.columns(2)
            if b1.button("Load Sample M1–M3 Variants", key="tb_load_sample"):
                ss.vtext = SAMPLE_VARIANTS
                ss.variants, ss.errors = parser.parse_variant_text(SAMPLE_VARIANTS, c)
                st.rerun()
            if b2.button("Parse Workspace Variants", key="tb_parse_ws"):
                vtext = ss.get("vtext", "").strip()
                if vtext:
                    ss.variants, ss.errors = parser.parse_variant_text(vtext, c)
                    st.rerun()
                else:
                    st.warning("The Sequence Workspace variant box is empty. Paste variants there or load the sample M1–M3 variants.")
            return
        with st.container(border=True):
            hud("Primer settings")
            a, b, d = st.columns(3)
            lo, hi = a.slider("Matching bases on each side of the change", 10, 20, (12, 18))
            tm = b.number_input("Target melting temperature (C)", 60.0, 90.0, 78.0, 0.5)
            gc = d.number_input("Minimum GC (%)", 20.0, 70.0, 40.0, 1.0)
            st.caption(f"{len(ss.variants)} variant(s) from the Workspace will be designed. Each gets a forward primer and its exact reverse complement.")
            if st.button("Design primers and build mutant plasmids", type="primary"):
                pairs, mutants, rows = [], [], []
                for v in ss.variants:
                    try:
                        pairs.append(mutagenesis.design_pair(c, v, lo, hi, tm, gc))
                        mutants.append((v.id, mutagenesis.apply_variant(c, v, f"{c.id[:30]}_{v.id}")))
                    except parser.SeqError as err:
                        rows.append(dict(check=v.id, status="fail", msg=str(err)))
                frames = mutagenesis.idt_frames(pairs)
                zbytes, notes = mutagenesis.build_zip(c, mutants) if mutants else (b"", [])
                for p in pairs:
                    rows.append(dict(check=p["variant"], status="warning" if p["warnings"] else "pass",
                                     msg=" ".join(p["warnings"]) or f"Both primers meet your settings (melting temperature {p['tm']:.1f} C, GC {p['gc']:.0f}%)."))
                ss.mutants = mutants
                ss.mut_result = dict(pairs=pairs, rows=rows, zip=zbytes, notes=notes,
                                     csv=frames[0].to_csv(index=False).encode() if frames else b"",
                                     xlsx=mutagenesis.excel_bytes(frames) if frames else b"", plates=len(frames), n_mut=len(mutants))
        r = ss.mut_result
        if not r:
            return
        with st.container(border=True):
            hud("Primers")
            heads = [("Primer", "Variant name plus F (forward) or R (reverse)."), ("Sequence (5' to 3')", "Read left to right, 5' end first."),
                     ("Length", "Number of bases."), ("GC %", "Share of G and C bases. Higher GC makes the primer stick more strongly."),
                     ("Tm (C)", "Melting temperature using the QuikChange formula, which lowers the value for each mismatched base.")]
            tab = []
            for p in r["pairs"]:
                tab += [[p["variant"] + "_F", p["fwd"], p["length"], f"{p['gc']:.0f}", f"{p['tm']:.1f}"],
                        [p["variant"] + "_R", p["rev"], p["length"], f"{p['gc']:.0f}", f"{p['tm']:.1f}"]]
            ui.show_table(heads, tab)
            if r["pairs"] and st.button("Send Primers to Primer Check", type="primary", key="send_to_primer_check"):
                lines = []
                for p in r["pairs"]:
                    lines.append(f"{p['variant']}_F,{p['fwd']}")
                    lines.append(f"{p['variant']}_R,{p['rev']}")
                ss.sc_mp = "\n".join(lines)
                ss.sc_sent_notice = True
                ss.sc_autorun = True
                st.switch_page(PAGES["a"])
            ui.show_cards(r["rows"])
        with st.container(border=True):
            hud("Downloads")
            d1, d2, d3 = st.columns(3)
            d1.download_button("IDT order sheet (CSV)", r["csv"], "idt_plate_order.csv", "text/csv")
            d2.download_button("IDT order sheet (Excel)", r["xlsx"], "idt_plate_order.xlsx",
                               "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
            d3.download_button(f"Plasmids ({r['n_mut']} mutants + wild type, ZIP)", r["zip"], "plasmids.zip", "application/zip")
            if r["plates"] > 1:
                st.caption("More than 96 primers: the CSV holds plate 1 only. Use the Excel file for all plates.")
            for n in r["notes"]:
                st.caption(n)


def lab_notebook_page():
    notebook.render_notebook(st.session_state, PAGES)


PAGES = {
    "home": st.Page(home, title="Home", default=True, url_path="home"),
    "workspace": st.Page(workspace, title="Sequence Workspace", url_path="workspace"),
    "a": st.Page(spellcheck, title="Primer Check", url_path="tool-a"),
    "b": st.Page(tool_b, title="Designer", url_path="tool-b"),
    "c": st.Page(lab_notebook_page, title="Lab Notebook", url_path="tool-c"),
}
pg = st.navigation(list(PAGES.values()), position="hidden")
if st.query_params.get("nav") == "home":
    st.query_params.clear()
    st.switch_page(PAGES["home"])
st.markdown(theme.css(st.session_state.bg, st.session_state.ac, st.session_state.tx, _logo_uri), unsafe_allow_html=True)

_BREADCRUMBS = {
    "home": ("Home", "Suite Overview"),
    "workspace": ("Sequence Workspace", "Plasmid Radar"),
    "tool-a": ("Primer Check", "Primer & Frame QC"),
    "tool-b": ("Designer", "UCSC & Cloning Primer Workshop"),
    "tool-c": ("Lab Notebook", f"Pages {st.session_state.nb_spread * 2 - 1}–{st.session_state.nb_spread * 2}"),
}
_cur = pg.url_path or "home"
_bc_tool, _bc_sub = _BREADCRUMBS.get(_cur, ("Home", "Suite Overview"))

nav_cols = st.columns([0.95, 1.35, 1.15, 1.05, 1.1, 0.45, 1.6, 0.9, 0.9, 0.7], vertical_alignment="center")
nav_cols[0].markdown(
    f'<a href="?nav=home" target="_self" class="cure-logo-link">'
    f'<img src="{_logo_uri}" alt="CURE RNA Lab" style="height:44px;width:auto;display:block;overflow:visible;" />'
    f'</a>',
    unsafe_allow_html=True,
)

_NAV_ITEMS = [
    ("workspace", "Sequence Workspace", "workspace"),
    ("a", "Primer Check", "tool-a"),
    ("b", "Designer", "tool-b"),
    ("c", "Lab Notebook", "tool-c"),
]
for idx, (pkey, label, upath) in enumerate(_NAV_ITEMS, start=1):
    is_act = _cur == upath
    if nav_cols[idx].button(label, key=f"nav_{pkey}", type="primary" if is_act else "secondary", use_container_width=False):
        st.switch_page(PAGES[pkey])

nav_cols[5].markdown('<div class="nav-spacer"></div>', unsafe_allow_html=True)
nav_cols[6].markdown(f'<div class="hud-breadcrumb">{_bc_tool} / <span>{_bc_sub}</span></div>', unsafe_allow_html=True)
nav_cols[7].markdown(f'<div class="saved-pill"><span>Saved</span> · {ui.esc(st.session_state.active_profile)}</div>', unsafe_allow_html=True)

with nav_cols[8].popover("Profile"):
    prof_names = profiles.list_profiles()
    cur_p = st.session_state.active_profile
    if cur_p not in prof_names:
        prof_names.append(cur_p)
    sel_p = st.selectbox("Active Workspace Profile", prof_names, index=prof_names.index(cur_p), key="prof_select")
    if sel_p != cur_p:
        profiles.save_profile(cur_p, st.session_state)
        st.session_state.active_profile = sel_p
        profiles.load_profile(sel_p, st.session_state)
        st.rerun()
    new_name = st.text_input("New / Duplicate / Rename", placeholder="e.g., BRCA1_Fall26", key="prof_name_in")
    pc1, pc2 = st.columns(2)
    if pc1.button("New Blank", key="prof_new_btn", use_container_width=True) and new_name.strip():
        profiles.save_profile(cur_p, st.session_state)
        created = profiles.create_profile(new_name, st.session_state, duplicate_current=False)
        st.session_state.active_profile = created
        profiles.load_profile(created, st.session_state)
        st.rerun()
    if pc2.button("Duplicate", key="prof_dup_btn", use_container_width=True) and new_name.strip():
        created = profiles.create_profile(new_name, st.session_state, duplicate_current=True)
        st.session_state.active_profile = created
        st.rerun()
    pr1, pr2 = st.columns(2)
    if pr1.button("Rename", key="prof_ren_btn", use_container_width=True) and new_name.strip():
        st.session_state.active_profile = profiles.rename_profile(cur_p, new_name, st.session_state)
        st.rerun()
    if pr2.button("Delete", key="prof_del_btn", disabled=(cur_p == profiles.DEFAULT_PROFILE), use_container_width=True):
        fallback = profiles.delete_profile(cur_p)
        st.session_state.active_profile = fallback
        profiles.load_profile(fallback, st.session_state)
        st.rerun()
    st.download_button(
        "Export Profile (.json)",
        profiles.export_profile_json(cur_p, st.session_state),
        f"{profiles.slugify(cur_p)}.json",
        "application/json",
        use_container_width=True,
    )
    imp = st.file_uploader("Import Profile (.json)", type=["json"], key="prof_import")
    if imp and st.button("Load Imported Profile", key="prof_imp_btn", use_container_width=True):
        imported_name = profiles.import_profile_json(imp.getvalue(), st.session_state)
        st.session_state.active_profile = imported_name
        st.rerun()

with nav_cols[9].popover("Theme"):
    st.selectbox("Preset", list(theme.PRESETS), key="preset", on_change=apply_preset)
    st.color_picker("Background", key="bg")
    st.color_picker("Accent", key="ac")
    st.color_picker("Text", key="tx")
pg.run()
profiles.save_profile(st.session_state.active_profile, st.session_state)
