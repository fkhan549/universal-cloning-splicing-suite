"""Home Page / Tool Switcher (HUD layout). Run with:  streamlit run app.py"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from core import annotate, map_component, ncbi, parser, sanger_qc, spellchecker, theme

st.set_page_config(page_title="Cloning & Splicing Suite", page_icon="🧬", layout="wide")

SAMPLE_VARIANT = "CM043834,TCCATGGTGGTGTCTGGCCTGACCCCAGAA(G-T)AATTTgtgagtgtatccatatgtatctccc"
for k, d in {"construct": None, "meta": None, "variants": [], "report": [], "errors": [],
             "fetched": {}, "preset": "Cyber Cyan HUD"}.items():
    st.session_state.setdefault(k, d)
for k, v in zip(("bg", "ac", "tx"), theme.PRESETS["Cyber Cyan HUD"]):
    st.session_state.setdefault(k, v)


def apply_preset():
    for k, v in zip(("bg", "ac", "tx"), theme.PRESETS[st.session_state.preset]):
        st.session_state[k] = v


def colors():
    return dict(bg=st.session_state.bg, ac=st.session_state.ac, tx=st.session_state.tx)


def hud(label):
    st.markdown(f'<div class="hud">▌{label.upper()}</div>', unsafe_allow_html=True)


# ---------------- Home ----------------
def home():
    st.title("🧬 Cloning, QC & Splicing Suite")
    st.caption("Plan, check and analyse cloning constructs and variants - for labs, core facilities and anyone designing DNA.")
    cards = [("🧫 Sequence Workspace", "Load plasmids, clone in silico, map variants.", "workspace"),
             ("✅ Tool A: Spellchecker", "Check primers, junctions, orientation, frame.", "a"),
             ("✂️ Tool B: Design & Splicing", "Mutagenesis, guides, splicing motifs. (Steps 4-5)", "b"),
             ("🔬 Tool C: Sanger QC", sanger_qc.STATUS, "c")]
    cols = st.columns(4)
    for col, (title, text, key) in zip(cols, cards):
        with col, st.container(border=True):
            st.subheader(title); st.write(text)
            st.page_link(PAGES[key], label="Open →")


# ---------------- Workspace ----------------
def get_entry(upload, role):
    if upload:
        return parser.load_sequences(upload.name, upload.getvalue())[0]
    return st.session_state.fetched.get(role)


def set_sample():
    st.session_state.vtext = SAMPLE_VARIANT


LAB_FWD = "CCAATAGAAACTGGGCATATGTCTTAACAGAGACCAGAACTTTGTA"
LAB_REV = "TGTCTCCACATGCCCAGATCTGCCTTCTGGGGAATAAAACTATAC"


def set_lab_primers():
    st.session_state.fwd, st.session_state.rev = LAB_FWD, LAB_REV


def inputs_form():
    ss = st.session_state
    try:
        if st.toggle("Enable NCBI import (needs internet)", key="ncbi_on"):
            c1, c2, c3 = st.columns(3)
            email = c1.text_input("Your email (NCBI requires it)")
            acc = c2.text_input("Accession (e.g. NM_007294)")
            role = c3.selectbox("Use as", ["construct", "vector", "insert"])
            if st.button("Fetch from NCBI"):
                text = ncbi.fetch_genbank(acc, email)
                ss.fetched[role] = parser.load_sequences("ncbi.gb", text)[0]
                st.success(f"Fetched {acc} as {role}.")
        path = st.radio("Construct source", ["Path 1: finished plasmid", "Path 2: vector + insert (in silico cloning)"])
        types = ["xdna", "gb", "gbk", "dna", "fasta", "fa"]
        if path.startswith("Path 1"):
            e = get_entry(st.file_uploader("Plasmid file", type=types), "construct")
            if e and (ss.construct is None or ss.construct.id != e.id):
                ss.construct, ss.meta, ss.variants, ss.report, ss.errors = e, None, [], [], []
                st.rerun()
        else:
            vec = get_entry(st.file_uploader("Vector backbone", type=types, key="vec"), "vector")
            ins = get_entry(st.file_uploader("Insert / template", type=types, key="ins"), "insert")
            mode = st.radio("Cloning mode", ["In-Fusion / Homology Overlap", "Directional (two enzymes)", "Single enzyme"],
                            horizontal=True)
            infusion, direct = mode.startswith("In-Fusion"), mode.startswith("Dir")
            names = list(parser.ENZYMES)
            c1, c2 = st.columns(2)
            e5 = c1.selectbox("5' enzyme (vector)", names, index=names.index("NdeI" if infusion or direct else "MluI"),
                              key=f"e5_{mode}")
            e3 = c2.selectbox("3' enzyme (vector)", names, index=names.index("BglII" if infusion else "BamHI"),
                              disabled=not (infusion or direct), key=f"e3_{mode}")
            if infusion:
                st.caption("In-Fusion: the vector is cut, the PCR product is NOT digested, so internal sites in the insert "
                           "are tolerated (and flagged). The primer tails must match the cut vector ends.")
            st.button("Load lab In-Fusion primers", on_click=set_lab_primers)
            fwd = st.text_input("Forward primer 5'→3' (with tail)", key="fwd")
            rev = st.text_input("Reverse primer 5'→3' (with tail)", key="rev")
            if vec and ins and st.button("Assemble construct", type="primary"):
                nm = f"{vec.id[:20]}+{ins.id[:20]}"
                if infusion:
                    res = parser.assemble_infusion(vec, ins.raw, e5, e3, fwd, rev, nm)
                elif direct:
                    res = parser.assemble_directional(vec, ins.raw, e5, e3, fwd, rev, nm)
                else:
                    res = parser.assemble_construct(vec, ins.raw, e5, nm)
                ss.construct, ss.report, ss.meta = res[0], res[1], res[2]
                ss.variants, ss.errors = [], []
                st.rerun()
    except parser.SeqError as err:
        ss.errors = [str(err)]
        st.error(str(err))
    if ss.construct:
        st.divider()
        st.selectbox("Reading frame offset from insert start (for variant effects)",
                     ["Unknown", "+0", "+1", "+2"], key="frame")
        st.button("Load sample (BRCA1 exon 16)", on_click=set_sample)
        text = st.text_area("Variants: variant_id,context  or  variant_id,415G>T", key="vtext", height=90)
        up = st.file_uploader("...or variants.csv", type=["csv", "txt"])
        if up:
            text = up.getvalue().decode()
        if st.button("Find variants"):
            ss.variants, ss.errors = parser.parse_variant_text(text, ss.construct)
            st.rerun()


def variant_rows(c, vs, meta):
    fr = st.session_state.get("frame", "Unknown")
    frame = None if fr == "Unknown" else int(fr[1])
    ins = (meta or {}).get("insert_start")
    return [{"id": v.id, "position": v.pos + 1, "change": f"{v.ref or '-'}>{v.alt or '-'}",
             "strand found": v.found_on, "effect": annotate.classify(c, v, frame, ins)} for v in vs]


def workspace():
    ss, col = st.session_state, colors()
    c, meta, vs = ss.construct, ss.meta, ss.variants
    left, right = st.columns([1.15, 1.35])
    with left, st.container(border=True):
        hud("Plasmid radar")
        if c:
            map_component.render_map(c, vs, meta, col, height=680)
        else:
            st.info("Open 'Inputs & Variants' below to load a construct.")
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
                m1.metric("Total bp", f"{len(c.seq):,}"); m2.metric("Insert bp", f"{ins_len:,}" if meta else "-")
                m1.metric("Orientation", "Forward" if meta else "-")
                m2.metric("GC %", f"{gc:.1f}")
                if vs:
                    st.dataframe(pd.DataFrame(variant_rows(c, vs, meta))[["id", "position", "change"]],
                                 hide_index=True, use_container_width=True)
            else:
                st.caption("No construct loaded.")
        with t2, st.container(border=True):
            hud("QC & system status")
            checks = [("Construct loaded", bool(c))]
            checks += [(m, lv == "pass") for lv, m in ss.report if lv != "info"]
            if c:
                checks.append((f"Variants located: {len(vs)}", bool(vs)))
                checks.append(("Reading frame set", ss.get("frame", "Unknown") != "Unknown"))
            st.progress(sum(ok for _, ok in checks) / len(checks), text=f"{sum(ok for _, ok in checks)}/{len(checks)} checks passed")
            for lv, m in ss.report:
                {"pass": st.success, "warning": st.warning}.get(lv, st.info)(m, icon=None)
            for e in ss.errors:
                st.error(e)
        with st.container(border=True):
            hud("Sequence & motif telemetry")
            tabs = st.tabs(["Features", "Variants", "Sites", "Splicing motifs"])
            if c:
                tabs[0].dataframe(pd.DataFrame(c.features), hide_index=True, use_container_width=True)
                if vs:
                    tabs[1].dataframe(pd.DataFrame(variant_rows(c, vs, meta)), hide_index=True, use_container_width=True)
                tabs[2].dataframe(pd.DataFrame((meta or {}).get("sites", []), columns=["enzyme", "position"]),
                                  hide_index=True, use_container_width=True)
            tabs[3].info("Motif profile curves arrive in Step 5.")


ICON = {"pass": "✅", "warning": "⚠️", "fail": "❌"}
CARD = {"pass": st.success, "warning": st.warning, "fail": st.error}


def show_rows(rows):
    for r in rows:
        CARD[r["status"]](f"**{r['check']}** - {r['msg']}", icon=ICON[r["status"]])


def spellcheck():
    ss = st.session_state
    c, meta = ss.construct, ss.meta
    st.title("Tool A: Construct & Primer Spellchecker")
    st.caption("Check primers, junctions, orientation and reading frame before you order oligos.")
    if not c:
        st.info("Load or assemble a construct in the Sequence Workspace first.")
        return
    left, right = st.columns([1, 1.6])
    with left, st.container(border=True):
        hud("Inputs")
        st.write(f"Construct: **{c.id}** ({len(c.seq):,} bp)")
        st.selectbox("Reading frame", ["Auto", "+0", "+1", "+2"], key="sc_frame",
                     help="Auto = annotated CDS, else the ATG in an NdeI site at the 5' junction.")
        cl = st.text_area("Extra cloning primers (name,sequence per line; the ones used in the Workspace are included)", height=80)
        mp = st.text_area("Mutagenesis primers (name,sequence per line; pair Fwd then Rev)", height=110)
        enzymes = (meta or {}).get("enzymes", ())
        run = st.button("Run checks", type="primary")
    with right:
        if not run:
            st.info("Press **Run checks**.")
            return
        rows = {}
        primers = dict((meta or {}).get("primers", {})); primers.update(spellchecker.parse_primers(cl))
        tmpl = (meta or {}).get("template", c.seq)
        rows["1. Primer binding & overhang audit"] = spellchecker.audit_primers(primers, tmpl, enzymes) if primers else \
            [dict(check="Primers", status="warning", msg="No cloning primers supplied.")]
        rows["2. Insert orientation & junction integrity"] = spellchecker.check_cloning(c, meta)
        rows["3. Reading frame & premature stops"] = spellchecker.check_frame(c, meta, ss.sc_frame)
        mprimers = spellchecker.parse_primers(mp)
        rows["4. Mutagenesis primer sanity"] = spellchecker.check_mutagenesis(c, mprimers, ss.variants) if mprimers else \
            [dict(check="Mutagenesis primers", status="warning", msg="None pasted.")]
        allr = [r for v in rows.values() for r in v]
        score = sum(r["status"] == "pass" for r in allr)
        with st.container(border=True):
            hud("Summary")
            st.progress(score / len(allr), text=f"{score}/{len(allr)} checks passed; "
                        f"{sum(r['status'] == 'warning' for r in allr)} warning(s), {sum(r['status'] == 'fail' for r in allr)} fail(s)")
        for title, rs in rows.items():
            with st.container(border=True):
                hud(title)
                show_rows(rs)


def placeholder(title, note):
    def page():
        st.title(title); st.info(note)
    return page


PAGES = {
    "home": st.Page(home, title="Home", icon="🏠", default=True, url_path="home"),
    "workspace": st.Page(workspace, title="Sequence Workspace", icon="🧫", url_path="workspace"),
    "a": st.Page(spellcheck, title="Tool A: Spellchecker", icon="✅", url_path="tool-a"),
    "b": st.Page(placeholder("Tool B: Design & Splicing", "Built in Steps 4-5."), title="Tool B: Design & Splicing", icon="✂️", url_path="tool-b"),
    "c": st.Page(placeholder("Tool C: Sanger QC", sanger_qc.STATUS), title="Tool C: Sanger QC", icon="🔬", url_path="tool-c"),
}
pg = st.navigation(list(PAGES.values()), position="top")
st.markdown(theme.css(**{"bg": st.session_state.bg, "ac": st.session_state.ac, "tx": st.session_state.tx}),
            unsafe_allow_html=True)
_, tcol = st.columns([6, 1])
with tcol.popover("🎨 Theme"):
    st.selectbox("Preset", list(theme.PRESETS), key="preset", on_change=apply_preset)
    st.color_picker("Background", key="bg")
    st.color_picker("Accent", key="ac")
    st.color_picker("Text", key="tx")
pg.run()
