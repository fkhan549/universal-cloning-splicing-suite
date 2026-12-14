"""Shared display helpers: severity-sorted status cards and themed HTML tables with info badges."""
import html

import streamlit as st

ORDER = {"fail": 0, "pass": 1, "info": 1, "warning": 2}   # red, green, orange
FEATURE_TYPES = {
    "misc_binding": ("Protein Binding Site", "DNA sequence where a regulatory protein like the Lac repressor binds to control transcription."),
    "rep_origin": ("Replication Origin", "The spot where the cell starts copying the plasmid. It decides how many copies each cell keeps and which bacteria can host it."),
    "primer_bind": ("Primer Binding Site", "A short stretch where a PCR or sequencing primer attaches. Useful for checking what is inside your insert."),
    "CDS": ("Coding Sequence", "A region the cell reads and turns into a protein, such as an antibiotic resistance gene."),
    "misc_feature": ("Annotated Region", "A labeled stretch of DNA that does not fit a more specific category, such as an exon or your insert."),
    "promoter": ("Promoter", "The place where the cell starts reading a gene. Think of it as the on switch for the gene next to it."),
    "terminator": ("Terminator", "A signal that tells the cell to stop reading the gene."),
    "polyA_signal": ("PolyA Signal", "A signal that tells the cell where to finish and tail the messenger RNA of a gene."),
    "gene": ("Gene", "A stretch of DNA that codes for a protein or RNA."),
    "exon": ("Exon", "A part of a gene that stays in the final messenger RNA and is translated into protein."),
    "intron": ("Intron", "A part of a gene that is cut out of the RNA before the protein is made."),
    "enhancer": ("Enhancer", "A DNA element that boosts how strongly a nearby gene is read."),
}


def esc(x):
    return html.escape(str(x))


def order_rows(rows):
    return sorted(rows, key=lambda r: ORDER.get(r["status"], 1))


def cards_html(rows):
    out = []
    for r in rows:
        title = f"<b>{esc(r['check'])}</b><br>" if r.get("check") else ""
        out.append(f'<div class="sc {r["status"]}"><span class="dot"></span><div>{title}{esc(r["msg"])}</div></div>')
    return "".join(out)


def show_cards(rows):
    """Always red first, green second, orange last."""
    st.markdown(cards_html(order_rows(rows)), unsafe_allow_html=True)


def info_badge(tip):
    return f'<span class="info">i<span class="tipbox">{esc(tip)}</span></span>' if tip else ""


def html_table(headers, rows):
    """headers: [(label, tip)], rows: [[text or (text, tip)]]. Single-line HTML (Markdown-safe)."""
    head = "".join(f"<th>{esc(h)}{info_badge(t)}</th>" for h, t in headers)
    body = ""
    for r in rows:
        cells = ""
        for c in r:
            text, tip = c if isinstance(c, tuple) else (c, None)
            cells += f"<td>{esc(text)}{info_badge(tip)}</td>"
        body += f"<tr>{cells}</tr>"
    return f'<div class="ht"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def show_table(headers, rows):
    st.markdown(html_table(headers, rows), unsafe_allow_html=True)


def feature_table(features):
    headers = [("Name", "The label given to this part of the plasmid."),
               ("Type", "What kind of DNA element this is. Hover the i next to each type for an explanation."),
               ("Start", "Position of the first base, counting from 1 at the start of the construct."),
               ("End", "Position of the last base."),
               ("Length (bp)", "How many base pairs long the feature is."),
               ("Direction", "Which strand the feature is read on. Forward reads left to right in the map; reverse reads right to left.")]
    rows = []
    for f in features:
        label, tip = FEATURE_TYPES.get(f["type"], (f["type"].replace("_", " ").title(), "A labeled part of the plasmid."))
        rows.append([f["label"], (label, tip), f"{f['start'] + 1:,}", f"{f['end']:,}", f"{f['end'] - f['start']:,}",
                     "Forward" if f["strand"] >= 0 else "Reverse"])
    show_table(headers, rows)
