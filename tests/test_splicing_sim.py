"""Regression unit tests for core.splicing_sim."""
from pathlib import Path

from core import parser, splicing_sim

ROOT = Path(__file__).resolve().parent.parent


def _build_minigene():
    vec = parser.load_sequences("pACT7_SC14Mlu.xdna", (ROOT / "sample_data" / "pACT7_SC14Mlu.xdna").read_bytes())[0]
    ins = parser.load_sequences("BRCA1_insert.fasta", (ROOT / "sample_data" / "BRCA1_insert.fasta").read_bytes())[0]
    fwd = "CCAATAGAAACTGGGCATATGTCTTAACAGAGACCAGAACTTTGTA"
    rev = "TGTCTCCACATGCCCAGATCTGCCTTCTGGGGAATAAAACTATAC"
    c, _, meta = parser.assemble_infusion(vec, ins.raw, "NdeI", "BglII", fwd, rev, "BRCA1_minigene")
    return c, meta


def test_brca1_variant_classifications():
    c, meta = _build_minigene()
    sample_vars = "\n".join([
        "M1_CM043834,TCCATGGTGGTGTCTGGCCTGACCCCAGAA(G-T)AATTTgtgagtgtatccatatgtatctccc,M1",
        "M2_CM064999,GGAATCAGCCTCTTCTCTGATGACCCTGAA(T-C)CTGATCCTTCTGAAGACAGAGCCCCAGAGT,M2",
        "M3_CM990289,tcccattcctttcagAGGGAACCCCTTACC(T-C)GGAATCTGGAATCAGCCTCTTCTCTGATGA,M3",
    ])
    vs, errs = parser.parse_variant_text(sample_vars, c)
    assert not errs and len(vs) == 3

    scores = [splicing_sim.score_variant_splicing(c, v, strand=1) for v in vs]
    assert scores[0]["category"] == "ESEdisrupt"
    assert scores[1]["category"] == "ESEcreate"
    assert scores[2]["category"] == "ESEdisrupt"

    # Silent neutral control (no ESE/ESS/SR motif threshold crossings)
    c_neutral = parser.SeqEntry("Neutral_Ctrl", "ATATATATATATATATATATATAT", "atatatatatatatatatatatat", False, [])
    neutral_v = parser.Variant("Silent_Ctrl", 12, "A", "C", "+")
    neutral_s = splicing_sim.score_variant_splicing(c_neutral, neutral_v, strand=1)
    assert neutral_s["category"] == "Minimal Motif Change"


def test_cassette_metrics_and_minigene_svg():
    c, meta = _build_minigene()
    cas = splicing_sim.extract_cassette_metrics(c, meta)
    assert cas["included_bp"] == 617
    assert cas["skipped_bp"] == 306

    svg = splicing_sim.minigene_svg(c, meta, [], [], exon_label="BRCA1 Exon 16")
    assert "\n" not in svg
    assert 'viewBox="0 0 920 295"' in svg
    assert "617 bp = Exon Included" in svg
    assert "306 bp = Exon Skipped" in svg
