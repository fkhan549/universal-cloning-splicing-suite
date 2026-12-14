"""Site-wide workspace profile manager (local JSON persistence in data/profiles/<slug>.json)."""
import json
import os
import re
from datetime import datetime
from pathlib import Path

from .parser import SeqEntry, Variant

PROFILES_DIR = Path(__file__).resolve().parent.parent / "data" / "profiles"
DEFAULT_PROFILE = "Default Workspace"
FARAZ_PROFILE = "Faraz Khan"


def slugify(name: str) -> str:
    s = re.sub(r"[^a-z0-9]+", "-", (name or "").strip().lower()).strip("-")
    return s or "default-workspace"


def _ensure_dir() -> Path:
    os.makedirs(PROFILES_DIR, exist_ok=True)
    return PROFILES_DIR


def _profile_path(name: str) -> Path:
    d = _ensure_dir()
    slug = slugify(name)
    primary = d / f"{slug}.json"
    if not primary.is_file():
        alt = d / f"{slug.replace('-', '_')}.json"
        if alt.is_file():
            return alt
    return primary


def _seq_to_dict(e: SeqEntry | None) -> dict | None:
    if e is None:
        return None
    return {
        "id": e.id,
        "seq": e.seq,
        "raw": e.raw,
        "circular": bool(e.circular),
        "features": list(e.features or []),
        "quality": e.quality,
    }


def _dict_to_seq(d: dict | None) -> SeqEntry | None:
    if not d:
        return None
    return SeqEntry(
        id=d["id"],
        seq=d["seq"],
        raw=d["raw"],
        circular=bool(d.get("circular", False)),
        features=list(d.get("features", [])),
        quality=d.get("quality"),
    )


def _var_to_dict(v: Variant) -> dict:
    return {
        "id": v.id,
        "pos": int(v.pos),
        "ref": v.ref,
        "alt": v.alt,
        "found_on": v.found_on,
        "note": getattr(v, "note", ""),
    }


def _dict_to_var(d: dict) -> Variant:
    return Variant(
        id=d["id"],
        pos=int(d["pos"]),
        ref=d["ref"],
        alt=d["alt"],
        found_on=d.get("found_on", "+"),
        note=d.get("note", ""),
    )


def serialize_state(ss, name: str) -> dict:
    """Serialize all workspace, Primer Check, Designer, and Lab Notebook state."""
    mut_res = ss.get("mut_result")
    mut_res_ser = None
    if isinstance(mut_res, dict):
        mut_res_ser = {
            "pairs": mut_res.get("pairs", []),
            "rows": mut_res.get("rows", []),
            "notes": mut_res.get("notes", []),
            "plates": mut_res.get("plates", 0),
            "n_mut": mut_res.get("n_mut", 0),
        }
    return {
        "profile_name": name,
        "updated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "workspace": {
            "construct": _seq_to_dict(ss.get("construct")),
            "meta": ss.get("meta"),
            "variants": [_var_to_dict(v) for v in (ss.get("variants") or [])],
            "report": ss.get("report", []),
            "errors": ss.get("errors", []),
            "fetched": {k: _seq_to_dict(v) for k, v in (ss.get("fetched") or {}).items()},
            "vtext": ss.get("vtext", ""),
            "ins_text": ss.get("ins_text", ""),
            "fwd": ss.get("fwd", ""),
            "rev": ss.get("rev", ""),
            "frame": ss.get("frame", "Unknown"),
        },
        "theme": {
            "preset": ss.get("preset", "Slate Cyan"),
            "bg": ss.get("bg", "#111922"),
            "ac": ss.get("ac", "#2BB6C4"),
            "tx": ss.get("tx", "#CBD5E1"),
        },
        "primer_check": {
            "sc_cl": ss.get("sc_cl", ""),
            "sc_mp": ss.get("sc_mp", ""),
            "sc_frame": ss.get("sc_frame", "Auto"),
        },
        "designer": {
            "ucsc_region": ss.get("ucsc_region"),
            "ucsc_fwd_range": list(ss["ucsc_fwd_range"]) if ss.get("ucsc_fwd_range") else None,
            "ucsc_rev_range": list(ss["ucsc_rev_range"]) if ss.get("ucsc_rev_range") else None,
            "mutants": [[vid, _seq_to_dict(m)] for vid, m in (ss.get("mutants") or [])],
            "mut_result": mut_res_ser,
        },
        "notebook": {
            "nb_spread": ss.get("nb_spread", 1),
            "nb_data": ss.get("nb_data", {}),
        },
    }


def apply_bundle(bundle: dict, ss) -> None:
    """Restore serialized profile bundle into st.session_state."""
    ws = bundle.get("workspace", {})
    ss["construct"] = _dict_to_seq(ws.get("construct"))
    ss["meta"] = ws.get("meta")
    ss["variants"] = [_dict_to_var(v) for v in ws.get("variants", [])]
    ss["report"] = ws.get("report", [])
    ss["errors"] = ws.get("errors", [])
    ss["fetched"] = {k: _dict_to_seq(v) for k, v in (ws.get("fetched") or {}).items() if v}
    ss["vtext"] = ws.get("vtext", "")
    ss["ins_text"] = ws.get("ins_text", "")
    ss["fwd"] = ws.get("fwd", "")
    ss["rev"] = ws.get("rev", "")
    ss["frame"] = ws.get("frame", "Unknown")

    th = bundle.get("theme", {})
    if th:
        ss["preset"] = th.get("preset", "Slate Cyan")
        ss["bg"] = th.get("bg", "#111922")
        ss["ac"] = th.get("ac", "#2BB6C4")
        ss["tx"] = th.get("tx", "#CBD5E1")

    pc = bundle.get("primer_check", {})
    ss["sc_cl"] = pc.get("sc_cl", "")
    ss["sc_mp"] = pc.get("sc_mp", "")
    ss["sc_frame"] = pc.get("sc_frame", "Auto")

    ds = bundle.get("designer", {})
    ss["ucsc_region"] = ds.get("ucsc_region")
    ss["ucsc_fwd_range"] = tuple(ds["ucsc_fwd_range"]) if ds.get("ucsc_fwd_range") else None
    ss["ucsc_rev_range"] = tuple(ds["ucsc_rev_range"]) if ds.get("ucsc_rev_range") else None
    ss["mutants"] = [(vid, _dict_to_seq(m)) for vid, m in ds.get("mutants", []) if m]
    mr = ds.get("mut_result")
    if isinstance(mr, dict):
        ss["mut_result"] = {
            **mr,
            "zip": b"",
            "csv": b"",
            "xlsx": b"",
        }
    else:
        ss["mut_result"] = None

    nb = bundle.get("notebook", {})
    ss["nb_spread"] = int(nb.get("nb_spread", 1))
    ss["nb_data"] = dict(nb.get("nb_data", {}))


def seed_default_profiles() -> None:
    """Ensure Default Workspace and Faraz Khan profiles exist on disk."""
    _ensure_dir()
    for pname in (DEFAULT_PROFILE, FARAZ_PROFILE):
        p = _profile_path(pname)
        if not p.is_file():
            empty_bundle = serialize_state({}, pname)
            p.write_text(json.dumps(empty_bundle, indent=2), encoding="utf-8")


def list_profiles() -> list[str]:
    seed_default_profiles()
    names = []
    for p in sorted(PROFILES_DIR.glob("*.json")):
        try:
            data = json.loads(p.read_text(encoding="utf-8"))
            names.append(data.get("profile_name") or p.stem)
        except Exception:
            continue
    if DEFAULT_PROFILE not in names:
        names.insert(0, DEFAULT_PROFILE)
    if FARAZ_PROFILE not in names:
        names.append(FARAZ_PROFILE)
    return names


def save_profile(name: str, ss) -> str:
    bundle = serialize_state(ss, name)
    _profile_path(name).write_text(json.dumps(bundle, indent=2), encoding="utf-8")
    return bundle["updated_at"]


def load_profile(name: str, ss) -> bool:
    seed_default_profiles()
    p = _profile_path(name)
    if not p.is_file():
        save_profile(name, ss)
        return False
    bundle = json.loads(p.read_text(encoding="utf-8"))
    apply_bundle(bundle, ss)
    return True


def create_profile(name: str, ss, duplicate_current: bool = False) -> str:
    clean = (name or "").strip() or "New Workspace"
    if not duplicate_current:
        empty_bundle = serialize_state({}, clean)
        _profile_path(clean).write_text(json.dumps(empty_bundle, indent=2), encoding="utf-8")
    else:
        save_profile(clean, ss)
    return clean


def rename_profile(old_name: str, new_name: str, ss) -> str:
    clean_new = (new_name or "").strip()
    if not clean_new or clean_new == old_name:
        return old_name
    old_p = _profile_path(old_name)
    new_p = _profile_path(clean_new)
    if old_p.is_file():
        bundle = json.loads(old_p.read_text(encoding="utf-8"))
        bundle["profile_name"] = clean_new
        new_p.write_text(json.dumps(bundle, indent=2), encoding="utf-8")
        if old_p != new_p and old_name != DEFAULT_PROFILE:
            old_p.unlink(missing_ok=True)
    else:
        save_profile(clean_new, ss)
    return clean_new


def delete_profile(name: str) -> str:
    if name != DEFAULT_PROFILE:
        _profile_path(name).unlink(missing_ok=True)
    return DEFAULT_PROFILE


def export_profile_json(name: str, ss) -> bytes:
    return json.dumps(serialize_state(ss, name), indent=2).encode("utf-8")


def import_profile_json(raw_bytes: bytes, ss, override_name: str | None = None) -> str:
    bundle = json.loads(raw_bytes.decode("utf-8"))
    name = (override_name or bundle.get("profile_name") or "Imported Workspace").strip()
    bundle["profile_name"] = name
    _profile_path(name).write_text(json.dumps(bundle, indent=2), encoding="utf-8")
    apply_bundle(bundle, ss)
    return name


seed_default_profiles()
