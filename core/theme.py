"""Live theme presets + CSS (background, accent, text)."""
PRESETS = {  # background, accent, text
    "Slate Cyan": ("#111922", "#2BB6C4", "#CBD5E1"),
    "Cyber Cyan HUD": ("#050b14", "#22d3ee", "#cfe9f5"),
    "Serika Dark": ("#323437", "#e2b714", "#d1d0c5"),
    "Aether": ("#101820", "#26e3c4", "#e1e6ea"),
    "Catppuccin": ("#1e1e2e", "#cba6f7", "#cdd6f4"),
    "Light": ("#f6f8fa", "#0969da", "#1f2328"),
}

_SANS = "'Inter','SF Pro Display',system-ui,-apple-system,sans-serif"
_MONO = "'JetBrains Mono',ui-monospace,Menlo,monospace"


def css(bg, ac, tx, logo_uri=""):
    is_slate = bg.lower() in ("#111922", "#0b111e")
    panel = "#18222F" if is_slate else "color-mix(in srgb,var(--bg) 90%,var(--tx) 10%)"
    border = "#2A384A" if is_slate else "color-mix(in srgb,var(--ac) 40%,transparent)"
    recessed = "#0E151E" if is_slate else "var(--bg)"
    rec_border = "#263344" if is_slate else "var(--border)"
    heading = "#F1F5F9" if is_slate else "var(--tx)"
    muted = "#7E8FA6" if is_slate else "color-mix(in srgb,var(--tx) 65%,transparent)"
    logo_bg = f'background-image:url("{logo_uri}");' if logo_uri else ""
    return f"""<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;600;700&display=swap');
:root{{--bg:{bg};--ac:{ac};--tx:{tx};--panel:{panel};--border:{border};--recessed:{recessed};--rec-border:{rec_border};--heading:{heading};--muted:{muted};--amber:#D9822B}}
.stApp,header[data-testid="stHeader"]{{background:var(--bg)}}
.stApp,.stApp p,.stApp label,.stApp li,.stApp button{{
 color:var(--tx);font-family:{_SANS}}}
.stApp h1,.stApp h2,.stApp h3{{color:var(--heading);font-family:{_SANS};letter-spacing:-.01em;font-weight:700}}
[data-testid="stHeaderActionElements"],[data-testid="stHeading"] a,h1 a,h2 a,h3 a,h4 a{{display:none!important}}
.stApp span:not([data-testid="stIconMaterial"]):not([translate="no"]):not(.material-symbols-rounded):not(.material-icons){{color:var(--tx)}}
[data-testid="stIconMaterial"],.material-symbols-rounded,.material-icons,
[data-testid="stExpander"] span[translate="no"],[data-testid="stPopover"] span[translate="no"],[data-testid="stFileUploader"] span[translate="no"]{{
 font-family:'Material Symbols Rounded','Material Icons'!important}}
header[data-testid="stHeader"]{{background:transparent!important;height:2.2rem!important;min-height:2.2rem!important}}
[data-testid="stAppViewContainer"] > .main .block-container,.stMainBlockContainer{{max-width:100%!important;width:100%!important;padding-left:1.5rem!important;padding-right:1.5rem!important;padding-top:1.5rem!important}}
.hud{{font-family:{_MONO}!important;letter-spacing:.08em;color:var(--ac)!important;font-size:.78rem;font-weight:700;
 border-left:3px solid var(--ac);padding-left:8px;margin-bottom:10px}}
code,pre,.mono,.ht th,.ht td:nth-child(n+2){{font-family:{_MONO}}}
[data-testid="stMetricValue"],[data-testid="stMetricValue"]>div,[data-testid="stMetricValue"] span{{
 font-family:'JetBrains Mono','IBM Plex Mono','SFMono-Regular',Menlo,monospace!important;
 font-variant-numeric:tabular-nums!important;font-weight:600!important;letter-spacing:-0.02em!important;color:var(--ac)!important}}
[data-testid="stVerticalBlockBorderWrapper"]{{border:1px solid var(--border)!important;
 background:var(--panel)!important;border-radius:8px!important;padding:16px 18px!important}}
.stProgress>div>div>div>div{{background:var(--ac)}}
.stApp input,.stApp textarea,.stApp [data-baseweb="select"]>div,.stApp [data-baseweb="input"]>div,.stApp [data-baseweb="base-input"]{{
 background:var(--recessed)!important;border-color:var(--rec-border)!important;color:var(--heading)!important;border-radius:6px!important}}
.stApp input:focus,.stApp textarea:focus,.stApp [data-baseweb="select"]>div:focus-within,.stApp [data-baseweb="input"]>div:focus-within{{
 border-color:var(--ac)!important;box-shadow:0 0 0 1px color-mix(in srgb,var(--ac) 35%,transparent)!important}}
.stApp button[kind="primary"]{{
 background:var(--ac)!important;color:#0E151E!important;border:1px solid var(--ac)!important;
 font-weight:700!important;border-radius:6px!important;transition:all .15s ease!important}}
.stApp button[kind="primary"] p,.stApp button[kind="primary"] span{{color:#0E151E!important;font-weight:700!important}}
.stApp button[kind="primary"]:hover{{background:#38C6D4!important;border-color:#38C6D4!important;transform:translateY(-1px);box-shadow:0 4px 12px rgba(43,182,196,.22)!important}}
.stApp button[kind="secondary"]{{
 background:var(--panel)!important;color:#E2E8F0!important;border:1px solid var(--border)!important;
 border-radius:6px!important;transition:all .15s ease!important}}
.stApp button[kind="secondary"]:hover{{border-color:var(--ac)!important;color:#FFFFFF!important}}
[data-testid="stHorizontalBlock"]:has(.cure-logo-link){{
 display:flex!important;flex-wrap:nowrap!important;align-items:center!important;gap:6px!important;
 min-height:50px!important;background:#16202C!important;border:1px solid #2A384A!important;border-radius:8px!important;
 padding:6px 16px!important;margin-bottom:1.25rem!important}}
[data-testid="stHorizontalBlock"]:has(.cure-logo-link) > [data-testid="stColumn"]{{
 flex:0 0 auto!important;width:auto!important;min-width:0!important}}
[data-testid="stHorizontalBlock"]:has(.cure-logo-link) > [data-testid="stColumn"]:has(.nav-spacer){{
 flex:1 1 auto!important}}
.cure-logo-link{{display:inline-flex;align-items:center;padding:2px 8px 2px 2px;border-radius:8px;border:1px solid transparent;
 text-decoration:none;overflow:visible;transition:all 0.2s ease;cursor:pointer;margin-right:6px}}
.cure-logo-link img{{height:44px!important;width:107px!important;max-height:none!important;display:block}}
.cure-hero-logo{{height:120px;width:291px;margin:0.5rem 0 1rem 0;overflow:visible}}
.cure-hero-logo img{{height:120px!important;width:291px!important;max-height:none!important;max-width:none!important;display:block}}
.cure-logo-link:hover{{transform:translateY(-1px);border-color:var(--ac);background:rgba(24,34,47,0.72);
 box-shadow:0 4px 14px rgba(43,182,196,0.2);filter:brightness(1.08)}}
.hud-breadcrumb{{font-family:{_MONO};font-size:.74rem;color:var(--muted);text-align:right;white-space:nowrap;margin-right:8px}}
.hud-breadcrumb span{{color:var(--ac)}}
.stApp .st-key-nav_workspace button[kind="secondary"],.stApp .st-key-nav_a button[kind="secondary"],
.stApp .st-key-nav_b button[kind="secondary"],.stApp .st-key-nav_c button[kind="secondary"]{{
 width:auto!important;background:transparent!important;border:1px solid transparent!important;border-radius:6px!important;
 padding:6px 12px!important;min-height:34px!important;font-size:.82rem!important;font-weight:500!important;box-shadow:none!important;transition:all .15s ease!important}}
.stApp .st-key-nav_workspace button[kind="secondary"] p,.stApp .st-key-nav_a button[kind="secondary"] p,
.stApp .st-key-nav_b button[kind="secondary"] p,.stApp .st-key-nav_c button[kind="secondary"] p{{
 color:#94A3B8!important;white-space:nowrap!important;font-size:.82rem!important;font-weight:500!important}}
.stApp .st-key-nav_workspace button[kind="secondary"]:hover,.stApp .st-key-nav_a button[kind="secondary"]:hover,
.stApp .st-key-nav_b button[kind="secondary"]:hover,.stApp .st-key-nav_c button[kind="secondary"]:hover{{
 background:rgba(255,255,255,0.04)!important;border-color:transparent!important;transform:none!important}}
.stApp .st-key-nav_workspace button[kind="secondary"]:hover p,.stApp .st-key-nav_a button[kind="secondary"]:hover p,
.stApp .st-key-nav_b button[kind="secondary"]:hover p,.stApp .st-key-nav_c button[kind="secondary"]:hover p{{
 color:#F1F5F9!important}}
.stApp .st-key-nav_workspace button[kind="primary"],.stApp .st-key-nav_a button[kind="primary"],
.stApp .st-key-nav_b button[kind="primary"],.stApp .st-key-nav_c button[kind="primary"]{{
 width:auto!important;background:#223042!important;border:1px solid #38BDF8!important;border-radius:6px!important;
 padding:6px 12px!important;min-height:34px!important;box-shadow:none!important;transform:none!important}}
.stApp .st-key-nav_workspace button[kind="primary"] p,.stApp .st-key-nav_a button[kind="primary"] p,
.stApp .st-key-nav_b button[kind="primary"] p,.stApp .st-key-nav_c button[kind="primary"] p{{
 color:#F1F5F9!important;white-space:nowrap!important;font-size:.82rem!important;font-weight:600!important}}
.sc{{display:flex;gap:10px;align-items:flex-start;padding:9px 12px;margin:6px 0;border:1px solid color-mix(in srgb,var(--c) 30%,transparent);
 border-left:4px solid var(--c);border-radius:6px;background:var(--sc-bg,color-mix(in srgb,var(--c) 10%,transparent));font-size:.88rem;line-height:1.4}}
.sc.fail{{--c:#EF4444;--sc-bg:rgba(239,68,68,.10);border-color:rgba(239,68,68,.28);border-left-color:#EF4444}}
.sc.pass,.sc.info{{--c:#22C55E;--sc-bg:rgba(34,197,94,.10);border-color:rgba(34,197,94,.28);border-left-color:#22C55E}}
.sc.warning{{--c:#F59E0B;--sc-bg:rgba(245,158,11,.10);border-color:rgba(245,158,11,.28);border-left-color:#F59E0B}}
.sc .dot{{flex:none;width:9px;height:9px;border-radius:50%;background:var(--c);margin-top:6px}}
.ht{{max-height:380px;overflow:auto;border:1px solid var(--border);background:var(--bg);border-radius:6px}}
.ht table{{border-collapse:collapse;width:100%;font-size:.85rem}}
.ht th{{position:sticky;top:0;z-index:2;background:var(--panel);text-align:left;color:var(--ac);padding:7px 10px;white-space:nowrap;
 border-bottom:1px solid var(--border);font-size:.78rem}}
.ht td{{padding:5px 10px;border-bottom:1px solid color-mix(in srgb,var(--tx) 12%,transparent)}}
.ht tr:hover td{{background:color-mix(in srgb,var(--ac) 8%,transparent)}}
.info{{display:inline-flex;align-items:center;justify-content:center;width:15px;height:15px;font-size:10px;border-radius:50%;
 border:1px solid #475569;color:#94A3B8!important;margin-left:6px;cursor:help;position:relative;font-weight:700;font-style:normal;vertical-align:middle}}
.info .tipbox{{visibility:hidden;opacity:0;position:absolute;z-index:999;bottom:130%;left:50%;transform:translateX(-50%);width:230px;white-space:normal;
 background:#0F172A;border:1px solid #334155;color:#E2E8F0!important;padding:8px 10px;border-radius:6px;font-size:11.5px;line-height:1.4;
 pointer-events:none;font-weight:400;text-align:left;letter-spacing:0;transition:opacity .15s ease}}
.info:hover .tipbox{{visibility:visible;opacity:1}}
.ht th .info .tipbox{{bottom:auto;top:130%}}
.ht th:first-child .info .tipbox,.ht td:first-child .info .tipbox{{left:0;transform:none}}
.ht th:nth-last-child(-n+2) .info .tipbox,.ht td:nth-last-child(-n+2) .info .tipbox{{left:auto;right:0;transform:none}}
[data-testid="stPopoverBody"]{{min-width:min(640px,92vw);background:var(--bg);border:1px solid var(--ac);z-index:9999}}
.stApp .st-key-home_logo_btn button,.stApp .st-key-home_logo_btn button[kind="secondary"]{{
 {logo_bg}background-color:transparent!important;background-repeat:no-repeat!important;background-position:center!important;background-size:108px auto!important;
 width:124px!important;height:36px!important;min-height:36px!important;border:1px solid transparent!important;border-radius:8px!important;
 padding:2px 6px!important;cursor:pointer;overflow:visible!important;transition:all 0.2s ease!important;box-shadow:none!important}}
.stApp .st-key-home_logo_btn button:hover,.stApp .st-key-home_logo_btn button[kind="secondary"]:hover{{
 transform:translateY(-1px);border-color:var(--ac)!important;background-color:rgba(19,28,46,0.72)!important;
 box-shadow:0 4px 16px rgba(31,182,193,0.22)!important;filter:brightness(1.08)}}
[data-testid="stHorizontalBlock"]:has(.st-key-card_workspace){{align-items:stretch!important}}
.st-key-card_workspace,.st-key-card_a,.st-key-card_b,.st-key-card_c{{height:100%}}
.st-key-card_workspace button,.st-key-card_a button,.st-key-card_b button,.st-key-card_c button{{
 width:100%!important;min-height:205px!important;height:100%!important;padding:22px!important;
 background:var(--panel)!important;border:1px solid var(--border)!important;border-radius:10px!important;
 display:flex!important;flex-direction:column!important;align-items:flex-start!important;justify-content:flex-start!important;
 text-align:left!important;white-space:normal!important;transition:all 0.2s ease!important;cursor:pointer}}
.st-key-card_workspace button>div,.st-key-card_a button>div,.st-key-card_b button>div,.st-key-card_c button>div,
.st-key-card_workspace button [data-testid="stMarkdownContainer"],.st-key-card_a button [data-testid="stMarkdownContainer"],
.st-key-card_b button [data-testid="stMarkdownContainer"],.st-key-card_c button [data-testid="stMarkdownContainer"]{{
 width:100%!important;height:100%!important;display:flex!important;flex-direction:column!important;
 align-items:flex-start!important;justify-content:space-between!important;text-align:left!important;white-space:normal!important}}
.st-key-card_workspace button p,.st-key-card_a button p,.st-key-card_b button p,.st-key-card_c button p{{
 white-space:pre-line!important;overflow:visible!important;text-overflow:unset!important;
 text-align:left!important;line-height:1.5!important;width:100%!important;margin:0!important}}
.st-key-card_workspace button strong,.st-key-card_a button strong,.st-key-card_b button strong,.st-key-card_c button strong{{
 display:block!important;font-size:1.1rem!important;font-weight:700!important;margin-bottom:8px!important}}
.st-key-card_workspace button em,.st-key-card_a button em,.st-key-card_b button em,.st-key-card_c button em{{
 display:block!important;font-style:normal!important;color:var(--ac)!important;font-weight:600!important;
 font-size:.9rem!important;margin-top:16px!important;transition:filter .2s ease}}
.st-key-card_workspace button:hover,.st-key-card_a button:hover,.st-key-card_b button:hover,.st-key-card_c button:hover{{
 border-color:var(--ac)!important;box-shadow:0 6px 24px color-mix(in srgb,var(--ac) 24%,transparent)!important;
 transform:translateY(-2px)}}
.st-key-card_workspace button:hover em,.st-key-card_a button:hover em,.st-key-card_b button:hover em,.st-key-card_c button:hover em{{
 filter:brightness(1.25)}}
@keyframes flipLeafNext0{{
 0%{{transform:rotateY(0deg);opacity:0.96;box-shadow:-8px 0 24px rgba(0,0,0,0.45)}}
 50%{{transform:rotateY(-90deg);opacity:0.92;box-shadow:-20px 0 42px rgba(0,0,0,0.75)}}
 92%{{transform:rotateY(-180deg);opacity:0.25}}
 100%{{transform:rotateY(-180deg);opacity:0;visibility:hidden}}
}}
@keyframes flipLeafNext1{{
 0%{{transform:rotateY(0deg);opacity:0.96;box-shadow:-8px 0 24px rgba(0,0,0,0.45)}}
 50%{{transform:rotateY(-90deg);opacity:0.92;box-shadow:-20px 0 42px rgba(0,0,0,0.75)}}
 92%{{transform:rotateY(-180deg);opacity:0.25}}
 100%{{transform:rotateY(-180deg);opacity:0;visibility:hidden}}
}}
@keyframes flipLeafPrev0{{
 0%{{transform:rotateY(0deg);opacity:0.96;box-shadow:8px 0 24px rgba(0,0,0,0.45)}}
 50%{{transform:rotateY(90deg);opacity:0.92;box-shadow:20px 0 42px rgba(0,0,0,0.75)}}
 92%{{transform:rotateY(180deg);opacity:0.25}}
 100%{{transform:rotateY(180deg);opacity:0;visibility:hidden}}
}}
@keyframes flipLeafPrev1{{
 0%{{transform:rotateY(0deg);opacity:0.96;box-shadow:8px 0 24px rgba(0,0,0,0.45)}}
 50%{{transform:rotateY(90deg);opacity:0.92;box-shadow:20px 0 42px rgba(0,0,0,0.75)}}
 92%{{transform:rotateY(180deg);opacity:0.25}}
 100%{{transform:rotateY(180deg);opacity:0;visibility:hidden}}
}}
@keyframes spreadEaseNext0{{0%{{opacity:0.35;transform:translateX(14px)}}100%{{opacity:1;transform:translateX(0)}}}}
@keyframes spreadEaseNext1{{0%{{opacity:0.35;transform:translateX(14px)}}100%{{opacity:1;transform:translateX(0)}}}}
@keyframes spreadEasePrev0{{0%{{opacity:0.35;transform:translateX(-14px)}}100%{{opacity:1;transform:translateX(0)}}}}
@keyframes spreadEasePrev1{{0%{{opacity:0.35;transform:translateX(-14px)}}100%{{opacity:1;transform:translateX(0)}}}}
[data-testid="stVerticalBlock"]:has(.notebook-spread-stage){{perspective:1800px}}
[data-testid="stHorizontalBlock"]:has(.nb-spine){{
 position:relative!important;gap:0!important;background:#111922!important;
 max-width:1280px!important;min-height:780px!important;margin:0 auto 16px auto!important;
 border:1px solid #2A384A!important;border-radius:10px!important;padding:22px 18px!important;
 box-shadow:0 16px 40px rgba(0,0,0,.45)!important;
 transform-style:preserve-3d!important;will-change:transform,opacity;overflow:hidden!important}}
[data-testid="stHorizontalBlock"]:has(.notebook-spread-stage.flip-next.parity-0){{animation:spreadEaseNext0 0.55s cubic-bezier(0.22,1,0.36,1)}}
[data-testid="stHorizontalBlock"]:has(.notebook-spread-stage.flip-next.parity-1){{animation:spreadEaseNext1 0.55s cubic-bezier(0.22,1,0.36,1)}}
[data-testid="stHorizontalBlock"]:has(.notebook-spread-stage.flip-prev.parity-0){{animation:spreadEasePrev0 0.55s cubic-bezier(0.22,1,0.36,1)}}
[data-testid="stHorizontalBlock"]:has(.notebook-spread-stage.flip-prev.parity-1){{animation:spreadEasePrev1 0.55s cubic-bezier(0.22,1,0.36,1)}}
.nb-turn-leaf{{position:absolute;top:14px;bottom:14px;pointer-events:none;z-index:20;border-radius:6px;
 background-color:#15202E;background-image:repeating-linear-gradient(transparent,transparent 27px,rgba(43,182,196,0.06) 28px);
 border:1px solid #2BB6C433;backface-visibility:hidden;will-change:transform,opacity}}
.nb-turn-leaf.flip-next{{left:50%;width:calc(50% - 14px);transform-origin:left center}}
.nb-turn-leaf.flip-prev{{left:14px;width:calc(50% - 14px);transform-origin:right center}}
.nb-turn-leaf.flip-next.parity-0{{animation:flipLeafNext0 0.55s cubic-bezier(0.22,1,0.36,1) forwards}}
.nb-turn-leaf.flip-next.parity-1{{animation:flipLeafNext1 0.55s cubic-bezier(0.22,1,0.36,1) forwards}}
.nb-turn-leaf.flip-prev.parity-0{{animation:flipLeafPrev0 0.55s cubic-bezier(0.22,1,0.36,1) forwards}}
.nb-turn-leaf.flip-prev.parity-1{{animation:flipLeafPrev1 0.55s cubic-bezier(0.22,1,0.36,1) forwards}}
[data-testid="stHorizontalBlock"]:has(.nb-spine) > [data-testid="stColumn"]{{
 padding:6px 14px!important}}
.nb-page-hdr{{font-family:{_MONO};font-size:.76rem;color:#7E8FA6;display:flex;justify-content:space-between;
 align-items:center;border-bottom:1px solid #263344;padding-bottom:8px;margin-bottom:14px}}
.nb-page-hdr strong{{color:#2BB6C4;letter-spacing:.06em}}
.nb-proto{{background-color:#131D29;
 background-image:repeating-linear-gradient(transparent,transparent 27px,rgba(43,182,196,.045) 28px);
 border:1px solid #263344;border-radius:8px;padding:14px 16px;margin-bottom:12px;font-size:.86rem;line-height:1.55;color:#CBD5E1}}
.nb-proto h4{{margin:0 0 6px 0;font-size:.84rem;color:#2BB6C4;font-family:{_MONO};letter-spacing:.05em;text-transform:uppercase}}
.nb-proto ul,.nb-proto ol{{margin:4px 0 8px 18px;padding:0}}
.nb-proto li{{margin-bottom:4px}}
.nb-proto a.nb-ext,.nb-calc-box a.nb-ext{{color:#5EEAD4!important;text-decoration:none;border-bottom:1px dotted rgba(94,234,212,0.45);font-weight:500;transition:color 0.15s ease,border-color 0.15s ease}}
.nb-proto a.nb-ext:hover,.nb-calc-box a.nb-ext:hover{{color:#2BB6C4!important;text-decoration:underline;border-bottom-color:transparent}}
.nb-warn{{border-left:3px solid #D9822B;background:rgba(217,130,43,.09);padding:8px 12px;border-radius:5px;font-size:.82rem;color:#F59E0B;margin-top:8px}}
.nb-spine{{width:100%;height:100%;min-height:740px;
 background:linear-gradient(90deg,transparent 48.5%,rgba(0,0,0,0.45) 50%,rgba(43,182,196,0.08) 50.4%,transparent 52%);
 border-radius:2px}}
.nb-gate-locked{{border:1px solid #D9822B;background:rgba(217,130,43,.09);border-radius:6px;
 padding:8px 12px;font-size:.82rem;color:#F59E0B;margin-top:6px}}
.nb-calc-box{{border:1px solid #263344;background:#0E151E;border-radius:8px;padding:12px 14px;
 font-family:{_MONO};font-size:.82rem;line-height:1.55;margin:8px 0}}
.nb-topbar{{max-width:1280px;margin:0 auto 10px auto;display:flex;justify-content:space-between;align-items:center;
 padding:8px 14px;background:#16202C;border:1px solid #2A384A;border-radius:8px;font-family:{_MONO};font-size:.8rem}}
.nb-topbar-title{{color:#F1F5F9;font-weight:700;letter-spacing:.03em}}
.nb-topbar-pages{{color:#2BB6C4;font-weight:600}}
.nb-toc-card{{background:#131D29;border:1px solid #263344;border-radius:8px;padding:10px 14px;margin-bottom:8px;
 display:flex;justify-content:space-between;align-items:center;gap:10px}}
.nb-toc-title{{font-size:.88rem;font-weight:700;color:#F1F5F9;margin-bottom:2px}}
.nb-toc-sub{{font-family:{_MONO};font-size:.74rem;color:#7E8FA6}}
.nb-toc-badge{{font-family:{_MONO};font-size:.70rem;font-weight:700;padding:3px 8px;border-radius:4px;white-space:nowrap;letter-spacing:.05em}}
.nb-toc-badge.done{{background:rgba(34,197,94,.14);color:#22C55E;border:1px solid rgba(34,197,94,.35)}}
.nb-toc-badge.todo{{background:rgba(126,143,166,.12);color:#94A3B8;border:1px solid #2A384A}}
.saved-pill{{font-family:{_MONO};font-size:.72rem;color:#7E8FA6;white-space:nowrap;margin-right:6px}}
.saved-pill span{{color:#22C55E}}
</style>"""
