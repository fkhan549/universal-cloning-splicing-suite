"""Live theme presets + CSS (background, accent, text)."""
PRESETS = {  # background, accent, text  (community-style palettes, approximated)
    "Cyber Cyan HUD": ("#050b14", "#22d3ee", "#cfe9f5"),
    "Serika Dark": ("#323437", "#e2b714", "#d1d0c5"),
    "Aether": ("#101820", "#26e3c4", "#e1e6ea"),
    "Catppuccin": ("#1e1e2e", "#cba6f7", "#cdd6f4"),
    "Light": ("#f6f8fa", "#0969da", "#1f2328"),
}


def css(bg, ac, tx):
    return f"""<style>
:root{{--bg:{bg};--ac:{ac};--tx:{tx};--panel:color-mix(in srgb,var(--bg) 90%,var(--tx) 10%)}}
.stApp,header[data-testid="stHeader"]{{background:var(--bg)}}
.stApp,.stApp p,.stApp label,.stApp span,.stApp li,.stApp h1,.stApp h2,.stApp h3{{color:var(--tx)}}
.stApp h1,.stApp h2,.stApp h3,.hud{{font-family:ui-monospace,Menlo,monospace;letter-spacing:.06em}}
.hud{{color:var(--ac)!important;font-size:.8rem;font-weight:700}}
[data-testid="stVerticalBlockBorderWrapper"]{{border:1px solid color-mix(in srgb,var(--ac) 40%,transparent)!important;
 background:var(--panel);border-radius:3px!important;position:relative}}
[data-testid="stVerticalBlockBorderWrapper"]::before,[data-testid="stVerticalBlockBorderWrapper"]::after{{content:"";
 position:absolute;width:14px;height:14px;pointer-events:none}}
[data-testid="stVerticalBlockBorderWrapper"]::before{{top:-1px;left:-1px;border-top:2px solid var(--ac);border-left:2px solid var(--ac)}}
[data-testid="stVerticalBlockBorderWrapper"]::after{{bottom:-1px;right:-1px;border-bottom:2px solid var(--ac);border-right:2px solid var(--ac)}}
[data-testid="stMetricValue"]{{color:var(--ac)!important}}
.stProgress>div>div>div>div{{background:var(--ac)}}
</style>"""
