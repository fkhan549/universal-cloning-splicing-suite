# Project Context: CURE RNA Lab — Cloning, QC & Splicing Suite

## 1. Overview & Architecture
- **Framework:** Python + Streamlit (`streamlit run app.py`)
- **Brand Identity:** CURE RNA Lab ("Cloning, QC & Splicing Suite") — a molecular biology, pre-mRNA splicing, plasmid cloning, and Sanger QC workbench.
- **Core Files:**
  - `app.py`: Main entry point, page config, global HUD header, and view router.
  - `core/theme.py`: Theme presets, CSS overrides, typography, and card/button styling.
  - `core/ui.py`: Shared HTML tables, hover tooltips, and QC/status card components.
  - `core/map_component.py`: Interactive Plasmid Radar (circular & zoomed linear sequence viewer with drag-selection and restriction enzyme tracks).
  - `core/spellchecker.py`: Construct & primer spellchecker (Tool A).
  - `core/mutagenesis.py`: Mutagenesis primer design & mutant `.gb`/`.xdna` export (Tool B, Tab 1).
  - `core/annotate.py`, `core/ncbi.py`, `core/parser.py`, `core/sanger_qc.py`: Domain logic modules.
  - `assets/CURElogo.svg`: Ultra-bold text-free cyan plasmid C-ring used for the 16x16 browser tab favicon (loaded via `Path("assets/CURElogo.svg")` and encoded as `data:image/svg+xml` in `st.set_page_config`).
  - `assets/cure_logo.svg`: Horizontal `C + URE / RNA LAB` SVG wordmark used as the clickable top-left Home button.

## 2. Design System & Non-Negotiable UI Rules
- **Theme (`Slate Cyan`):**
  - Canvas background: `#0B111E`
  - Elevated card/panel surfaces: `#131C2E`
  - Borders: `1px solid #24324A`
  - Primary accent: Vibrant teal-cyan `#1FB6C1`
  - Secondary highlight / splice junctions / warnings: Warm amber `#D9822B`
- **Typography Split:**
  - Geometric sans-serif (`'Inter', 'SF Pro Display', system-ui, sans-serif`) for UI titles, navigation items, card headings, descriptions, buttons, and form labels.
  - Monospace (`'JetBrains Mono', monospace`) strictly for uppercase `| HUD KICKERS`, SVG map coordinates/labels, DNA/primer sequences, and numeric telemetry readouts.
- **Zero-Emoji Policy:** Never use emojis anywhere in headers, navigation tabs, buttons, cards, or status labels.
- **SVG Rendering Rule:** Always encode local SVGs as `data:image/svg+xml` URIs via `urllib.parse.quote` (never pass `.svg` paths directly to `st.set_page_config`, which fails in Pillow) and ensure `overflow: visible` so circular strokes never clip.

## 3. Current Build Status & Roadmap
- **Step 1 (5-Bug Fix + Prompt 1 Completion):** Fix table `"i"` badge hover tooltips (`core/ui.py`), restore red/green/amber left-bordered QC cards with inline `st.expander`, fix `audit_primers()` argument mismatch (`app.py` / `core/spellchecker.py`), sync construct/variant `st.session_state` between Workspace and Tool B (`core/mutagenesis.py`), restore `assets/CURElogo.svg` tab favicon, and verify all 4 items of Prompt 1 (`Slate Cyan` theme, font split, full-card landing buttons, and clickable `assets/cure_logo.svg` Home logo with hover lift/glow).
- **Step 2 — Prompt 2 (`core/map_component.py`):** Implement smooth `requestAnimationFrame` edge auto-panning when click-dragging to select base pairs near the left/right edges in zoomed-in linear sequence view, syncing the selection anchor, live telemetry (`start–end · length bp · GC %`), and bottom scrollbar.
- **Step 3 — Prompt 3 (Sitewide HUD Top-Nav & Tool B UCSC Splicing View):**
  - Add a persistent global top nav bar across all views: left clickable `cure_logo.svg` Home mark + suite title, center tool-switcher tabs (`Sequence Workspace`, `Tool A: Spellchecker`, `Tool B: Design & Splicing`, `Tool C: Sanger QC`) with `[active]` pill styling, and right context breadcrumb + `Theme` selector.
  - Standardize `#131C2E` panels, `#0B111E` recessed inputs, and solid `#1FB6C1` primary CTA buttons across all 4 tools, plus build out Tool B's UCSC Genome Browser fetcher, interactive splicing/RepeatMasker/GC track, and In-Fusion primer audit panels.