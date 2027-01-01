"""The app's only custom CSS: the dark theme of the approved example site (base colours in .streamlit/config.toml).

Nothing is loaded from the internet: the Manrope font (ui/assets/Manrope-*.ttf, SIL Open Font License 1.1, see
ui/assets/OFL.txt) and the pictures are embedded as data URIs; Streamlit's own icon font is bundled with Streamlit.
Gel images are not restyled here (their colours are part of the result). The PDF/HTML report has its own white,
printable style (digesttwin/compare/report.py); nothing here reaches it.
"""

from __future__ import annotations

import base64
import html
from functools import lru_cache
from pathlib import Path

import streamlit as st

ASSETS = Path(__file__).resolve().parent / "assets"

# colours of the example's last :root block (and the values it uses directly)
BG = "#0b0914"          # page
HERO_BG = "#100d20"     # start page hero and strip
PANEL = "#141120"       # highlighted result area
PANEL_BORDER = "#38304f"
LINE = "#2e293e"        # section lines
ROW = "#2a2439"         # table row lines
TEXT = "#f4f1ff"
MUTED = "#c6bfda"       # menu, secondary text
SOFT = "#bcb7cf"        # explanatory text
ACCENT = "#c2a5ff"
BUTTON = "#c5aaff"
BUTTON_HOVER = "#d9c5ff"
BUTTON_TEXT = "#181127"
BIG = "#c8b1ff"         # big result numbers
NAV_ON_BG = "#241d39"
NAV_ON = "#d6bdff"
GHOST_BORDER = "#4a4263"
FIELD = "#120f1d"
OK = "#7fe3b0"
FOOTER_BG = "#08060f"
CHART_PRIMARY = "#b596ff"
CHART_SECOND = "#497aff"

LOGO_SVG = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 40 44" fill="none" stroke="#c2a5ff" '
            'stroke-width="4" stroke-linecap="round"><path d="M6 3C6 27 34 17 34 41M34 3C34 27 6 17 6 41M10 8H30'
            'M10 36H30M15 14H25M15 30H25"/></svg>')


def data_uri(mime: str, data: bytes) -> str:
    return f"data:{mime};base64," + base64.b64encode(data).decode("ascii")


def logo_html(cls: str = "dt-logo") -> str:
    """DigestTwin logo (the example's DNA mark; st.html removes inline SVG, so it is an <img>)."""
    return (f'<div class="{cls}"><img src="{data_uri("image/svg+xml", LOGO_SVG.encode())}" alt="">'
            "<span>DigestTwin</span></div>")


@lru_cache(maxsize=1)
def _font_faces() -> str:
    faces = []
    for weight, name in ((400, "Manrope-Regular.ttf"), (700, "Manrope-Bold.ttf")):
        uri = data_uri("font/ttf", (ASSETS / name).read_bytes())
        faces.append(f'@font-face {{ font-family: "Manrope"; font-weight: {weight}; font-style: normal; '
                     f'font-display: swap; src: url({uri}) format("truetype"); }}')
    return "\n".join(faces)


# Full-bleed background of a centred block (top menu, footer): a wide shadow in the block's colour, clipped to its
# own height.
def _bleed(colour: str) -> str:
    return f"box-shadow: 0 0 0 100vmax {colour}; clip-path: inset(0 -100vmax);"



# Horizontal radios drawn as the example's segmented choice (.ch); the radio itself stays (same key and widget).
SEGMENTED_KEYS = ("topology", "input_mode", "cmp_source", "gel4_band_method", "gel4_method")


def _segmented() -> str:
    def sel(tail: str) -> str:
        return ", ".join(f".st-key-{k} {tail}" for k in SEGMENTED_KEYS)
    return (f"{sel('[role=\"radiogroup\"]')} {{ display: inline-flex; flex-wrap: wrap; gap: 0; border: 1px solid "
            f"{GHOST_BORDER}; border-radius: 9px; overflow: hidden; width: auto; }}\n"
            f"{sel('[role=\"radiogroup\"] > div + div')} {{ border-left: 1px solid {GHOST_BORDER}; }}\n"
            f"{sel('[data-testid=\"stRadioOption\"]')} {{ margin: 0; padding: 8px 16px; cursor: pointer; }}\n"
            f"{sel('[data-testid=\"stRadioOption\"] > div > div:first-child')} {{ display: none; }}\n"
            f"{sel('[data-testid=\"stRadioOption\"][data-selected=\"true\"]')} {{ background: {ACCENT}; }}\n"
            f"{sel('[data-testid=\"stRadioOption\"][data-selected=\"true\"] p')} {{ color: #150c2c; font-weight: 700; }}\n"
            f"{sel('[data-testid=\"stRadioOption\"] p')} {{ font-size: 15px; }}")


_SEGMENTED = _segmented()

CSS_BODY = f"""
/* page */
html, body, .stApp {{ background: {BG}; }}
.stApp, .stApp button, .stApp input, .stApp textarea {{ font-family: "Manrope", sans-serif; }}
[data-testid="stHeader"] {{ display: none; }}
[data-testid="stMain"] {{ overflow-x: clip; }}
.block-container {{ max-width: 1370px; padding: 0 32px 0; }}
.stApp, .stMarkdown p, .stMarkdown li, label {{ line-height: 1.55; }}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p {{ font-size: 0.93rem; color: {SOFT}; opacity: 1; }}
[data-testid="stMain"] h1 {{ font-weight: 700; color: {TEXT}; }}
[data-testid="stMain"] h3 {{ font-size: 22px; font-weight: 700; letter-spacing: -0.01em; color: {TEXT}; }}
[data-testid="stWidgetLabel"] p {{ font-size: 15px; font-weight: 700; color: {TEXT}; }}
a {{ color: {ACCENT}; }}
hr {{ border-color: {LINE} !important; }}

/* focus: one visible frame everywhere */
.stApp button:focus-visible, .stApp input:focus-visible, .stApp textarea:focus-visible,
.stApp [role="radio"]:focus-visible, .stApp [role="checkbox"]:focus-visible, .stApp [tabindex]:focus-visible,
.stApp label:has(input:focus-visible) {{ outline: 3px solid #8d6cf3 !important; outline-offset: 3px; }}

/* buttons: primary = lilac, secondary = outlined ("gh"), tertiary = link */
.stApp button[kind="primary"] {{
    background: {BUTTON}; color: {BUTTON_TEXT}; border: 0; border-radius: 12px; font-weight: 700;
    box-shadow: none; transition: transform .15s ease-out, background .15s;
}}
.stApp button[kind="primary"] p {{ color: {BUTTON_TEXT}; font-weight: 700; }}
.stApp button[kind="primary"]:hover {{ background: {BUTTON_HOVER}; color: {BUTTON_TEXT}; transform: translateY(-2px); }}
.stApp button[kind="secondary"] {{
    background: transparent; color: {TEXT}; border: 1px solid {GHOST_BORDER}; border-radius: 10px; font-weight: 700;
}}
.stApp button[kind="secondary"]:hover {{ border-color: {ACCENT}; color: {ACCENT}; }}
.stApp button[kind="secondary"]:hover p {{ color: {ACCENT}; }}
.stApp button[kind="tertiary"] {{ color: {ACCENT}; font-weight: 700; padding: 4px 0; min-height: 0; }}
.stApp button[kind="tertiary"]:hover {{ color: {BUTTON_HOVER}; }}
.stButton button p, .stDownloadButton button p {{ font-size: 15px; }}
/* disabled buttons: dark, readable grey text */
.stApp button:disabled, .stApp button[kind="primary"]:disabled {{
    background: #1c1830 !important; color: #9d97b4 !important; border: 1px solid {LINE} !important;
    box-shadow: none !important; opacity: 1 !important; transform: none !important; cursor: not-allowed;
}}
.stApp button:disabled p {{ color: #9d97b4 !important; }}

/* inputs, lists, upload, popover, editor, tooltip, alerts: dark and readable */
[data-baseweb="input"], [data-baseweb="textarea"], [data-baseweb="select"] > div, [data-baseweb="base-input"] {{
    background-color: {FIELD} !important; border-color: {GHOST_BORDER} !important;
}}
[data-baseweb="input"] input, [data-baseweb="textarea"] textarea, [data-baseweb="select"] span {{ color: {TEXT}; }}
[data-baseweb="input"] input::placeholder, [data-baseweb="textarea"] textarea::placeholder {{ color: #8f89a8; opacity: 1; }}
[data-baseweb="popover"] [role="listbox"], [data-baseweb="menu"] {{ background: #171426 !important; }}
[data-baseweb="popover"] [role="option"] {{ color: {TEXT}; }}
[data-baseweb="popover"] [role="option"]:hover, [data-baseweb="popover"] [aria-selected="true"] {{ background: #241d39 !important; }}
[data-baseweb="tag"] {{ background: #2f2350 !important; color: #e4d8ff !important; border-radius: 7px !important; }}
[data-baseweb="tag"] span {{ color: #e4d8ff !important; }}
/* selected values of a multiselect (Streamlit 1.68 draws them as [data-tag]): dark text on the light purple */
[data-testid="stMultiSelectTagsContainer"] [data-tag], [data-testid="stMultiSelectTagsContainer"] [data-tag] * {{
    color: {BUTTON_TEXT} !important; font-weight: 600; }}
[data-testid="stMultiSelectTagsContainer"] [data-tag] {{ background: {BUTTON} !important; }}
[data-testid="stFileUploaderDropzone"] {{
    background: {FIELD}; border: 1.5px dashed #6a5a99; border-radius: 10px; color: {TEXT};
}}
[data-testid="stFileUploaderDropzone"] small, [data-testid="stFileUploaderDropzoneInstructions"] span {{ color: {SOFT}; }}
[data-testid="stPopoverBody"] {{ background: #171426; border: 1px solid {PANEL_BORDER}; color: {TEXT}; }}
[data-testid="stTooltipContent"], [data-baseweb="tooltip"] > div {{ background: #241d39 !important; color: {TEXT} !important; }}
[data-testid="stAlertContainer"] {{ border-radius: 10px; }}
[data-testid="stAlertContainer"] p, [data-testid="stAlertContainer"] li {{ color: {TEXT}; }}
[data-testid="stExpander"] details {{ border-color: {LINE}; }}
[data-testid="stExpander"] summary:hover p {{ color: {ACCENT}; }}
[data-testid="stDataFrame"], [data-testid="stDataEditor"] {{ border: 1px solid {ROW}; border-radius: 8px; }}
[data-testid="stCode"] pre, [data-testid="stCodeBlock"] pre {{ background: {FIELD}; }}
[data-testid="stSpinner"] p {{ color: {SOFT}; }}
{_SEGMENTED}

/* top menu: sticky, fully opaque, full width; logo left, steps centred, "Sıfırla" right */
[data-testid="stLayoutWrapper"]:has(> .st-key-dt_topbar) {{ position: sticky; top: 0; z-index: 999; }}
.st-key-dt_topbar {{
    position: relative; background: {BG}; {_bleed(BG)} min-height: 78px; padding: 10px 0; margin-bottom: 0;
}}
.st-key-dt_topbar::after {{
    content: ""; position: absolute; left: -100vmax; right: -100vmax; bottom: 0; height: 1px; background: #ffffff14;
}}
.st-key-dt_topbar button {{
    border: 0 !important; background: transparent !important; box-shadow: none !important; padding: 10px;
    min-height: 38px; color: {MUTED}; border-radius: 8px; transform: none !important;
}}
.st-key-dt_topbar button p {{ font-size: 14px; font-weight: 700; white-space: nowrap; color: {MUTED}; }}
.st-key-dt_topbar button:hover p {{ color: #fff; }}
.st-key-dt_topbar button[kind="primary"] {{ background: {NAV_ON_BG} !important; }}
.st-key-dt_topbar button[kind="primary"] p {{ color: {NAV_ON}; }}
.dt-logo {{ display: flex; align-items: center; gap: 9px; white-space: nowrap; font-weight: 700; font-size: 23px;
            letter-spacing: -1px; color: {TEXT}; }}
.dt-logo img {{ width: 32px; height: auto; }}
/* the logo is a button to the start page: an invisible button lies over the logo */
.st-key-dt_logo {{ position: relative; }}
.st-key-dt_logo [data-testid="stElementContainer"]:has(button) {{ position: absolute; inset: 0; width: 100% !important;
    margin: 0 !important; z-index: 2; }}
.st-key-dt_logo [data-testid="stElementContainer"]:has(button) > div,
.st-key-dt_logo button {{ width: 100%; height: 100%; }}
.st-key-dt_logo button {{ opacity: 0; cursor: pointer; }}
.st-key-dt_logo button:focus-visible {{ opacity: 1; background: transparent; outline: 2px solid #8d6cf3; }}
.st-key-dt_logo button:focus-visible p {{ visibility: hidden; }}

/* module header: "ADIM 01", title, one sentence */
.dt-over {{
    font-size: 13px; letter-spacing: .15em; font-weight: 700; color: {ACCENT}; display: flex; gap: 12px;
    align-items: center; text-transform: uppercase;
}}
.dt-over::before {{ content: ""; width: 30px; height: 2px; background: currentColor; }}
.st-key-dt_step_head {{ padding-top: 64px; }}
.st-key-dt_step_head h1 {{ font-size: 44px; line-height: 1.15; letter-spacing: -.045em; padding: 0; margin: 0; }}
.dt-lead {{ color: {SOFT}; font-size: 18px; line-height: 1.55; margin: 8px 0 26px 0; max-width: 60rem; }}
.st-key-dt_step_nav {{ margin-top: 48px; border-top: 1px solid {LINE}; padding-top: 28px; margin-bottom: 72px; }}

/* highlighted result area (example .dk): the one panel of a page (containers with key dt_hl_*) */
[class*="st-key-dt_hl_"] {{
    border: 1px solid {PANEL_BORDER}; border-radius: 18px; padding: 30px 34px;
    background: radial-gradient(ellipse at 85% 5%, #261c40, transparent 72%), {PANEL};
}}
/* plain sections (former white cards): no box */
[class*="st-key-dt_card_"] {{ background: transparent; border: 0; padding: 0; box-shadow: none; }}
[data-testid="stVerticalBlockBorderWrapper"]:has(> div > [data-testid="stVerticalBlock"]) {{ background: transparent; }}
.dt-mu {{ color: {SOFT}; font-size: 15px; }}
.dt-big {{ font-size: clamp(32px, 3.4vw, 54px); font-weight: 700; letter-spacing: -.045em; line-height: 1.08;
           color: {BIG}; margin: 10px 0; overflow-wrap: anywhere; }}
.dt-small {{ display: block; color: {MUTED}; font-size: 15px; }}
.dt-ok {{ color: {OK}; font-weight: 700; }}
.dt-warn {{ color: #ffbe5c; font-weight: 700; }}
.dt-tag {{ background: #2f2350; color: #e4d8ff; border-radius: 7px; padding: 5px 12px; margin: 0 8px 6px 0;
           display: inline-block; font-weight: 600; font-size: 15px; }}

/* plain tables (thin row lines) */
table.dt-t {{ width: 100%; border-collapse: collapse; font-variant-numeric: tabular-nums; font-size: 15px; }}
table.dt-t th {{ font-size: 14px; font-weight: 700; color: #c6bcdf; text-align: left; padding: 13px 6px;
                 border-bottom: 1px solid {ROW}; white-space: nowrap; }}
table.dt-t td {{ padding: 13px 6px; border-bottom: 1px solid {ROW}; color: {TEXT}; vertical-align: top; }}
table.dt-t .r {{ text-align: right; }}
table.dt-t tr:hover td {{ background: #ffffff05; }}
.dt-scroll {{ overflow-x: auto; max-width: 100%; }}

/* proportional fragment bar */
.dt-bar {{ display: flex; gap: 4px; height: 62px; margin: 0.3rem 0; }}
.dt-seg {{
    min-width: 6px; border-radius: 8px; display: flex; align-items: center; padding-left: 12px; overflow: hidden;
    container-type: inline-size;
}}
.dt-seg span {{ color: #fff; font-weight: 700; font-size: 15px; white-space: nowrap; }}
.dt-seg .dt-n {{ display: none; }}
@container (max-width: 70px) {{ .dt-seg .dt-l {{ display: none; }} .dt-seg .dt-n {{ display: inline; font-size: 13px; }} }}
@container (max-width: 34px) {{ .dt-seg .dt-n {{ display: none; }} }}
.dt-bar-small {{ color: {SOFT}; font-size: 14px; margin-top: 6px; }}
.dt-neutral {{ background: #1b1829; border: 1px solid {LINE}; border-radius: 10px; padding: 14px 16px;
               color: {TEXT}; font-size: 1rem; line-height: 1.5; }}
.dt-mid {{ font-size: 20px; font-weight: 600; color: {TEXT}; line-height: 1.45; margin: 4px 0 8px; }}

/* GA result area: recommended enzymes and score in large type */
.st-key-dt_hl_ga [data-testid="stMetricValue"], .st-key-dt_hl_ga [data-testid="stMetricValue"] > div {{
    font-size: clamp(32px, 3.4vw, 54px); font-weight: 700; letter-spacing: -.04em; color: {BIG}; line-height: 1.1;
    white-space: normal; overflow-wrap: anywhere; }}

/* DNA summary, uploaded file, panel header */
.dt-nt {{ display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 18px; margin: 6px 0 4px; }}
.dt-nt b {{ display: block; font-size: 27px; color: {TEXT}; letter-spacing: -.02em; white-space: nowrap; }}
.dt-nt small {{ color: {MUTED}; font-size: 14px; }}
.dt-up {{ border: 1px solid {PANEL_BORDER}; border-radius: 12px; padding: 12px 16px; background: {FIELD}; }}
.dt-up b {{ display: block; color: {TEXT}; overflow-wrap: anywhere; }}
.dt-up span {{ color: {MUTED}; font-size: 14px; }}
.dt-head {{ display: flex; justify-content: space-between; align-items: baseline; gap: 8px 20px; flex-wrap: wrap; }}
.dt-head b {{ font-size: 22px; color: {TEXT}; }}

/* virtual gel (HTML; bands slide down from the wells) */
.dt-gel {{ position: relative; background: #07060d; border: 1px solid {LINE}; border-radius: 14px; overflow: hidden; }}
.dt-gl {{ position: absolute; top: 0; bottom: 0; }}
.dt-gl > b {{ position: absolute; top: 12px; left: -40%; right: -40%; text-align: center; font-size: 13px;
              color: {MUTED}; font-weight: 600; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }}
.dt-gl::before {{ content: ""; position: absolute; left: 0; right: 0; top: calc(var(--well) - 12px); height: 10px;
                  border: 1px solid #4a4263; border-radius: 3px; }}
.dt-gb {{ position: absolute; left: 0; right: 0; height: 5px; border-radius: 3px; background: #e4dcff;
          box-shadow: 0 0 10px #b89cff99, 0 0 2px #ffffff; animation: dt-run 1.1s cubic-bezier(.2,.7,.3,1) both; }}
.dt-gb-lad {{ background: #a59cc4; box-shadow: 0 0 6px #8f7fc455; }}
.dt-gb s {{ text-decoration: none; position: absolute; left: calc(100% + 16px); top: -8px; font-size: 12px;
            color: {SOFT}; white-space: nowrap; }}
.dt-gld {{ position: absolute; left: 100%; overflow: visible; }}
.dt-gld path {{ stroke: #8d86a8; stroke-width: 1; fill: none; }}
.dt-gm {{ position: absolute; left: -30%; right: -30%; text-align: center; font-size: 12px; font-style: normal;
          color: #ffbe5c; }}
.dt-sim {{ position: absolute; right: 14px; bottom: 10px; font-size: 12px; letter-spacing: .14em; color: {MUTED};
           font-weight: 700; }}
@keyframes dt-run {{ from {{ top: var(--well); opacity: .5; }} }}

/* comparison: big score and the two lanes side by side */
.st-key-dt_score [data-testid="stMetricValue"], .st-key-dt_score [data-testid="stMetricValue"] > div {{
    font-size: clamp(72px, 8vw, 120px); font-weight: 700; letter-spacing: -.05em; color: {BIG}; line-height: 1; }}
.dt-scn {{ font-size: 96px; font-weight: 700; color: #8f89a8; line-height: 1.1; }}
.dt-cat {{ font-size: 22px; font-weight: 700; color: {TEXT}; }}
.st-key-dt_counts [data-testid="stMetricValue"] {{ font-size: 40px; color: {TEXT}; }}
.st-key-dt_counts [data-testid="stMetricLabel"] p {{ color: {MUTED}; }}
.dt-cap, .dt-cmp {{ display: grid; grid-template-columns: 104px minmax(0, 1fr) 64px minmax(0, 1fr) 104px; }}
.dt-cap {{ font-size: 14px; color: {MUTED}; font-weight: 700; text-align: center; margin-bottom: 6px; }}
.dt-cmp {{ grid-template-rows: 100%; }}
.dt-cmp-exp, .dt-cmp-obs {{ position: relative; background: #07060d; border: 1px solid {LINE}; border-radius: 10px;
                           overflow: hidden; }}
.dt-cmp-obs img {{ position: absolute; inset: 0; width: 100%; height: 100%; object-fit: fill; opacity: .9; display: block; }}
.dt-cmp-lines {{ width: 100%; height: 100%; display: block; min-height: 0; }}
.dt-cmp-side {{ position: relative; }}
.dt-lead-lines {{ position: absolute; inset: 0; width: 100%; height: 100%; }}
.dt-cb, .dt-co {{ position: absolute; left: 14%; right: 14%; height: 5px; margin-top: -2px; border-radius: 3px; }}
.dt-cb {{ background: #e4dcff; box-shadow: 0 0 9px #c2a5ff99; }}
.dt-cb-miss {{ background: transparent; box-shadow: none; border: 2px dashed #ff9b9b; height: 8px; margin-top: -4px; }}
.dt-co {{ left: 3%; right: 3%; background: transparent; border: 2px solid {OK}; height: 9px; margin-top: -4px; }}
.dt-co-extra {{ border: 2px dashed #ffbe5c; }}
.dt-lab {{ position: absolute; font-size: 14px; font-weight: 600; line-height: 1; margin-top: -7px; white-space: nowrap;
           color: {TEXT}; font-variant-numeric: tabular-nums; }}
.dt-lab-exp {{ right: 16px; }}
.dt-lab-obs {{ left: 16px; }}
.dt-lab-miss {{ color: #ff9b9b; }}
.dt-lab-extra {{ color: #ffbe5c; }}
.dt-cmp-out {{ position: absolute; left: 10px; right: 10px; bottom: 10px; font-size: 13px; color: {SOFT}; }}

/* footer: three columns and the bottom line, full width */
.st-key-dt_footer {{ background: {FOOTER_BG}; {_bleed(FOOTER_BG)} position: relative; padding: 64px 0 0; }}
.st-key-dt_footer::before {{
    content: ""; position: absolute; left: -100vmax; right: -100vmax; top: 0; height: 1px; background: {LINE};
}}
.dt-foot-logo .dt-logo {{ font-size: 27px; margin-bottom: 16px; }}
.dt-foot-logo p {{ color: {MUTED}; margin: 0 0 22px; max-width: 34ch; line-height: 1.65; font-size: 16px; }}
.dt-gt {{ display: inline-block; border: 1px solid {GHOST_BORDER}; border-radius: 10px; padding: 10px 18px;
          color: #fff !important; font-weight: 700; text-decoration: none; }}
.dt-gt:hover {{ border-color: {ACCENT}; color: {ACCENT} !important; }}
.dt-foot h4 {{ margin: 0 0 10px; color: #fff; font-size: 17px; padding: 0; font-weight: 700; }}
.dt-ps {{ margin: 0 0 18px; }}
.dt-ps b {{ display: block; color: #fff; font-size: 18px; }}
.dt-ps a {{ color: {MUTED}; font-size: 15px; text-decoration: none; }}
.dt-ps a:hover {{ color: {ACCENT}; }}
.st-key-dt_footer_pages button[kind="tertiary"] {{ color: {MUTED}; padding: 5px 0; justify-content: flex-start; }}
.st-key-dt_footer_pages button[kind="tertiary"] p {{ font-size: 16px; font-weight: 400; color: {MUTED}; }}
.st-key-dt_footer_pages button[kind="tertiary"]:hover p {{ color: {ACCENT}; }}
.st-key-dt_footer_pages {{ gap: 0 !important; }}
.dt-alt {{
    display: flex; justify-content: space-between; flex-wrap: wrap; gap: 10px 40px; color: {MUTED}; font-size: 14px;
    border-top: 1px solid {LINE}; padding: 22px 0 30px; margin-top: 18px;
}}

/* LEGACY: classes of screens not yet redrawn (removed as each page moves to the new layout) */
.dt-cip {{ display: inline-block; background: #2f2350; color: #e4d8ff; border-radius: 7px; padding: 4px 11px;
           font-size: 0.85rem; font-weight: 600; margin: 0 6px 6px 0; }}
.dt-bilgi {{ border: 1px solid {PANEL_BORDER}; border-radius: 12px; padding: 12px 16px; color: {MUTED}; font-size: 0.95rem; }}
.dt-th {{ color: #c6bcdf; font-weight: 700; font-size: 0.85rem; }}
.dt-td {{ font-size: 0.92rem; color: {TEXT}; white-space: nowrap; }}
.st-key-dt_enz_table {{ border-top: 1px solid {LINE}; border-bottom: 1px solid {LINE}; }}
.st-key-dt_enz_table [data-testid="stHorizontalBlock"] {{ border-bottom: 1px solid {ROW}; padding: 0; min-height: 28px; }}
.st-key-dt_enz_table, .st-key-dt_enz_table [data-testid="stVerticalBlock"] {{ gap: 0 !important; }}
.dt-ring {{ --p: 0%; width: 200px; height: 200px; margin: 0 auto; border-radius: 50%; display: grid; place-items: center;
            background: conic-gradient({ACCENT} 0%, {ACCENT} var(--p), #241d39 var(--p) 100%); }}
.dt-ring-none {{ background: #241d39; }}
.dt-ring-in {{ width: 166px; height: 166px; border-radius: 50%; background: {BG}; display: flex; flex-direction: column;
               align-items: center; justify-content: center; }}
.dt-ring-in b {{ font-size: 2.6rem; color: #8f89a8; min-height: 3.4rem; }}
.dt-ring-in span {{ font-size: 0.85rem; color: {SOFT}; }}
.st-key-dt_ring {{ position: relative; }}
.st-key-dt_ring [data-testid="stElementContainer"]:has([data-testid="stMetric"]) {{
    position: absolute; left: 0; right: 0; top: 50%; transform: translateY(-62%); width: auto !important; }}
.st-key-dt_ring [data-testid="stMetricValue"], .st-key-dt_ring [data-testid="stMetricValue"] > div {{
    justify-content: center; text-align: center; font-size: 3.1rem; color: {BIG}; }}
.st-key-dt_ring_text, .st-key-dt_ring_text p {{ text-align: center; }}
.dt-durum {{ display: inline-block; padding: 2px 10px; border-radius: 999px; font-weight: 700; font-size: 0.85rem; white-space: nowrap; }}
.dt-eksik {{ color: #ff9b9b; }}
.dt-fazla {{ color: #ffbe5c; }}
.dt-dis {{ color: {SOFT}; }}
.dt-chip {{ font-size: 0.9rem; padding: 6px 12px; white-space: nowrap; }}
[class*="st-key-dt_stats_"] [data-testid="stMetricValue"] {{ color: {BIG}; font-weight: 700; }}
/* marked gel and model mask: full box width; a narrow, tall gel keeps its shape, fits the screen and is centred */
.st-key-dt_hl_gel4 [data-testid="stElementContainer"]:has([data-testid="stImage"]),
.st-key-dt_card_gel4_mask [data-testid="stElementContainer"]:has([data-testid="stImage"]) {{ width: 100% !important; }}
.st-key-dt_hl_gel4 [data-testid="stFullScreenFrame"] > div,
.st-key-dt_card_gel4_mask [data-testid="stFullScreenFrame"] > div {{ width: 100% !important; }}
.st-key-dt_card_gel4_mask [data-testid="stCaptionContainer"] {{ text-align: center; }}
.st-key-dt_hl_gel4 [data-testid="stImage"], .st-key-dt_card_gel4_mask [data-testid="stImage"] {{ width: 100%; justify-content: center; }}
.st-key-dt_hl_gel4 [data-testid="stImageContainer"], .st-key-dt_card_gel4_mask [data-testid="stImageContainer"] {{
    width: 100%; align-items: center; }}
.st-key-dt_hl_gel4 [data-testid="stImage"] img, .st-key-dt_card_gel4_mask [data-testid="stImage"] img {{
    width: 100% !important; height: auto !important; max-height: min(76vh, 900px); object-fit: contain;
    margin: 0 auto; display: block; }}

/* the page-language script takes no room (its empty element would add a row gap) */
[data-testid="stElementContainer"]:has(.dt-lang) {{ display: none; }}

@media (max-width: 1210px) {{
    .block-container {{ padding: 0 18px; }}
    .st-key-dt_topbar button {{ padding: 8px 5px; }}
    .st-key-dt_topbar button p {{ font-size: 13px; }}
}}
@media (prefers-reduced-motion: reduce) {{
    .stApp *, .stApp *::before, .stApp *::after {{ animation: none !important; transition: none !important; }}
}}
"""


def css() -> str:
    return f"<style>\n{_font_faces()}\n{CSS_BODY}\n</style>"


# Streamlit serves its page as <html lang="en">, so Edge and Chrome offer to translate the Turkish page. This script
# (local, no request) marks the page as Turkish and not to be translated, and keeps it so if the attributes change.
PAGE_LANGUAGE = """<span class="dt-lang"></span><script>
(function () {
  var root = document.documentElement;
  function mark() {
    if (root.getAttribute("lang") !== "tr") root.setAttribute("lang", "tr");
    if (root.getAttribute("translate") !== "no") root.setAttribute("translate", "no");
    if (!document.querySelector('meta[name="google"][content="notranslate"]')) {
      var meta = document.createElement("meta");
      meta.name = "google";
      meta.content = "notranslate";
      document.head.appendChild(meta);
    }
  }
  mark();
  if (!window.__dtPageLanguage) {
    window.__dtPageLanguage = new MutationObserver(mark);
    window.__dtPageLanguage.observe(root, {attributes: true, attributeFilter: ["lang", "translate"]});
  }
})();
</script>"""


# Streamlit keeps the scroll position when the script reruns, so a page opened from the bottom of another page would
# open half-way down. This script carries the page id: its text changes only when the page changes, and it scrolls
# to the top only then (a setting changed or an analysis finished on the same page keeps the scroll position).
SCROLL_TOP = """<span class="dt-lang" data-page="%s"></span><script>
(function () {
  var W = window, page = %s;
  if (W.__dtPage === page) return;
  var first = W.__dtPage === undefined;
  W.__dtPage = page;
  if (first) return;
  function top() {
    var m = document.querySelector('[data-testid="stMain"]');
    if (m) m.scrollTo(0, 0);
    W.scrollTo(0, 0);
  }
  top(); [60, 200, 450].forEach(function (t) { setTimeout(top, t); });
})();
</script>"""


def scroll_to_top_on_page_change(page: str) -> None:
    """Open a newly chosen page at its top (see SCROLL_TOP); call once per run with the page being drawn."""
    import json

    st.html(SCROLL_TOP % (html.escape(page), json.dumps(page)), unsafe_allow_javascript=True)


def apply_theme() -> None:
    """Inject the CSS and the page language (Turkish, not to be translated) once per run (call before anything is
    drawn)."""
    st.html(css())
    st.html(PAGE_LANGUAGE, unsafe_allow_javascript=True)


# --- start page (Başlangıç): hero with the DNA picture, the five steps with a preview, the turning DNA ------------

HOME_JS = """<span class="dt-lang"></span><script>
(function () {
  var W = window;
  if (W.__dtHome) W.__dtHome.stop();
  var still = W.matchMedia('(prefers-reduced-motion: reduce)').matches;
  var frame = 0, tries = 0, active = -1, offs = [];
  function on(t, ev, fn, opt) { t.addEventListener(ev, fn, opt); offs.push(function () { t.removeEventListener(ev, fn, opt); }); }
  function steps() { return Array.prototype.slice.call(document.querySelectorAll('[class*="st-key-dt_step_"]')); }
  function show(i) {
    if (i === active) return;
    var pv = document.querySelectorAll('.dt-pv');
    if (!pv.length) return;
    active = i;
    steps().forEach(function (e, j) { e.classList.toggle('dt-hot', i === j); });
    Array.prototype.forEach.call(pv, function (e, j) { e.classList.toggle('dt-pv-on', i === j); });
  }
  function nearest() {
    var list = steps(); if (!list.length) return;
    var best = 0, d = 1e9;
    list.forEach(function (el, j) { var r = el.getBoundingClientRect(); var x = Math.abs(r.top + r.height / 2 - innerHeight * .54); if (x < d) { d = x; best = j; } });
    show(best);
  }
  function dna(c) {
    var g = c.getContext('2d'), s = 42, r = function () { return (s = s * 16807 % 2147483647) / 2147483647; };
    var pt = [], co = ['#9461ff', '#497aff', '#e2bcff'], t = .5, m = 0, mm = 0, la = 0;
    for (var n = 0; n < 5200; n++) pt.push([r(), r(), r(), r(), r()]);
    on(c.parentNode, 'pointermove', function (e) { m = e.clientX / innerWidth - .5; });
    function q(x, b, e) { b = b || 0; e = e || 0; var f = x / 98 + t + mm * .7 + b; return [x, Math.cos(f) * (151 + e) + Math.sin(x / 170) * 32, .65 + Math.sin(f) * .32]; }
    function draw() {
      W.__dtDraws = (W.__dtDraws || 0) + 1;  // drawing counter (checked in the offline browser test)
      var w = c.clientWidth, h = c.clientHeight, k = Math.min(W.devicePixelRatio || 1, 1.5);
      if (!w || !h) return;
      if (c.width !== ~~(w * k) || c.height !== ~~(h * k)) { c.width = ~~(w * k); c.height = ~~(h * k); }
      g.setTransform(k, 0, 0, k, 0, 0); g.globalAlpha = 1; g.globalCompositeOperation = 'source-over'; g.clearRect(0, 0, w, h);
      g.globalCompositeOperation = 'lighter';
      var z = Math.min(w / 1370, h / 640); g.translate(w * .76, h * .5); g.scale(z, z); g.rotate(-.87 + mm * .1);
      for (var j = 0; j < 2; j++) {
        g.strokeStyle = co[j]; g.beginPath();
        for (var i = -800; i < 800; i += 6) { var p = q(i, j * Math.PI); g.lineTo(p[0], p[1]); }
        [[34, .06], [20, .09], [9, .16], [2, .7]].forEach(function (a) { g.lineWidth = a[0]; g.globalAlpha = a[1]; g.stroke(); });
      }
      for (var i2 = -720; i2 < 720; i2 += 19) {
        var A = q(i2), B = q(i2, Math.PI), l = g.createLinearGradient(A[0], A[1], B[0], B[1]);
        l.addColorStop(0, co[0]); l.addColorStop(1, co[1]); g.strokeStyle = l; g.beginPath(); g.moveTo(A[0], A[1]); g.lineTo(B[0], B[1]);
        g.lineWidth = 5; g.globalAlpha = .16; g.stroke(); g.lineWidth = 1.2; g.globalAlpha = .75; g.stroke();
      }
      pt.forEach(function (P) {
        var j = +(P[4] > .5), Q = q(P[0] * 1380 - 690, j * Math.PI + (P[1] - .5) * .25, (P[2] - .5) * 36), S = (.6 + P[3] * P[3] * 2.3) * Q[2];
        g.globalAlpha = Math.max(.1, Q[2] * .9); g.fillStyle = co[P[1] > .76 ? 2 : j]; g.fillRect(Q[0] - S, Q[1] - S, S * 2, S * 2);
      });
    }
    var visible = false;
    function loop(now) {
      frame = 0;
      if (!document.body.contains(c)) { stop(); return; }
      if (!visible) { la = 0; return; }  // off screen: the loop stops; the observer restarts it
      frame = requestAnimationFrame(loop);
      if (la && now - la < 33) return;  // about 30 frames per second is enough
      var dt = la ? Math.min(now - la, 80) : 0; la = now || 1; t += dt * .00028; mm += (m - mm) * .06; draw();
    }
    if (still) { draw(); return; }  // reduced motion: one still picture
    var io = new IntersectionObserver(function (es) {
      visible = es[es.length - 1].isIntersecting;
      if (visible && !frame) frame = requestAnimationFrame(loop);
    });
    io.observe(c);
    offs.push(function () { io.disconnect(); });
  }
  function stop() { cancelAnimationFrame(frame); offs.forEach(function (f) { f(); }); offs = []; }
  function init() {
    var c = document.querySelector('.dt-closing-canvas'), hero = document.querySelector('.st-key-dt_hero');
    if (!c || !hero || !document.querySelector('.dt-pv')) { if (tries++ < 40) setTimeout(init, 250); return; }
    steps().forEach(function (el, j) { on(el, 'mouseenter', function () { show(j); }); on(el, 'focusin', function () { show(j); }); });
    on(document, 'scroll', nearest, {capture: true, passive: true});
    var how = document.querySelector('.dt-howto');
    if (how) on(how, 'click', function () { document.querySelector('.st-key-dt_story').scrollIntoView({behavior: still ? 'instant' : 'smooth'}); });
    if (!still) on(W, 'pointermove', function (e) {
      hero.style.setProperty('--mx', (e.clientX / innerWidth - .5) * -26 + 'px');
      hero.style.setProperty('--my', (e.clientY / innerHeight - .5) * -16 + 'px');
    }, {passive: true});
    show(0);
    dna(c);
  }
  W.__dtHome = {stop: stop};
  init();
})();
</script>"""


@lru_cache(maxsize=1)
def home_css() -> str:
    hero = data_uri("image/webp", (ASSETS / "dna_hero.webp").read_bytes())
    full = ("width: 100vw !important; max-width: none !important; margin-left: calc(50% - 50vw); "
            "padding-inline: max(32px, calc(50vw - 653px)) !important;")
    return f"""<style>
.st-key-dt_hero {{
    {full} position: relative; overflow: hidden; isolation: isolate; background: {HERO_BG};
    min-height: clamp(590px, 72vh, 840px); justify-content: center; padding-block: 60px !important;
    margin-top: -1rem;
}}
.st-key-dt_hero::before, .st-key-dt_hero::after {{ content: ""; position: absolute; inset: 0; z-index: -1; pointer-events: none; }}
.st-key-dt_hero::before {{
    /* the layer is the picture's own size (3:2, right-aligned, a little larger than the hero), so its left edge can
       be faded into the background: no straight cut, also while it sways or follows the mouse */
    inset: -5% -4% -5% auto; aspect-ratio: 3 / 2; background: url({hero}) center / cover no-repeat;
    -webkit-mask-image: linear-gradient(90deg, transparent 0%, #0006 14%, #000 40%);
    mask-image: linear-gradient(90deg, transparent 0%, #0006 14%, #000 40%);
    animation: dt-sway 16s ease-in-out infinite alternate; translate: var(--mx, 0) var(--my, 0);
    transition: translate .7s ease-out;
}}
.st-key-dt_hero::after {{
    background: linear-gradient(90deg, {HERO_BG} 5%, {HERO_BG} 34%, #100d20ce 43%, transparent 71%),
                linear-gradient(0deg, {HERO_BG}, transparent 17%);
}}
@keyframes dt-sway {{ from {{ transform: scale(1) rotate(-.6deg); }} to {{ transform: scale(1.045) rotate(.9deg); }} }}
.dt-hero-text h1 {{ font-size: clamp(44px, 4.65vw, 80px); letter-spacing: -.054em; line-height: 1.12; margin: 21px 0 24px;
                    padding: 0; font-weight: 700; color: {TEXT}; }}
.dt-hero-text h1 em {{ font-style: normal; color: {ACCENT}; display: block; }}
.dt-hero-text p {{ color: {MUTED}; font-size: 19px; max-width: 510px; line-height: 1.65; margin: 0 0 14px; }}
.st-key-dt_hero_btns button[kind="primary"] {{ padding: 16px 24px; font-size: 16px; }}
.dt-howto {{ background: none; color: #fff; border: 0; padding: 15px 24px; font: inherit; font-weight: 700; font-size: 16px;
             cursor: pointer; }}
.dt-howto:hover {{ color: {ACCENT}; }}
.st-key-dt_story {{ padding: 105px 0 100px; }}
.dt-h2 {{ font-size: clamp(42px, 4.1vw, 65px); letter-spacing: -.045em; line-height: 1.15; margin: 16px 0 44px; padding: 0;
          font-weight: 700; color: {TEXT}; }}
[class*="st-key-dt_step_"] {{ padding: 34px 20px 36px 30px; border-left: 2px solid #352d47; transition: .3s; gap: 0 !important; }}
[class*="st-key-dt_step_"] b {{ font-size: 27px; letter-spacing: -1px; color: {TEXT}; }}
[class*="st-key-dt_step_"] small {{ color: {ACCENT}; font-size: 14px; margin-right: 14px; font-weight: 700; }}
[class*="st-key-dt_step_"] p {{ margin: 10px 0; color: {MUTED}; font-size: 17px; }}
[class*="st-key-dt_step_"] button[kind="tertiary"] p {{ font-size: 15px; font-weight: 700; color: {ACCENT}; }}
[class*="st-key-dt_step_"].dt-hot {{ border-color: {ACCENT}; background: linear-gradient(90deg, #9970ff16, transparent); }}
[class*="st-key-dt_step_"].dt-hot b {{ color: {ACCENT}; }}
[data-testid="stColumn"]:has(.dt-display) {{ position: sticky; top: calc(50vh - 220px); align-self: flex-start; }}
.dt-display {{
    padding: 28px; border-radius: 24px; box-shadow: 0 30px 90px #0003; border: 1px solid {PANEL_BORDER};
    background: radial-gradient(ellipse at 85% 5%, #261c40, transparent 72%), {PANEL};
}}
.dt-pv {{ display: none; }}
.dt-pv.dt-pv-on {{ display: block; animation: dt-appear .32s ease-out; }}
@keyframes dt-appear {{ from {{ opacity: .3; transform: translateY(8px); }} }}
.dt-pv-line {{ display: flex; justify-content: space-between; align-items: center; gap: 15px; color: {MUTED};
               margin-bottom: 18px; font-size: 14px; }}
.dt-pv-line b {{ color: #fff; font-size: 18px; }}
.dt-pv-body {{ height: 410px; display: grid; align-content: center; overflow: hidden; padding: 0 18px; }}
.dt-pv-body .dt-big {{ font-size: 40px; }}
.dt-pv-gel {{ position: relative; height: 380px; background: #05060d; border-radius: 12px; overflow: hidden; }}
.dt-pv-ln {{ position: absolute; top: 0; width: 90px; text-align: center; color: {MUTED}; font-size: 13px; }}
.dt-pv-ln::before {{ content: ""; display: block; margin: 30px 0 0; height: 8px; border-radius: 2px; background: #39405a; }}
.dt-pv-ln em {{ position: absolute; top: 6px; left: -30px; right: -30px; font-style: normal; }}
.dt-pv-bd {{ position: absolute; left: 0; width: 90px; height: 5px; border-radius: 2px; background: #eaf0ff;
             box-shadow: 0 0 14px #9f8bff; }}
.dt-pv-bd s {{ position: absolute; left: 98px; top: -9px; text-decoration: none; font-size: 13px; color: {TEXT}; white-space: nowrap; }}
.dt-pv-sim {{ position: absolute; right: 14px; bottom: 10px; color: #ffbe5c; font-weight: 700; font-size: 13px; }}
.dt-pv-box {{ position: absolute; top: 28px; bottom: 16px; width: 56px; border: 1.5px solid #5a7bd8; border-radius: 3px; }}
.dt-pv-box.dt-lad {{ border-color: #e8c15a; }}
.dt-pv-box i {{ position: absolute; left: 6px; right: 6px; height: 5px; border-radius: 2px; background: #d9e4ff; outline: 1.5px solid #4fd8e8; }}
.dt-sc {{ font-size: clamp(90px, 9vw, 150px); font-weight: 700; letter-spacing: -.06em; line-height: .95; color: {BIG}; }}
.dt-ct {{ display: flex; gap: 30px; margin-top: 18px; color: {MUTED}; }}
.dt-ct b {{ display: block; font-size: 30px; color: {TEXT}; }}
.st-key-dt_closing {{ {full} position: relative; overflow: hidden; padding-block: 104px !important; }}
.st-key-dt_closing [data-testid="stElementContainer"]:has(.dt-closing-canvas) {{ position: absolute !important; inset: 0; margin: 0; }}
.dt-closing-canvas {{ position: absolute; inset: 0; width: 100%; height: 100%; opacity: .62; display: block; }}
.st-key-dt_closing .dt-h2 {{ margin-bottom: 30px; }}
.st-key-dt_closing [data-testid="stElementContainer"] {{ position: relative; }}
@media (max-width: 1000px) {{
    .st-key-dt_hero::before {{ background-size: cover; opacity: .5; }}
    [data-testid="stColumn"]:has(.dt-display) {{ display: none; }}
    .dt-closing-canvas {{ opacity: .25; }}
}}
@media (prefers-reduced-motion: reduce) {{ .st-key-dt_hero::before {{ translate: none; animation: none; }} }}
</style>"""
