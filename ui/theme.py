"""The app's only custom CSS: the dark theme of the approved example site (base colours in .streamlit/config.toml).

Nothing is loaded from the internet: the Manrope font (ui/assets/Manrope-*.ttf, SIL Open Font License 1.1, see
ui/assets/OFL.txt) and the pictures are embedded as data URIs; Streamlit's own icon font is bundled with Streamlit.
Gel images are not restyled here (their colours are part of the result). The PDF/HTML report has its own white,
printable style (digesttwin/compare/report.py); nothing here reaches it.
"""

from __future__ import annotations

import base64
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
.dt-sayi {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(118px, 1fr)); gap: 10px; margin: 0.3rem 0; }}
.dt-sayi div {{ border: 1px solid {PANEL_BORDER}; border-radius: 12px; padding: 10px 14px; font-size: 0.85rem; color: {SOFT}; }}
.dt-sayi strong {{ display: block; font-size: 1.4rem; color: {BIG}; white-space: nowrap; }}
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
.st-key-dt_card_gel4_img img {{ max-width: 100% !important; height: auto !important; }}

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


def apply_theme() -> None:
    """Inject the CSS and the page language (Turkish, not to be translated) once per run (call before anything is
    drawn)."""
    st.html(css())
    st.html(PAGE_LANGUAGE, unsafe_allow_javascript=True)

