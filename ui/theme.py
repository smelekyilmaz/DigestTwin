"""The app's only custom CSS (light lilac theme; base colours in .streamlit/config.toml).

No fonts, icons or files are loaded from the internet: Streamlit's bundled fonts are used (Source Sans and the
bundled "Material Symbols Rounded" icon font); the start page DNA picture (ui/assets/dna.svg) is embedded as a
data URI. Gel images are not styled here (their colours are part of the result).
"""

from __future__ import annotations

import base64
from pathlib import Path

import streamlit as st

PRIMARY = "#6d55e8"
PRIMARY_DARK = "#5a3fd6"
GRADIENT = "linear-gradient(100deg, #6a50e6, #a566ea)"
PAGE_BG = "#f6f5fc"
CARD_BG = "#ffffff"
SOFT = "#ebe5fd"  # selected menu item, chips, icon circles
TEXT = "#1a1633"
MUTED = "#4b4566"  # explanatory text: dark enough to read from a distance
FAINT = "#6a6485"
BORDER = "#e4dff5"
CHART_PRIMARY = "#6d55e8"
CHART_SECOND = "#17ad9a"

DNA_SVG = Path(__file__).resolve().parent / "assets" / "dna.svg"


def _dna_uri() -> str:
    return "data:image/svg+xml;base64," + base64.b64encode(DNA_SVG.read_bytes()).decode("ascii")


CSS = f"""
<style>
/* page: lilac background, no Streamlit header bar, centred content */
.stApp {{
    background: radial-gradient(900px 500px at 88% 0, #ece6fd 0, transparent 70%),
                radial-gradient(900px 600px at 0 75%, #ebe7fb 0, transparent 70%), {PAGE_BG};
}}
[data-testid="stHeader"] {{ display: none; }}
.block-container {{ max-width: 1400px; padding: 1.2rem 2rem 2.5rem; }}
.stApp, .stMarkdown p, .stMarkdown li, .stCaption, label {{ line-height: 1.5; }}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p {{ font-size: 0.95rem; color: {MUTED}; opacity: 1; }}
h1 {{ font-weight: 750; color: {TEXT}; letter-spacing: -0.4px; }}
[data-testid="stMain"] h3 {{ font-size: 1.3rem; }}
[data-testid="stWidgetLabel"] p {{ font-size: 1rem; }}
.stButton button p {{ font-size: 1rem; }}
.dt-mi {{
    font-family: "Material Symbols Rounded"; font-weight: 400; font-size: 26px; line-height: 1; color: {PRIMARY};
    font-feature-settings: "liga"; -webkit-font-feature-settings: "liga"; font-style: normal; display: inline-block;
}}

/* buttons: primary = purple gradient (the top menu has its own style below) */
[data-testid="stMain"] button[kind="primary"] {{
    background: {GRADIENT}; border: 0; font-weight: 650; box-shadow: 0 6px 16px rgba(123, 85, 226, 0.30);
}}
[data-testid="stMain"] button[kind="secondary"] {{ background: {CARD_BG}; border-color: {BORDER}; }}

/* top menu: sticky white bar (the sticky box is Streamlit's wrapper around it, whose parent is the whole page);
   buttons wrap to a new line on narrow screens */
[data-testid="stLayoutWrapper"]:has(> .st-key-dt_topbar) {{ position: sticky; top: 10px; z-index: 99; }}
.st-key-dt_topbar {{
    background: rgba(255, 255, 255, 0.94); border: 1px solid #fff;
    border-radius: 18px; padding: 8px 14px; box-shadow: 0 8px 26px rgba(91, 65, 184, 0.12); margin-bottom: 0.6rem;
    backdrop-filter: blur(6px);
}}
.st-key-dt_topbar button {{
    border: 0 !important; background: transparent !important; box-shadow: none !important; padding: 0.3rem 0.55rem;
    min-height: 36px; color: {MUTED};
}}
.st-key-dt_topbar button p {{ font-size: 0.93rem; white-space: nowrap; }}
.st-key-dt_topbar button:hover {{ background: #f3effe !important; color: {PRIMARY_DARK}; }}
.st-key-dt_topbar button[kind="primary"] {{ background: {SOFT} !important; color: {PRIMARY_DARK}; }}
.st-key-dt_topbar button[kind="primary"] p {{ font-weight: 650; }}
.dt-logo {{ display: flex; gap: 8px; align-items: center; white-space: nowrap; margin-right: 1.1rem; }}
.dt-logo b {{ font-size: 1.15rem; line-height: 1.1; display: block; color: {TEXT}; }}
.dt-logo small {{ color: {FAINT}; font-size: 0.75rem; }}
.dt-logo .dt-mi {{ font-size: 34px; }}

/* module header: "Adım N / 5" chip, heading, one-sentence description */
.dt-adim {{
    display: inline-block; background: {SOFT}; border: 1px solid #d5caf8; color: #5139c4; border-radius: 10px;
    padding: 4px 12px; font-size: 0.85rem; font-weight: 650; margin-top: 0.4rem;
}}
.st-key-dt_step_head h1 {{ font-size: 2.1rem; line-height: 1.25; padding: 0.2rem 0 0 0; margin: 0; }}
.dt-lead {{ color: {MUTED}; font-size: 1.05rem; line-height: 1.5; margin: 0.35rem 0 0.4rem 0; }}
.st-key-dt_step_nav {{ margin-top: 1.2rem; }}

/* footer */
.dt-footer {{
    display: flex; flex-wrap: wrap; gap: 0.4rem 1.5rem; justify-content: space-between; color: {FAINT};
    font-size: 0.85rem; border-top: 1px solid #e1dbf3; padding-top: 0.9rem; margin-top: 1.6rem;
}}

/* start page */
.dt-hero {{
    border-radius: 22px; border: 1px solid #fff; padding: 2.6rem 2.5rem 6rem 2.5rem; min-height: 330px;
    box-shadow: 0 10px 30px rgba(91, 65, 184, 0.10);
    background: linear-gradient(90deg, #fff 0, rgba(255, 255, 255, 0.95) 42%, rgba(255, 255, 255, 0) 66%),
                url({_dna_uri()}) right center / 62% auto no-repeat, linear-gradient(120deg, #fff, #e7e0fb);
}}
.dt-hero h1 {{ font-size: 2.5rem; line-height: 1.16; padding: 0; margin: 0 0 0.8rem 0; max-width: 34rem; }}
.dt-hero p {{ font-size: 1.1rem; color: {MUTED}; max-width: 32rem; margin: 0; }}
.st-key-dt_hero_btn {{ margin-top: -5.2rem; padding-left: 2.5rem; margin-bottom: 2.4rem; }}
.st-key-dt_hero_btn button {{ padding: 0.6rem 1.3rem; border-radius: 12px; }}
.dt-steps {{ display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 1rem; margin: 1.2rem 0 0.6rem 0; }}
.dt-kart, [class*="st-key-dt_ex_card_"] {{
    background: rgba(255, 255, 255, 0.94); border: 1px solid #fff; border-radius: 18px; padding: 1.2rem;
    box-shadow: 0 6px 22px rgba(91, 65, 184, 0.09);
}}
.dt-kart b {{ display: block; font-size: 1.1rem; margin: 0.7rem 0 0.2rem 0; color: {TEXT}; }}
.dt-kart span.dt-t {{ color: {MUTED}; font-size: 0.95rem; }}
.dt-ic {{
    width: 46px; height: 46px; flex: 0 0 46px; border-radius: 50%; background: {SOFT}; display: grid;
    place-items: center;
}}
.dt-ex-head {{ display: flex; gap: 10px; align-items: center; }}
.dt-ex-head b {{ font-size: 1.05rem; color: {TEXT}; }}
.dt-ex-text {{ color: {MUTED}; font-size: 0.95rem; margin: 0.5rem 0 0.6rem 0; min-height: 2.9rem; }}
.dt-cip {{
    display: inline-block; background: {SOFT}; color: #5139c4; border-radius: 9px; padding: 3px 11px;
    font-size: 0.85rem; font-weight: 600;
}}
.dt-cards {{ display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 1rem; margin-top: 0.8rem; }}
.dt-card {{ background: {CARD_BG}; border-radius: 16px; padding: 1.1rem 1.2rem; border: 1px solid {BORDER}; }}
.dt-card h3 {{ font-size: 1.15rem; font-weight: 750; color: {TEXT}; margin: 0 0 0.4rem 0; padding: 0; }}
.dt-card p {{ font-size: 1rem; color: {TEXT}; margin: 0; }}
@media (max-width: 1440px) {{
    .block-container {{ padding-left: 1.2rem; padding-right: 1.2rem; }}
}}
@media (max-width: 1100px) {{
    .dt-steps {{ grid-template-columns: repeat(3, minmax(0, 1fr)); }}
    .dt-hero {{ background: linear-gradient(120deg, #fff, #e7e0fb); }}
}}
@media (max-width: 700px) {{
    .dt-steps, .dt-cards {{ grid-template-columns: minmax(0, 1fr); }}
    .dt-hero h1 {{ font-size: 1.9rem; }}
}}

/* module cards (2nd part): chips, number boxes, info box, tables, proportional fragment bar */
.dt-sayi {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(118px, 1fr)); gap: 10px; margin: 0.3rem 0; }}
.dt-sayi div {{
    background: #f8f6fe; border: 1px solid #e9e3fa; border-radius: 14px; padding: 10px 14px; font-size: 0.85rem;
    color: {MUTED};
}}
.dt-sayi strong {{ display: block; font-size: 1.45rem; color: {PRIMARY_DARK}; line-height: 1.25; white-space: nowrap; }}
.dt-bilgi {{
    background: #efeafd; border: 1px solid #d9cff8; border-radius: 14px; padding: 12px 16px; color: #3c3357;
    font-size: 0.95rem;
}}
table.dt-t {{ width: 100%; border-collapse: collapse; font-size: 0.95rem; }}
table.dt-t th {{
    text-align: left; color: #5f5979; font-weight: 600; font-size: 0.85rem; padding: 7px 10px;
    border-bottom: 1px solid {BORDER};
}}
table.dt-t td {{ padding: 7px 10px; border-bottom: 1px solid #f0ecfa; }}
.dt-th {{ color: #5f5979; font-weight: 600; font-size: 0.85rem; }}
.dt-td {{ font-size: 0.92rem; color: {TEXT}; white-space: nowrap; }}
.st-key-dt_enz_table {{ border-top: 1px solid {BORDER}; border-bottom: 1px solid {BORDER}; }}
.st-key-dt_enz_table [data-testid="stHorizontalBlock"] {{ border-bottom: 1px solid #f0ecfa; padding: 0; min-height: 38px; }}
.st-key-dt_enz_table [data-testid="stCheckbox"] label {{ min-height: 0; padding: 0; }}
.st-key-dt_enz_table [data-testid="stVerticalBlock"] {{ gap: 0; }}
.st-key-dt_enz_table [data-testid="stCheckbox"] label p {{ font-weight: 650; }}
.dt-bar {{ display: flex; gap: 4px; height: 52px; margin: 0.3rem 0; }}
.dt-seg {{
    min-width: 6px; border-radius: 10px; display: grid; place-items: center; overflow: hidden;
    container-type: inline-size;
}}
.dt-seg span {{ color: #fff; font-weight: 650; font-size: 0.85rem; white-space: nowrap; }}
@container (max-width: 62px) {{ .dt-seg span {{ display: none; }} }}
.st-key-dt_best_ga [data-testid="stMetricValue"] div {{ white-space: normal; line-height: 1.15; }}

/* white rounded cards: st.container(border=True) and module input cards (key dt_card_*) */
[data-testid="stVerticalBlockBorderWrapper"]:has(> div > [data-testid="stVerticalBlock"]) {{
    background: {CARD_BG}; border-radius: 16px; box-shadow: 0 6px 22px rgba(91, 65, 184, 0.07);
}}
[class*="st-key-dt_card_"] {{
    background: {CARD_BG}; border-radius: 18px; padding: 1.2rem 1.3rem; border: 1px solid #fff;
    box-shadow: 0 6px 22px rgba(91, 65, 184, 0.09);
}}
/* main action buttons: large */
.st-key-run_digest button, .st-key-run_ga button, .st-key-send_compare button {{ padding: 0.8rem 1.6rem; border-radius: 14px; min-height: 3.2rem; }}
.st-key-run_digest button p, .st-key-run_ga button p, .st-key-send_compare button p {{ font-size: 1.2rem; font-weight: 700; }}
/* big result numbers (st.metric inside a container with key dt_stats_*) */
[class*="st-key-dt_stats_"] [data-testid="stMetric"] {{
    background: #f8f6fe; border-radius: 14px; padding: 0.9rem 1.1rem; border: 1px solid #e9e3fa;
}}
[class*="st-key-dt_stats_"] [data-testid="stMetricValue"] {{ font-size: 2.2rem; font-weight: 750; color: {PRIMARY_DARK}; }}
[class*="st-key-dt_stats_"] [data-testid="stMetricLabel"] p {{ font-size: 1rem; }}
/* GA best-result card */
.st-key-dt_best_ga {{ background: #f4f1fe; border-radius: 18px; padding: 1.3rem 1.4rem; border: 1px solid #ddd3fa; }}
.st-key-dt_best_ga [data-testid="stMetricValue"] {{ font-size: 2.1rem; font-weight: 750; color: {PRIMARY_DARK}; }}
/* comparison: score card and colour bar (continuous scale, no thresholds) */
.st-key-dt_score_card {{
    background: {CARD_BG}; border-radius: 18px; padding: 1.3rem 1.5rem; border: 1px solid #fff;
    box-shadow: 0 6px 22px rgba(91, 65, 184, 0.09);
}}
.st-key-dt_score_card [data-testid="stMetricValue"] {{ font-size: 2.2rem; font-weight: 750; color: {PRIMARY_DARK}; }}
.dt-scorebar {{
    position: relative; height: 18px; border-radius: 9px; overflow: hidden; margin: 0.3rem 0 0.2rem 0;
    background: linear-gradient(90deg, #d64545 0%, #e8a33d 50%, #2e9e5b 100%);
}}
.dt-scorebar-rest {{ position: absolute; right: 0; top: 0; bottom: 0; background: #e9e5f5; }}
.dt-scorebar-wrap {{ position: relative; padding-top: 1.55rem; }}
.dt-scorebar-tag {{
    position: absolute; top: 0; transform: translateX(-50%); background: {TEXT}; color: #fff; font-weight: 700;
    font-size: 0.85rem; padding: 0 0.4rem; border-radius: 4px; white-space: nowrap;
}}
.dt-scorebar-tag::after {{
    content: ""; position: absolute; left: 50%; top: 100%; transform: translateX(-50%);
    border: 5px solid transparent; border-top-color: {TEXT};
}}
.dt-scorebar-marker {{
    position: absolute; top: 0; bottom: 0; width: 4px; transform: translateX(-50%); background: {TEXT};
    border: 1px solid #fff; border-radius: 2px;
}}
.dt-scorebar-scale {{ display: flex; justify-content: space-between; font-size: 0.85rem; color: {MUTED}; }}
</style>
"""


def apply_theme() -> None:
    """Inject the CSS once per run (call before anything is drawn)."""
    st.html(CSS)
