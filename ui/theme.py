"""The app's only custom CSS (light theme; colours in .streamlit/config.toml).

No fonts, icons or files are loaded from the internet: Streamlit's bundled font is used.
Gel images are not styled here (their colours are part of the result).
"""

from __future__ import annotations

import streamlit as st

PRIMARY = "#6453e6"
PRIMARY_DARK = "#4b3bc8"
PAGE_BG = "#f3f6fc"
CARD_BG = "#ffffff"
TEXT = "#17243c"
MUTED = "#55627a"  # explanatory text: dark enough to read from a distance
SIDEBAR_BG = "#111a32"
SIDEBAR_TEXT = "#dbe3f7"
CHART_PRIMARY = "#6453e6"
CHART_SECOND = "#17ad9a"

CSS = f"""
<style>
/* body text: at least 16 px (theme baseFontSize 17) */
.stApp, .stMarkdown p, .stMarkdown li, .stCaption, label {{ line-height: 1.5; }}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p {{ font-size: 0.95rem; color: {MUTED}; opacity: 1; }}
h1 {{ font-weight: 750; color: {TEXT}; }}
[data-testid="stWidgetLabel"] p {{ font-size: 1rem; }}
.stButton button p {{ font-size: 1rem; }}

/* white, rounded cards: st.container(border=True) */
[data-testid="stVerticalBlockBorderWrapper"]:has(> div > [data-testid="stVerticalBlock"]) {{
    background: {CARD_BG}; border-radius: 16px; box-shadow: 0 2px 10px rgba(23, 36, 60, 0.06);
}}

/* sidebar menu: full-width buttons, the selected one purple */
section[data-testid="stSidebar"] .stButton > button {{
    justify-content: flex-start; text-align: left; padding: 0.6rem 0.95rem; border-radius: 12px; min-height: 2.9rem;
}}
section[data-testid="stSidebar"] .stButton > button > div {{ justify-content: flex-start; width: 100%; }}
section[data-testid="stSidebar"] .stButton > button p {{ font-size: 1.1rem; text-align: left; }}
section[data-testid="stSidebar"] [data-testid="stCaptionContainer"],
section[data-testid="stSidebar"] [data-testid="stCaptionContainer"] p {{ color: {SIDEBAR_TEXT}; opacity: 0.85; }}
section[data-testid="stSidebar"] .st-key-reset_session button > div {{ justify-content: center; }}
section[data-testid="stSidebar"] .stButton > button[kind="secondary"] {{
    background: transparent; border: 1px solid transparent; color: {SIDEBAR_TEXT};
}}
section[data-testid="stSidebar"] .stButton > button[kind="secondary"]:hover {{
    background: rgba(255, 255, 255, 0.07); border-color: rgba(255, 255, 255, 0.12);
}}
section[data-testid="stSidebar"] .stButton > button[kind="primary"] {{
    background: {PRIMARY}; border-color: {PRIMARY}; color: #ffffff; font-weight: 650;
}}
.dt-brand {{ font-size: 1.6rem; font-weight: 800; color: #ffffff; margin: 0.2rem 0 0.1rem 0; }}
.dt-brand-sub {{ font-size: 0.9rem; color: {SIDEBAR_TEXT}; opacity: 0.8; margin-bottom: 0.8rem; }}

/* home page */
.dt-hero {{
    background: linear-gradient(120deg, {PRIMARY_DARK} 0%, {PRIMARY} 55%, #8b7cf6 100%);
    color: #ffffff; border-radius: 20px; padding: 2.4rem 2.6rem; margin-bottom: 1.4rem;
}}
.dt-hero h1 {{ color: #ffffff; font-size: 2.3rem; line-height: 1.2; margin: 0 0 0.8rem 0; padding: 0; }}
.dt-hero p {{ color: #f1efff; font-size: 1.2rem; max-width: 60rem; margin: 0; }}
.dt-steps {{ display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 0.9rem; margin: 0.4rem 0 1.2rem 0; }}
.dt-step {{
    background: {CARD_BG}; border-radius: 16px; padding: 1.1rem 1.1rem; border: 1px solid #e1e7f4;
    box-shadow: 0 2px 10px rgba(23, 36, 60, 0.05);
}}
.dt-step .dt-num {{
    display: inline-block; width: 2rem; height: 2rem; line-height: 2rem; text-align: center; border-radius: 50%;
    background: #ece9fd; color: {PRIMARY}; font-weight: 800; margin-bottom: 0.5rem;
}}
.dt-step .dt-title {{ font-size: 1.2rem; font-weight: 750; color: {TEXT}; }}
.dt-step .dt-sub {{ font-size: 1rem; color: {MUTED}; }}
.st-key-home_start button {{ padding: 0.75rem 1.6rem; border-radius: 14px; }}
.st-key-home_start button p {{ font-size: 1.2rem; font-weight: 700; }}
.dt-cards {{
    display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 1rem; align-items: stretch;
    margin-top: 2.2rem;
}}
.dt-card {{
    background: {CARD_BG}; border-radius: 16px; padding: 1.3rem 1.4rem; border: 1px solid #e1e7f4;
    box-shadow: 0 2px 10px rgba(23, 36, 60, 0.05);
}}
.dt-card h3 {{ font-size: 1.3rem; font-weight: 750; color: {TEXT}; margin: 0 0 0.5rem 0; padding: 0; }}
.dt-card p {{ font-size: 1.05rem; color: {TEXT}; margin: 0; }}
.dt-note {{ font-size: 0.95rem; color: {MUTED}; margin-top: 1.2rem; }}
@media (max-width: 900px) {{
    .dt-steps {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
    .dt-cards {{ grid-template-columns: minmax(0, 1fr); }}
}}

/* module pages: white input cards (st.container with key dt_card_*) */
[class*="st-key-dt_card_"] {{
    background: {CARD_BG}; border-radius: 16px; padding: 1.2rem 1.3rem; border: 1px solid #e1e7f4;
    box-shadow: 0 2px 10px rgba(23, 36, 60, 0.05);
}}
/* main action buttons: large and purple */
.st-key-run_digest button, .st-key-run_ga button, .st-key-send_compare button {{ padding: 0.8rem 1.6rem; border-radius: 14px; min-height: 3.2rem; }}
.st-key-run_digest button p, .st-key-run_ga button p, .st-key-send_compare button p {{ font-size: 1.25rem; font-weight: 700; }}
/* big result numbers (st.metric inside a container with key dt_stats_*) */
[class*="st-key-dt_stats_"] [data-testid="stMetric"] {{
    background: {CARD_BG}; border-radius: 16px; padding: 1rem 1.2rem; border: 1px solid #e1e7f4;
    box-shadow: 0 2px 10px rgba(23, 36, 60, 0.05);
}}
[class*="st-key-dt_stats_"] [data-testid="stMetricValue"] {{ font-size: 2.4rem; font-weight: 800; color: {PRIMARY_DARK}; }}
[class*="st-key-dt_stats_"] [data-testid="stMetricLabel"] p {{ font-size: 1.05rem; }}
/* GA best-result card */
.st-key-dt_best_ga {{
    background: #f4f2ff; border-radius: 18px; padding: 1.3rem 1.4rem; border: 1px solid #d9d3fb;
}}
.st-key-dt_best_ga [data-testid="stMetricValue"] {{ font-size: 2.2rem; font-weight: 800; color: {PRIMARY_DARK}; }}
/* comparison: score card and colour bar (continuous scale, no thresholds) */
.st-key-dt_score_card {{
    background: {CARD_BG}; border-radius: 18px; padding: 1.3rem 1.5rem; border: 1px solid #d9d3fb;
    box-shadow: 0 2px 12px rgba(23, 36, 60, 0.07);
}}
.st-key-dt_score_card [data-testid="stMetricValue"] {{ font-size: 2.2rem; font-weight: 800; color: {PRIMARY_DARK}; }}
.dt-scorebar {{
    position: relative; height: 18px; border-radius: 9px; overflow: hidden; margin: 0.3rem 0 0.2rem 0;
    background: linear-gradient(90deg, #d64545 0%, #e8a33d 50%, #2e9e5b 100%);
}}
.dt-scorebar-rest {{ position: absolute; right: 0; top: 0; bottom: 0; background: #e6eaf3; }}
.dt-examples-title {{ font-size: 0.85rem; font-weight: 700; letter-spacing: 0.08em; color: {MUTED}; margin-top: 0.6rem; }}
.dt-scorebar-wrap {{ position: relative; padding-top: 1.55rem; }}
.dt-scorebar-tag {{
    position: absolute; top: 0; transform: translateX(-50%); background: #17243c; color: #fff; font-weight: 700;
    font-size: 0.85rem; padding: 0 0.4rem; border-radius: 4px; white-space: nowrap;
}}
.dt-scorebar-tag::after {{
    content: ""; position: absolute; left: 50%; top: 100%; transform: translateX(-50%);
    border: 5px solid transparent; border-top-color: #17243c;
}}
.dt-scorebar-marker {{
    position: absolute; top: 0; bottom: 0; width: 4px; transform: translateX(-50%); background: #17243c;
    border: 1px solid #fff; border-radius: 2px;
}}
.dt-scorebar-scale {{ display: flex; justify-content: space-between; font-size: 0.85rem; color: {MUTED}; }}
</style>
"""


def apply_theme() -> None:
    """Inject the CSS once per run (call before anything is drawn)."""
    st.html(CSS)
