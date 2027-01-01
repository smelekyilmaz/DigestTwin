"""DigestTwin Streamlit entry point."""

import streamlit as st

from ui import home, tab1, tab2, tab3, tab4, tab5
from ui.session import invalidate_dna_dependents
from ui.sidebar import (MODULE_COMPARE, MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_HOME, MODULE_REALGEL, clear_forward,
                        current_page, render_footer, render_step_nav, render_topbar)
from ui.theme import apply_theme, scroll_to_top_on_page_change

st.set_page_config(page_title="DigestTwin", layout="wide", initial_sidebar_state="collapsed")
apply_theme()

PAGES = {MODULE_HOME: home.render, MODULE_DNA: tab1.render, MODULE_GA: tab2.render, MODULE_GEL: tab3.render,
         MODULE_REALGEL: tab4.render, MODULE_COMPARE: tab5.render}

page = current_page(st.session_state)
invalidate_dna_dependents(st.session_state)  # GA result must match the current Module 01 DNA
clear_forward(st.session_state)
scroll_to_top_on_page_change(page)
# Top menu: its place is reserved first (sticky, at the top), it is filled after the page (✓ sees this run's results).
topbar = st.container(key="dt_topbar", horizontal=True, vertical_alignment="center", gap="xxsmall")
try:
    PAGES[page]()
    render_step_nav(page)  # "Geri" and the page's own forward button(s)
finally:
    render_topbar(topbar, page)  # also drawn if the page fails
    render_footer()
