"""DigestTwin Streamlit entry point."""

import streamlit as st

from ui import home, tab1, tab2, tab3, tab4, tab5
from ui.session import invalidate_dna_dependents
from ui.sidebar import (MODULE_COMPARE, MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_HOME, MODULE_REALGEL, current_page,
                        render_sidebar)
from ui.theme import apply_theme

st.set_page_config(page_title="DigestTwin", layout="wide")
apply_theme()

PAGES = {MODULE_HOME: home.render, MODULE_DNA: tab1.render, MODULE_GA: tab2.render, MODULE_GEL: tab3.render,
         MODULE_REALGEL: tab4.render, MODULE_COMPARE: tab5.render}

page = current_page(st.session_state)
invalidate_dna_dependents(st.session_state)  # GA result must match the current Module 01 DNA
try:
    PAGES[page]()
finally:
    render_sidebar(page)  # after the page (✓ sees this run's results); also drawn if the page fails
