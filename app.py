"""DigestTwin Streamlit entry point."""

import streamlit as st

from ui import tab1, tab2, tab3, tab4, tab5
from ui.session import invalidate_dna_dependents
from ui.sidebar import MODULE_DNA, MODULE_GA, MODULE_COMPARE, MODULE_GEL, MODULE_REALGEL, render_sidebar

st.set_page_config(page_title="DigestTwin", layout="wide")

PAGES = {MODULE_DNA: tab1.render, MODULE_GA: tab2.render, MODULE_GEL: tab3.render, MODULE_REALGEL: tab4.render, MODULE_COMPARE: tab5.render}

module, implemented = render_sidebar()
invalidate_dna_dependents(st.session_state)  # GA result must match the current Module 01 DNA
if implemented:
    PAGES[module]()
else:
    st.title(module)
    st.info("Yakında: bu modül sonraki aşamalarda eklenecek. Henüz hesaplama yapılmıyor.")
