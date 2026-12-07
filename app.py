"""DigestTwin Streamlit entry point."""

import streamlit as st

from ui import tab1, tab2
from ui.sidebar import MODULE_DNA, MODULE_GA, render_sidebar

st.set_page_config(page_title="DigestTwin", layout="wide")

PAGES = {MODULE_DNA: tab1.render, MODULE_GA: tab2.render}

module, implemented = render_sidebar()
if implemented:
    PAGES[module]()
else:
    st.title(module)
    st.info("Yakında: bu modül sonraki aşamalarda eklenecek. Henüz hesaplama yapılmıyor.")
