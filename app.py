"""DigestTwin Streamlit entry point."""

import streamlit as st

from ui import tab1
from ui.sidebar import render_sidebar

st.set_page_config(page_title="DigestTwin", layout="wide")

module, implemented = render_sidebar()
if implemented:
    tab1.render()
else:
    st.title(module)
    st.info("Yakında: bu modül sonraki aşamalarda eklenecek. Henüz hesaplama yapılmıyor.")
