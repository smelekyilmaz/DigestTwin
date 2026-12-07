"""DigestTwin Streamlit entry point (Stage 0: minimal shell)."""

import streamlit as st

MODULES = [
    "1. DNA ve Enzim Analizi",
    "2. AI Enzim Optimizasyonu",
    "3. Sanal Jel",
    "4. Gerçek Jel Analizi",
    "5. Karşılaştırma ve Uzman Sistem",
]

st.set_page_config(page_title="DigestTwin", layout="wide")

st.sidebar.title("DigestTwin")
selected = st.sidebar.radio("Modül", MODULES)
st.sidebar.caption("Aşama 0: altyapı. Modüller henüz uygulanmadı.")

st.title(selected)
st.info("Yakında: bu modül sonraki aşamalarda eklenecek. Henüz hesaplama yapılmıyor.")
