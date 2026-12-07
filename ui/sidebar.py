"""Sidebar: the single navigation of the app."""

from __future__ import annotations

import streamlit as st

from ui.session import reset_session

MODULE_DNA = "01 DNA ve Enzim Analizi"
MODULE_GA = "02 AI Enzim Optimizasyonu"
MODULE_GEL = "03 Sanal Jel"
MODULE_REALGEL = "04 Gerçek Jel Analizi"
MODULE_COMPARE = "05 Karşılaştırma ve Uzman Sistem"
# Only the five scientific modules; no other pages (overview/methods/experiments screens are not built).
MODULES: list[str] = [MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_REALGEL, MODULE_COMPARE]


def render_sidebar() -> str:
    """Draw the sidebar; return the selected module label."""
    st.sidebar.title("DigestTwin")
    choice = st.sidebar.radio("Modüller", MODULES, key="nav_module")
    st.sidebar.divider()
    if st.sidebar.button("Oturumu sıfırla", key="reset_session", help="Girdileri ve bütün sonuçları siler."):
        reset_session(st.session_state)
        st.rerun()
    st.sidebar.caption("Çevrimdışı çalışır. Sonuçlar yalnızca bu oturumda tutulur.")
    return choice
