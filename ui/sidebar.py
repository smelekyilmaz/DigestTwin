"""Sidebar: the single navigation of the app."""

from __future__ import annotations

import streamlit as st

from ui.session import reset_session

MODULE_DNA = "01 DNA ve Enzim Analizi"
MODULE_GA = "02 AI Enzim Optimizasyonu"
MODULE_GEL = "03 Sanal Jel"
MODULE_REALGEL = "04 Gerçek Jel Analizi"
MODULE_COMPARE = "05 Karşılaştırma ve Uzman Sistem"
MODULES: list[tuple[str, bool]] = [  # (label, implemented)
    (MODULE_DNA, True),
    (MODULE_GA, True),
    (MODULE_GEL, True),
    (MODULE_REALGEL, True),
    (MODULE_COMPARE, True),
]
SOON = " (yakında)"


def render_sidebar() -> tuple[str, bool]:
    """Draw the sidebar; return (selected module label, implemented)."""
    st.sidebar.title("DigestTwin")
    labels = [label + ("" if done else SOON) for label, done in MODULES]
    choice = st.sidebar.radio("Modüller", labels, key="nav_module")
    index = labels.index(choice)
    st.sidebar.divider()
    if st.sidebar.button("Oturumu sıfırla", key="reset_session", help="Girdileri ve bütün sonuçları siler."):
        reset_session(st.session_state)
        st.rerun()
    st.sidebar.caption("Çevrimdışı çalışır. Sonuçlar yalnızca bu oturumda tutulur.")
    return MODULES[index][0], MODULES[index][1]
