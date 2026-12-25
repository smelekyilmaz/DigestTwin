"""Sidebar: the single navigation of the app (full-width menu buttons, ✓ for steps with a valid result)."""

from __future__ import annotations

from collections.abc import MutableMapping
from typing import Any

import streamlit as st

from ui.progress import done_steps
from ui.session import reset_session

MODULE_HOME = "Başlangıç"
MODULE_DNA = "01 DNA ve Enzim Analizi"
MODULE_GA = "02 AI Enzim Optimizasyonu"
MODULE_GEL = "03 Sanal Jel"
MODULE_REALGEL = "04 Gerçek Jel Analizi"
MODULE_COMPARE = "05 Karşılaştırma ve Uzman Sistem"
# Only the five scientific modules (and the start page); no other pages.
MODULES: list[str] = [MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_REALGEL, MODULE_COMPARE]
PAGES: list[str] = [MODULE_HOME, *MODULES]
MENU_LABELS = {MODULE_HOME: "Başlangıç", MODULE_DNA: "1 · DNA ve enzimler", MODULE_GA: "2 · Enzim kombinasyonu",
               MODULE_GEL: "3 · Sanal jel", MODULE_REALGEL: "4 · Gerçek jel analizi",
               MODULE_COMPARE: "5 · Karşılaştırma"}
NAV_KEY = "nav_module"  # current page (module ids above; other modules may set it, e.g. 04 -> 05)


def current_page(state: MutableMapping[str, Any]) -> str:
    """The page to draw; the app opens with the start page."""
    page = state.get(NAV_KEY)
    if page not in PAGES:
        page = MODULE_HOME
        state[NAV_KEY] = page
    return page


def go_to(page: str) -> None:
    """Button callback: switch page (inputs stay in the session)."""
    st.session_state[NAV_KEY] = page


def nav_button(page: str, key: str, label: str | None = None, primary: bool = False) -> None:
    """In-page button that opens ``page`` (same as its menu button; inputs and results stay)."""
    st.button(label or f"{MENU_LABELS[page]} →", key=key, type="primary" if primary else "secondary",
              on_click=go_to, args=(page,))


def menu_label(page: str, done: set[int]) -> str:
    label = MENU_LABELS[page]
    if page in MODULES and MODULES.index(page) + 1 in done:
        label += "  ✓"
    return label


def render_sidebar(page: str) -> None:
    """Draw the sidebar after the page, so the ✓ marks reflect results made or invalidated in this run."""
    done = done_steps(st.session_state)
    with st.sidebar:
        st.html('<div class="dt-brand">DigestTwin</div><div class="dt-brand-sub">Restriksiyon kesimi · jel · '
                'yapay zekâ</div>')
        for i, name in enumerate(PAGES):
            st.button(menu_label(name, done), key=f"nav_btn_{i}", type="primary" if name == page else "secondary",
                      width="stretch", on_click=go_to, args=(name,))
        st.divider()
        if st.button("Oturumu sıfırla", key="reset_session", help="Girdileri ve bütün sonuçları siler.",
                     width="stretch"):
            reset_session(st.session_state)
            st.rerun()
        st.caption("Çevrimdışı çalışır. Sonuçlar yalnızca bu oturumda tutulur. ✓: sonucu hazır ve geçerli adım.")
