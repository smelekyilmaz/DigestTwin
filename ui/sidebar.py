"""Navigation: the sticky top menu (✓ for steps with a valid result), the module step header ("ADIM 01"),
the Geri / forward row under each module and the footer. (The file keeps its old name; there is no sidebar now.)"""

from __future__ import annotations

from collections.abc import Callable, MutableMapping
from typing import Any

import streamlit as st

from ui.progress import done_steps
from ui.session import reset_session
from ui.theme import logo_html

MODULE_HOME = "Başlangıç"
MODULE_DNA = "01 DNA ve Enzim Analizi"
MODULE_GA = "02 AI Enzim Optimizasyonu"
MODULE_GEL = "03 Sanal Jel"
MODULE_REALGEL = "04 Gerçek Jel Analizi"
MODULE_COMPARE = "05 Karşılaştırma ve Uzman Sistem"
# Only the five scientific modules (and the start page); no other pages.
MODULES: list[str] = [MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_REALGEL, MODULE_COMPARE]
PAGES: list[str] = [MODULE_HOME, *MODULES]
MENU_LABELS = {MODULE_HOME: "Başlangıç", MODULE_DNA: "DNA ve enzimler", MODULE_GA: "Enzim kombinasyonu",
               MODULE_GEL: "Sanal jel", MODULE_REALGEL: "Gerçek jel analizi", MODULE_COMPARE: "Karşılaştırma"}
DONE_MARK = "✓ "  # in front of the menu label of a step with a valid result
NAV_KEY = "nav_module"  # current page (module ids above; other modules may set it, e.g. 04 -> 05)
FORWARD_KEY = "dt_forward"  # this run's forward buttons (registered by the module page, drawn in the step row)
# Step header ("ADIM 01"): heading (the page name, as in the menu) and one-sentence description of each module.
STEP_NAMES = {MODULE_DNA: "DNA ve enzimler", MODULE_GA: "Enzim kombinasyonu", MODULE_GEL: "Sanal jel",
              MODULE_REALGEL: "Gerçek jel analizi", MODULE_COMPARE: "Karşılaştırma"}
STEP_HEADINGS = dict(STEP_NAMES)
STEP_LEADS = {
    MODULE_DNA: "DNA dizisini ve incelemek istediğin enzimleri seç.",
    MODULE_GA: "Genetik algoritma, jelde en iyi ayrılan parçaları veren enzimleri arar.",
    MODULE_GEL: "Beklenen parçalar jelde böyle görünür. Küçük parçalar daha aşağı iner.",
    MODULE_REALGEL: "Fotoğrafı yükle, kendi eğittiğimiz model bantları bulsun.",
    MODULE_COMPARE: "Hesaplanan bantlar jelde bulunanlarla eşleştirilir.",
}
MENU_HELP = "Çevrimdışı çalışır. Sonuçlar yalnızca bu oturumda tutulur. ✓: sonucu hazır ve geçerli adım."
FOOTER_COPYRIGHT = "© 2027 DigestTwin. Tüm hakları saklıdır."
FOOTER_NOTE = "Eğitim ve araştırma amaçlıdır; laboratuvar doğrulamasının yerini almaz."
FOOTER_TEXT = "DNA kesimini hesaplar, jel fotoğrafındaki bantları bulur ve ikisini karşılaştırır."
REPO_URL = "https://github.com/smelekyilmaz/DigestTwin"
# (name, GitHub address) of the project team, as in the example site's footer
TEAM = (("Merve Sude Kaya", "https://github.com/mervesudekaya"),
        ("Sümeyye Melek Yılmaz", "https://github.com/smelekyilmaz"))
FOOTER_NAMES = " · ".join(name for name, _ in TEAM)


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
        label = DONE_MARK + label
    return label


def step_header(page: str) -> None:
    """Top of a module: "ADIM 01" line, heading and one-sentence description."""
    n = MODULES.index(page) + 1
    with st.container(key="dt_step_head", gap="small"):
        st.html(f'<span class="dt-over">Adım {n:02d}</span>')
        st.title(STEP_HEADINGS[page], anchor=False)
        st.html(f'<p class="dt-lead">{STEP_LEADS[page]}</p>')


def set_forward(draw: Callable[[], None]) -> None:
    """Called by a module page: ``draw`` draws its existing forward button(s) (same keys, same conditions) in the
    step row at the bottom of the page. Not called -> no forward button (e.g. no result yet, or the last step)."""
    st.session_state[FORWARD_KEY] = draw


def clear_forward(state: MutableMapping[str, Any]) -> None:
    """Start of each run: forget the previous run's forward buttons."""
    state.pop(FORWARD_KEY, None)


def render_step_nav(page: str) -> None:
    """Bottom of a module: "Geri" (previous page; step 1 goes to the start page) and the forward button(s)."""
    if page not in MODULES:
        return
    previous = PAGES[PAGES.index(page) - 1]
    draw = st.session_state.get(FORWARD_KEY)
    with st.container(key="dt_step_nav", horizontal=True, vertical_alignment="center"):
        st.button("← Geri", key="nav_back", on_click=go_to, args=(previous,),
                  help=f"{MENU_LABELS[previous]} sayfasına döner; girdiler ve sonuçlar silinmez.")
        st.space("stretch")
        if callable(draw):
            draw()


def render_topbar(bar: Any, page: str) -> None:
    """Fill the top menu (created before the page) after the page, so the ✓ marks reflect this run's results."""
    done = done_steps(st.session_state)
    with bar:
        with st.container(key="dt_logo", width="content"):  # the logo opens the start page (nothing is deleted)
            st.html(logo_html(), width="content")
            st.button("Başlangıç", key="logo_home", type="tertiary", on_click=go_to, args=(MODULE_HOME,),
                      help="Başlangıç sayfasını açar; girdiler ve sonuçlar silinmez.")
        st.space("stretch")
        for i, name in enumerate(PAGES):
            st.button(menu_label(name, done), key=f"nav_btn_{i}", type="primary" if name == page else "secondary",
                      help=MENU_HELP if i == 0 else None, on_click=go_to, args=(name,))
        st.space("stretch")
        if st.button("Sıfırla", key="reset_session", icon=":material/refresh:",
                     help="Oturumu sıfırlar: girdileri ve bütün sonuçları siler. " + MENU_HELP):
            reset_session(st.session_state)
            st.rerun()


def render_footer() -> None:
    """Footer of every page: logo and one sentence with the GitHub link, the page links, the team (static text:
    nothing from the user, so no escaping is needed)."""
    with st.container(key="dt_footer", gap=None):
        left, mid, right = st.columns([1.7, 1, 1.3], gap="large")
        left.html(f'<div class="dt-foot-logo">{logo_html()}<p>{FOOTER_TEXT}</p>'
                  f'<a class="dt-gt" href="{REPO_URL}" target="_blank" rel="noopener">GitHub\'da incele ↗</a></div>')
        with mid.container(key="dt_footer_pages", gap=None):
            st.html('<div class="dt-foot"><h4>Sayfalar</h4></div>')
            for i, page in enumerate(MODULES, start=1):
                st.button(STEP_NAMES[page], key=f"foot_nav_{i}", type="tertiary", on_click=go_to, args=(page,))
        team = "".join(f'<div class="dt-ps"><b>{name}</b><a href="{url}" target="_blank" rel="noopener">'
                       f'{url.removeprefix("https://")} ↗</a></div>' for name, url in TEAM)
        right.html(f'<div class="dt-foot"><h4>Proje ekibi</h4>{team}</div>')
        st.html(f'<div class="dt-alt"><span>{FOOTER_COPYRIGHT}</span><span>{FOOTER_NOTE}</span></div>')
