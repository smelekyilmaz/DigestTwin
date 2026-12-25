"""Navigation helpers for the AppTest UI tests (sidebar menu buttons; the app opens with the start page)."""

from __future__ import annotations

from streamlit.testing.v1 import AppTest

from ui.sidebar import MODULE_DNA, MODULES, NAV_KEY, PAGES


def goto(at: AppTest, page: str, timeout: float = 60) -> AppTest:
    """Click the sidebar menu button of ``page`` (a module id from ui.sidebar) and rerun."""
    return at.sidebar.button(key=f"nav_btn_{PAGES.index(page)}").click().run(timeout=timeout)


def goto_index(at: AppTest, index: int, timeout: float = 60) -> AppTest:
    """Module by position 0–4 (01–05), as the old radio options."""
    return goto(at, MODULES[index], timeout)


def open_module_01(path: str, timeout: float = 60) -> AppTest:
    """Start the app and go to Module 01 from the menu (the app itself opens with the start page)."""
    return goto(AppTest.from_file(path).run(timeout=timeout), MODULE_DNA, timeout)


def current_page(at: AppTest) -> str:
    """The page the app shows (session value behind the menu)."""
    return at.session_state[NAV_KEY]


def module_menu_pages(at: AppTest) -> list[str]:
    """Module ids of the module menu buttons, in menu order (start page excluded)."""
    keys = [b.key for b in at.sidebar.button if b.key and b.key.startswith("nav_btn_")]
    return [PAGES[int(k.removeprefix("nav_btn_"))] for k in keys if PAGES[int(k.removeprefix("nav_btn_"))] in MODULES]
