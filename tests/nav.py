"""Navigation helpers for the AppTest UI tests (top menu buttons; the app opens with the start page)."""

from __future__ import annotations

from collections.abc import MutableMapping

from streamlit.testing.v1 import AppTest

from ui.sidebar import MODULE_DNA, MODULES, NAV_KEY, PAGES


def goto(at: AppTest, page: str, timeout: float = 60) -> AppTest:
    """Click the top menu button of ``page`` (a module id from ui.sidebar) and rerun."""
    return at.button(key=f"nav_btn_{PAGES.index(page)}").click().run(timeout=timeout)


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
    keys = [b.key for b in at.button if b.key and b.key.startswith("nav_btn_")]
    return [PAGES[int(k.removeprefix("nav_btn_"))] for k in keys if PAGES[int(k.removeprefix("nav_btn_"))] in MODULES]


# --- data that the simplified screens no longer offer (arayuz-sade) --------------------------------------------
# The start page has no example buttons, Module 01 no "Demo verisini yükle" button and Module 04 no "Sentetik örnek
# üret" box any more. Their code is unchanged; these helpers feed the same data into the session the way those
# buttons did, so the UI tests keep covering the rest of the screen.

class State(MutableMapping):
    """AppTest's session state as a mutable mapping (pop, setdefault, ...), for app functions that take a state."""

    def __init__(self, at: AppTest) -> None:
        self._s = at.session_state

    def __getitem__(self, key):
        if key not in self._s:
            raise KeyError(key)
        return self._s[key]

    def __setitem__(self, key, value) -> None:
        self._s[key] = value

    def __delitem__(self, key) -> None:
        if key not in self._s:
            raise KeyError(key)
        del self._s[key]

    def __iter__(self):
        return iter(list(self._s.keys()))

    def pop(self, key, default=None):
        """Like dict.pop. AppTest can list a widget key whose value it cannot read yet; it is deleted all the same."""
        if key not in self._s:
            return default
        try:
            value = self._s[key]
        except KeyError:
            value = default
        try:
            del self._s[key]
        except KeyError:
            pass
        return value

    def __len__(self) -> int:
        return len(self._s)


def open_example(path: str, key: str, timeout: float = 300) -> AppTest:
    """A fresh app with example ``key`` computed by ui.examples.run_example (as its start-page button did)."""
    from ui import examples

    state: dict = {}
    examples.run_example(state, key)
    at = AppTest.from_file(path)
    for k, v in state.items():
        at.session_state[k] = v
    return at.run(timeout=timeout)


def demo_text() -> str:
    """The synthetic demo DNA as FASTA text (pasted into Module 01 instead of the removed demo button)."""
    from digesttwin.demo import load_demo

    demo = load_demo()
    return f">{demo.record.name}\n{demo.record.sequence}\n"


def enter_demo(at: AppTest, timeout: float = 60) -> AppTest:
    """Module 01 with the demo DNA pasted and the demo enzymes chosen (linear, as in data/demo/demo.yaml)."""
    from digesttwin.demo import load_demo

    demo = load_demo()
    at.text_area(key="dna_text").input(demo_text()).run(timeout=timeout)
    ms = at.multiselect(key="enzymes")
    for name in demo.enzymes:
        ms = ms.select(name)
    return ms.run(timeout=timeout)


def make_synthetic(at: AppTest, seed: int = 1, preset: str = "orta", rotation: float = 0.0, invert: bool = False,
                   use_03: bool = True) -> AppTest:
    """Make the labelled synthetic gel exactly as the removed "Sentetik örnek üret" button did (Module 03 lanes,
    else the Module 01 digest, when ``use_03``), set it as the current image and rerun."""
    from digesttwin.image.settings import load_image_config
    from digesttwin.image.synthetic import SyntheticSettings, generate
    from ui.session import DNA_RECORD
    from ui.tab4 import set_image, synthetic_lanes

    state = State(at)
    cfg = load_image_config()
    gel_lanes, _ = synthetic_lanes(state)
    settings = SyntheticSettings(seed=int(seed), rotation_deg=float(rotation), invert=bool(invert),
                                 **cfg.presets.get(preset, {}))
    lanes = [(lane.name, lane.fragments) for lane in gel_lanes] if (use_03 and gel_lanes) else None
    record = state.get(DNA_RECORD)
    enzymes = sorted({e for lane in gel_lanes for e in lane.enzymes}) if lanes else []
    gel = generate(settings, lanes, dna=record.name if (lanes and record) else "", enzymes=enzymes)
    set_image(state, gel.png, gel.name, gel.label, "sentetik üretici")
    return at.run(timeout=60)


# --- screen tables (arayuz-siyah) ------------------------------------------------------------------------------
# The result tables are plain HTML tables now (<table class="dt-t" data-t="name">), not st.dataframe; these helpers
# read them back as text.

def html_text(at: AppTest) -> str:
    """All st.html bodies of the current screen, joined."""
    return " ".join(str(h.proto.body) for h in at.get("html"))


def screen_table(at: AppTest, name: str) -> list[list[str]] | None:
    """Rows (cell texts, header excluded) of the screen table ``name``; None when it is not on screen."""
    import html as _html
    import re

    m = re.search(rf'<table class="dt-t" data-t="{re.escape(name)}">(.*?)</table>', html_text(at), re.S)
    if m is None:
        return None
    rows = []
    for tr in re.findall(r"<tr>(.*?)</tr>", m.group(1), re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)
        if cells:
            rows.append([_html.unescape(re.sub(r"<[^>]+>", "", c)).strip() for c in cells])
    return rows


def fragment_lengths(at: AppTest) -> list[int]:
    """Fragment lengths (bp) of the Module 01 fragment table on screen, in table order."""
    rows = screen_table(at, "fragments") or []
    return [int(r[1].removesuffix(" bp")) for r in rows]


def gel4_counts(at: AppTest) -> tuple[int, int] | None:
    """(lanes, bands) from the Module 04 panel header ("6 şerit · 21 bant · …"); None when it is not shown."""
    import re

    m = re.search(r"(\d+) şerit · (\d+) bant", html_text(at))
    return (int(m.group(1)), int(m.group(2))) if m else None
