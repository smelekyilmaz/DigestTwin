"""Start page (Başlangıç), drawn after the approved example site: the hero with the DNA picture, "Yeni deney başlat"
and "Nasıl çalışır?", the five steps with a preview beside them and the turning DNA at the bottom.

The previews are labelled "Örnek görünüm": they show what each page looks like, not a result of this session
(their numbers are those of the example site: pBAD24 HindIII + VspI and the pHAPE GA run). Every result page shows
only values computed in the session. Styles and the animation script are in ui/theme.py.
"""

from __future__ import annotations

import math

import streamlit as st

from ui.sidebar import FOOTER_NOTE, MODULE_DNA, MODULES, STEP_NAMES, go_to
from ui.theme import HOME_JS, data_uri, home_css

HERO_OVER = "DNA restriksiyon analizi"
HERO_LINES = ("Deneyini planla,", "sonucu tahmin et,", "gerçek jelle doğrula.")
HERO_TITLE = "Deneyini planla, sonucu tahmin et, gerçek jelle doğrula"
HERO_TEXT = ("DNA'nın nereden kesileceğini gör. Sanal jelde beklediğin bantları gerçek jel fotoğrafınla "
             "karşılaştır.")
STORY_TITLE = "DNA dizisinden uyum puanına"
CLOSING_TITLE = "İlk adım, DNA dizin."
PREVIEW_LABEL = "Örnek görünüm"
# (title, text) of the five steps, in page order
STEPS = [("Keşfet", "DNA dizisindeki kesim noktalarını ve oluşacak parçaların boylarını incele."),
         ("Tasarla", "Enzim kombinasyonlarını karşılaştır ve deneyine uygun olanı seç."),
         ("Tahmin et", "Beklenen bantların sanal jelde nerede görüneceğini incele."),
         ("Analiz et", "Jel fotoğrafında yapay zekânın işaretlediği bantları kontrol et."),
         ("Karşılaştır", "Beklenen ve ölçülen bantları yan yana gör, uyum puanını incele.")]
NOTE = FOOTER_NOTE  # shown in the footer of every page


def _bar(fragments: list[int]) -> str:
    from ui.tab2 import fragment_bar  # same bar as the result pages (narrow parts hide their text)

    return fragment_bar(fragments, fragments)


def _gel_preview() -> str:
    """Example gel: band heights from the example site's own drawing (log scale), not from a result."""
    def y(bp: int) -> float:
        return 52 + (4 - math.log10(bp)) / 2 * 300

    def lane(x: int, name: str, bands: list[int], ladder: bool = False) -> str:
        marks = "".join(f'<span class="dt-pv-bd" style="top:{y(b):.0f}px;{"height:3px;opacity:.75" if ladder else ""}">'
                        f'<s>{b}{"" if ladder else " bp"}</s></span>' for b in bands)
        return f'<div class="dt-pv-ln" style="left:{x}%"><em>{name}</em>{marks}</div>'

    return ('<div class="dt-pv-gel">' + lane(8, "Merdiven", [10000, 6000, 4000, 3000, 2000, 1500, 1000, 500, 250], True)
            + lane(40, "HindIII + VspI", [3406, 1136]) + lane(70, "EcoRI", [4542])
            + '<span class="dt-pv-sim">SİMÜLASYON</span></div>')


def _marked_preview() -> str:
    """Example marked gel (drawn, no numbers): lane boxes, the ladder lane yellow, bands marked."""
    lanes = [(6, [16, 24, 31, 38, 47, 58, 70]), (22, [30, 61]), (38, [30, 60]), (54, [27]), (70, [12, 27])]
    boxes = "".join(f'<div class="dt-pv-box{" dt-lad" if i == 0 else ""}" style="left:{x}%">'
                    + "".join(f'<i style="top:{t}%"></i>' for t in ys) + "</div>" for i, (x, ys) in enumerate(lanes))
    return f'<div class="dt-pv-gel">{boxes}</div>'


def _compare_preview() -> str:
    lines = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 300" preserveAspectRatio="none">'
             '<path d="M0 80H100M0 238L100 235" stroke="#8fe3bd" stroke-width="2" stroke-dasharray="5 4" '
             'vector-effect="non-scaling-stroke" fill="none"/></svg>')
    return ('<div style="display:grid;grid-template-columns:1fr 1.1fr;gap:24px;align-items:center">'
            '<div><span class="dt-small">Uyum puanı</span><div class="dt-sc">100</div>'
            '<div class="dt-ct"><span><b>2</b>eşleşen</span><span><b>0</b>eksik</span><span><b>0</b>fazla</span></div></div>'
            '<div style="display:grid;grid-template-columns:60px 1fr 60px;height:300px">'
            '<div class="dt-pv-gel" style="height:300px"><span class="dt-pv-bd" style="top:78px;width:44px;left:8px"></span>'
            '<span class="dt-pv-bd" style="top:236px;width:44px;left:8px"></span></div>'
            f'<img alt="" src="{data_uri("image/svg+xml", lines.encode())}" style="width:100%;height:300px">'
            '<div class="dt-pv-gel" style="height:300px;background:#1b1b22"><span class="dt-pv-bd" style="top:77px;width:44px;'
            'left:8px;opacity:.8"></span><span class="dt-pv-bd" style="top:233px;width:44px;left:8px;opacity:.8"></span></div>'
            "</div></div>")


def previews() -> list[str]:
    """The five example previews (HTML, static; every one carries the "Örnek görünüm" label)."""
    bodies = [
        '<div><span class="dt-small">Parçalar</span><div class="dt-big">3406 + 1136 bp</div>'
        '<span class="dt-small">4542 bp · Halkasal · 2 kesim · toplam tutuyor ✓</span>'
        + _bar([3406, 1136]) + "</div>",
        '<div><span class="dt-small">Önerilen enzimler</span><div class="dt-big">EcoRI + XhoI + NotI</div>'
        '<span class="dt-small">Uygunluk puanı 0,90 · 4 parça</span>'
        + _bar([180, 432, 4000, 5388]) + "</div>",
        _gel_preview(),
        _marked_preview(),
        _compare_preview(),
    ]
    return [f'<div class="dt-pv{" dt-pv-on" if i == 0 else ""}"><div class="dt-pv-line"><b>{STEP_NAMES[page]}</b>'
            f'{PREVIEW_LABEL}</div><div class="dt-pv-body">{body}</div></div>'
            for i, (page, body) in enumerate(zip(MODULES, bodies))]


def render() -> None:
    # Static text only (nothing from the user), so the HTML needs no escaping.
    st.html(home_css())
    with st.container(key="dt_hero", gap=None):
        st.html(f'<div class="dt-hero-text"><span class="dt-over">{HERO_OVER}</span><h1>{HERO_LINES[0]}<br>'
                f'{HERO_LINES[1]}<em>{HERO_LINES[2]}</em></h1><p>{HERO_TEXT}</p></div>')
        with st.container(key="dt_hero_btns", horizontal=True, vertical_alignment="center", gap="small"):
            st.button("Yeni deney başlat　→", key="home_start", type="primary", on_click=go_to, args=(MODULE_DNA,),
                      help="DNA ve enzimler sayfasına geçer; oturumdaki veriler silinmez.")
            st.html('<button class="dt-howto" type="button">Nasıl çalışır?　↓</button>', width="content")

    with st.container(key="dt_story", gap=None):
        st.html(f'<span class="dt-over">Nasıl çalışır?</span><h2 class="dt-h2">{STORY_TITLE}</h2>')
        left, _, right = st.columns([35, 5, 60])
        with left:
            for i, ((title, text), page) in enumerate(zip(STEPS, MODULES), start=1):
                with st.container(key=f"dt_step_{i}", gap=None):
                    st.html(f"<b><small>0{i}</small>{title}</b><p>{text}</p>")
                    st.button(f"{STEP_NAMES[page]}　↗", key=f"home_step_{i}", type="tertiary", on_click=go_to,
                              args=(page,))
        right.html(f'<div class="dt-display">{"".join(previews())}</div>')

    with st.container(key="dt_closing", gap=None):
        st.html('<canvas class="dt-closing-canvas" aria-hidden="true"></canvas>')
        st.html(f'<span class="dt-over" lang="en">DigestTwin</span><h2 class="dt-h2">{CLOSING_TITLE}</h2>')
        st.button("Yeni deney başlat　→", key="home_start_end", type="primary", on_click=go_to, args=(MODULE_DNA,))
    st.html(HOME_JS, unsafe_allow_javascript=True)
