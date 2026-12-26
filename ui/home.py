"""Start page (Başlangıç): what DigestTwin does and where to begin, plus the example experiments
(computed by ui/examples.py with the app's own functions only when a button is pressed)."""

from __future__ import annotations

import streamlit as st

from ui import examples
from ui.sidebar import FOOTER_NOTE, MENU_HELP, MODULE_DNA, go_to

HERO_TITLE = "Deneyini planla, sonucu tahmin et, gerçek jelle doğrula"
HERO_TEXT = ("DigestTwin, DNA'nın hangi enzimle nereden kesileceğini hesaplar, jel fotoğrafındaki bantları kendi "
             "eğittiğimiz yapay zekâ modeliyle bulur ve beklenen sonuçla karşılaştırır.")
# (icon of the bundled Material Symbols font, title, text) of the five steps
STEPS = [("genetics", "Keşfet", "DNA dizisini ve kesim yerlerini incele."),
         ("science", "Tasarla", "Genetik algoritma en uygun enzimleri bulsun."),
         ("subject", "Tahmin et", "Sanal jelde beklenen bantları gör."),
         ("image_search", "Analiz et", "Yapay zekâ jel fotoğrafındaki bantları bulsun."),
         ("compare", "Karşılaştır", "Uyum puanını ve olası nedenleri gör.")]
CARDS = [
    ("Kimler için?", "Moleküler biyoloji öğrencileri ve laboratuvarda restriksiyon kesimi planlayan "
                     "araştırmacılar."),
    ("Ne gerekir?", "Bir DNA dizisi (FASTA veya düz metin) ve enzim seçimi. Gerçek jel analizi için bir jel "
                    "fotoğrafı (PNG, JPG, TIFF). İnternet bağlantısı gerekmez."),
    ("Ne elde edilir?", "Kesim noktaları ve parça boyları, önerilen enzim kombinasyonu, sanal jel, fotoğraftaki "
                        "bantların bp tahmini ve beklenen–gözlenen uyum puanı ile olası açıklamalar."),
]
NOTE = FOOTER_NOTE  # shown in the footer of every page
EXAMPLES_TITLE = "Örnek deneyler"
ABOUT_TITLE = "Bu uygulama hakkında: kimler için, ne gerekir, ne elde edilir"
# Card icon and data chip of each example (the chip says whether the gel image is real or computer-made).
EXAMPLE_ICONS = {examples.EXAMPLE_PBAD: "biotech", examples.EXAMPLE_MATCH: "check_circle",
                 examples.EXAMPLE_PARTIAL: "error", examples.EXAMPLE_REAL: "photo_camera"}
REAL_EXAMPLES = {examples.EXAMPLE_PBAD, examples.EXAMPLE_REAL}
EXAMPLES_TEXT = ("Hazır sonuç yoktur: düğmeye basınca bütün adımlar bu bilgisayarda hesaplanır (model CPU'da çalışır; "
                 "biraz sürebilir). Sentetik örnekler gerçek deney değildir.")
CONFIRM_TEXT = ("Oturumda veri var (DNA, enzimler, görüntü veya sonuçlar). Örneği açmak bu verileri siler. "
                "Devam edilsin mi?")


def _run(key: str) -> None:
    title = examples.TITLES[key]
    try:
        with st.spinner(f"{title} hesaplanıyor: kesim, optimizasyon, sanal jel, jel analizi ve karşılaştırma…"
                        if key != examples.EXAMPLE_REAL else f"{title} açılıyor ve analiz ediliyor…"):
            examples.run_example(st.session_state, key)
    except Exception as exc:  # noqa: BLE001 - a failing example must not break the start page
        st.error(f"Örnek açılamadı ({type(exc).__name__}: {exc}).")
        return
    st.rerun()  # draw the module the example opened


def _examples() -> None:
    st.subheader(EXAMPLES_TITLE, anchor=False)
    items = examples.available_examples()
    cols = st.columns(len(items))
    for col, ex in zip(cols, items):
        with col.container(key=f"dt_ex_card_{ex.key}", height="stretch"):
            st.html(f'<div class="dt-ex-head"><span class="dt-ic"><span class="dt-mi">'
                    f'{EXAMPLE_ICONS.get(ex.key, "science")}</span></span><b>{ex.title}</b></div>')
            st.caption(ex.caption)
            st.html(f'<span class="dt-cip">{"Gerçek" if ex.key in REAL_EXAMPLES else "Sentetik"}</span>')
            clicked = st.button("Çalıştır", key=f"home_ex_{ex.key}", help=ex.help, type="primary", width="stretch")
        if clicked:
            if examples.has_session_data(st.session_state):
                st.session_state[examples.PENDING] = ex.key  # ask first (drawn below)
            else:
                _run(ex.key)
    pending = st.session_state.get(examples.PENDING)
    if pending in examples.TITLES:
        with st.container(border=True, key="dt_example_confirm"):
            st.warning(f"**{examples.TITLES[pending]}** — {CONFIRM_TEXT}")
            c1, c2, _ = st.columns([2, 1, 2])
            if c1.button("Evet, verileri sil ve örneği aç", key="home_ex_confirm", type="primary", width="stretch"):
                _run(pending)
            if c2.button("Vazgeç", key="home_ex_cancel", width="stretch"):
                st.session_state.pop(examples.PENDING, None)
                st.rerun()


def render() -> None:
    # Static text only (nothing from the user), so the HTML needs no escaping. The DNA picture is a CSS background
    # embedded from ui/assets/dna.svg (no internet).
    st.html(f'<div class="dt-hero"><h1>{HERO_TITLE}</h1><p>{HERO_TEXT}</p></div>')
    with st.container(key="dt_hero_btn"):
        st.button("Yeni deney başlat →", key="home_start", type="primary", on_click=go_to, args=(MODULE_DNA,),
                  help="1. modüle (DNA ve enzimler) geçer; oturumdaki veriler silinmez.")
    steps = "".join(f'<div class="dt-kart"><span class="dt-ic"><span class="dt-mi">{icon}</span></span>'
                    f'<b>{i}. {title}</b><span class="dt-t">{text}</span></div>'
                    for i, (icon, title, text) in enumerate(STEPS, start=1))
    st.html(f'<div class="dt-steps">{steps}</div>')
    _examples()
    with st.expander(ABOUT_TITLE, expanded=False):
        st.caption(EXAMPLES_TEXT)
        # One HTML grid: the three cards are white and always the same height.
        cards = "".join(f'<div class="dt-card"><h3>{title}</h3><p>{text}</p></div>' for title, text in CARDS)
        st.html(f'<div class="dt-cards">{cards}</div>')
        st.caption(MENU_HELP)
