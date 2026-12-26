"""Start page (Başlangıç): what DigestTwin does and where to begin, plus the example experiments
(computed by ui/examples.py with the app's own functions only when a button is pressed)."""

from __future__ import annotations

import streamlit as st

from ui import examples
from ui.sidebar import MODULE_DNA, go_to

HERO_TITLE = "Deneyini planla, sonucu tahmin et, gerçek jelle doğrula"
HERO_TEXT = ("DigestTwin, DNA'nın hangi enzimle nereden kesileceğini hesaplar, jel fotoğrafındaki bantları kendi "
             "eğittiğimiz yapay zekâ modeliyle bulur ve beklenen sonuçla karşılaştırır.")
STEPS = [("Keşfet", "DNA + enzimler"), ("Tasarla", "Genetik algoritma"), ("Tahmin et", "Sanal jel"),
         ("Analiz et", "Jel fotoğrafı"), ("Karşılaştır", "Uyum puanı")]
CARDS = [
    ("Kimler için?", "Moleküler biyoloji öğrencileri ve laboratuvarda restriksiyon kesimi planlayan "
                     "araştırmacılar."),
    ("Ne gerekir?", "Bir DNA dizisi (FASTA veya düz metin) ve enzim seçimi. Gerçek jel analizi için bir jel "
                    "fotoğrafı (PNG, JPG, TIFF). İnternet bağlantısı gerekmez."),
    ("Ne elde edilir?", "Kesim noktaları ve parça boyları, önerilen enzim kombinasyonu, sanal jel, fotoğraftaki "
                        "bantların bp tahmini ve beklenen–gözlenen uyum puanı ile olası açıklamalar."),
]
NOTE = "Eğitim ve araştırma amaçlıdır; laboratuvar doğrulamasının yerini almaz."
EXAMPLES_TITLE = "ÖRNEK DENEYLER"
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
    st.html(f'<div class="dt-examples-title">{EXAMPLES_TITLE}</div>')
    st.caption(EXAMPLES_TEXT)
    items = examples.available_examples()
    cols = st.columns(len(items))
    for col, ex in zip(cols, items):
        clicked = col.button(ex.title, key=f"home_ex_{ex.key}", help=ex.help, width="stretch")
        col.caption(ex.caption)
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
    st.html(f'<div class="dt-hero"><h1>{HERO_TITLE}</h1><p>{HERO_TEXT}</p></div>')
    steps = "".join(f'<div class="dt-step"><div class="dt-num">{i}</div><div class="dt-title">{title}</div>'
                    f'<div class="dt-sub">{sub}</div></div>' for i, (title, sub) in enumerate(STEPS, start=1))
    st.html(f'<div class="dt-steps">{steps}</div>')
    st.button("Yeni deney başlat →", key="home_start", type="primary", on_click=go_to, args=(MODULE_DNA,),
              help="1. modüle (DNA ve enzimler) geçer; oturumdaki veriler silinmez.")
    _examples()
    # One HTML grid: the three cards are white and always the same height (static text, nothing to escape).
    cards = "".join(f'<div class="dt-card"><h3>{title}</h3><p>{text}</p></div>' for title, text in CARDS)
    st.html(f'<div class="dt-cards">{cards}</div>')
    st.html(f'<div class="dt-note">{NOTE}</div>')
