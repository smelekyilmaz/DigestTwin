"""Start page (Başlangıç): what DigestTwin does and where to begin. Static text only; computes nothing."""

from __future__ import annotations

import streamlit as st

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


def render() -> None:
    st.html(f'<div class="dt-hero"><h1>{HERO_TITLE}</h1><p>{HERO_TEXT}</p></div>')
    steps = "".join(f'<div class="dt-step"><div class="dt-num">{i}</div><div class="dt-title">{title}</div>'
                    f'<div class="dt-sub">{sub}</div></div>' for i, (title, sub) in enumerate(STEPS, start=1))
    st.html(f'<div class="dt-steps">{steps}</div>')
    st.button("Yeni deney başlat →", key="home_start", type="primary", on_click=go_to, args=(MODULE_DNA,),
              help="1. modüle (DNA ve enzimler) geçer; oturumdaki veriler silinmez.")
    # One HTML grid: the three cards are white and always the same height (static text, nothing to escape).
    cards = "".join(f'<div class="dt-card"><h3>{title}</h3><p>{text}</p></div>' for title, text in CARDS)
    st.html(f'<div class="dt-cards">{cards}</div>')
    st.html(f'<div class="dt-note">{NOTE}</div>')
