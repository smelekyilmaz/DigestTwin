"""Start page (Başlangıç): welcome, the five steps and the start button. The example experiments of ui/examples.py
are no longer offered here (simplified screen); their code is kept and tested."""

from __future__ import annotations

import streamlit as st

from ui.sidebar import FOOTER_NOTE, MODULE_DNA, go_to

HERO_TITLE = "Deneyini planla, sonucu tahmin et, gerçek jelle doğrula"
HERO_TEXT = ("DigestTwin, DNA'nın hangi enzimle nereden kesileceğini hesaplar, jel fotoğrafındaki bantları kendi "
             "eğittiğimiz yapay zekâ modeliyle bulur ve beklenen sonuçla karşılaştırır.")
# (icon of the bundled Material Symbols font, title, text) of the five steps
STEPS = [("genetics", "Keşfet", "DNA dizisini ve kesim yerlerini incele."),
         ("science", "Tasarla", "Genetik algoritma en uygun enzimleri bulsun."),
         ("subject", "Tahmin et", "Sanal jelde beklenen bantları gör."),
         ("image_search", "Analiz et", "Yapay zekâ jel fotoğrafındaki bantları bulsun."),
         ("compare", "Karşılaştır", "Uyum puanını ve olası nedenleri gör.")]
NOTE = FOOTER_NOTE  # shown in the footer of every page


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
