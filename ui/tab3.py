"""Module 03: virtual gel electrophoresis screen."""

from __future__ import annotations

import hashlib
import html
import json
from dataclasses import replace

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from digesttwin.exceptions import DigestTwinError
from digesttwin.gel.ladders import load_ladders
from digesttwin.gel.virtual_gel import (
    LIMITATION_NOTE,
    SOURCE_LADDER,
    GelResult,
    GelVisual,
    Lane,
    compute_gel,
    draw_gel,
    load_gel_settings,
    png_bytes,
)
from digesttwin.optimize.fitness import load_fitness_config
from ui.gel_lanes import (GEL_LANES_PERSIST, GEL_LANES_WIDGET, MAX_LANES, LaneCandidate, build_candidates,
                          with_new_primaries)
from ui.session import GEL, current_result, gel_fingerprint, invalidate_result, remember_widget, restore_widget, store_result
from ui.sidebar import MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_REALGEL, nav_button, set_forward, step_header

NO_LADDER = "Merdiven yok"
META_KEY = "p_gel_meta"  # {lane id: {"Sıra": int, "Şerit adı": str}}
RANGE_SOURCE = ("config/fitness.yaml visible_range, temel değer; model tercihi (%0,8–2,0 agaroz ayrım aralıklarının "
                "birleşimi; Thermo Fisher Invitrogen School of Molecular Biology, Tablo 2–3)")


def order_lanes(ids: list[str], meta: dict[str, dict]) -> list[str]:
    """Sort lane ids by the user's 'Sıra' value; ties keep the selection order."""
    return [i for _, _, i in sorted((int(meta.get(i, {}).get("Sıra", pos + 1)), pos, i) for pos, i in enumerate(ids))]


def gel_inputs(ordered: list[tuple[str, str]], candidates: dict[str, LaneCandidate], ladder, gel_cfg,
               visible_range: tuple[float, float]) -> tuple[list[Lane], str | None]:
    """Lanes in gel order and the fingerprint of the gel inputs (lane contents, ladder, model settings)."""
    lanes = [Lane(name, candidates[i].lane.fragments, candidates[i].lane.source, candidates[i].lane.enzymes,
                  candidates[i].lane.note) for i, name in ordered]
    lane_payload = [{"id": i, "name": name, "fragments": list(candidates[i].lane.fragments),
                     "note": candidates[i].lane.note} for i, name in ordered]
    ladder_payload = None if ladder is None else {"name": ladder.name, "bands": list(ladder.bands_bp)}
    model = {"d_top": gel_cfg.d_top, "d_bottom": gel_cfg.d_bottom,
             "threshold": gel_cfg.comigration_log10_threshold, "visible_range": list(visible_range)}
    return lanes, gel_fingerprint(lane_payload, ladder_payload, model)


def prepare_default_gel(state) -> GelResult | None:
    """Virtual gel with the screen's defaults (no ladder, default lanes in selection order), as Module 03 computes
    it when opened without changes. Used by the example experiments."""
    gel_cfg, _ = load_gel_settings()
    base_fit = load_fitness_config()
    visible_range = (base_fit.min_bp, base_fit.max_bp)
    candidates = build_candidates(state)
    ids = [i for i in with_new_primaries(state, candidates, state.get(GEL_LANES_PERSIST)) if i in candidates][:MAX_LANES]
    state[GEL_LANES_PERSIST] = ids
    lanes, fp = gel_inputs([(i, candidates[i].lane.name) for i in ids], candidates, None, gel_cfg, visible_range)
    invalidate_result(state, GEL, fp)
    if fp is None:
        return None
    result = compute_gel(lanes, None, gel_cfg, visible_range, RANGE_SOURCE)
    store_result(state, GEL, result, fp)
    return result


def _select_lanes(candidates: dict[str, LaneCandidate], limit: int) -> list[str]:
    # Module 01 result and GA recommendation are selected by default when they appear (both if both exist)
    persisted = with_new_primaries(st.session_state, candidates, st.session_state.get(GEL_LANES_PERSIST))
    dropped = [i for i in persisted if i not in candidates]
    if dropped:
        st.info(f"Kaynak sonuç değiştiği veya geçersiz sayıldığı için {len(dropped)} şerit kaldırıldı.")
    valid = [i for i in persisted if i in candidates][:limit]
    st.session_state[GEL_LANES_PERSIST] = valid
    if GEL_LANES_WIDGET not in st.session_state:
        st.session_state[GEL_LANES_WIDGET] = valid
    else:  # widget already exists: drop ids that are no longer candidates
        st.session_state[GEL_LANES_WIDGET] = [i for i in st.session_state[GEL_LANES_WIDGET] if i in candidates][:limit]
    chosen = st.multiselect(
        f"Şeritler (en fazla {limit})", list(candidates), key=GEL_LANES_WIDGET, max_selections=limit,
        format_func=lambda i: f"{candidates[i].lane.name} — {candidates[i].lane.source}", placeholder="Şerit seçin",
    )
    st.session_state[GEL_LANES_PERSIST] = chosen
    return chosen


def _order_editor(ids: list[str], candidates: dict[str, LaneCandidate]) -> list[tuple[str, str]]:
    """Editable order/name table; returns [(id, display name)] in gel order."""
    meta: dict[str, dict] = dict(st.session_state.get(META_KEY) or {})
    ordered = order_lanes(ids, meta)
    df = pd.DataFrame([
        {"id": i, "Sıra": pos, "Şerit adı": meta.get(i, {}).get("Şerit adı", candidates[i].lane.name),
         "Kaynak": candidates[i].lane.source, "Enzimler": ", ".join(candidates[i].lane.enzymes),
         "Parça sayısı": len(candidates[i].lane.fragments)}
        for pos, i in enumerate(ordered, start=1)
    ])
    edited = st.data_editor(
        df, key="gel_editor_" + hashlib.sha1("|".join(ordered).encode()).hexdigest()[:10], hide_index=True, width="stretch",
        column_config={"id": None, "Sıra": st.column_config.NumberColumn("Sıra", min_value=1, step=1)},
        disabled=["Kaynak", "Enzimler", "Parça sayısı"],
    )
    for _, row in edited.iterrows():
        name = str(row["Şerit adı"]).strip() or candidates[row["id"]].lane.name
        meta[row["id"]] = {"Sıra": int(row["Sıra"]) if pd.notna(row["Sıra"]) else 1, "Şerit adı": name}
    st.session_state[META_KEY] = meta
    return [(i, meta[i]["Şerit adı"]) for i in order_lanes(ids, meta)]


ABOUT = ("**Bu modül ne yapar:** Kesim parçalarının agaroz jelde nerede görüneceğini d = a − b·log10(bp) göç "
         "modeliyle çizer; DNA merdiveniyle birlikte PNG ve CSV olarak indirilebilir.")
SCREEN_GEL_PX = 400  # on-screen gel height (px) so that the whole gel fits a 1366x768 screen; display only
SCREEN_DPI = 150


def _visual_settings(base: GelVisual) -> GelVisual:
    c1, c2, c3 = st.columns(3)
    values = {}
    for col, key, label, default, lo, hi in ((c1, "gel_brightness", "Parlaklık", base.brightness, 0.2, 2.0),
                                              (c2, "gel_contrast", "Kontrast", base.contrast, 0.2, 3.0)):
        restore_widget(st.session_state, key)
        if key not in st.session_state:
            st.session_state[key] = float(default)
        values[key] = col.slider(label, lo, hi, key=key, step=0.05)
        remember_widget(st.session_state, key, values[key])
    restore_widget(st.session_state, "gel_labels")
    labels = c3.checkbox("Bant etiketleri", key="gel_labels")
    remember_widget(st.session_state, "gel_labels", labels)
    return GelVisual(**{**base.__dict__, "brightness": values["gel_brightness"], "contrast": values["gel_contrast"],
                        "show_band_labels": labels})


def band_rows(result: GelResult) -> list[tuple[str, str]]:
    """(lane name, band text) rows of the expected-bands table, in gel order (ladder excluded)."""
    rows: list[tuple[str, str]] = []
    for lay in result.layouts:
        if lay.lane.source == SOURCE_LADDER:
            continue
        texts = [" + ".join(str(m) for m in band.members) for band in lay.bands]
        texts += [f"{bp} (ölçek dışı ▲)" for bp in lay.above] + [f"{bp} (ölçek dışı ▼)" for bp in lay.below]
        if not texts:
            texts = [lay.lane.note or "bant yok"]
        rows.extend((lay.lane.name if i == 0 else "", t) for i, t in enumerate(texts))
    return rows


def _bands_table(result: GelResult) -> str:
    """HTML table (lane names are user-editable: escaped)."""
    body = "".join(f'<tr><td><b>{html.escape(lane)}</b></td><td>{html.escape(text)}</td></tr>'
                   for lane, text in band_rows(result))
    return f'<table class="dt-t"><tr><th>Şerit</th><th>Bant (bp)</th></tr>{body}</table>'


def _downloads(result: GelResult, visual: GelVisual) -> None:
    table = result.table()
    params = {**result.params, "visual_only (hesabı etkilemez)": {
        "brightness": visual.brightness, "contrast": visual.contrast, "show_band_labels": visual.show_band_labels,
        "dpi": visual.dpi}}
    d1, d2 = st.columns(2)
    d1.download_button("Göç tablosu CSV", table.to_csv(index=False).encode("utf-8-sig"), "sanal_jel_tablo.csv",
                       "text/csv", key="dl_gel_csv", width="stretch")
    d2.download_button("Parametreler JSON", json.dumps(params, ensure_ascii=False, indent=2).encode("utf-8"),
                       width="stretch", file_name="sanal_jel_parametreler.json", mime="application/json", key="dl_gel_json")


def render() -> None:
    step_header(MODULE_GEL)
    try:
        gel_cfg, base_visual = load_gel_settings()
        ladders = load_ladders()
        base_fit = load_fitness_config()  # base value only; Module 02 temporary settings do not apply
    except DigestTwinError as exc:
        st.warning(LIMITATION_NOTE)
        st.error(str(exc))
        return
    visible_range = (base_fit.min_bp, base_fit.max_bp)

    # Layout first (top to bottom), filled in computation order: ladder and lane choices are read before the gel.
    gel_col, side_col = st.columns([3, 2], gap="medium")
    gel_card = gel_col.container(key="dt_card_gel3")
    side_card = side_col.container(key="dt_card_gel3_side")
    bands_box, choice_box = side_card.container(), side_card.container()
    order_box = st.expander("Şerit sırası ve adları")
    visual_box = st.expander("Görünüm (yalnızca görüntü; hesaplanan konumları değiştirmez)")
    tables_box = st.expander("Ayrıntılı tablolar (şerit özeti, parça / göç tablosu) ve diğer indirmeler")
    method_box = st.expander("Yöntem notu ve ölçek")
    with method_box:
        st.markdown(ABOUT)

    with choice_box:
        st.markdown("**Merdiven ve şeritler**")
        if not ladders.ladders:
            st.info("Merdiven verisi bekleniyor (Merve). Jel merdivensiz çizilir; ölçek görünür aralık varsayımından gelir.")
            ladder_name = NO_LADDER
        else:
            options = [NO_LADDER, *(lad.name for lad in ladders.ladders)]
            restore_widget(st.session_state, "gel_ladder", options)
            ladder_name = st.selectbox("Merdiven", options, key="gel_ladder")
            remember_widget(st.session_state, "gel_ladder", ladder_name)
        if ladders.skipped:
            st.caption("Seçilemeyen merdiven kayıtları: " + "; ".join(f"{n} ({why})" for n, why in ladders.skipped))
        ladder = ladders.get(ladder_name) if ladder_name != NO_LADDER else None

        candidates = build_candidates(st.session_state)
        limit = MAX_LANES - (1 if ladder else 0)
        if not candidates:
            st.markdown("_Şerit yok: önce 01'de kesim yapın veya 02'de optimizasyon çalıştırın._")
            b1, b2 = st.columns(2)
            with b1:
                nav_button(MODULE_DNA, "goto_dna_tab3")
            with b2:
                nav_button(MODULE_GA, "goto_ga_tab3")
        chosen = _select_lanes(candidates, limit) if candidates else []
        if ladder:
            st.caption("Merdiven her zaman ilk şerittir ve 10 şerit sınırına dahildir.")
    with order_box:
        if chosen:
            ordered = _order_editor(chosen, candidates)
        else:
            ordered = []
            st.markdown("_Şerit seçilmedi._")

    lanes, fp = gel_inputs(ordered, candidates, ladder, gel_cfg, visible_range)
    invalidate_result(st.session_state, GEL, fp)

    with bands_box:
        st.subheader("Beklenen bantlar", anchor=False)
        st.warning(LIMITATION_NOTE)  # always visible (CLAUDE.md: the virtual gel is a model)
    if fp is None:
        with gel_card:
            st.subheader("Sanal jel", anchor=False)
            st.markdown("_Henüz hesaplanmadı._")
        with visual_box:
            st.markdown("_Henüz hesaplanmadı._")
        with tables_box:
            st.markdown("_Henüz hesaplanmadı._")
        return
    result: GelResult | None = current_result(st.session_state, GEL, fp)
    if result is None:  # inputs changed -> recompute automatically (fast)
        result = compute_gel(lanes, ladder, gel_cfg, visible_range, RANGE_SOURCE)
        store_result(st.session_state, GEL, result, fp)

    with visual_box:
        visual = _visual_settings(base_visual)
    fig = draw_gel(result, visual)  # download: full height, 300 dpi
    png = png_bytes(fig, dpi=visual.dpi)
    plt.close(fig)
    # Screen copy: shorter figure, same model and positions (d is relative), so the whole gel fits on the screen.
    screen = replace(visual, height_in=visual.screen_height_in)
    fig = draw_gel(result, screen)
    width_in, height_in = fig.get_size_inches()
    screen_png = png_bytes(fig, dpi=SCREEN_DPI)
    plt.close(fig)
    with gel_card:
        st.subheader("Sanal jel", anchor=False)
        st.image(screen_png, width=int(SCREEN_GEL_PX * width_in / height_in))
        st.caption(f"Ölçek: {result.scale.source}. Model: d = a − b·log10(bp), a = {result.scale.a:.4f}, "
                   f"b = {result.scale.b:.4f}; d göreli (0 = kuyucuk, 1 = jel sonu). Soldaki bp ölçeği aynı "
                   "modelden hesaplanır.")
        if ladder:
            st.caption("Sanal jelde merdiven de aynı modelle çizilir: boy referansıdır, ölçüm değildir "
                       "(gerçek kalibrasyon Modül 04'te).")
    with bands_box:
        st.html(_bands_table(result))
        st.download_button("Görüntüyü indir (PNG, 300 dpi)", png, "sanal_jel.png", "image/png", key="dl_gel_png",
                           width="stretch", icon=":material/download:")
        st.divider()

    with tables_box:
        st.markdown("**Şerit özeti** — parça sayısı ile bant sayısı farklı olabilir (birlikte göç eden parçalar tek bant çizilir).")
        st.dataframe(pd.DataFrame(result.summary()), hide_index=True, width="stretch")
        st.markdown("**Parça / göç tablosu**")
        st.dataframe(result.table(), hide_index=True, width="stretch")
        st.caption(f"Birlikte göç eşiği |Δlog10| < {gel_cfg.comigration_log10_threshold} (görselleştirme varsayımı). "
                   "Ölçek dışı parçalar ▲/▼ ile kenarda gösterilir; göç mesafesi verilmez.")
        _downloads(result, visual)
    set_forward(lambda: nav_button(MODULE_REALGEL, "goto_realgel_tab3", "Gerçek jel analizine geç →", primary=True))
