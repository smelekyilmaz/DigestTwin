"""Module 03: virtual gel electrophoresis screen."""

from __future__ import annotations

import hashlib
import html
import json

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from digesttwin.exceptions import DigestTwinError
from digesttwin.gel.ladders import load_ladders
from digesttwin.gel.virtual_gel import (
    SOURCE_LADDER,
    screen_visual,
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
from ui.session import GEL, GEL_RESULT, current_result, gel_fingerprint, invalidate_result, remember_widget, restore_widget, store_result
from ui.sidebar import MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_REALGEL, nav_button, set_forward, step_header
from ui.tab5 import spread_labels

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
        format_func=lambda i: candidates[i].lane.name, placeholder="Şerit seçin",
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


GEL_HEIGHT_PX = 430   # screen gel: height of the migration area (d = 0 … 1)
GEL_TOP_PX = 52       # lane names above the wells
LABEL_GAP_PX = 13     # band labels (12 px text) at least this far apart
RERUN_KEY = "p_gel_run"  # "Jeli yeniden çalıştır": counter in the gel's HTML, a new value replays the animation


SCREEN_NOTE = "Bu teorik bir çizimdir; voltaj, süre, agaroz ve DNA miktarı hesaba katılmaz."  # long note: report
LEADER_PX = 14  # room between a band and its label for the thin line to a moved label


def _band_label(members: tuple[int, ...], ladder: bool) -> str:
    """"500 bp × 5" for equal co-migrating fragments, "979 + 943 bp" for different ones; ladder: the number only."""
    if ladder:
        return " + ".join(str(m) for m in members)
    if len(members) > 1 and len(set(members)) == 1:
        return f"{members[0]} bp × {len(members)}"
    return " + ".join(str(m) for m in members) + " bp"


def _leader(shift: float) -> str:
    """Thin line from the band's right end to its moved label (``shift`` px below the band; negative = above)."""
    if abs(shift) <= 1.5:
        return ""
    top, h = min(0.0, shift), abs(shift)
    y0, y1 = (h, 0.0) if shift < 0 else (0.0, h)
    return (f'<svg class="dt-gld" style="top:{top + 2.5:.1f}px;height:{h + 1:.1f}px" width="{LEADER_PX}" '
            f'viewBox="0 0 {LEADER_PX} {h + 1:.1f}"><path d="M0 {y0 + 0.5:.1f}L{LEADER_PX} {y1 + 0.5:.1f}"/></svg>')


def gel_html(result: GelResult, run: int = 0) -> str:
    """The virtual gel as HTML: every band at the distance d the migration model gave it (d = a − b·log10(bp),
    result.layouts), drawn at GEL_TOP_PX + d × GEL_HEIGHT_PX, the same place as in the PNG download. The bands
    slide down from the wells (CSS animation; drawing only). Lane names come from the user: escaped."""
    n = max(1, len(result.layouts))
    slot = 100 / n
    lane_w = f"min(110px, {slot * 0.55:.2f}%)"
    lanes = []
    for i, lay in enumerate(result.layouts):
        ladder = lay.lane.source == SOURCE_LADDER
        name = result.ladder.gel_label if (ladder and result.ladder is not None) else lay.lane.name
        tops = [GEL_TOP_PX + band.d * GEL_HEIGHT_PX for band in lay.bands]
        # close bands (e.g. 1000 / 900 / 800 of a ladder): only the labels move apart; the bands stay put
        rows = spread_labels(tops, LABEL_GAP_PX, lo=0.0, hi=GEL_TOP_PX + GEL_HEIGHT_PX + 30)
        bands = "".join(
            f'<span class="dt-gb{" dt-gb-lad" if ladder else ""}" style="top:{top:.1f}px;'
            f'animation-delay:{0.05 * j:.2f}s">{_leader(row - top)}<s style="top:{row - top - 8:.1f}px">'
            f'{html.escape(_band_label(band.members, ladder))}</s></span>'
            for j, (band, top, row) in enumerate(zip(lay.bands, tops, rows)))
        marks = ""
        if lay.above:
            marks += (f'<em class="dt-gm" style="top:{GEL_TOP_PX + result.scale.d_top * GEL_HEIGHT_PX - 24:.0f}px">'
                      f'▲ {len(lay.above)} ölçek dışı</em>')
        if lay.below:
            marks += (f'<em class="dt-gm" style="top:{GEL_TOP_PX + result.scale.d_bottom * GEL_HEIGHT_PX + 10:.0f}px">'
                      f'▼ {len(lay.below)} ölçek dışı</em>')
        if lay.lane.note:
            marks += f'<em class="dt-gm" style="top:{GEL_TOP_PX + 0.45 * GEL_HEIGHT_PX:.0f}px">{html.escape(lay.lane.note)}</em>'
        lanes.append(f'<div class="dt-gl" style="left:calc({slot * (i + 0.5):.3f}% - {lane_w} / 2);width:{lane_w}">'
                     f'<b>{html.escape(name)}</b>{bands}{marks}</div>')
    height = GEL_TOP_PX + GEL_HEIGHT_PX + 40
    return (f'<div class="dt-gel" data-run="{run}" style="height:{height}px;--well:{GEL_TOP_PX}px">{"".join(lanes)}'
            '<span class="dt-sim">SİMÜLASYON</span></div>')


def _rerun() -> None:
    st.session_state[RERUN_KEY] = st.session_state.get(RERUN_KEY, 0) + 1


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
        st.warning(SCREEN_NOTE)
        st.error(str(exc))
        return
    visible_range = (base_fit.min_bp, base_fit.max_bp)

    # Layout first (top to bottom), filled in computation order: ladder and lane choices are read before the gel.
    gel_box = st.container(key="dt_hl_gel")
    note_box = st.container()
    choice_box = st.container(key="dt_opt_gel", horizontal=True, vertical_alignment="bottom", gap="medium")
    # Simplified screen (2026-12-30): lane order/names, view settings, detailed tables, other downloads and the
    # method note are not shown (the functions stay; tables and method notes are in the report).

    with choice_box:
        if not ladders.ladders:
            ladder_name = NO_LADDER
        else:
            options = [NO_LADDER, *(lad.name for lad in ladders.ladders)]
            restore_widget(st.session_state, "gel_ladder", options)
            if "gel_ladder" not in st.session_state and GEL_RESULT not in st.session_state:
                # first visit with no gel yet: a ladder is chosen by default (an existing gel, e.g. a ready example
                # computed without a ladder, keeps its own setting)
                st.session_state["gel_ladder"] = ladders.ladders[0].name
            ladder_name = st.selectbox("Merdiven", options, key="gel_ladder", width=470)  # full ladder name, not cut
            remember_widget(st.session_state, "gel_ladder", ladder_name)
        ladder = ladders.get(ladder_name) if ladder_name != NO_LADDER else None
        candidates = build_candidates(st.session_state)
        limit = MAX_LANES - (1 if ladder else 0)
        with st.container(width="stretch"):
            chosen = _select_lanes(candidates, limit) if candidates else []
        rerun_slot, download_slot = st.container(width="content"), st.container(width="content")
    with note_box:
        if not ladders.ladders:
            st.info("Merdiven verisi bekleniyor (ekip). Jel merdivensiz çizilir; ölçek görünür aralık varsayımından gelir.")
        if ladders.skipped:
            st.caption("Seçilemeyen merdiven kayıtları: " + "; ".join(f"{n} ({why})" for n, why in ladders.skipped))
        if not candidates:
            st.markdown("_Şerit yok: önce DNA ve enzimler sayfasında kesim yapın veya enzim kombinasyonu arayın._")
            with st.container(horizontal=True):
                nav_button(MODULE_DNA, "goto_dna_tab3")
                nav_button(MODULE_GA, "goto_ga_tab3")
    ordered = [(i, candidates[i].lane.name) for i in chosen]  # selection order, default lane names

    lanes, fp = gel_inputs(ordered, candidates, ladder, gel_cfg, visible_range)
    invalidate_result(st.session_state, GEL, fp)

    with note_box:
        st.warning(SCREEN_NOTE)  # always visible (CLAUDE.md: the virtual gel is a model)
    if fp is None:
        with gel_box:
            st.markdown("_Henüz hesaplanmadı._")
        return
    result: GelResult | None = current_result(st.session_state, GEL, fp)
    if result is None:  # inputs changed -> recompute automatically (fast)
        result = compute_gel(lanes, ladder, gel_cfg, visible_range, RANGE_SOURCE)
        store_result(st.session_state, GEL, result, fp)

    visual = base_visual  # config/gel.yaml view defaults (no view settings on the simplified screen)
    fig = draw_gel(result, visual)  # download: full height, 300 dpi (same model and positions as the screen)
    png = png_bytes(fig, dpi=visual.dpi)
    plt.close(fig)
    with gel_box:
        st.html(gel_html(result, st.session_state.get(RERUN_KEY, 0)))
        if ladder:
            st.caption("Merdiven de aynı modelle çizilir: boy referansıdır, ölçüm değildir.")
    with rerun_slot:
        st.button("Jeli yeniden çalıştır", key="gel_rerun", on_click=_rerun,
                  help="Bantların kuyulardan inişini yeniden gösterir (hesap değişmez).")
    with download_slot:
        st.download_button("Jel görüntüsünü indir", png, "sanal_jel.png", "image/png", key="dl_gel_png",
                           help="PNG, 300 dpi; ekrandaki jelle aynı konumlar.")

    set_forward(lambda: nav_button(MODULE_REALGEL, "goto_realgel_tab3", "Gerçek jel analizine geç →", primary=True))
