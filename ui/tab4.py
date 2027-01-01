"""Module 04: real gel image analysis screen."""

from __future__ import annotations

import html
import json
import math
import re
from dataclasses import asdict, replace

import cv2
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

from digesttwin.exceptions import DigestTwinError
from digesttwin.gel.ladders import Ladder, load_ladders
from digesttwin.image.analysis import RealGelAnalysis, analyse, label_ladder, overlay
from digesttwin.image.calibration import METHOD_LABELS, METHOD_SOUTHERN, METHODS, SOUTHERN_NOTE
from digesttwin.image.exhibit import ExhibitGel, apply_saved_mapping, faint_ladder_bands, load_exhibit_gels
from digesttwin.image.bands import DetectedBand, detect_bands, measure_band, normalise
from digesttwin.image.labels import LABEL_SYNTHETIC, GelLabel, dump_label, parse_label
from digesttwin.image.lanes import LaneBox, detect_lanes
from digesttwin.image.loader import LoadedImage, encode_png, image_hash, load_image
from digesttwin.image.plots import calibration_figure, caption_for, figure_png, image_figure, is_test_ladder
from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import (BandSettings, ImageConfig, LaneSettings, PreprocessSettings, UnetSettings,
                                       load_image_config)
from digesttwin.image.unet_bands import (FALLBACK, region_dropped_components, METHOD_CLASSIC, METHOD_UNET, METHOD_V16, bands_from_mask, is_model,
                                         lanes_from_mask, model_file, model_mask, model_path, model_probability,
                                         model_threshold, network_input, resolve_method)
from digesttwin.image.unet_bands import METHOD_LABELS as BAND_METHOD_LABELS
from digesttwin.image.synthetic import SyntheticSettings, generate, load_test_ladder
from ui.gel_lanes import build_candidates, current_gel_lanes, digest_lane_id
from ui.session import (
    DNA_RECORD,
    REALGEL,
    REALGEL_MASK,
    current_result,
    invalidate_result,
    payload_fingerprint,
    persist_key,
    remember_widget,
    restore_widget,
    store_result,
)
from ui.mask_overlay import tint_mask
from ui.sidebar import MODULE_REALGEL, set_forward, step_header

IMAGE_KEY = "p_gel4_image"  # {"data": bytes, "name": str, "label": GelLabel | None, "origin": str}
UPLOAD_SEEN = "p_gel4_upload_seen"
LANE_ROWS = "p_gel4_lane_rows"  # {"base": fingerprint, "rows": [...]}
BAND_ROWS = "p_gel4_band_rows"
MAP_ROWS = "p_gel4_map_rows"
EDIT_KEYS = (LANE_ROWS, BAND_ROWS, MAP_ROWS)
NO_LADDER = "Merdiven yok (kalibrasyon pasif)"
NO_MAP = "eşleme yok"
INVERT_LABELS = {"auto": "Otomatik", "on": "Ters çevir", "off": "Çevirme"}
INVERT_KEY = "gel4_invert"
DARK_BANDS_KEY = "gel4_dark_bands"  # checkbox under the gel: same value as INVERT_KEY == "on"
DARK_BANDS_LABEL = "Bantlar koyu renkli (beyaz zemin)"
EXHIBIT_APPLIED = "gel4_exhibit_applied"  # SHA-256 of the image whose saved ladder settings were filled in
EXHIBIT_LEAD = "Bu jel için kayıtlı merdiven eşlemesi kullanıldı"
EXHIBIT_NOTE = f"{EXHIBIT_LEAD}. Bantlar ve puan şimdi hesaplandı."
# screen wording of the analysis' saturation warning (the full text, with the table column, stays in the report)
SATURATED_RE = re.compile(r"^(\d+) bant doygun ")
FAINT_NOTE = "Merdiven otomatik eşlendi ama bir bant çok silik, eşlemeyi kontrol et."
DARK_BANDS_HINT = "Bu fotoğrafta bantlar koyu, zemin açık mı? Öyleyse 'Bantlar koyu renkli' kutusunu işaretle."
MODULE_NOTE = (
    "Bu modül fotoğraftan bant konumu ölçer. bp tahmini yalnızca merdivenle kalibrasyon aralığında verilir; "
    "aralık dışı bantlara bp yazılmaz. Yoğunluk göreli bir ölçüdür (en güçlü bant = 1), DNA miktarı değildir."
)
MAX_GEL_HEIGHT_PX = 520  # tall gels are shown at most this high, so the whole gel fits a 1366x768 screen
ABOUT = ("**Bu modül ne yapar:** Jel fotoğrafında şeritleri ve bantları bulur, merdiven şeridiyle kalibrasyon yaparak "
         "bantların bp boyunu tahmin eder; tespitler elle düzeltilebilir.")
CHANGE_IMAGE = "Fotoğrafı değiştir"
SETTINGS_LABEL = "Ayarlar"  # small button: "Düzeltme ve gelişmiş ayarlar" (method, preprocessing, tables, calibration)
SETTINGS_HINT = "'Ayarlar' düğmesi → Kalibrasyon → 'Elle eşle'"
MASK_TITLE = "Yapay zekânın gördüğü"
IMAGE_INFO_KEY = "p_gel4_image_info"  # image size, loader notes and model-mask figures: report only (not on screen)
GEL_CAPTION = "Mavi: şeritler · Sarı: merdiven · Kırmızı: yapay zekânın bulduğu bantlar"
GEL_CAPTION_PLAIN = "Mavi: şeritler · Sarı: merdiven · Camgöbeği: bulunan bantlar"
SYNTHETIC_NOTE = ("SENTETİK görüntü: Aşama 3 göç modelinden üretildi; gerçek jel verisi yerine geçmez. "
                  "Buradaki başarı ölçüleri yalnızca yazılımın regresyon kontrolüdür.")


# --- small helpers -----------------------------------------------------------

def _widget(key: str, default, valid=None) -> None:
    """Restore a persisted widget value, else seed the default (widget must not pass `value`)."""
    restore_widget(st.session_state, key, valid)
    if key not in st.session_state:
        st.session_state[key] = default


def _remember(key: str, value) -> None:
    remember_widget(st.session_state, key, value)


def _clear_edits() -> None:
    for key in EDIT_KEYS:
        st.session_state.pop(key, None)


def set_image(state, data: bytes, name: str, label: GelLabel | None, origin: str) -> None:
    """Make ``data`` the current image; a different image drops edits and the old result."""
    prev = state.get(IMAGE_KEY)
    state[IMAGE_KEY] = {"data": data, "name": name, "label": label, "origin": origin}
    if prev is None or image_hash(prev["data"]) != image_hash(data):
        for key in (*EDIT_KEYS, EXHIBIT_APPLIED):
            state.pop(key, None)
        if state.get(INVERT_KEY) == "on" or state.get(persist_key(INVERT_KEY)) == "on":
            for key in (INVERT_KEY, persist_key(INVERT_KEY), DARK_BANDS_KEY):  # a new photo starts unticked
                state.pop(key, None)
        invalidate_result(state, REALGEL, None)


def go_to_compare(state) -> None:
    state["nav_module"] = "05 Karşılaştırma ve Uzman Sistem"


def exhibit_entry(sha256: str) -> tuple[ExhibitGel | None, float]:
    """Saved ladder settings of an exhibition gel (config/sergi_jelleri.yaml), found by the file's SHA-256."""
    catalog = load_exhibit_gels()
    return catalog.find(sha256), catalog.max_shift_px


def apply_exhibit(state, entry: ExhibitGel, sha256: str) -> None:
    """Fill in the saved ladder name, "Bantlar koyu renkli" box and "Elle eşle" once per image, before the widgets
    are drawn (the ladder lane and the mapping table are filled where they are built). The user may change all."""
    if state.get(EXHIBIT_APPLIED) == sha256:
        return
    values = {"gel4_ladder": entry.ladder, "gel4_manual_map": True}
    if entry.dark_bands:
        values[INVERT_KEY] = "on"
    for key, value in values.items():
        state[key] = value
        state[persist_key(key)] = value
    state[EXHIBIT_APPLIED] = sha256


def saved_mapping_rows(entry: ExhibitGel, ladder: Ladder, ladder_ys: list[float],
                       max_shift_px: float) -> tuple[list[dict], list[tuple[float, int | None]]]:
    """Mapping-table rows from the saved mapping (one per FOUND ladder band) and the saved values that were skipped
    (no found band within max_shift_px, or a bp the chosen ladder does not have)."""
    applied = apply_saved_mapping(entry.mapping, ladder_ys, max_shift_px)
    skipped = list(applied.skipped)
    rows = []
    for y, bp in applied.rows:
        if bp is not None and bp not in ladder.bands_bp:
            skipped.append((y, bp))
            bp = None
        rows.append({"y (px)": round(y, 2), "bp": NO_MAP if bp is None else str(bp)})
    return rows, skipped


def _display(img: LoadedImage) -> np.ndarray:
    raw = img.raw
    if raw.ndim == 3 and raw.dtype == np.uint8:
        return cv2.cvtColor(raw[:, :, :3], cv2.COLOR_BGR2RGB)
    return np.clip(img.gray * 255.0, 0, 255).astype(np.uint8)


# --- sections ----------------------------------------------------------------

def _other_options(cfg: ImageConfig):
    """Label file and synthetic example (drawn inside a closed section). Returns the label upload."""
    label_file = st.file_uploader("Etiket dosyası (isteğe bağlı, YAML)", type=["yaml", "yml"], key="gel4_label",
                                  max_upload_size=int(cfg.limits.label_max_mb))
    st.markdown("**Sentetik örnek üret (etiketli; gerçek veri değil)**")
    s1, s2, s3, s4 = st.columns(4)
    _widget("gel4_syn_seed", 1)
    seed = s1.number_input("Seed", 0, 10_000, step=1, key="gel4_syn_seed")
    _remember("gel4_syn_seed", seed)
    presets = list(cfg.presets) or ["orta"]
    _widget("gel4_syn_preset", "orta" if "orta" in presets else presets[0], presets)
    preset = s2.selectbox("Zorluk", presets, key="gel4_syn_preset")
    _remember("gel4_syn_preset", preset)
    _widget("gel4_syn_rot", 0.0)
    rot = s3.slider("Döndürme (°)", -3.0, 3.0, step=0.5, key="gel4_syn_rot")
    _remember("gel4_syn_rot", rot)
    _widget("gel4_syn_inv", False)
    inv = s4.checkbox("Ters renk", key="gel4_syn_inv")
    _remember("gel4_syn_inv", inv)
    gel_lanes, from_01 = synthetic_lanes(st.session_state)
    _widget("gel4_syn_use03", bool(gel_lanes))
    label = ("Modül 01 kesim sonucunu kullan (1 şerit; Modül 03'te şerit seçilmedi)" if from_01
             else f"Modül 03 şeritlerini kullan ({len(gel_lanes)} şerit)")
    use03 = st.checkbox(label, key="gel4_syn_use03", disabled=not gel_lanes,
                        help="Kapalıysa örnek şeritler seed'e bağlı rastgele parçalardır.")
    _remember("gel4_syn_use03", use03)
    if st.button("Sentetik örnek üret", key="gel4_syn_make"):
        settings = SyntheticSettings(seed=int(seed), rotation_deg=float(rot), invert=bool(inv),
                                     **cfg.presets.get(preset, {}))
        lanes = [(lane.name, lane.fragments) for lane in gel_lanes] if (use03 and gel_lanes) else None
        record = st.session_state.get(DNA_RECORD)
        enzymes = sorted({e for lane in gel_lanes for e in lane.enzymes}) if lanes else []
        gel = generate(settings, lanes, dna=record.name if (lanes and record) else "", enzymes=enzymes)
        set_image(st.session_state, gel.png, gel.name, gel.label, "sentetik üretici")
    return label_file


def synthetic_lanes(state) -> tuple[list, bool]:
    """Lanes for the synthetic example: Module 03 selection; if none is selected, the Module 01 digest
    (True = taken from Module 01). Empty when neither exists (the generator then uses random lanes)."""
    lanes = current_gel_lanes(state)
    if lanes:
        return lanes, False
    lane_id = digest_lane_id(state)
    if lane_id is None:
        return [], False
    return [build_candidates(state)[lane_id].lane], True


def _image_uploader(cfg: ImageConfig):
    return st.file_uploader("Jel görüntüsü (PNG, JPG, JPEG, TIFF)", type=["png", "jpg", "jpeg", "tif", "tiff"],
                            key="gel4_upload", max_upload_size=int(cfg.limits.max_file_mb),
                            help=f"En fazla {cfg.limits.max_file_mb:g} MB ve "
                                 f"{cfg.limits.max_pixels / 1e6:g} megapiksel.")


def _image_section(cfg: ImageConfig, change_box=None) -> None:
    """Empty screen: a large upload card (other options closed). With an image: a closed 'change image' section
    drawn in ``change_box`` (under the marked gel)."""
    had_image = st.session_state.get(IMAGE_KEY) is not None
    if not had_image:
        with st.container(key="dt_hl_upload"):
            st.subheader("Jel fotoğrafı yükleyin", anchor=False)
            st.markdown("Fotoğrafı sürükleyin veya seçin. Model şeritleri ve bantları bulur; merdiveni seçerseniz "
                        "bantların bp boyu tahmin edilir.")
            upload = _image_uploader(cfg)
            st.caption(f"PNG, JPG veya TIFF; en fazla {cfg.limits.max_file_mb:g} MB ve "
                       f"{cfg.limits.max_pixels / 1e6:g} megapiksel. Görüntü yalnızca bu bilgisayarda işlenir.")
    else:
        with (change_box or st.container()), st.popover(CHANGE_IMAGE, icon=":material/photo_camera:"):
            upload = _image_uploader(cfg)
    # Simplified screen (2026-12-30): the label file and the synthetic generator (_other_options) are not shown.
    label_file = None
    if upload is not None:
        seen = f"{upload.name}:{upload.size}:{getattr(upload, 'file_id', '')}"
        label = None
        if label_file is not None:
            try:
                label = parse_label(label_file.getvalue().decode("utf-8"))
            except (DigestTwinError, UnicodeDecodeError) as exc:
                st.error(f"Etiket dosyası kullanılamadı: {exc}")
        seen += f"|{label_file.name if label_file else ''}"
        if st.session_state.get(UPLOAD_SEEN) != seen:
            st.session_state[UPLOAD_SEEN] = seen
            set_image(st.session_state, upload.getvalue(), upload.name, label, "yüklenen dosya")
    if not had_image and st.session_state.get(IMAGE_KEY) is not None:
        st.rerun()  # switch from the upload card to the result layout


def _dark_bands_changed(default_invert: str) -> None:
    """Checkbox callback: ticked = "Ters çevir"; unticked = back to the default (normally "Otomatik")."""
    value = "on" if st.session_state.get(DARK_BANDS_KEY) else (default_invert if default_invert != "on" else "auto")
    st.session_state[INVERT_KEY] = value
    _remember(INVERT_KEY, value)


def _dark_bands_checkbox(cfg: ImageConfig) -> None:
    """Under the gel: the easy-to-find form of "Ters çevir" (the model then gets the flipped image). It always shows
    the current value of the advanced setting, and changing it changes that setting."""
    _widget(INVERT_KEY, cfg.preprocess.invert, list(INVERT_LABELS))
    st.session_state[DARK_BANDS_KEY] = st.session_state[INVERT_KEY] == "on"
    st.checkbox(DARK_BANDS_LABEL, key=DARK_BANDS_KEY, on_change=_dark_bands_changed, args=(cfg.preprocess.invert,),
                help="Beyaz zemin üstünde siyah bantlı fotoğraflar için. İşaretlenince görüntü ters çevrilir ve modele "
                     "bantlar açık renkli olacak şekilde verilir (gelişmiş ayarlardaki 'Ters çevirme: Ters çevir' ile "
                     "aynı). Yeni fotoğraf yüklenince işaret kalkar.")


def dark_bands_hint(settings: PreprocessSettings, auto_inverted: bool) -> bool:
    """Show the hint only when the automatic check says "dark bands" and the box is not ticked. It changes nothing."""
    return settings.invert == "auto" and auto_inverted


def _preprocess_settings(cfg: ImageConfig, shape: tuple[int, int]) -> PreprocessSettings:
    base = cfg.preprocess
    h, w = shape
    with st.container(border=True):
        st.markdown("**Ön işleme ayarları** (orijinal görüntü değişmez)")
        c1, c2, c3, c4 = st.columns(4)
        _widget(INVERT_KEY, base.invert, list(INVERT_LABELS))
        invert = c1.radio("Ters çevirme", list(INVERT_LABELS), format_func=INVERT_LABELS.get, key=INVERT_KEY,
                          help=f"'Ters çevir' = '{DARK_BANDS_LABEL}' kutusu; yalnız bu seçimde model ters çevrilmiş "
                               "görüntüyü alır. 'Otomatik' yalnızca ekrandaki görüntüyü ve bant ölçümünü etkiler.")
        _remember(INVERT_KEY, invert)
        _widget("gel4_median", base.median_ksize, [0, 3, 5])
        median = c2.selectbox("Medyan filtre", [0, 3, 5], key="gel4_median", format_func=lambda k: "kapalı" if k == 0 else f"{k}×{k}")
        _remember("gel4_median", median)
        _widget("gel4_rotate", 0.0)
        rotate = c3.slider("Döndürme (°)", -10.0, 10.0, step=0.5, key="gel4_rotate")
        _remember("gel4_rotate", rotate)
        _widget("gel4_clahe", base.clahe)
        clahe = c4.checkbox("CLAHE (görünürlük; yoğunluğu bozar)", key="gel4_clahe")
        _remember("gel4_clahe", clahe)
        _widget("gel4_crop", False)
        crop_on = st.checkbox("Kırp", key="gel4_crop")
        _remember("gel4_crop", crop_on)
        crop = None
        if crop_on:
            k1, k2, k3, k4 = st.columns(4)
            values = []
            for col, key, label, default, hi in ((k1, "gel4_cx0", "x başlangıç", 0, w - 1), (k2, "gel4_cy0", "y başlangıç", 0, h - 1),
                                                 (k3, "gel4_cx1", "x bitiş", w, w), (k4, "gel4_cy1", "y bitiş", h, h)):
                _widget(key, default)
                st.session_state[key] = min(int(st.session_state[key]), hi)
                values.append(col.number_input(label, 0, hi, step=1, key=key))
                _remember(key, values[-1])
            crop = tuple(int(v) for v in values)
            if crop[2] - crop[0] < 16 or crop[3] - crop[1] < 16:
                st.warning("Kırpma alanı çok küçük; görüntünün tamamı kullanılıyor.")
    return replace(base, crop=crop, rotate_deg=float(rotate), invert=invert, median_ksize=int(median), clahe=bool(clahe))


def _rows_state(key: str, base: str, auto_rows: list[dict]) -> list[dict]:
    stored = st.session_state.get(key)
    if stored is None or stored.get("base") != base:
        if stored is not None and stored.get("rows") != auto_rows:
            st.info("Otomatik sonuç değişti; bu tablodaki elle düzeltmeler sıfırlandı.")
        stored = {"base": base, "rows": auto_rows}
        st.session_state[key] = stored
    return stored["rows"]


def _editor(state_key: str, rows: list[dict], columns: list[str], prefix: str, **kwargs) -> pd.DataFrame:
    """Data editor of a stored table (st.session_state[state_key] = {"base", "rows"}).

    The widget key and the data given to it stay the same while the editor is on screen, so Streamlit keeps every
    edit under that key. (Before 2026-12-30 the key was computed from the table content: each edit changed it, and
    the next edit, sent to the editor still on screen, was lost.) A new key, showing the current rows, is made
    only when the editor's widget state is gone: a new table (photo, ladder, lane or settings changed) or after
    leaving the module (Streamlit drops the state of widgets that are not drawn)."""
    stored = st.session_state[state_key]
    key = stored.get("widget")
    if key is None or key not in st.session_state:
        stored["shown"] = [dict(r) for r in rows]
        key = f"{prefix}_{payload_fingerprint([stored.get('base'), stored['shown']])[:12]}"
        stored["widget"] = key
    return st.data_editor(pd.DataFrame(stored["shown"], columns=columns), key=key, hide_index=True, width="stretch",
                          **kwargs)


def _store_rows(state_key: str, rows: list[dict]) -> None:
    """Keep the edited rows (survive leaving the module) without changing the editor's key or shown data."""
    st.session_state[state_key]["rows"] = rows


def _lanes_section(cfg: ImageConfig, img: np.ndarray, label: GelLabel | None, proc_fp: str,
                   method: str = METHOD_CLASSIC, mask: np.ndarray | None = None,
                   region: tuple[int, int, int, int] | None = None, notes=None,
                   ladder_lane: str | None = None) -> list[LaneBox]:
    notes = notes or st
    _widget("gel4_expected", len(label.lanes) if label else 0)
    expected = st.number_input("Beklenen şerit sayısı (0 = otomatik)", 0, 30, step=1, key="gel4_expected")
    _remember("gel4_expected", expected)
    settings: LaneSettings = replace(cfg.lanes, expected=int(expected) or None)
    from_mask = is_model(method) and mask is not None
    result = (lanes_from_mask(mask, settings, cfg.unet, region, cfg.bands) if from_mask
              else detect_lanes(img, settings))
    st.caption("Şeritler " + (f"{BAND_METHOD_LABELS[method]} maskesinden (bant lekelerinin merkezleri gruplandı; "
                               "jel bölgesi ve kuyucuk bölgesi dışındaki lekeler sayılmadı)."
                              if from_mask else "klasik yöntemle (sütun izdüşümü) bulundu."))
    for warning in result.warnings:
        notes.warning(warning)
    names_found = [lane.name for lane in result.lanes]
    saved = ladder_lane if ladder_lane in names_found else None  # saved exhibition ladder lane, if found
    if ladder_lane is not None and saved is None:
        notes.warning(f"Kayıtlı merdiven şeridi ({ladder_lane}) bu görüntüde bulunamadı; ilk şerit merdiven sayıldı.")
    auto_rows = [{"Şerit adı": lane.name, "x başlangıç": lane.x0, "x bitiş": lane.x1,
                  "Merdiven": (lane.name == saved) if saved else i == 0}
                 for i, lane in enumerate(result.lanes)]
    base = payload_fingerprint([proc_fp, asdict(settings), method,
                                asdict(cfg.unet) if from_mask else None] + ([saved] if saved else []))
    rows = _rows_state(LANE_ROWS, base, auto_rows)
    w = img.shape[1]
    st.caption("Şeritleri düzeltin: x sınırlarını değiştirin, satır ekleyin/silin, merdiven şeridini işaretleyin.")
    edited = _editor(LANE_ROWS, rows, ["Şerit adı", "x başlangıç", "x bitiş", "Merdiven"], "gel4_lanes",
                     num_rows="dynamic", column_config={
        "x başlangıç": st.column_config.NumberColumn(min_value=0, max_value=w - 1, step=1),
        "x bitiş": st.column_config.NumberColumn(min_value=1, max_value=w, step=1),
        "Merdiven": st.column_config.CheckboxColumn()})
    new_rows = edited.to_dict("records")
    if new_rows != rows:
        _store_rows(LANE_ROWS, new_rows)
    auto = {(lane.x0, lane.x1) for lane in result.lanes}
    lanes, names = [], set()
    for i, row in enumerate(new_rows, start=1):
        x0, x1 = row.get("x başlangıç"), row.get("x bitiş")
        if x0 is None or x1 is None or (isinstance(x0, float) and math.isnan(x0)) or (isinstance(x1, float) and math.isnan(x1)):
            continue
        x0, x1 = max(0, int(x0)), min(w, int(x1))
        if x1 - x0 < 3:
            notes.warning(f"{i}. satırdaki şerit çok dar; atlandı.")
            continue
        name = str(row.get("Şerit adı") or f"Şerit {i}").strip()
        while name in names:
            name += "'"
        names.add(name)
        lanes.append(LaneBox(x0, x1, name, bool(row.get("Merdiven")), (x0, x1) not in auto))
    lanes.sort(key=lambda lane: lane.x0)
    return lanes


def _band_settings(cfg: ImageConfig) -> BandSettings:
    base = cfg.bands
    with st.container(border=True):
        st.markdown("**Bant tespit ayarları**")
        c1, c2, c3, c4 = st.columns(4)
        _widget("gel4_prom", float(base.prominence_frac))
        prom = c1.slider("Belirginlik (dinamik aralık oranı)", 0.01, 0.5, step=0.01, key="gel4_prom")
        _remember("gel4_prom", prom)
        _widget("gel4_dist", int(base.min_distance_px))
        dist = c2.number_input("En küçük bant aralığı (px)", 1, 100, step=1, key="gel4_dist")
        _remember("gel4_dist", dist)
        _widget("gel4_top", float(base.ignore_top_frac))
        top = c3.slider("Üst bölgeyi atla (kuyucuk, oran)", 0.0, 0.3, step=0.01, key="gel4_top")
        _remember("gel4_top", top)
        _widget("gel4_center", float(base.center_frac))
        center = c4.slider("Şeridin kullanılan orta kısmı", 0.2, 1.0, step=0.05, key="gel4_center")
        _remember("gel4_center", center)
    return replace(base, prominence_frac=float(prom), min_distance_px=int(dist), ignore_top_frac=float(top),
                   center_frac=float(center))


BAND_OPTIONS = [METHOD_V16, METHOD_UNET, METHOD_CLASSIC]


def _band_method(unet: UnetSettings, notes=None) -> str:
    """Band detection method chosen in the UI; a model that cannot run falls back V16.1 -> v2 -> classic."""
    default, _ = resolve_method(unet, unet.default_method)
    _widget("gel4_band_method", default, BAND_OPTIONS)
    chosen = st.radio("Şerit ve bant tespit yöntemi", BAND_OPTIONS, format_func=BAND_METHOD_LABELS.get,
                      horizontal=True, key="gel4_band_method",
                      help="DigestTwin V16.1 (U-Net++) ve DigestTwin U-Net (v2): ekibin eğittiği bant bölütleme "
                           "modelleri (CPU); şeritler ve bantlar maskeden bulunur. Klasik: sütun izdüşümüyle şerit, "
                           "profil + Savitzky–Golay + tepe bulmayla bant.")
    _remember("gel4_band_method", chosen)
    method, notes_list = resolve_method(unet, chosen)
    for note in notes_list:
        (notes or st).warning(note)
    return method


unet_input = network_input  # kept name: the logic lives in digesttwin.image.unet_bands


def model_stamp(unet: UnetSettings, method: str) -> str:
    """Size and modification time of the weight file (a replaced file gives a new cache entry)."""
    stat = model_path(unet, method).stat()
    return f"{stat.st_size}|{stat.st_mtime_ns}"


@st.cache_data(show_spinner=False, max_entries=8)
def _unet_probability(method: str, weights: str, stamp: str, image: np.ndarray, tta: bool) -> np.ndarray:
    """Cached per model: ``method``, ``weights`` and ``stamp`` are part of the key, so switching models never
    shows the other model's result."""
    field = "v16_model_file" if method == METHOD_V16 else "model_file"
    return model_probability(method, image, replace(UnetSettings(), tta=tta, **{field: weights}))


def unet_mask(gray: np.ndarray, settings: PreprocessSettings, unet: UnetSettings, method: str = METHOD_UNET,
              raw: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, str]:
    """(mask 0/1, probability, input note) for the current image and preprocessing, with the model's own threshold."""
    image, note = unet_input(gray, settings, unet, method, raw)
    prob = _unet_probability(method, model_file(unet, method), model_stamp(unet, method),
                             np.ascontiguousarray(image, dtype=np.float32), bool(unet.tta))
    return model_mask(method, prob).astype(np.uint8), prob, note


def _run_model(img, settings: PreprocessSettings, unet: UnetSettings, method: str):
    """(method used, mask, prob, note); a model that fails at run time falls back V16.1 -> v2 -> classic."""
    while is_model(method):
        label = BAND_METHOD_LABELS[method]
        try:
            with st.spinner(f"Jel analiz ediliyor: {label} (CPU; büyük görüntüde bir dakikadan uzun sürebilir)…"):
                mask, prob, note = unet_mask(img.gray, settings, unet, method, img.raw)
            return method, mask, prob, note
        except Exception as exc:  # noqa: BLE001 - model load or inference failure must not break the screen
            nxt, _ = resolve_method(unet, FALLBACK[method])
            st.error(f"{label} çalıştırılamadı ({type(exc).__name__}: {exc}). {BAND_METHOD_LABELS[nxt]} kullanılıyor.")
            method = nxt
    return METHOD_CLASSIC, None, None, ""


def _bands_section(img: np.ndarray, lanes: list[LaneBox], settings: BandSettings, proc_fp: str,
                   region: tuple[int, int, int, int] | None = None, method: str = METHOD_CLASSIC,
                   mask: np.ndarray | None = None, unet: UnetSettings | None = None, notes=None) -> list[DetectedBand]:
    st.markdown("**Bantlar**")
    st.caption(f"Bant tespit yöntemi: **{BAND_METHOD_LABELS[method]}**")
    if is_model(method) and mask is not None:
        auto = bands_from_mask(mask, img, lanes, settings, unet or UnetSettings(), region) if lanes else []
    else:
        auto = detect_bands(img, lanes, settings, region) if lanes else []
    if lanes and not auto:
        (notes or st).info("Bant bulunamadı. Bant tespit ayarlarını değiştirin veya tabloya elle bant ekleyin.")
    names = [lane.name for lane in lanes]
    auto_rows = [{"Şerit": names[b.lane], "y (px)": round(b.y, 2), "Manuel": False} for b in auto]
    base = payload_fingerprint([proc_fp, [asdict(lane) for lane in lanes], asdict(settings), method,
                                asdict(unet) if is_model(method) and unet else None])
    rows = _rows_state(BAND_ROWS, base, auto_rows)
    if not lanes:
        return []
    st.caption("Bant eklemek için satır ekleyin (şerit ve y); silmek için satırı silin. Eklenen bantlar 'Manuel' sayılır.")
    edited = _editor(BAND_ROWS, rows, ["Şerit", "y (px)", "Manuel"], "gel4_bands", num_rows="dynamic",
                     column_config={"Şerit": st.column_config.SelectboxColumn(options=names, required=True),
                                    "y (px)": st.column_config.NumberColumn(min_value=0.0, max_value=float(img.shape[0] - 1),
                                                                            format="%.2f"),
                                    "Manuel": st.column_config.CheckboxColumn(disabled=True)})
    new_rows = edited.to_dict("records")
    auto_by_key = {(b.lane, round(b.y, 2)): b for b in auto}
    bands: list[DetectedBand] = []
    clean_rows = []
    for row in new_rows:
        y, lane_name = row.get("y (px)"), row.get("Şerit")
        if lane_name not in names or y is None or (isinstance(y, float) and math.isnan(y)):
            clean_rows.append(row)
            continue
        li = names.index(lane_name)
        found = auto_by_key.get((li, round(float(y), 2)))
        band = found if found is not None else measure_band(img, lanes[li], li, float(y), settings)
        bands.append(band)
        clean_rows.append({"Şerit": lane_name, "y (px)": round(float(y), 2), "Manuel": band.manual})
    if clean_rows != rows:
        _store_rows(BAND_ROWS, clean_rows)
    return normalise(bands)


def _ladder_options(is_synthetic: bool) -> tuple[list[str], dict[str, Ladder], list[str]]:
    catalog = load_ladders()
    ladders = {lad.name: lad for lad in catalog.ladders}
    notes = []
    if is_synthetic:
        test = load_test_ladder()
        ladders[test.name] = test
        notes.append("Test merdiveni yalnızca sentetik görüntüde seçilebilir: TEST MERDİVENİ — gerçek değil.")
    if not catalog.ladders:
        notes.append("Merdiven verisi bekleniyor (ekip): config/ladders.yaml'da kaynaklı merdiven yok.")
    return [NO_LADDER, *ladders], ladders, notes


def _ladder_select(is_synthetic: bool, label: GelLabel | None) -> Ladder | None:
    options, ladders, notes = _ladder_options(is_synthetic)
    default = label.ladder if (label and label.ladder in ladders) else NO_LADDER
    _widget("gel4_ladder", default, options)
    name = st.selectbox("Merdiven", options, key="gel4_ladder",
                        format_func=lambda n: f"{n} ⚠" if is_test_ladder(n) else n)
    _remember("gel4_ladder", name)
    for note in notes:
        st.caption(note)
    ladder = ladders.get(name)
    if ladder is not None and is_test_ladder(ladder.name):
        st.warning("TEST MERDİVENİ — gerçek değil. bp değerleri sahtedir; yalnızca sentetik görüntüyle yazılım testi içindir.")
    return ladder


def _calibration_method(default_method: str) -> str:
    _widget("gel4_method", default_method, list(METHODS))
    method = st.radio("Kalibrasyon yöntemi", list(METHODS), key="gel4_method", horizontal=True,
                      format_func=lambda m: METHOD_LABELS[m][:1].upper() + METHOD_LABELS[m][1:],
                      help="Yerel interpolasyon: bandın bp'si, onu çevreleyen iki merdiven bandı arasında log10(bp)–konum "
                           "doğrusal interpolasyonuyla bulunur. Doğrusal / 2. derece: tek genel eğri. Yerel ters ilişki "
                           "(Southern): (L − L0)(m − m0) = c, bandın çevresindeki 4 (kenarda 3) merdiven bandıyla. "
                           "Hiçbir yöntem merdiven aralığı dışında tahmin yapmaz.")
    _remember("gel4_method", method)
    if method == METHOD_SOUTHERN:
        st.caption(SOUTHERN_NOTE)
    return str(method)


# Turkish 3rd-person possessive suffix after a number, by how its last word is pronounced (12 -> "12'si").
_ONES = {1: "i", 2: "si", 3: "ü", 4: "ü", 5: "i", 6: "sı", 7: "si", 8: "i", 9: "u"}
_TENS = {1: "u", 2: "si", 3: "u", 4: "ı", 5: "si", 6: "ı", 7: "i", 8: "i", 9: "ı"}


def region_warning(mask: np.ndarray, region: tuple[int, int, int, int] | None, bands: BandSettings,
                   unet: UnetSettings) -> str | None:
    """Yellow note when model band components were dropped only because of the gel region; None otherwise."""
    n = region_dropped_components(mask, region, bands, unet)
    if not n:
        return None
    return (f"Modelin bulduğu {n} parça jel kenarının dışında kaldığı için sayılmadı. Kenara yakın bant varsa "
            "fotoğrafı daha geniş çekin veya bandı elle ekleyin.")


def possessive(n: int) -> str:
    n = abs(int(n))
    if n % 10:
        return f"{n}'{_ONES[n % 10]}"
    if n % 100:
        return f"{n}'{_TENS[(n // 10) % 10]}"
    if n % 1000:
        return f"{n}'ü"  # yüz
    return f"{n}'i"  # bin, milyon


def accusative(n: int) -> str:
    """Number with the 3rd-person possessive + accusative suffix: 9 -> "9'unu", 12 -> "12'sini"."""
    p = possessive(n)
    return f"{p}n{p[-1]}"


def mapping_done_note(ladder: Ladder, mapping: list[tuple[float, int | None]] | None,
                      analysis: RealGelAnalysis, saved: bool = False) -> str | None:
    """Calm note when the band counts differ but the ladder bands found have been mapped and the calibration
    was made; None (keep the red warning) if the mapping is missing, incomplete or invalid.

    ``saved``: the saved exhibition mapping is in use; its "eşleme yok" rows are deliberate (spots that are not
    ladder bands), so they do not make the mapping incomplete."""
    if not mapping or analysis.calibration is None or (not saved and any(bp is None for _, bp in mapping)):
        return None
    bps = [bp for _, bp in mapping if bp is not None]
    if not bps:
        return None
    how = "kayıtlı eşleme kullanıldı" if saved else "eşleme elle yapıldı"
    note = (f"Model, merdivenin {len(ladder.bands_bp)} bandından {accusative(len(bps))} buldu; {how} "
            f"({max(bps)}–{min(bps)} bp).")
    unmapped = len(mapping) - len(bps)
    if unmapped:
        note += f" {unmapped} leke merdiven bandı sayılmadı (kayıtlı eşlemede 'eşleme yok')."
    return note


def exhibit_done_note(ladder: Ladder, mapping: list[tuple[float, int | None]]) -> str:
    """One box for the saved exhibition mapping and the ladder bands it mapped (instead of two boxes)."""
    bps = [bp for _, bp in mapping if bp is not None]
    note = (f"{EXHIBIT_LEAD}: model, merdivenin {len(ladder.bands_bp)} bandından {accusative(len(bps))} buldu "
            f"({max(bps)}–{min(bps)} bp). Bantlar ve puan şimdi hesaplandı.")
    unmapped = len(mapping) - len(bps)
    if unmapped:
        note += f" {unmapped} leke merdiven bandı sayılmadı (kayıtlı eşlemede 'eşleme yok')."
    return note


def screen_warning(warning: str) -> str:
    """Short screen text for an analysis warning: the saturation warning becomes "1 bant fotoğrafta çok parlak; ..."
    (the count comes from the analysis); every other warning is shown as it is."""
    m = SATURATED_RE.match(warning)
    return f"{m.group(1)} bant fotoğrafta çok parlak; boyu tam güvenilir olmayabilir." if m else warning


def _mapping_editor(ladder: Ladder, ladder_ys: list[float], base: str,
                    initial: list[dict] | None = None) -> list[tuple[float, int | None]]:
    auto_rows = initial if initial is not None else [{"y (px)": round(y, 2), "bp": NO_MAP} for y in sorted(ladder_ys)]
    rows = _rows_state(MAP_ROWS, base, auto_rows)
    options = [NO_MAP, *(str(b) for b in ladder.bands_bp)]
    edited = _editor(MAP_ROWS, rows, ["y (px)", "bp"], "gel4_map",
                     column_config={"y (px)": st.column_config.NumberColumn(disabled=True, format="%.2f"),
                                    "bp": st.column_config.SelectboxColumn(options=options, required=True)})
    new_rows = edited.to_dict("records")
    if new_rows != rows:
        _store_rows(MAP_ROWS, new_rows)
    return [(float(r["y (px)"]), None if r["bp"] in (None, NO_MAP) else int(r["bp"])) for r in new_rows]


def _metrics(analysis: RealGelAnalysis) -> None:
    ev = analysis.evaluation
    if ev is None:
        return
    with st.expander("Etikete göre başarı (etiket dosyasıyla karşılaştırma)"):
        _metric_rows(ev)


def _metric_rows(ev) -> None:
    fmt = lambda v: "—" if v is None else f"{v:.3f}"  # noqa: E731
    m = st.columns(6)
    for col, (name, value) in zip(m, (("Precision", fmt(ev.precision)), ("Recall", fmt(ev.recall)), ("F1", fmt(ev.f1)),
                                      ("TP", ev.tp), ("FP", ev.fp), ("FN", ev.fn))):
        col.metric(name, value)
    if ev.band_free is not None:
        bf = ev.band_free
        st.caption(f"Şeritten bağımsız bant ölçütü (şerit eşleşmesi hesaba girmez): precision {fmt(bf.precision)}, "
                   f"recall {fmt(bf.recall)}, F1 {fmt(bf.f1)} (TP {bf.tp}, FP {bf.fp}, FN {bf.fn}).")
    st.caption(f"Veri: **{ev.data_label}**, tolerans ±{ev.tolerance_px:g} px, Macar algoritmasıyla eşleme. "
               "Sentetik ve gerçek görüntü sonuçları ayrı raporlanır; sentetik başarı gerçek jel başarısı değildir.")


def _caption(analysis: RealGelAnalysis) -> str:
    """caption_for() with the shown data label (an example's "literatür" label; display only)."""
    from ui.examples import image_label  # local import: ui.examples imports this module
    shown = image_label(st.session_state, analysis.data_label)
    return caption_for(analysis).replace(f"Veri: {analysis.data_label}", f"Veri: {shown}", 1)


def _downloads(analysis: RealGelAnalysis, rgb: np.ndarray, settings_payload: dict) -> None:
    caption = _caption(analysis)
    fig = image_figure(rgb, caption)
    overlay_png = figure_png(fig)
    plt.close(fig)
    cal_fig = calibration_figure(analysis)
    cal_png = figure_png(cal_fig)
    plt.close(cal_fig)
    table = analysis.table()
    d = st.columns(5)
    d[0].download_button("İşlenmiş görüntü PNG", encode_png(analysis.processed.image), "islenmis_jel.png", "image/png",
                         key="dl_gel4_proc")
    d[1].download_button("İşaretli görüntü PNG", overlay_png, "isaretli_jel.png", "image/png", key="dl_gel4_overlay")
    d[2].download_button("Bant tablosu CSV", table.to_csv(index=False).encode("utf-8-sig"), "bantlar.csv", "text/csv",
                         key="dl_gel4_csv")
    d[3].download_button("Kalibrasyon PNG", cal_png, "kalibrasyon.png", "image/png", key="dl_gel4_cal",
                         disabled=analysis.calibration is None)
    d[4].download_button("Ayarlar JSON", json.dumps(settings_payload, ensure_ascii=False, indent=2, default=str).encode("utf-8"),
                         "jel_analiz_ayarlar.json", "application/json", key="dl_gel4_json")


# --- page --------------------------------------------------------------------

def _store_mask(state, fp: str, mask: np.ndarray | None) -> None:
    """Keep the model mask of the current analysis for the report's marked gel (drawing only)."""
    if mask is None:
        state.pop(REALGEL_MASK, None)
    else:
        state[REALGEL_MASK] = {"fp": fp, "mask": mask}


def display_width(shape: tuple[int, ...]) -> int | str:
    """st.image width: card-wide for wide gels (at least 2:1); others are scaled down so that they are at most
    MAX_GEL_HEIGHT_PX high (a wider value is limited to the card width; the aspect ratio is kept)."""
    h, w = shape[:2]
    return "stretch" if 2 * h <= w else max(200, int(MAX_GEL_HEIGHT_PX * w / h))


def prepare_default_analysis(state, ladder_name: str | None = None,
                             ladder_bp: list[int] | None = None) -> RealGelAnalysis | None:
    """Analyse the current image with the screen's default settings, as Module 04 does when it is opened without
    changes (same functions, same fingerprint), and store the result. Used by the example experiments.

    ``ladder_name`` chooses the ladder as the user would in the "Merdiven" list. ``ladder_bp`` fills the screen's
    mapping table (Düzeltme ve gelişmiş ayarlar -> Kalibrasyon) when the band counts differ: the i-th ladder band
    from the top gets ladder_bp[i]. Nothing is guessed: the counts must agree, else ValueError."""
    current = state.get(IMAGE_KEY)
    if current is None:
        return None
    cfg = load_image_config()
    img = load_image(current["data"], current["name"], cfg.limits)
    label: GelLabel | None = current["label"]
    base = cfg.preprocess
    settings = replace(base, crop=None, rotate_deg=0.0, invert=base.invert, median_ksize=int(base.median_ksize),
                       clahe=bool(base.clahe))
    processed = preprocess(img.gray, settings)
    method, _ = resolve_method(cfg.unet, cfg.unet.default_method)
    band_method, mask, _, _ = _run_model(img, settings, cfg.unet, method)
    lane_settings = replace(cfg.lanes, expected=(len(label.lanes) if label else 0) or None)
    from_mask = is_model(band_method) and mask is not None
    found = (lanes_from_mask(mask, lane_settings, cfg.unet, processed.gel_region, cfg.bands) if from_mask
             else detect_lanes(processed.image, lane_settings)).lanes
    w = processed.image.shape[1]
    lanes = sorted((LaneBox(max(0, int(lane.x0)), min(w, int(lane.x1)), lane.name, i == 0, False)
                    for i, lane in enumerate(found) if min(w, int(lane.x1)) - max(0, int(lane.x0)) >= 3),
                   key=lambda lane: lane.x0)
    band_settings = cfg.bands
    if is_model(band_method) and mask is not None:
        bands = bands_from_mask(mask, processed.image, lanes, band_settings, cfg.unet, processed.gel_region) if lanes else []
    else:
        bands = detect_bands(processed.image, lanes, band_settings, processed.gel_region) if lanes else []
    bands = normalise(bands)
    options, ladders, _ = _ladder_options(bool(label and label.label == LABEL_SYNTHETIC))
    ladder = ladders.get(label.ladder) if (label and label.ladder in ladders) else None
    if ladder_name is not None:  # as choosing it in the "Merdiven" list (persistent copy read by the screen)
        ladder = ladders[ladder_name]
        state[persist_key("gel4_ladder")] = ladder_name
    method_cal = cfg.default_method
    common = dict(image_name=img.name, image_sha=img.sha256, processed=processed, lanes=lanes, bands=bands,
                  ladder=ladder, method=method_cal, label=label, tolerance_px=cfg.tolerance_px,
                  min_linear=cfg.min_points_linear, min_quadratic=cfg.min_points_quadratic,
                  band_method=BAND_METHOD_LABELS[band_method])
    analysis = analyse(mapping=None, **common)
    mapping = None
    if ladder_bp is not None and ladder is not None and analysis.ladder_lane is not None and analysis.needs_mapping:
        ladder_ys = [b.y for b in analysis.lane_bands(analysis.ladder_lane)]
        if len(ladder_ys) != len(ladder_bp):
            raise ValueError(f"Merdiven şeridinde {len(ladder_ys)} bant var, eşleme {len(ladder_bp)} değer veriyor.")
        rows = [{"y (px)": round(y, 2), "bp": str(bp)} for y, bp in zip(sorted(ladder_ys), ladder_bp)]
        state[MAP_ROWS] = {"base": payload_fingerprint([ladder.name, [round(y, 2) for y in ladder_ys]]), "rows": rows}
        mapping = [(float(r["y (px)"]), int(r["bp"])) for r in rows]  # what the screen's mapping table returns
        analysis = analyse(mapping=mapping, **common)
    fp = payload_fingerprint([img.sha256, asdict(settings), [asdict(lane) for lane in lanes],
                              [(b.lane, round(b.y, 2), b.manual) for b in bands], ladder.name if ladder else None,
                              mapping, method_cal, dump_label(label) if label else None, band_method])
    invalidate_result(state, REALGEL, fp)
    store_result(state, REALGEL, analysis, fp)
    _store_mask(state, fp, mask)
    return analysis

def faint_auto_mapping(analysis: RealGelAnalysis, mapping, frac: float) -> bool:
    """True when the ladder was mapped automatically (top-down, counts equal) and a mapped ladder band is much
    fainter than the brightest ladder band. Warning only: the mapping is not changed."""
    if mapping is not None or analysis.calibration is None or analysis.ladder_lane is None:
        return False
    return bool(faint_ladder_bands(analysis.lane_bands(analysis.ladder_lane), frac))


def _calibration_card(analysis: RealGelAnalysis, ladder: Ladder | None, done: str | None,
                      faint: bool = False) -> None:
    """Calibration part of the result card: done (range) or clearly not done, and why."""
    if analysis.calibration is not None:
        lo, hi = analysis.calibration.bp_range
        if faint:
            st.warning(f"{FAINT_NOTE} Kalibrasyon {lo}–{hi} bp; eşlemeyi {SETTINGS_HINT} ile kontrol edin.")
        if done:
            st.info(done, icon=":material/bookmark:" if done.startswith(EXHIBIT_LEAD) else None)
        if analysis.calibration.loo_failed:
            st.warning(f"LOO: {analysis.calibration.loo_failed} iç merdiven bandında Southern uyumu kararsız; "
                       "ortalamaya katılmadı.")
    elif ladder is None:
        st.info("Kalibrasyon yapılmadı: merdiven seçilmedi. bp tahmini için görüntüdeki merdiveni seçin.")
    elif analysis.needs_mapping:
        st.warning(f"Kalibrasyon yapılmadı: merdiven bantları eşlenmedi. Eşlemeyi {SETTINGS_HINT} ile yapın.")
    else:
        st.warning(f"Kalibrasyon yapılmadı: {analysis.calibration_note}")


def band_rows(analysis: RealGelAnalysis) -> list[list[str]]:
    """Screen rows of the band table, one per sample lane: lane, number of bands, sizes top to bottom
    ("3499 · 1194 bp"; bands without a calibrated size are counted as "ölçülemedi"). The ladder lane is not listed
    (its sizes are written on the gel); the full table stays in the report."""
    table = analysis.table()
    rows = []
    for i, lane in enumerate(analysis.lanes):
        if i == analysis.ladder_lane:
            continue
        own = table[table["Şerit"] == lane.name] if not table.empty else table
        sizes = [int(bp) for bp in own["Tahmini bp"] if bp is not None and bp == bp] if len(own) else []
        unmeasured = len(own) - len(sizes)
        parts = [" · ".join(str(v) for v in sizes) + " bp"] if sizes else []
        if unmeasured:
            parts.append(f"{unmeasured} ölçülemedi")
        rows.append([lane.name, str(len(own)), " · ".join(parts) if parts else "—"])
    return rows


def header_line(n_lanes: int, n_bands: int, analysis: RealGelAnalysis) -> str:
    """"6 şerit · 22 bant · Kalibrasyon 750–10000 bp" (or "kalibrasyon yok")."""
    cal = analysis.calibration
    return (f"{n_lanes} şerit · {n_bands} bant · "
            + (f"Kalibrasyon {cal.bp_range[0]}–{cal.bp_range[1]} bp" if cal is not None else "kalibrasyon yok"))


def saved_in_use(saved_rows: list[dict], mapping: list[tuple[float, int | None]]) -> bool:
    """True while the mapping table still holds the saved exhibition mapping unchanged."""
    return [(float(r["y (px)"]), None if r["bp"] == NO_MAP else int(r["bp"])) for r in saved_rows] == mapping


def _exhibit_note(notes, in_use: bool, skipped: list[tuple[float, int | None]], changed: bool = False) -> None:
    """Say that the saved mapping is in use (or was changed by hand) and list the saved values that were skipped.
    ``in_use`` False and ``changed`` False: the combined box (exhibit_done_note) already says it."""
    if in_use:
        notes.info(EXHIBIT_NOTE, icon=":material/bookmark:")
    elif changed:
        notes.caption("Kayıtlı merdiven eşlemesi bu jel için elle değiştirildi.")
    if skipped:
        text = ", ".join(f"y {y:.2f} px → {'yok' if bp is None else f'{bp} bp'}" for y, bp in skipped)
        notes.warning(f"Kayıtlı eşlemede bulunan banda karşılık gelmeyen değerler atlandı (yeni bant eklenmedi): {text}.")


def _method_box() -> None:
    with st.expander("Yöntem notu ve sınırlılıklar"):
        st.markdown(ABOUT)
        st.info(MODULE_NOTE)


def render() -> None:
    step_header(MODULE_REALGEL)
    try:
        cfg = load_image_config()
    except DigestTwinError as exc:
        st.error(str(exc))
        return
    if st.session_state.get(IMAGE_KEY) is None:  # empty screen: the upload card is the main element
        _image_section(cfg)
        st.markdown("_Henüz görüntü yok: bir jel fotoğrafı yükleyin._")
        return

    # Layout first (top to bottom), filled in computation order below: the result sits on top, while the settings
    # that produce it are drawn further down. Streamlit reads the widgets before the result is drawn, so every
    # change in the settings section shows in the result of the same run.
    gel_card = st.container(key="dt_hl_gel4")
    gel_head, gel_slot, gel_tint = gel_card.container(), gel_card.container(), gel_card.container()
    buttons = st.container(key="dt_opt_gel4", horizontal=True, vertical_alignment="bottom", gap="medium")
    change_box = buttons.container(width="content")
    # "Düzeltme ve gelişmiş ayarlar": behind a small "Ayarlar" button (a popover always runs its content, so
    # every setting works as before). The original/processed images, calibration chart, downloads and method
    # note are in the report (Module 05), not on this screen.
    advanced = buttons.container(width="content").popover(SETTINGS_LABEL, icon=":material/tune:")
    card_ladder = buttons.container(width=470)  # wide enough for the longest ladder name
    card_status = buttons.container(width="stretch")
    notes = st.container()                      # model progress, fallbacks and detection warnings (always visible)
    card_cal, card_info = st.container(), st.container()
    details = st.container(key="dt_card_gel4_bands")  # band table
    mask_box = st.container()                          # what the model saw (model methods only)
    _image_section(cfg, change_box)  # a new image here replaces the current one before it is read below

    current = st.session_state.get(IMAGE_KEY)
    try:
        img = load_image(current["data"], current["name"], cfg.limits)
    except DigestTwinError as exc:
        st.error(str(exc))
        return
    label: GelLabel | None = current["label"]
    is_synthetic = bool(label and label.label == LABEL_SYNTHETIC)
    from ui.examples import example_info, image_label, info_text  # local import: ui.examples imports this module
    tag = image_label(st.session_state, label.label if label else "etiketsiz (kullanıcı görüntüsü)")
    info = example_info(st.session_state)
    if is_synthetic:
        notes.warning(SYNTHETIC_NOTE)
    with card_info:
        if info and info.get("short_source"):
            st.caption(info["short_source"])
        shown_tag = "" if tag.startswith("etiketsiz") else f" · {tag}"
        st.caption(f"{img.name}{shown_tag}")  # pixel size and loader notes (e.g. grey conversion): in the report
        if info:
            st.caption(info_text(info))

    # A ready example (start page) keeps its own ladder settings: the pBAD24 example image is also a saved
    # exhibition file (pbad24_kirpilmis.png); the saved entry is used when the user uploads that file.
    entry, max_shift = (None, 0.0) if info else exhibit_entry(img.sha256)
    if entry is not None:  # saved exhibition gel: fill in its ladder settings once (before the widgets are drawn)
        apply_exhibit(st.session_state, entry, img.sha256)
    with gel_tint:
        _dark_bands_checkbox(cfg)  # read before the settings below, so both show the same value in this run
    with advanced:
        chosen = _band_method(cfg.unet, notes)
        settings = _preprocess_settings(cfg, img.shape)
    processed = preprocess(img.gray, settings)
    proc_fp = payload_fingerprint([img.sha256, asdict(settings)])

    with notes:
        band_method, mask, prob, unet_note = _run_model(img, settings, cfg.unet, chosen)
    image_info = {"sha": img.sha256, "size": f"{img.shape[1]}×{img.shape[0]} px", "notes": list(img.notes)}
    if mask is not None:
        model_label = BAND_METHOD_LABELS[band_method]
        rule = "≥" if band_method == METHOD_V16 else ">"
        # the probability threshold and the band-pixel share go to the report only
        image_info["mask"] = (f"{model_label}: olasılık {rule} " + f"{model_threshold(band_method):g}".replace(".", ",")
                              + f", bant pikseli %{100 * mask.mean():.1f}".replace(".", ","))
        with mask_box.container(key="dt_card_gel4_mask"):
            st.subheader(MASK_TITLE, anchor=False)
            st.image(mask.astype(np.float32), width="stretch", clamp=True)
            st.caption(f"{model_label}: beyaz yerler bant.")
    st.session_state[IMAGE_INFO_KEY] = image_info
    with advanced:
        st.caption(f"Kullanılan şerit ve bant tespit yöntemi: **{BAND_METHOD_LABELS[band_method]}**")
        st.markdown("**Şeritler**")
        lanes = _lanes_section(cfg, processed.image, label, proc_fp, band_method, mask, processed.gel_region, notes,
                               entry.ladder_lane if entry else None)
        band_settings = _band_settings(cfg)
        bands = _bands_section(processed.image, lanes, band_settings, proc_fp, processed.gel_region,
                               band_method, mask, cfg.unet, notes)
        st.markdown("**Kalibrasyon**")
        method = _calibration_method(cfg.default_method)
    if is_model(band_method) and mask is not None:  # information only: counting is not changed
        warning = region_warning(mask, processed.gel_region, band_settings, cfg.unet)
        if warning:
            notes.warning(warning)

    with card_ladder:
        ladder = _ladder_select(is_synthetic, label)

    common = dict(image_name=img.name, image_sha=img.sha256, processed=processed, lanes=lanes, bands=bands,
                  ladder=ladder, method=method, label=label, tolerance_px=cfg.tolerance_px,
                  min_linear=cfg.min_points_linear, min_quadratic=cfg.min_points_quadratic,
                  band_method=BAND_METHOD_LABELS[band_method])
    analysis = analyse(mapping=None, **common)
    mapping = None
    done = None
    if ladder is not None and analysis.ladder_lane is not None:
        ladder_ys = [b.y for b in analysis.lane_bands(analysis.ladder_lane)]
        with advanced:
            _widget("gel4_manual_map", False)
            manual = st.checkbox("Elle eşle", key="gel4_manual_map", disabled=analysis.needs_mapping,
                                 help="Merdiven bantlarını bilinen bp değerleriyle tek tek eşleyin.")
            _remember("gel4_manual_map", manual)
            if analysis.needs_mapping or manual:
                needs, count_note = analysis.needs_mapping, analysis.calibration_note
                saved_rows, skipped = (saved_mapping_rows(entry, ladder, ladder_ys, max_shift)
                                       if entry is not None and entry.ladder == ladder.name else (None, []))
                mapping = _mapping_editor(ladder, ladder_ys,
                                          payload_fingerprint([ladder.name, [round(y, 2) for y in ladder_ys]]),
                                          saved_rows)
                analysis = analyse(mapping=mapping, **common)
                saved = saved_rows is not None and saved_in_use(saved_rows, mapping)
                if needs:  # counts differ: red until the mapping is complete and the calibration is made
                    done = mapping_done_note(ladder, mapping, analysis, saved)
                    if not done:
                        notes.error(count_note + f" Eşlemeyi {SETTINGS_HINT} ile yapın.")
                    elif saved:  # saved mapping + ladder bands found: one box instead of two
                        done = exhibit_done_note(ladder, mapping)
                if saved_rows is not None:
                    _exhibit_note(notes, saved and not done, skipped, changed=not saved)
    for warning in analysis.warnings:
        notes.warning(screen_warning(warning))

    fp = payload_fingerprint([img.sha256, asdict(settings), [asdict(lane) for lane in lanes],
                              [(b.lane, round(b.y, 2), b.manual) for b in bands], ladder.name if ladder else None,
                              mapping, method, dump_label(label) if label else None, band_method])
    invalidate_result(st.session_state, REALGEL, fp)
    if current_result(st.session_state, REALGEL, fp) is None:
        store_result(st.session_state, REALGEL, analysis, fp)
    _store_mask(st.session_state, fp, mask)

    # Drawing only: without a chosen ladder no lane is shown as the (yellow) ladder lane; the analysis is unchanged.
    rgb = overlay(processed.image, lanes, bands, analysis.ladder_lane if ladder is not None else None)
    if ladder is not None and analysis.ladder_lane is not None:  # mapped bp beside each ladder band ("–": none)
        pairs = analysis.calibration.points if analysis.calibration is not None else ()
        rgb = label_ladder(rgb, lanes[analysis.ladder_lane], analysis.lane_bands(analysis.ladder_lane), pairs)
    shown = rgb
    if mask is not None:  # classic method: no mask, no option
        with gel_tint:
            _widget("gel4_tint_mask", True)
            tint = st.checkbox("Modelin bulduğu bantları renklendir", key="gel4_tint_mask",
                               help="Modelin bant maskesini yarı saydam kırmızıyla gösterir (yalnızca görüntü; "
                                    "ölçümleri değiştirmez, model yeniden çalışmaz).")
            _remember("gel4_tint_mask", tint)
        if tint:
            shown = tint_mask(rgb, processed.image, mask)
    with gel_head:
        st.html(f'<div class="dt-head"><b>İşaretli jel</b><span class="dt-mu">'
                f'{html.escape(header_line(len(lanes), len(bands), analysis))}</span></div>')
    with gel_slot:
        if dark_bands_hint(settings, processed.inverted):
            st.info(DARK_BANDS_HINT, icon=":material/info:")
        st.image(shown, width="stretch", caption=GEL_CAPTION if shown is not rgb else GEL_CAPTION_PLAIN)

    with card_status:
        if analysis.calibration is not None and not faint_auto_mapping(analysis, mapping, cfg.faint_ladder_band_frac):
            lo, hi = analysis.calibration.bp_range
            st.html(f'<span class="dt-ok">✓ Kalibrasyon {lo}–{hi} bp</span>', width="content")
    with card_cal:
        _calibration_card(analysis, ladder, done, faint_auto_mapping(analysis, mapping, cfg.faint_ladder_band_frac))
    set_forward(lambda: st.button(  # drawn in the step row at the bottom of the page
        "Karşılaştırmaya gönder →", key="send_compare", type="primary", on_click=go_to_compare,
        args=(st.session_state,),
        help="Modül 05'e geçer; bu analiz (kalibrasyon dahil) beklenen bantlarla karşılaştırılır."))

    with details:
        from ui.tab1 import table_html  # local import: tab1 is a sibling screen module

        st.subheader("Bulunan bantlar", anchor=False)
        rows = band_rows(analysis)
        if not rows:
            st.markdown("_Merdiven dışında şerit yok._" if analysis.lanes else "_Bant yok._")
        else:
            st.html(table_html("bands", ["Şerit", "Bant sayısı", "Boylar"], rows, right=(1,)))
            st.caption("Ölçülemedi: merdiven seçilmedi ya da bant kalibrasyon aralığının dışında. Merdiven bantlarının "
                       "boyları jelin üstünde; tam tablo (konum, yoğunluk, durum) raporda.")
        _metrics(analysis)
    # Calibration chart and downloads: in the report (Module 05). A calibration that could not be made is said here.
    if analysis.calibration is None and not analysis.needs_mapping and ladder is not None:
        with card_cal:
            st.caption(analysis.calibration_note)

