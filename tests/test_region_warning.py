"""Module 04 note (2026-12-26): model band components dropped only because of the gel region are counted and named
in a yellow warning; counting and results are not changed."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

from digesttwin.image.labels import parse_label
from digesttwin.image.settings import load_image_config
from digesttwin.image.unet_bands import region_dropped_components
from ui import examples, tab4
from tests.nav import gel4_counts

CFG = load_image_config()
PPSU = Path(os.environ.get("DIGESTTWIN_PPSU", Path.home() / "Downloads" / "ppsu_kirpilmis.png"))
PICTURE5 = Path(os.environ.get("GELGENIE_FULL", "C:/GelVeri/gelgenie")) / "external_gels" / "images" / "Picture5.jpg"


def _picture5_like() -> tuple[np.ndarray, tuple[int, int, int, int]]:
    """A ladder lane at the left edge (x 20–60) lies left of the gel region (x0 = 68); one sample lane inside."""
    mask = np.zeros((1000, 1000), np.uint8)
    for y in (250, 300, 350, 430, 600, 650, 720):  # 7 ladder bands, 40 x 8 px = 320 px each
        mask[y - 4:y + 4, 20:60] = 1
    mask[300:304, 30:36] = 0  # (a hole does not split a component)
    mask[800:803, 30:34] = 1  # 12 px: below lane_min_area_px (30), not counted
    for y in (300, 450):
        mask[y - 4:y + 4, 200:260] = 1  # inside the region: kept
    mask[990:998, 300:360] = 1  # within the image-edge margin: dropped with or without a region, not counted
    return mask, (68, 0, 1000, 1000)


def test_dropped_components_are_counted_only_when_the_region_drops_them() -> None:
    mask, region = _picture5_like()
    bands, unet = CFG.bands, CFG.unet  # app config: lane_min_area_px 30, edge_margin_px 30
    assert unet.lane_min_area_px == 30 and bands.edge_margin_px == 30
    assert region_dropped_components(mask, region, bands, unet) == 7
    assert region_dropped_components(mask, None, bands, unet) == 0
    assert region_dropped_components(mask, (0, 0, 1000, 1000), bands, unet) == 0
    bottom = (0, 0, 1000, 640)  # bottom edge 640: band limit 640 - 1 - 30 = 609; bands at 650 and 720 are dropped
    assert region_dropped_components(mask, bottom, bands, unet) == 2


def test_region_warning_text_and_none_without_drops() -> None:
    mask, region = _picture5_like()
    text = tab4.region_warning(mask, region, CFG.bands, CFG.unet)
    assert text == ("Modelin bulduğu 7 parça jel kenarının dışında kaldığı için sayılmadı. Kenara yakın bant varsa "
                    "fotoğrafı daha geniş çekin veya bandı elle ekleyin.")
    assert tab4.region_warning(mask, None, CFG.bands, CFG.unet) is None


def _analyse(path: Path, label_path: Path | None = None):
    state: dict = {}
    label = parse_label(label_path.read_text(encoding="utf-8")) if label_path else None
    tab4.set_image(state, path.read_bytes(), path.name, label, "test")
    res = tab4.prepare_default_analysis(state)
    warning = tab4.region_warning(state[tab4.REALGEL_MASK]["mask"], res.processed.gel_region, CFG.bands, CFG.unet)
    return res, warning


def test_no_warning_on_pbad24() -> None:
    if not examples.pbad_available():
        pytest.skip("pBAD24 görüntüsü yok")
    res, warning = _analyse(examples.PBAD_GEL)
    assert warning is None and (len(res.lanes), len(res.bands)) == (6, 21)


@pytest.mark.skipif(not examples.real_gel_available(), reason="1_Thermo.tif bu bilgisayarda yok (GelGenie verisi, depoda değil)")
def test_no_warning_on_1_thermo() -> None:
    res, warning = _analyse(examples.REAL_GEL, examples.REAL_LABEL)
    assert warning is None and (len(res.lanes), len(res.bands)) == (12, 218)


@pytest.mark.skipif(not PPSU.is_file(), reason="ppsu_kirpilmis.png bu bilgisayarda yok (depoda değil)")
def test_no_warning_on_ppsu_and_its_counts_with_the_plateau_rule() -> None:
    res, warning = _analyse(PPSU)
    assert warning is None and res.processed.gel_region is None
    assert (len(res.lanes), len(res.bands)) == (7, 63)
    assert [sum(b.lane == i for b in res.bands) for i in range(7)] == [11, 5, 3, 8, 11, 8, 17]


@pytest.mark.skipif(not PICTURE5.is_file(), reason="GelGenie external_gels/Picture5.jpg bu bilgisayarda yok")
def test_warning_on_picture5_left_ladder() -> None:
    res, warning = _analyse(PICTURE5)
    assert res.processed.gel_region is not None and (len(res.lanes), len(res.bands)) == (16, 100)  # unchanged counts
    assert warning is not None and warning.startswith("Modelin bulduğu 7 parça jel kenarının dışında kaldığı")


def _module_04_with(image: Path):
    from streamlit.testing.v1 import AppTest

    from tests.nav import goto
    from ui.sidebar import MODULE_REALGEL

    at = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py")).run(timeout=180)
    at.session_state[tab4.IMAGE_KEY] = {"data": image.read_bytes(), "name": image.name, "label": None, "origin": "test"}
    goto(at, MODULE_REALGEL, timeout=180)
    assert not at.exception, [e.value for e in at.exception]
    return at


def test_module_04_screen_shows_no_region_warning_on_pbad24() -> None:
    if not examples.pbad_available():
        pytest.skip("pBAD24 görüntüsü yok")
    at = _module_04_with(examples.PBAD_GEL)
    assert not any("jel kenarının dışında" in w.value for w in at.warning)
    assert gel4_counts(at)[1] == 21  # arayuz-siyah: band count in the panel header


@pytest.mark.skipif(not PICTURE5.is_file(), reason="GelGenie external_gels/Picture5.jpg bu bilgisayarda yok")
def test_module_04_screen_shows_the_region_warning_on_picture5() -> None:
    at = _module_04_with(PICTURE5)
    assert any(w.value.startswith("Modelin bulduğu 7 parça jel kenarının dışında kaldığı") for w in at.warning)
    assert gel4_counts(at)[1] == 100  # counting unchanged (arayuz-siyah: panel header)
