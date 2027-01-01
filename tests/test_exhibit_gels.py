"""Exhibition gels: saved ladder mappings (config/sergi_jelleri.yaml), the faint-ladder warning and ladder labels.

The saved file holds ONLY ladder information. A saved mapping goes to the bands the model FOUND (nearest y,
at most en_fazla_kayma_px); a value without such a band is skipped, and no band is ever added. The images are not
in the repository: the tests that need them look in Downloads / Desktop and are skipped when the file is missing.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

import numpy as np
import pytest
import yaml
from streamlit.testing.v1 import AppTest

from digesttwin.gel.ladders import load_ladders
from digesttwin.image.analysis import label_ladder, spread_labels
from digesttwin.image.bands import DetectedBand
from digesttwin.image.exhibit import DEFAULT_EXHIBIT_GELS, apply_saved_mapping, faint_ladder_bands, load_exhibit_gels
from digesttwin.image.lanes import LaneBox
from digesttwin.image.settings import load_image_config
from tests.nav import goto_index
from ui.session import REALGEL
from ui.tab4 import EXHIBIT_LEAD, FAINT_NOTE, IMAGE_KEY, INVERT_KEY

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 300  # the model run in AppTest can be slow


def _exhibit_box(at) -> bool:
    """2027-01-02: the saved-mapping note and the "ladder bands found" note are one box on screen (it starts
    with EXHIBIT_LEAD); exactly one such box."""
    return sum(i.value.startswith(EXHIBIT_LEAD) for i in at.info) == 1


def _band(y: float, area: float, lane: int = 0) -> DetectedBand:
    return DetectedBand(lane=lane, y=y, intensity=0.0, manual=False, area=area)


# --- the saved file -------------------------------------------------------------

def test_saved_file_holds_only_ladder_information() -> None:
    data = yaml.safe_load(DEFAULT_EXHIBIT_GELS.read_text(encoding="utf-8"))
    assert set(data) == {"source", "en_fazla_kayma_px", "jeller"}
    for entry in data["jeller"]:  # no score, expected band, DNA or enzyme
        assert set(entry) == {"ad", "sha256", "merdiven", "merdiven_seridi", "bantlar_koyu", "esleme"}
        assert all(set(m) == {"y", "bp"} for m in entry["esleme"])


def test_saved_entries_use_known_ladders_and_their_bands() -> None:
    catalog, ladders = load_exhibit_gels(), load_ladders()
    assert len(catalog.gels) == 8 and catalog.max_shift_px == 5
    for gel in catalog.gels:
        ladder = ladders.get(gel.ladder)
        assert ladder is not None, gel.ladder
        assert all(len(s) == 64 and int(s, 16) >= 0 for s in gel.sha256)
        bps = [bp for _, bp in gel.mapping if bp is not None]
        assert set(bps) <= set(ladder.bands_bp) and bps == sorted(bps, reverse=True)  # top to bottom: big to small


def test_missing_file_gives_an_empty_catalog(tmp_path: Path) -> None:
    assert load_exhibit_gels(tmp_path / "yok.yaml").gels == ()


def test_faint_threshold_is_in_config() -> None:
    assert load_image_config().faint_ladder_band_frac == pytest.approx(0.10)


# --- applying a saved mapping ---------------------------------------------------------

def test_saved_mapping_goes_to_nearest_found_band_within_limit() -> None:
    saved = [(100.0, 1000), (150.0, None), (200.0, 500), (300.0, 100)]
    found = [101.5, 149.0, 204.9, 250.0]  # 300 has no band; 250 has no saved value
    applied = apply_saved_mapping(saved, found, 5.0)
    assert applied.rows == ((101.5, 1000), (149.0, None), (204.9, 500), (250.0, None))
    assert applied.skipped == ((300.0, 100),)


def test_saved_mapping_never_adds_bands_and_is_one_to_one() -> None:
    applied = apply_saved_mapping([(100.0, 1000), (102.0, 900)], [101.0], 5.0)
    assert len(applied.rows) == 1 and applied.rows[0] == (101.0, 1000)  # the closer saved value; one row per band
    assert applied.skipped == ((102.0, 900),)
    assert apply_saved_mapping([(100.0, 1000)], [], 5.0).rows == ()
    assert apply_saved_mapping([(100.0, 1000)], [105.01], 5.0).skipped == ((100.0, 1000),)  # more than 5 px


# --- faint-ladder warning ----------------------------------------------------------

def test_faint_ladder_bands_relative_to_brightest_ladder_band() -> None:
    bands = [_band(10, 1.0), _band(20, 0.5), _band(30, 0.09), _band(40, 0.1)]
    assert [b.y for b in faint_ladder_bands(bands, 0.10)] == [30]
    assert faint_ladder_bands([], 0.10) == []


# --- ladder labels (drawing only) -------------------------------------------------------

def test_ladder_labels_are_drawn_beside_the_ladder_lane_only() -> None:
    rgb = np.zeros((200, 300, 3), np.uint8)
    lane = LaneBox(20, 40, "Şerit 1", True, False)
    bands = [_band(50, 1.0), _band(120, 1.0)]
    out = label_ladder(rgb, lane, bands, [(50.0, 1000)])  # second band unmapped: a dash
    assert not rgb.any()  # input untouched
    changed = np.argwhere(out.any(axis=2))
    assert changed.size and changed[:, 1].min() >= lane.x1  # right of the lane, not over it
    rows = set(changed[:, 0])
    assert any(abs(r - 50) <= 12 for r in rows) and any(abs(r - 120) <= 3 for r in rows)
    assert not any(70 < r < 110 for r in rows)


def test_close_ladder_labels_are_spread_without_overlap() -> None:
    ys = [248.46, 258.58, 269.59, 282.55, 297.85]  # akr1c3_ham.png: bands closer than one text row
    centres = spread_labels(ys, 14.0, 680.0)
    assert all(b - a >= 14.0 - 1e-9 for a, b in zip(centres, centres[1:]))
    assert centres[0] == ys[0]  # the first label stays at its band
    assert spread_labels([100.0, 200.0], 14.0, 680.0) == [100.0, 200.0]  # far apart: not moved
    near_bottom = spread_labels([670.0, 675.0], 14.0, 676.0)
    assert near_bottom[-1] <= 676.0 and near_bottom[1] - near_bottom[0] >= 14.0


def test_moved_labels_get_a_leader_line_and_stay_beside_the_lane() -> None:
    rgb = np.zeros((300, 300, 3), np.uint8)
    lane = LaneBox(20, 40, "Şerit 1", True, False)
    bands = [_band(100 + 3 * i, 1.0) for i in range(4)]  # 3 px apart: labels must move
    out = label_ladder(rgb, lane, bands, [(b.y, 100 * (i + 1)) for i, b in enumerate(bands)])
    changed = np.argwhere(out.any(axis=2))
    assert changed[:, 1].min() >= lane.x1 - 1  # nothing drawn inside the lane (x1 - 1 = its box edge; anti-aliasing)
    assert out[103, lane.x1 + 1].any()  # the 2nd label was moved: its leader line starts at its band


# --- exhibition images (skipped when the file is not on this computer) -----------------------

def _find_image(name: str) -> bytes | None:
    home = Path.home()
    dirs = [os.environ.get("DIGESTTWIN_SERGI_DIR", ""), home / "Downloads", home / "Desktop",
            home / "OneDrive" / "Desktop", home / "OneDrive" / "Masaüstü", home / "Masaüstü"]
    gel = next(g for g in load_exhibit_gels().gels if g.name == name)
    for d in dirs:
        path = Path(d) / name
        if d and path.is_file():
            data = path.read_bytes()
            if hashlib.sha256(data).hexdigest() in gel.sha256:
                return data
    return None


def _open(name: str) -> AppTest:
    data = _find_image(name)
    if data is None:
        pytest.skip(f"{name} bu bilgisayarda yok (görüntü depoda tutulmaz)")
    at = AppTest.from_file(APP)
    at.session_state[IMAGE_KEY] = {"data": data, "name": name, "label": None, "origin": "yüklenen dosya"}
    at.run(timeout=T)
    at = goto_index(at, 3, timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    return at


def test_bco2_saved_mapping_applied_and_auto_mapping_warns() -> None:
    at = _open("bco2_tam.png")
    analysis = at.session_state[f"{REALGEL}_result"]
    assert at.selectbox(key="gel4_ladder").value == "Takara DL2000 (2000-100 arası)"
    assert analysis.lanes[analysis.ladder_lane].name == "Şerit 1"
    assert _exhibit_box(at)
    assert [bp for _, bp in analysis.calibration.points] == [2000, 1000, 750, 500, 250]  # the faint spot is unmapped
    assert not any(FAINT_NOTE in w.value for w in at.warning)
    at.checkbox(key="gel4_manual_map").uncheck().run(timeout=T)  # the user goes back to the automatic mapping
    assert not at.exception, [e.value for e in at.exception]
    assert at.session_state[f"{REALGEL}_result"].calibration.bp_range == (100, 2000)  # unchanged: counts 6 = 6
    assert any(FAINT_NOTE in w.value for w in at.warning)  # ... but the orange warning replaces the green box
    assert not any("Kalibrasyon yapıldı" in s.value for s in at.success)


def test_phape_hindiii_saved_mapping_ticks_dark_bands() -> None:
    at = _open("phape_hindiii_kirpilmis.png")
    analysis = at.session_state[f"{REALGEL}_result"]
    assert at.session_state[INVERT_KEY] == "on"
    assert [bp for _, bp in analysis.calibration.points] == [1500, 1000, 900, 800, 700, 600, 500, 400, 300, 200]
    assert _exhibit_box(at)


def test_akr1c3_saved_mapping_applied_without_the_1000_bp_band() -> None:
    at = _open("akr1c3_ham.png")
    analysis = at.session_state[f"{REALGEL}_result"]
    assert at.selectbox(key="gel4_ladder").value == "100 bp merdiven, markası yazılmamış (1000-100 arası)"
    assert analysis.lanes[analysis.ladder_lane].name == "Şerit 1"
    assert _exhibit_box(at)
    assert [bp for _, bp in analysis.calibration.points] == [900, 800, 700, 600, 500, 400, 300, 200, 100]
    assert len(analysis.lane_bands(analysis.ladder_lane)) == 9  # no band added


LAMBDA_BPS = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1200, 1000, 900, 800, 700, 600, 500, 400]


def test_lambda_saved_entry_is_ladder_only() -> None:
    gel = next(g for g in load_exhibit_gels().gels if g.name == "lambda_tam.png")
    assert gel.ladder == "NEB Quick-Load Purple 1 kb Plus DNA Ladder (N0550)" and gel.ladder_lane == "Şerit 10"
    assert gel.dark_bands and [bp for _, bp in gel.mapping] == LAMBDA_BPS


def test_lambda_saved_mapping_applied_without_added_bands() -> None:
    at = _open("lambda_tam.png")
    analysis = at.session_state[f"{REALGEL}_result"]
    assert at.session_state[INVERT_KEY] == "on"  # "Bantlar koyu renkli" ticked by the saved entry
    assert analysis.lanes[analysis.ladder_lane].name == "Şerit 10"
    assert [bp for _, bp in analysis.calibration.points] == LAMBDA_BPS
    assert len(analysis.lane_bands(analysis.ladder_lane)) == 16  # no band added
    assert _exhibit_box(at) and not at.error


PBAD_RIGHT_BPS = [10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750]


def test_pbad24_right_half_entry_matches_the_example_image() -> None:
    """pbad24_kirpilmis.png is the pBAD24 example's image; its saved mapping equals the example's mapping. (The
    example itself keeps its own settings: test_examples.py::test_pbad24_module_04_calm_note_and_red_warning_...)"""
    import hashlib

    from ui import examples

    gel = next(g for g in load_exhibit_gels().gels if g.name == "pbad24_kirpilmis.png")
    assert hashlib.sha256(examples.PBAD_GEL.read_bytes()).hexdigest() in gel.sha256
    assert gel.ladder == examples.PBAD_LADDER and gel.ladder_lane == "Şerit 1" and not gel.dark_bands
    assert [bp for _, bp in gel.mapping] == PBAD_RIGHT_BPS == examples.pbad_ladder_bp()


def test_pbad24_right_half_uploaded_gets_the_saved_mapping() -> None:
    at = _open("pbad24_kirpilmis.png")
    analysis = at.session_state[f"{REALGEL}_result"]
    assert at.selectbox(key="gel4_ladder").value == "Thermo Scientific GeneRuler 1 kb DNA Ladder (SM0311)"
    assert analysis.lanes[analysis.ladder_lane].name == "Şerit 1"
    assert [bp for _, bp in analysis.calibration.points] == PBAD_RIGHT_BPS
    assert _exhibit_box(at) and not at.error
