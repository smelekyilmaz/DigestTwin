"""Dark bands on a light background: the "Bantlar koyu renkli" box in Module 04 and the V16.1 input.

The model gets a flipped image ONLY when the user chooses "Ters çevir" (the box or the advanced setting);
"Otomatik" and "Çevirme" give the model the file values, as before.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
from streamlit.testing.v1 import AppTest

from digesttwin.image.settings import PreprocessSettings, load_image_config
from digesttwin.image.synthetic import SyntheticSettings, generate
from digesttwin.image.unet_bands import METHOD_V16, model_gray, network_input
from tests.nav import goto_index
from ui.tab4 import DARK_BANDS_HINT, DARK_BANDS_KEY, IMAGE_KEY, INVERT_KEY, dark_bands_hint

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 180  # slow machines: the model run in AppTest can take close to a minute
UNET = load_image_config().unet


def _bands16(dark: bool) -> np.ndarray:
    img = np.full((120, 160), 8000, np.uint16)
    for y in (30, 60, 90):
        img[y:y + 4, 20:140] = 50000
    return (65535 - img).astype(np.uint16) if dark else img


def _v16(raw: np.ndarray, invert: str) -> tuple[np.ndarray, str]:
    return network_input(raw.astype(np.float32) / 65535.0, replace(PreprocessSettings(), invert=invert), UNET,
                         METHOD_V16, raw)


def test_v16_input_flipped_only_for_manual_invert() -> None:
    dark = _bands16(True)
    raw = model_gray(dark)
    for mode in ("auto", "off"):  # unchanged: the file values, even though the auto check would say "dark"
        image, note = _v16(dark, mode)
        assert np.array_equal(image, raw) and "ters çevrildi" not in note
    image, note = _v16(dark, "on")
    assert np.array_equal(image, raw.max() + raw.min() - raw) and "'Ters çevir'" in note
    light, _ = _v16(_bands16(False), "auto")
    scaled = lambda x: (x - x.min()) / (x.max() - x.min())  # noqa: E731 - V16.1 scales by the value range itself
    assert np.allclose(scaled(image), scaled(light))  # the network sees the same light-band image


def test_hint_only_for_auto_dark_and_box_not_ticked() -> None:
    assert dark_bands_hint(replace(PreprocessSettings(), invert="auto"), True)
    assert not dark_bands_hint(replace(PreprocessSettings(), invert="auto"), False)
    assert not dark_bands_hint(replace(PreprocessSettings(), invert="on"), True)  # box ticked
    assert not dark_bands_hint(replace(PreprocessSettings(), invert="off"), True)  # user chose "Çevirme"


def _with_gel(invert: bool) -> AppTest:
    gel = generate(SyntheticSettings(seed=4, invert=invert))
    at = AppTest.from_file(APP)
    at.session_state[IMAGE_KEY] = {"data": gel.png, "name": "foto.png", "label": None, "origin": "yüklenen dosya"}
    at.run(timeout=T)
    return goto_index(at, 3, timeout=T)


def _infos(at: AppTest) -> list[str]:
    return [i.value for i in at.info]


def test_box_and_advanced_setting_show_the_same_value_and_hint() -> None:
    at = _with_gel(invert=True)  # dark bands on a light background
    assert not at.exception, [e.value for e in at.exception]
    assert at.checkbox(key=DARK_BANDS_KEY).value is False and at.radio(key=INVERT_KEY).value == "auto"
    assert DARK_BANDS_HINT in _infos(at)  # the auto check says "dark"; nothing is changed by itself
    at.checkbox(key=DARK_BANDS_KEY).check().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert at.radio(key=INVERT_KEY).value == "on" and DARK_BANDS_HINT not in _infos(at)
    at.radio(key=INVERT_KEY).set_value("auto").run(timeout=T)
    assert at.checkbox(key=DARK_BANDS_KEY).value is False
    at.radio(key=INVERT_KEY).set_value("on").run(timeout=T)
    assert at.checkbox(key=DARK_BANDS_KEY).value is True
    at.checkbox(key=DARK_BANDS_KEY).uncheck().run(timeout=T)
    assert at.radio(key=INVERT_KEY).value == "auto"


def test_no_hint_for_light_bands() -> None:
    at = _with_gel(invert=False)
    assert not at.exception, [e.value for e in at.exception]
    assert at.checkbox(key=DARK_BANDS_KEY).value is False and DARK_BANDS_HINT not in _infos(at)


def test_new_photo_unticks_the_box() -> None:
    at = _with_gel(invert=True)
    at.checkbox(key=DARK_BANDS_KEY).check().run(timeout=T)
    assert at.radio(key=INVERT_KEY).value == "on"
    # arayuz-sade: the synthetic generator box left the screen and AppTest cannot press the file uploader, so the
    # new photo goes through set_image() (what the uploader calls) on a copy of this session's values
    from ui.session import persist_key
    from ui.tab4 import set_image
    state = {IMAGE_KEY: at.session_state[IMAGE_KEY], INVERT_KEY: at.session_state[INVERT_KEY],
             persist_key(INVERT_KEY): "on", DARK_BANDS_KEY: True}
    new = generate(SyntheticSettings(seed=7))
    set_image(state, new.png, "yeni.png", None, "yüklenen dosya")
    assert INVERT_KEY not in state and persist_key(INVERT_KEY) not in state and DARK_BANDS_KEY not in state
    at = AppTest.from_file(APP)
    at.session_state[IMAGE_KEY] = state[IMAGE_KEY]
    at = goto_index(at.run(timeout=T), 3, timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert at.checkbox(key=DARK_BANDS_KEY).value is False and at.radio(key=INVERT_KEY).value == "auto"
