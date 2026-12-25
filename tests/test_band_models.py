"""Model choice in Module 04: V16.1 / v2 / classic fallback, model inputs, thresholds and per-model cache."""

from __future__ import annotations

import importlib.util
from dataclasses import replace

import numpy as np
import pytest

from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import PreprocessSettings, UnetSettings, load_image_config
from digesttwin.image.unet_bands import (METHOD_CLASSIC, METHOD_UNET, METHOD_V16, geometry, model_gray, network_input,
                                         resolve_method, unet_status)

UNET = load_image_config().unet
MISSING = "models/yok.pt"
needs_torch = pytest.mark.skipif(importlib.util.find_spec("torch") is None, reason="PyTorch (torch) kurulu değil")


@pytest.mark.parametrize(("v16", "v2", "expected", "n_notes"), [
    (None, None, METHOD_V16, 0), (MISSING, None, METHOD_UNET, 1), (MISSING, MISSING, METHOD_CLASSIC, 2)])
def test_fallback_v16_then_v2_then_classic(v16, v2, expected, n_notes) -> None:
    if not unet_status(UNET, METHOD_V16)[0] and v16 is None:
        pytest.skip("V16.1 model dosyası veya torch yok")
    settings = replace(UNET, **({"v16_model_file": v16} if v16 else {}), **({"model_file": v2} if v2 else {}))
    method, notes = resolve_method(settings, METHOD_V16)
    assert method == expected and len(notes) == n_notes
    assert all("kullanılıyor" in n for n in notes)  # the user is told which method is used
    if n_notes:
        assert "DigestTwin V16.1 (U-Net++) çalıştırılamıyor" in notes[0] and MISSING in notes[0]


def test_classic_needs_nothing() -> None:
    assert resolve_method(replace(UNET, model_file=MISSING, v16_model_file=MISSING), METHOD_CLASSIC) == (METHOD_CLASSIC, [])
    assert resolve_method(replace(UNET, model_file=MISSING), METHOD_UNET)[0] == METHOD_CLASSIC


def _raw16() -> np.ndarray:
    rng = np.random.default_rng(0)
    return rng.integers(1000, 60000, (120, 160)).astype(np.uint16)


@pytest.mark.parametrize("crop, rot", [(None, 0.0), ((10, 5, 150, 100), 0.0), (None, 7.5), ((20, 10, 140, 110), -4.0)])
def test_v16_input_has_the_processed_coordinates(crop, rot) -> None:
    """Same crop/rotation as preprocess (so the mask lines up), but the file values, not the 0–1 image."""
    raw = _raw16()
    gray = raw.astype(np.float32) / 65535.0
    settings = replace(PreprocessSettings(), crop=crop, rotate_deg=rot)
    plain = replace(settings, invert="off", gel_region="off", median_ksize=0, clahe=False)
    v16, note = network_input(gray, settings, UNET, METHOD_V16, raw)
    assert v16.shape == preprocess(gray, settings).image.shape
    assert np.allclose(v16 / 65535.0, preprocess(gray, plain).image, atol=1e-6)
    assert v16.max() > 1.0 and "ölçeklemeyi model kendisi yapar" in note  # not scaled twice


def test_v16_input_colour_and_requires_raw() -> None:
    bgr = np.dstack([_raw16(), _raw16() // 2, _raw16() // 4])
    assert np.allclose(model_gray(bgr), bgr.astype(np.float32).mean(-1))
    assert np.array_equal(geometry(model_gray(bgr), PreprocessSettings()), model_gray(bgr))
    with pytest.raises(ValueError):
        network_input(np.zeros((40, 40), np.float32), PreprocessSettings(), UNET, METHOD_V16)


def test_v2_input_is_unchanged() -> None:
    gray = _raw16().astype(np.float32) / 65535.0
    a, _ = network_input(gray, PreprocessSettings(), UNET)
    b, _ = network_input(gray, PreprocessSettings(), UNET, METHOD_UNET, _raw16())
    assert np.array_equal(a, b) and a.max() <= 1.0


@needs_torch
def test_each_model_uses_its_own_threshold() -> None:
    from digesttwin.image.unet_bands import model_mask, model_threshold

    prob = np.array([0.49, 0.5, 0.52, 0.55, 0.6], np.float32)
    assert model_threshold(METHOD_V16) == 0.55 and model_threshold(METHOD_UNET) == 0.5
    assert model_mask(METHOD_V16, prob).tolist() == [False, False, False, True, True]  # >= 0.55
    assert model_mask(METHOD_UNET, prob).tolist() == [False, False, True, True, True]  # > 0.5


def test_cache_is_separate_per_model(monkeypatch, tmp_path) -> None:
    """Switching the model must never show the other model's (cached) probability."""
    import ui.tab4 as tab4

    calls = []

    def fake(method, image, unet):
        calls.append(method)
        return np.full(image.shape, 0.9 if method == METHOD_V16 else 0.1, np.float32)

    monkeypatch.setattr(tab4, "model_probability", fake)
    monkeypatch.setattr(tab4, "model_stamp", lambda unet, method: "1|1")
    monkeypatch.setattr(tab4, "model_mask", lambda method, prob: prob > 0.5)
    tab4._unet_probability.clear()
    gray = _raw16().astype(np.float32) / 65535.0
    settings = replace(PreprocessSettings(), gel_region="off")
    m16, p16, _ = tab4.unet_mask(gray, settings, UNET, METHOD_V16, _raw16())
    m2, p2, _ = tab4.unet_mask(gray, settings, UNET, METHOD_UNET, _raw16())
    m16b, _, _ = tab4.unet_mask(gray, settings, UNET, METHOD_V16, _raw16())
    assert m16.all() and not m2.any() and m16b.all()
    assert calls == [METHOD_V16, METHOD_UNET]  # third call from the V16.1 cache entry, not v2's
    tab4._unet_probability.clear()
