"""DigestTwin V16.1 (Residual U-Net++): reference check on a synthetic gel (skipped without torch or the model file)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "models" / "digesttwin_unetpp_v16_1.pt"
pytestmark = [pytest.mark.skipif(importlib.util.find_spec("torch") is None, reason="PyTorch (torch) kurulu değil")]
needs_model = pytest.mark.skipif(not MODEL.is_file(), reason=f"model dosyası yok: {MODEL.relative_to(ROOT)} "
                                 "(depoya eklenmez; ekipten alınır)")


def kontrol_goruntusu():
    y, x = np.mgrid[0:700, 0:1200]
    a = 6000 + 2000 * x / 1200
    for k in range(8):
        cx = 120 + 135 * k
        for j in range(5):
            cy = 110 + 105 * j + 6 * k
            a += (30000 - 4500 * j) * np.exp(-((x - cx) / 32) ** 4 - ((y - cy) / 6) ** 2)
    return a.astype("uint16")


@needs_model
def test_reference_measurement_on_the_control_image() -> None:
    """Reference (DigestTwin team): mask 29891 px (±1 %), mean probability 0.03585 (±0.0005), exactly 40 separate parts."""
    import gel_model_v16 as g

    prob = g.predict_probability(g.load_model(), kontrol_goruntusu())  # TTA on (the model's default)
    mask = prob >= g.ESIK
    assert prob.shape == (700, 1200) and prob.dtype == np.float32
    assert abs(int(mask.sum()) - 29891) <= 0.01 * 29891
    assert abs(float(prob.mean()) - 0.03585) <= 0.0005
    assert ndi.label(mask)[1] == 40


def test_wrong_weight_file_is_refused(tmp_path: Path) -> None:
    import gel_model_v16 as g

    fake = tmp_path / "baska.pt"
    fake.write_bytes(b"not the V16.1 weights")
    with pytest.raises(ValueError, match="V16.1"):
        g.load_model(fake)


def test_prepare_image_scales_by_its_own_percentiles() -> None:
    import gel_model_v16 as g

    a = np.arange(1000, 61000, 6, dtype=np.float32).reshape(100, 100)  # integers: exact in uint16
    out = g.prepare_image(a.astype(np.uint16))
    assert out.dtype == np.float32 and out.min() == 0.0 and out.max() == 1.0
    assert np.allclose(g.prepare_image(a / 65535.0), out, atol=1e-5)  # a linear rescale does not change it
    assert not g.prepare_image(np.full((20, 20), 7, np.uint16)).any()  # flat image -> zeros
    rgb = np.stack([a, a, a], -1)
    assert np.allclose(g.prepare_image(rgb), g.prepare_image(a))
