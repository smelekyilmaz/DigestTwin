"""Image loading: supported formats, Turkish errors, original never modified."""

from __future__ import annotations

import struct
import zlib

import cv2
import numpy as np
import pytest

from digesttwin.exceptions import ImageError
from digesttwin.image.loader import encode_png, load_image
from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import ImageLimits, PreprocessSettings


def _png(arr: np.ndarray) -> bytes:
    return cv2.imencode(".png", arr)[1].tobytes()


def test_png_loads_as_gray_float() -> None:
    arr = np.full((40, 50), 128, np.uint8)
    img = load_image(_png(arr), "jel.png")
    assert img.shape == (40, 50) and img.gray.dtype == np.float32
    assert img.gray.max() == pytest.approx(128 / 255)
    assert len(img.sha256) == 64


def test_color_jpeg_and_16bit_tiff() -> None:
    color = np.zeros((32, 32, 3), np.uint8)
    color[:, :, 2] = 200
    jpg = load_image(cv2.imencode(".jpg", color)[1].tobytes(), "a.JPG")
    assert jpg.gray.ndim == 2 and any("Renkli" in n for n in jpg.notes)
    deep = np.full((32, 32), 65535, np.uint16)
    tif = load_image(cv2.imencode(".tiff", deep)[1].tobytes(), "b.tiff")
    assert tif.gray.max() == pytest.approx(1.0) and any("16 bit" in n for n in tif.notes)
    assert any("ilk sayfası" in n for n in tif.notes)


@pytest.mark.parametrize(("data", "name", "message"), [
    (b"abc", "jel.bmp", "Desteklenmeyen dosya türü"),
    (b"", "jel.png", "Dosya boş"),
    (b"GIF89a....", "jel.png", "bozuk"),
    (b"\x89PNG\r\n\x1a\n" + b"\x00" * 40, "jel.png", "okunamadı"),
])
def test_bad_files_raise_turkish_errors(data: bytes, name: str, message: str) -> None:
    with pytest.raises(ImageError, match=message):
        load_image(data, name)


def test_too_large_file_and_pixel_count() -> None:
    data = _png(np.zeros((64, 64), np.uint8))
    with pytest.raises(ImageError, match="Dosya çok büyük"):
        load_image(data, "x.png", ImageLimits(max_file_mb=len(data) / 1024 / 1024 / 2))
    with pytest.raises(ImageError, match="Görüntü çok büyük"):
        load_image(data, "x.png", ImageLimits(max_pixels=1000))
    # header claims a huge image: rejected before decoding
    ihdr = struct.pack(">IIBBBBB", 100000, 100000, 8, 0, 0, 0, 0)
    fake = b"\x89PNG\r\n\x1a\n" + struct.pack(">I", 13) + b"IHDR" + ihdr + struct.pack(">I", zlib.crc32(b"IHDR" + ihdr))
    with pytest.raises(ImageError, match="Görüntü çok büyük"):
        load_image(fake, "bomb.png")


def test_too_small_image() -> None:
    with pytest.raises(ImageError, match="çok küçük"):
        load_image(_png(np.zeros((8, 8), np.uint8)), "x.png")


def test_original_is_never_modified() -> None:
    arr = (np.random.default_rng(0).random((60, 60)) * 255).astype(np.uint8)
    img = load_image(_png(arr), "x.png")
    gray_before, raw_before = img.gray.copy(), img.raw.copy()
    preprocess(img.gray, PreprocessSettings(crop=(5, 5, 50, 50), rotate_deg=3, invert="on", median_ksize=5, clahe=True))
    assert np.array_equal(img.gray, gray_before) and np.array_equal(img.raw, raw_before)
    assert not img.raw.flags.writeable


def test_encode_png_roundtrip() -> None:
    data = encode_png(np.linspace(0, 1, 32 * 32, dtype=np.float32).reshape(32, 32))
    assert load_image(data, "r.png").gray.max() == pytest.approx(1.0)


def test_upload_limits_are_consistent() -> None:
    """Gel images up to 50 MB (real lab TIFFs are 7–31 MB); labels and FASTA stay at 5 MB; pixel guard unchanged."""
    import tomllib
    from pathlib import Path

    from digesttwin.image.settings import load_image_config
    from ui.tab1 import FASTA_MAX_MB

    limits = load_image_config().limits
    toml = tomllib.loads((Path(__file__).resolve().parents[1] / ".streamlit" / "config.toml").read_text(encoding="utf-8"))
    assert limits.max_file_mb == 50 == toml["server"]["maxUploadSize"]
    assert limits.label_max_mb == 5 and FASTA_MAX_MB == 5
    assert limits.max_pixels == 40_000_000
