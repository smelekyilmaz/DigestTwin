"""Read gel images (PNG, JPG/JPEG, TIFF) from bytes with user-facing Turkish errors.

Images are decoded with OpenCV from memory (no file path), so non-ASCII
Windows paths are not an issue. The decoded array is kept unchanged; analysis
works on a grey-scale float copy.
"""

from __future__ import annotations

import hashlib
import struct
from dataclasses import dataclass
from pathlib import Path

import cv2
import numpy as np

from digesttwin.exceptions import ImageError
from digesttwin.image.settings import ImageLimits

SUPPORTED_EXTENSIONS = (".png", ".jpg", ".jpeg", ".tif", ".tiff")
_SIGNATURES = {
    ".png": (b"\x89PNG\r\n\x1a\n",),
    ".jpg": (b"\xff\xd8\xff",),
    ".jpeg": (b"\xff\xd8\xff",),
    ".tif": (b"II*\x00", b"MM\x00*"),
    ".tiff": (b"II*\x00", b"MM\x00*"),
}


@dataclass(frozen=True)
class LoadedImage:
    name: str
    data: bytes  # original file bytes (never modified)
    raw: np.ndarray  # decoded array as stored in the file (uint8/uint16/float; grey, BGR or BGRA)
    gray: np.ndarray  # float32 grey copy in [0, 1]
    sha256: str
    notes: tuple[str, ...] = ()

    @property
    def shape(self) -> tuple[int, int]:
        return int(self.gray.shape[0]), int(self.gray.shape[1])


def image_hash(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _png_size(data: bytes) -> tuple[int, int] | None:
    if len(data) >= 24 and data[12:16] == b"IHDR":
        width, height = struct.unpack(">II", data[16:24])
        return width, height
    return None


def to_gray_float(raw: np.ndarray) -> np.ndarray:
    """Grey-scale float32 copy in [0, 1] (input not modified)."""
    arr = raw
    if arr.ndim == 3:
        if arr.shape[2] == 4:
            arr = arr[:, :, :3]
        arr = cv2.cvtColor(np.ascontiguousarray(arr), cv2.COLOR_BGR2GRAY) if arr.shape[2] == 3 else arr[:, :, 0]
    if arr.dtype == np.uint8:
        return arr.astype(np.float32) / 255.0
    if arr.dtype == np.uint16:
        return arr.astype(np.float32) / 65535.0
    out = arr.astype(np.float32)
    lo, hi = float(np.nanmin(out)), float(np.nanmax(out))
    return np.zeros_like(out) if hi <= lo else (out - lo) / (hi - lo)


def load_image(data: bytes, name: str, limits: ImageLimits | None = None) -> LoadedImage:
    """Decode an image; raise ImageError (Turkish message) when it cannot be used."""
    limits = limits or ImageLimits()
    ext = Path(name).suffix.lower()
    if ext not in SUPPORTED_EXTENSIONS:
        raise ImageError(f"Desteklenmeyen dosya türü: '{ext or 'uzantısız'}'. Desteklenenler: PNG, JPG, JPEG, TIFF.")
    if not data:
        raise ImageError("Dosya boş.")
    if len(data) > limits.max_file_mb * 1024 * 1024:
        raise ImageError(f"Dosya çok büyük ({len(data) / 1024 / 1024:.1f} MB). En fazla {limits.max_file_mb:g} MB.")
    if not data.startswith(_SIGNATURES[ext]):
        raise ImageError(f"Dosya içeriği '{ext}' biçimiyle uyuşmuyor veya dosya bozuk.")
    size = _png_size(data) if ext == ".png" else None
    if size and size[0] * size[1] > limits.max_pixels:
        raise ImageError(f"Görüntü çok büyük ({size[0]}×{size[1]} piksel). En fazla {limits.max_pixels:,} piksel.")
    raw = cv2.imdecode(np.frombuffer(data, dtype=np.uint8), cv2.IMREAD_UNCHANGED)
    if raw is None or raw.size == 0:
        raise ImageError("Görüntü okunamadı: dosya bozuk veya desteklenmeyen bir alt biçimde.")
    height, width = raw.shape[:2]
    if height * width > limits.max_pixels:
        raise ImageError(f"Görüntü çok büyük ({width}×{height} piksel). En fazla {limits.max_pixels:,} piksel.")
    if height < 16 or width < 16:
        raise ImageError(f"Görüntü çok küçük ({width}×{height} piksel).")
    notes = []
    if ext in (".tif", ".tiff"):
        notes.append("TIFF dosyasının yalnızca ilk sayfası okunur.")
    if raw.ndim == 3:
        notes.append("Renkli görüntü gri tona çevrildi.")
    if raw.dtype == np.uint16:
        notes.append("16 bit görüntü 0–1 aralığına ölçeklendi.")
    raw.setflags(write=False)
    return LoadedImage(Path(name).name, data, raw, to_gray_float(raw), image_hash(data), tuple(notes))


def encode_png(gray01: np.ndarray) -> bytes:
    """PNG bytes of a [0, 1] grey image (8 bit)."""
    ok, buf = cv2.imencode(".png", np.clip(gray01 * 255.0 + 0.5, 0, 255).astype(np.uint8))
    if not ok:
        raise ImageError("PNG oluşturulamadı.")
    return buf.tobytes()


def encode_png_rgb(rgb: np.ndarray) -> bytes:
    ok, buf = cv2.imencode(".png", cv2.cvtColor(rgb, cv2.COLOR_RGB2BGR))
    if not ok:
        raise ImageError("PNG oluşturulamadı.")
    return buf.tobytes()
