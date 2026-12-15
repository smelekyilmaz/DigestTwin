"""Shared helpers for experiments with a DigestTwin U-Net weight file (``--model``).

Any weight file of the ``gel_model.UNet`` architecture (1 input channel, c = 32) can be
loaded: v2 now, later v5 / v6. Probability maps can be cached outside the repository
(keyed by the weight file's SHA-256, the image content and TTA), so a grid of
post-processing settings does not run the network again.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

import numpy as np

DEFAULT_CACHE = Path(os.environ.get("DIGESTTWIN_CACHE", Path.home() / ".digesttwin_cache")) / "unet_prob"


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class ProbPredictor:
    """Probability map (0–1) of one weight file; ``threshold`` is gel_model.ESIK."""

    def __init__(self, model_path: Path, cache_dir: Path | None = DEFAULT_CACHE) -> None:
        self.model_path = Path(model_path)
        if not self.model_path.is_file():
            raise FileNotFoundError(f"Model dosyası bulunamadı: {self.model_path}")
        self.sha256 = file_sha256(self.model_path)
        self.cache_dir = None if cache_dir is None else Path(cache_dir) / self.sha256[:16]
        self._gel_model = None

    @property
    def threshold(self) -> float:
        return float(self._module().ESIK)

    def _module(self):
        if self._gel_model is None:
            import gel_model  # torch is imported only here

            if Path(gel_model.MODEL_PATH).resolve() != self.model_path.resolve():
                gel_model.MODEL_PATH = str(self.model_path)
                gel_model._model = None  # load the requested weights on the next call
            self._gel_model = gel_model
        return self._gel_model

    def __call__(self, image: np.ndarray, tta: bool) -> np.ndarray:
        image = np.ascontiguousarray(image, dtype=np.float32)
        cached = None
        if self.cache_dir is not None:
            key = hashlib.sha1(image.tobytes() + str(image.shape).encode()).hexdigest()
            cached = self.cache_dir / f"{key}_{'tta' if tta else 'notta'}.npz"
            if cached.is_file():
                return np.load(cached)["prob"]
        prob = np.asarray(self._module().predict_probability(image, tta=tta), dtype=np.float32)
        if cached is not None:
            cached.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(cached, prob=prob)
        return prob
