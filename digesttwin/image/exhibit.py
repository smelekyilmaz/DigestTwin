"""Exhibition gels (config/sergi_jelleri.yaml) and ladder-mapping safety helpers for Module 04.

A saved entry holds ONLY ladder information for one image (recognised by the SHA-256 of the file): ladder name,
ladder lane, the "Bantlar koyu renkli" box and the manual ladder mapping. It never holds scores, expected bands,
DNA or enzymes. The saved mapping is applied to the bands the model FOUND: each saved y goes to the nearest found
band within ``max_shift_px``; a saved value with no such band is skipped (and reported), and no band is ever added.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import yaml

from digesttwin.exceptions import ConfigError
from digesttwin.image.bands import DetectedBand

DEFAULT_EXHIBIT_GELS = Path(__file__).resolve().parents[2] / "config" / "sergi_jelleri.yaml"
NO_BP = "yok"


@dataclass(frozen=True)
class ExhibitGel:
    name: str  # display name (the file it was made from)
    sha256: tuple[str, ...]  # file SHA-256 values that select this entry
    ladder: str  # name in config/ladders.yaml
    ladder_lane: str  # lane name as Module 04 gives it, e.g. "Şerit 6"
    dark_bands: bool  # tick "Bantlar koyu renkli (beyaz zemin)"
    mapping: tuple[tuple[float, int | None], ...]  # (y px, bp or None = "eşleme yok"), top to bottom


@dataclass(frozen=True)
class ExhibitCatalog:
    gels: tuple[ExhibitGel, ...]
    max_shift_px: float

    def find(self, sha256: str) -> ExhibitGel | None:
        return next((g for g in self.gels if sha256 in g.sha256), None)


def _bp(value: object) -> int | None:
    if value is None or str(value).strip().lower() == NO_BP:
        return None
    bp = int(value)
    if bp <= 0:
        raise ValueError(f"bp pozitif olmalı: {value}")
    return bp


def load_exhibit_gels(path: str | Path = DEFAULT_EXHIBIT_GELS) -> ExhibitCatalog:
    path = Path(path)
    if not path.is_file():
        return ExhibitCatalog((), 5.0)
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        gels = []
        for entry in data.get("jeller") or []:
            sha = entry["sha256"]
            shas = tuple(str(s).strip().lower() for s in (sha if isinstance(sha, list) else [sha]))
            mapping = tuple(sorted((float(m["y"]), _bp(m["bp"])) for m in entry.get("esleme") or []))
            gels.append(ExhibitGel(str(entry["ad"]), shas, str(entry["merdiven"]), str(entry["merdiven_seridi"]),
                                   bool(entry.get("bantlar_koyu", False)), mapping))
        return ExhibitCatalog(tuple(gels), float(data.get("en_fazla_kayma_px", 5.0)))
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as exc:
        raise ConfigError(f"{path.name} okunamadı: {exc}") from exc


@dataclass(frozen=True)
class AppliedMapping:
    rows: tuple[tuple[float, int | None], ...]  # one row per FOUND ladder band (y, bp or None), top to bottom
    skipped: tuple[tuple[float, int | None], ...]  # saved (y, bp) with no found band within the limit


def apply_saved_mapping(saved: Sequence[tuple[float, int | None]], found_ys: Sequence[float],
                        max_shift_px: float) -> AppliedMapping:
    """Give each found ladder band the bp of the nearest saved y (≤ ``max_shift_px``); others get None.

    Each found band takes at most one saved value and each saved value at most one band (closest pairs first).
    Saved "yok" entries only mark a found band as unmapped. Nothing is added or removed.
    """
    found = sorted(float(y) for y in found_ys)
    pairs = sorted(((abs(fy - sy), fi, si) for fi, fy in enumerate(found) for si, (sy, _) in enumerate(saved)
                    if abs(fy - sy) <= max_shift_px), key=lambda t: t[0])
    band_to_saved: dict[int, int] = {}
    used: set[int] = set()
    for _, fi, si in pairs:
        if fi not in band_to_saved and si not in used:
            band_to_saved[fi] = si
            used.add(si)
    rows = tuple((fy, saved[band_to_saved[fi]][1] if fi in band_to_saved else None) for fi, fy in enumerate(found))
    skipped = tuple(s for si, s in enumerate(saved) if si not in used)
    return AppliedMapping(rows, skipped)


def faint_ladder_bands(ladder_bands: Sequence[DetectedBand], frac: float) -> list[DetectedBand]:
    """Ladder bands whose area is below ``frac`` × the brightest ladder band's area (warning only)."""
    top = max((b.area for b in ladder_bands), default=0.0)
    if top <= 0:
        return []
    return [b for b in ladder_bands if b.area < frac * top]
