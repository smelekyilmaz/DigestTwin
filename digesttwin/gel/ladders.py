"""DNA ladders from config/ladders.yaml.

Ladder band sizes are never written in code. A ladder is selectable only if it
has a name, a non-empty list of positive integer band sizes and a filled,
non-TODO ``source``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

from digesttwin.exceptions import ConfigError

DEFAULT_LADDERS = Path(__file__).resolve().parents[2] / "config" / "ladders.yaml"


@dataclass(frozen=True)
class Ladder:
    name: str
    bands_bp: tuple[int, ...]  # sorted, largest first
    source: str
    short_name: str = ""  # optional "kisa_ad": label drawn on the virtual gel (lane names are wrapped); "" = name

    @property
    def gel_label(self) -> str:
        return self.short_name or self.name


@dataclass(frozen=True)
class LadderCatalog:
    ladders: tuple[Ladder, ...]
    skipped: tuple[tuple[str, str], ...]  # (entry label, reason in Turkish)

    def get(self, name: str) -> Ladder | None:
        return next((lad for lad in self.ladders if lad.name == name), None)


def _is_todo(value: object) -> bool:
    return isinstance(value, str) and value.strip().upper().startswith("TODO")


def load_ladders(path: str | Path = DEFAULT_LADDERS) -> LadderCatalog:
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"Merdiven dosyası okunamadı: {exc}") from exc
    ladders: list[Ladder] = []
    skipped: list[tuple[str, str]] = []
    for index, entry in enumerate(data.get("ladders") or [], start=1):
        entry = entry or {}
        label = str(entry.get("name") or f"kayıt {index}")
        name, source, bands = entry.get("name"), entry.get("source"), entry.get("bands_bp")
        if not name or _is_todo(name):
            skipped.append((label, "ad yok veya TODO"))
        elif not source or not str(source).strip() or _is_todo(source):
            skipped.append((label, "kaynak (source) yok veya TODO"))
        elif not isinstance(bands, list) or not bands:
            skipped.append((label, "bant listesi (bands_bp) yok"))
        elif not all(isinstance(b, int) and not isinstance(b, bool) and b > 0 for b in bands):
            skipped.append((label, "bant değerleri pozitif tam sayı değil (TODO olabilir)"))
        elif len(set(bands)) < 2:
            skipped.append((label, "en az iki farklı bant gerekir"))
        else:
            ladders.append(Ladder(str(name), tuple(sorted(set(bands), reverse=True)), str(source),
                                  str(entry.get("kisa_ad") or "").strip()))
    return LadderCatalog(tuple(ladders), tuple(skipped))
