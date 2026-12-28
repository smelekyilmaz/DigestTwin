"""Enzyme catalogue: names come from config/enzymes.yaml, properties from Bio.Restriction."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import yaml
from Bio import Restriction
from Bio.Restriction.Restriction import RestrictionType

from digesttwin.exceptions import ConfigError, EnzymeError
from digesttwin.models import END_3_OVERHANG, END_5_OVERHANG, END_BLUNT, EnzymeInfo

CONFIG_DIR = Path(__file__).resolve().parents[1] / "config"
DEFAULT_CATALOG = CONFIG_DIR / "enzymes.yaml"
_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]*$")


def _is_todo(value: object) -> bool:
    return isinstance(value, str) and value.strip().upper().startswith("TODO")


def resolve_enzyme(name: str) -> RestrictionType:
    """Return the Bio.Restriction enzyme class for ``name``.

    Raises EnzymeError for unknown names and for enzymes the fragment model
    does not support (two cuts per site, or unknown cut position).
    """
    enzyme = getattr(Restriction, name, None) if _NAME_RE.match(str(name)) else None
    if not isinstance(enzyme, RestrictionType):
        raise EnzymeError(f"'{name}' Bio.Restriction veritabanında bulunamadı.")
    if enzyme.cut_twice():
        raise EnzymeError(
            f"{name} tek tanıma bölgesinde iki kez kesiyor; DigestTwin'in parça modeli bu enzimleri desteklemiyor."
        )
    if enzyme.is_unknown():
        raise EnzymeError(f"{name} için kesim konumu bilinmiyor; parça hesabı yapılamaz.")
    return enzyme


def end_type(enzyme: RestrictionType) -> str:
    if enzyme.is_blunt():
        return END_BLUNT
    if enzyme.is_5overhang():
        return END_5_OVERHANG
    if enzyme.is_3overhang():
        return END_3_OVERHANG
    raise EnzymeError(f"{enzyme} için uç tipi belirlenemedi.")


def enzyme_info(name: str, source: str = "", methylation: dict | None = None) -> EnzymeInfo:
    enzyme = resolve_enzyme(name)
    return EnzymeInfo(
        name=str(enzyme),
        site=str(enzyme.site),
        cut_notation=enzyme.elucidate(),
        end_type=end_type(enzyme),
        source=source,
        methylation=tuple((str(k), str(v)) for k, v in (methylation or {}).items()),
    )


@dataclass(frozen=True)
class Catalog:
    enzymes: tuple[EnzymeInfo, ...]
    missing_entries: tuple[int, ...]  # 1-based entry numbers still marked TODO
    methylation_source: str = ""
    # "elle_secilebilir": selectable by hand in Module 01 only; never part of `enzymes`/`names`,
    # so the optimisation (Module 02) keeps using the catalogue above.
    manual: tuple[EnzymeInfo, ...] = ()

    @property
    def names(self) -> list[str]:
        return [e.name for e in self.enzymes]


def load_catalog(path: str | Path = DEFAULT_CATALOG) -> Catalog:
    """Load the catalogue. TODO entries are skipped and reported separately.

    Any non-TODO name that Bio.Restriction does not know, or that the fragment
    model does not support, raises ConfigError.
    """
    path = Path(path)
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"Enzim kataloğu okunamadı ({path.name}): {exc}") from exc
    enzymes: list[EnzymeInfo] = []
    missing: list[int] = []
    seen: set[str] = set()
    for index, entry in enumerate(data.get("enzymes") or [], start=1):
        name = (entry or {}).get("name")
        if not name or _is_todo(name):
            missing.append(index)
            continue
        try:
            info = enzyme_info(str(name), source=str(entry.get("source", "")), methylation=entry.get("metilasyon"))
        except EnzymeError as exc:
            raise ConfigError(f"{path.name}, kayıt {index}: {exc}") from exc
        if info.name in seen:
            raise ConfigError(f"{path.name}: {info.name} katalogda birden fazla kez var.")
        seen.add(info.name)
        enzymes.append(info)
    manual: list[EnzymeInfo] = []
    for index, entry in enumerate(data.get("elle_secilebilir") or [], start=1):
        name = (entry or {}).get("name")
        if not name or _is_todo(name):
            continue
        try:
            info = enzyme_info(str(name), source=str(entry.get("source", "")), methylation=entry.get("metilasyon"))
        except EnzymeError as exc:
            raise ConfigError(f"{path.name}, elle_secilebilir kayıt {index}: {exc}") from exc
        if info.name in seen:
            raise ConfigError(f"{path.name}: {info.name} katalogda birden fazla kez var.")
        seen.add(info.name)
        manual.append(info)
    return Catalog(enzymes=tuple(enzymes), missing_entries=tuple(missing),
                   methylation_source=str(data.get("metilasyon_kaynagi") or ""), manual=tuple(manual))
