"""Gel label files (YAML): ground-truth lanes and bands for an image.

Format (keys in Turkish, coordinates in ORIGINAL image pixels):

    goruntu: jel_01.png
    kaynak: "<kim, nerede, ne zaman çekildi / sentetik üretici>"
    etiket: gerçek            # gerçek | sentetik
    dna: "<dizi adı veya erişim no>"
    enzimler: [XbaI, SmaI]
    merdiven: "<config/ladders.yaml'daki ad>"
    merdiven_seridi: "Şerit 1"   # seritler listesindeki ad
    etiketleyen: "<ad>"
    uzman_kontrolu: hayır     # evet | hayır
    seritler:
      - ad: "Şerit 1"
        x_baslangic: 30
        x_bitis: 74
        bantlar:
          - y: 120.5
            bp: [1000]          # isteğe bağlı; birlikte göç eden parçalar birlikte yazılır
"""

from __future__ import annotations

from dataclasses import dataclass, field

import yaml

from digesttwin.exceptions import ImageError

LABEL_REAL = "gerçek"
LABEL_SYNTHETIC = "sentetik"
DATA_LABELS = (LABEL_REAL, LABEL_SYNTHETIC)
_YES = {"evet", "yes", "true", True}
_NO = {"hayır", "hayir", "no", "false", False}


@dataclass(frozen=True)
class LabelBand:
    y: float
    bp: tuple[int, ...] = ()


@dataclass(frozen=True)
class LabelLane:
    name: str
    x0: float
    x1: float
    bands: tuple[LabelBand, ...] = ()

    @property
    def center(self) -> float:
        return (self.x0 + self.x1) / 2.0


@dataclass(frozen=True)
class GelLabel:
    image: str
    source: str
    label: str  # gerçek | sentetik
    lanes: tuple[LabelLane, ...]
    dna: str = ""
    enzymes: tuple[str, ...] = ()
    ladder: str = ""
    ladder_lane: str = ""
    labeled_by: str = ""
    expert_checked: bool = False
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def is_synthetic(self) -> bool:
        return self.label == LABEL_SYNTHETIC


def _yes_no(value: object) -> bool:
    if value in _YES or (isinstance(value, str) and value.strip().lower() in _YES):
        return True
    if value in _NO or (isinstance(value, str) and value.strip().lower() in _NO):
        return False
    raise ImageError("Etiket dosyası: 'uzman_kontrolu' evet veya hayır olmalı.")


def parse_label(text: str) -> GelLabel:
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        raise ImageError(f"Etiket dosyası okunamadı: {exc}") from exc
    if not isinstance(data, dict):
        raise ImageError("Etiket dosyası bir YAML sözlüğü olmalı.")
    for key in ("goruntu", "kaynak", "etiket", "seritler"):
        if not data.get(key):
            raise ImageError(f"Etiket dosyasında '{key}' alanı eksik.")
    if str(data.get("kaynak")).strip().upper().startswith("TODO"):
        raise ImageError("Etiket dosyasının kaynağı TODO; kullanılamaz.")
    label = str(data["etiket"]).strip().lower()
    if label not in DATA_LABELS:
        raise ImageError("Etiket dosyası: 'etiket' gerçek veya sentetik olmalı.")
    lanes = []
    try:
        for i, lane in enumerate(data["seritler"], start=1):
            x0, x1 = float(lane["x_baslangic"]), float(lane["x_bitis"])
            if x1 <= x0:
                raise ImageError(f"Etiket dosyası: {i}. şeritte x_bitis, x_baslangic'tan büyük olmalı.")
            bands = []
            for band in lane.get("bantlar") or []:
                bp = band.get("bp") or []
                bp = [bp] if isinstance(bp, int) else list(bp)
                bands.append(LabelBand(float(band["y"]), tuple(int(b) for b in bp)))
            lanes.append(LabelLane(str(lane.get("ad") or f"Şerit {i}"), x0, x1, tuple(bands)))
    except (KeyError, TypeError, ValueError) as exc:
        raise ImageError(f"Etiket dosyasında şerit/bant biçimi hatalı: {exc}") from exc
    return GelLabel(
        image=str(data["goruntu"]), source=str(data["kaynak"]), label=label, lanes=tuple(lanes),
        dna=str(data.get("dna") or ""), enzymes=tuple(str(e) for e in (data.get("enzimler") or [])),
        ladder=str(data.get("merdiven") or ""), ladder_lane=str(data.get("merdiven_seridi") or ""),
        labeled_by=str(data.get("etiketleyen") or ""), expert_checked=_yes_no(data.get("uzman_kontrolu", "hayır")),
        notes=tuple(str(n) for n in (data.get("notlar") or [])),
    )


def dump_label(label: GelLabel) -> str:
    data = {
        "goruntu": label.image, "kaynak": label.source, "etiket": label.label, "dna": label.dna,
        "enzimler": list(label.enzymes), "merdiven": label.ladder, "merdiven_seridi": label.ladder_lane,
        "etiketleyen": label.labeled_by, "uzman_kontrolu": "evet" if label.expert_checked else "hayır",
        "notlar": list(label.notes),
        "seritler": [{"ad": lane.name, "x_baslangic": round(lane.x0, 2), "x_bitis": round(lane.x1, 2),
                      "bantlar": [{"y": round(b.y, 2), "bp": list(b.bp)} for b in lane.bands]}
                     for lane in label.lanes],
    }
    return yaml.safe_dump(data, allow_unicode=True, sort_keys=False)
