"""Exhibition demo data (SYNTHETIC): data/demo/demo.yaml + FASTA from scripts/make_demo.py."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

from digesttwin.exceptions import SequenceError
from digesttwin.models import SequenceRecord
from digesttwin.sequence_io import load_fasta

DEMO_DIR = Path(__file__).resolve().parents[1] / "data" / "demo"
LABEL_SYNTHETIC = "sentetik"


@dataclass(frozen=True)
class Demo:
    record: SequenceRecord
    enzymes: list[str]
    circular: bool
    note: str
    expected: dict[str, list[int]]


def load_demo(folder: Path = DEMO_DIR) -> Demo:
    """Load the demo; raises SequenceError if the files are missing or not labelled synthetic."""
    meta_path = folder / "demo.yaml"
    if not meta_path.is_file():
        raise SequenceError("Demo verisi bulunamadı (data/demo/demo.yaml). Oluşturmak için: python scripts/make_demo.py")
    meta = yaml.safe_load(meta_path.read_text(encoding="utf-8")) or {}
    if meta.get("etiket") != LABEL_SYNTHETIC:
        raise SequenceError("Demo verisi 'sentetik' etiketli değil.")
    record = load_fasta(folder / meta["dosya"], source_label=LABEL_SYNTHETIC)
    record = SequenceRecord(Path(meta["dosya"]).stem, record.sequence, LABEL_SYNTHETIC)
    return Demo(record, list(meta["enzimler"]), str(meta["topoloji"]).startswith("halka"), str(meta["not"]),
                {k: list(v) for k, v in meta["beklenen_parcalar_dogrusal"].items()})
