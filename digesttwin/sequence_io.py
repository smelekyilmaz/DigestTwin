"""Reading and validating DNA input (FASTA or plain text)."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import yaml

from digesttwin.exceptions import ConfigError, SequenceError
from digesttwin.models import LABEL_REFERENCE, LABEL_USER, SequenceRecord

VALID_BASES = frozenset("ACGT")
DEFAULT_NAME = "Girilen dizi"


def clean_sequence(raw: str) -> str:
    """Remove all whitespace and convert to upper case."""
    return "".join(raw.split()).upper()


def validate_sequence(raw: str) -> str:
    """Return the cleaned sequence or raise SequenceError (Turkish message).

    Positions in messages are 1-based and refer to the cleaned sequence
    (whitespace and line breaks removed).
    """
    seq = clean_sequence(raw)
    if not seq:
        raise SequenceError("DNA dizisi boş. Lütfen bir dizi girin veya FASTA dosyası yükleyin.")
    for index, base in enumerate(seq, start=1):
        if base not in VALID_BASES:
            raise SequenceError(
                f"Geçersiz karakter '{base}' (konum {index}). "
                "Yalnızca A, C, G, T kabul edilir; N gibi belirsiz bazlar desteklenmez."
            )
    return seq


def parse_input(text: str, name: str = DEFAULT_NAME, source_label: str = LABEL_USER) -> SequenceRecord:
    """Parse FASTA or plain text into a SequenceRecord.

    Multiple FASTA records are rejected (never silently concatenated).
    """
    if text is None or not text.strip():
        raise SequenceError("DNA dizisi boş. Lütfen bir dizi girin veya FASTA dosyası yükleyin.")
    lines = text.strip().splitlines()
    if lines[0].lstrip().startswith(">"):
        headers = [line for line in lines if line.lstrip().startswith(">")]
        if len(headers) > 1:
            raise SequenceError(
                f"Dosyada {len(headers)} FASTA kaydı var. DigestTwin tek bir dizi ile çalışır; "
                "lütfen yalnızca bir kayıt bırakın."
            )
        header = lines[0].lstrip()[1:].strip()
        body = "\n".join(lines[1:])
        if not clean_sequence(body):
            raise SequenceError("FASTA başlığı var ama dizi satırı yok.")
        record_name = header.split()[0] if header else name
        return SequenceRecord(name=record_name, sequence=validate_sequence(body), source_label=source_label)
    return SequenceRecord(name=name, sequence=validate_sequence(text), source_label=source_label)


def load_fasta(path: str | Path, source_label: str = LABEL_USER) -> SequenceRecord:
    """Read a single-record FASTA file."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise SequenceError(f"Dosya okunamadı: {path.name} ({exc.strerror})") from exc
    return parse_input(text, name=path.stem, source_label=source_label)


@dataclass(frozen=True)
class SequenceStats:
    length: int
    counts: dict[str, int]
    gc_percent: float
    at_percent: float


def sequence_stats(seq: str) -> SequenceStats:
    """Length, A/C/G/T counts and GC/AT percentages of a validated sequence."""
    counter = Counter(seq)
    counts = {base: counter.get(base, 0) for base in "ACGT"}
    length = len(seq)
    if length == 0:
        return SequenceStats(0, counts, 0.0, 0.0)
    gc = 100.0 * (counts["G"] + counts["C"]) / length
    return SequenceStats(length, counts, gc, 100.0 - gc)


@dataclass(frozen=True)
class RegisteredSequence:
    """Entry of data/sequences/sequences.yaml whose file exists and has an accession."""

    file: Path
    name: str
    accession: str
    download_date: str
    source: str
    info_note: str = ""  # optional "bilgi_notu" shown in Module 01 (e.g. wild type vs commercial strain)
    info_source: str = ""  # its source ("bilgi_notu_kaynagi")
    use_in_experiments: bool = True  # "deneylerde_kullan: false" = exhibition sequence, offered in Module 01 only


def _is_todo(value: object) -> bool:
    return not value or (isinstance(value, str) and value.strip().upper().startswith("TODO"))


def load_sequence_registry(registry_path: str | Path) -> list[RegisteredSequence]:
    """Return usable reference sequences listed in the registry.

    Entries without an accession number or whose FASTA file is missing are
    skipped: only documented files are offered as "referans".
    """
    registry_path = Path(registry_path)
    if not registry_path.exists():
        return []
    try:
        data = yaml.safe_load(registry_path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError as exc:
        raise ConfigError(f"{registry_path.name} okunamadı: {exc}") from exc
    usable: list[RegisteredSequence] = []
    for entry in data.get("sequences") or []:
        file = registry_path.parent / str(entry.get("file", ""))
        if _is_todo(entry.get("accession")) or not entry.get("file") or not file.is_file():
            continue
        usable.append(
            RegisteredSequence(
                file=file,
                name=str(entry.get("name") or file.stem),
                accession=str(entry["accession"]),
                download_date=str(entry.get("download_date", "")),
                source=str(entry.get("source", "")),
                info_note=str(entry.get("bilgi_notu") or ""),
                info_source=str(entry.get("bilgi_notu_kaynagi") or ""),
                use_in_experiments=entry.get("deneylerde_kullan", True) is not False,
            )
        )
    return usable


def experiment_sequences(registry_path: str | Path) -> list[RegisteredSequence]:
    """Registry entries the experiment scripts use: exhibition sequences ("deneylerde_kullan: false") are left out,
    so adding a sequence for the exhibition never changes an experiment's input."""
    return [e for e in load_sequence_registry(registry_path) if e.use_in_experiments]


def load_registered(entry: RegisteredSequence) -> SequenceRecord:
    """Load a registry entry as a reference sequence."""
    record = load_fasta(entry.file, source_label=LABEL_REFERENCE)
    return SequenceRecord(name=f"{entry.name} ({entry.accession})", sequence=record.sequence, source_label=LABEL_REFERENCE)
