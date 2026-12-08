"""Deney 1 — DigestTwin vs NEB references (NEBcutter and NEB restriction maps; template-driven).

Reads data/exp1_scenarios.csv (filled by hand; see data/EXPERIMENT_TEMPLATES.md). Two kinds of rows
(column ``kaynak``; rows without it are NEBcutter rows):

* "NEBcutter V3": fragment list (and, when given, cut positions converted to DigestTwin's definition:
  last base before the cut, 1-based; docs/ARCHITECTURE.md).
* "NEB harita ..." / "NEB Location of Sites PDF": cut coordinates from an NEB document
  (data/references/neb_harita_kesimleri.yaml), already in DigestTwin's definition. NEB maps list only enzymes
  that cut once or twice (plus a "no sites" list); "Location of Sites" lists every site, given there as the
  first base of the recognition site and converted in the YAML (``ham_konumlar`` keeps the document's numbers).
  ``harita_durumu`` = koordinat | kesim_yok | harita_listelemiyor. The last means "referans yok":
  the cut count is not guessed.

Without filled rows: "veri bekleniyor".

    python -m experiments.exp1_nebcutter
"""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd  # noqa: E402

from digesttwin.digest import digest  # noqa: E402
from digesttwin.sequence_io import load_fasta, load_sequence_registry  # noqa: E402
from experiments.common import LABEL_REFERENCE, ROOT, out_dir, parser, waiting, write_csv, write_params  # noqa: E402

NAME = "exp1"
CSV = ROOT / "data" / "exp1_scenarios.csv"
REQUIRED = ("senaryo", "dna_dosyasi", "enzimler", "topoloji", "nebcutter_parcalar", "nebcutter_erisim_tarihi", "giren_kisi")
MAP_REQUIRED = ("senaryo", "dna_dosyasi", "enzimler", "topoloji", "kaynak", "harita_durumu", "harita_dosyasi", "giren_kisi")
SOURCE_NEBCUTTER = "NEBcutter V3"
MAP_STATES = ("koordinat", "kesim_yok", "harita_listelemiyor")
NO_REFERENCE = "referans yok"
DEFINITIONS = {"onceki_baz_1": 0, "sonraki_baz_1": -1}  # offset to DigestTwin's "last base before the cut"


def _ints(text: object) -> list[int]:
    return [int(float(v)) for v in str(text).replace(",", ";").split(";") if str(v).strip()]


def _text(row: pd.Series, column: str) -> str:
    value = str(row.get(column, "") or "").strip()
    return "" if value.lower() == "nan" else value


MAP_SOURCES = ("NEB harita", "NEB Location of Sites")


def is_map_row(row: pd.Series) -> bool:
    return _text(row, "kaynak").startswith(MAP_SOURCES)


def complete_rows(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df

    def filled(row: pd.Series) -> bool:
        return all(_text(row, c) for c in (MAP_REQUIRED if is_map_row(row) else REQUIRED))
    return df[df.apply(filled, axis=1)] if len(df) else df


def to_digesttwin_positions(positions: list[int], definition: str, length: int, circular: bool) -> list[int]:
    if definition not in DEFINITIONS:
        raise ValueError(f"Bilinmeyen konum tanımı: {definition!r} (onceki_baz_1 | sonraki_baz_1)")
    out = []
    for p in positions:
        q = p + DEFINITIONS[definition]
        if q == 0 and circular:
            q = length  # cut between the last and the first base
        out.append(q)
    return sorted(out)


def compare_map_row(row: pd.Series, record, label: str, circular: bool, enzymes: list[str], result) -> dict:
    """NEB map row: DigestTwin cut positions vs the map's coordinates (or "no sites"); no guess when unlisted."""
    state = _text(row, "harita_durumu")
    if state not in MAP_STATES:
        raise ValueError(f"Bilinmeyen harita_durumu: {state!r} ({' | '.join(MAP_STATES)})")
    ours_pos = [c.position for c in result.cut_sites]
    known = _text(row, "bilinen_fark")
    out = {"senaryo": row["senaryo"], "kaynak": _text(row, "kaynak"), "veri_etiketi": label, "dna": record.name,
           "uzunluk": len(record.sequence), "enzimler": "+".join(enzymes), "topoloji": "halkasal" if circular else "doğrusal",
           "referans_durumu": state, "digesttwin_parcalar": ";".join(map(str, sorted(result.fragment_lengths, reverse=True))),
           "digesttwin_konumlar": ";".join(map(str, ours_pos)), "harita_dosyasi": _text(row, "harita_dosyasi"),
           "giren_kisi": row["giren_kisi"], "bilinen_fark": known,
           "ham_konumlar": _text(row, "ham_konumlar"), "ham_konum_tanimi": _text(row, "ham_konum_tanimi")}
    if state == "harita_listelemiyor":
        out.update({"referans_konumlar": "", "konum_tam_uyusma": None,
                    "sonuc": NO_REFERENCE + ("; bilinen tür farkı" if known else "")})
        return out
    theirs_pos = [] if state == "kesim_yok" else to_digesttwin_positions(
        _ints(_text(row, "harita_kesim_konumlari")), _text(row, "harita_konum_tanimi"), len(record.sequence), circular)
    same = ours_pos == theirs_pos
    out.update({"referans_konumlar": ";".join(map(str, theirs_pos)), "konum_tam_uyusma": same,
                "sonuc": "uyuşuyor" if same else "uyuşmuyor"})
    return out


def compare_row(row: pd.Series) -> dict:
    path = ROOT / "data" / "sequences" / str(row["dna_dosyasi"]).strip()
    record = load_fasta(path)
    registered = {e.file.resolve() for e in load_sequence_registry(ROOT / "data" / "sequences" / "sequences.yaml")}
    label = LABEL_REFERENCE if path.resolve() in registered else "kullanıcı girdisi"
    circular = str(row["topoloji"]).strip().lower().startswith("halka")
    enzymes = [e.strip() for e in str(row["enzimler"]).split(";") if e.strip()]
    result = digest(record.sequence, enzymes, circular)
    if is_map_row(row):
        return compare_map_row(row, record, label, circular, enzymes, result)
    ours, theirs = sorted(result.fragment_lengths, reverse=True), sorted(_ints(row["nebcutter_parcalar"]), reverse=True)
    common = sum((Counter(ours) & Counter(theirs)).values())
    out = {"senaryo": row["senaryo"], "kaynak": _text(row, "kaynak") or SOURCE_NEBCUTTER, "veri_etiketi": label, "dna": record.name, "uzunluk": len(record.sequence),
           "enzimler": "+".join(enzymes), "topoloji": "halkasal" if circular else "doğrusal",
           "digesttwin_parcalar": ";".join(map(str, ours)), "nebcutter_parcalar": ";".join(map(str, theirs)),
           "parca_uyusma_orani": common / max(len(ours), len(theirs), 1), "tam_uyusma": ours == theirs,
           "yalniz_digesttwin": ";".join(map(str, sorted((Counter(ours) - Counter(theirs)).elements(), reverse=True))),
           "yalniz_nebcutter": ";".join(map(str, sorted((Counter(theirs) - Counter(ours)).elements(), reverse=True))),
           "nebcutter_erisim_tarihi": row["nebcutter_erisim_tarihi"], "giren_kisi": row["giren_kisi"]}
    pos_text = str(row.get("nebcutter_kesim_konumlari", "") or "").strip()
    if pos_text and pos_text.lower() != "nan":
        theirs_pos = to_digesttwin_positions(_ints(pos_text), str(row.get("nebcutter_konum_tanimi", "")).strip(),
                                             len(record.sequence), circular)
        ours_pos = [c.position for c in result.cut_sites]
        out.update({"digesttwin_konumlar": ";".join(map(str, ours_pos)), "nebcutter_konumlar_donusturulmus": ";".join(map(str, theirs_pos)),
                    "referans_konumlar": ";".join(map(str, theirs_pos)), "konum_tam_uyusma": ours_pos == theirs_pos})
    out["referans_durumu"] = "parça listesi" + (" + konum" if "konum_tam_uyusma" in out else "")
    out["sonuc"] = "uyuşuyor" if out["tam_uyusma"] and out.get("konum_tam_uyusma", True) else "uyuşmuyor"
    return out


def main(argv: list[str] | None = None) -> int:
    ap = parser(__doc__.splitlines()[0])
    ap.add_argument("--csv", type=Path, default=CSV, help="senaryo dosyası")
    args = ap.parse_args(argv)
    folder = out_dir(args, NAME)
    df = pd.read_csv(args.csv, dtype=str) if args.csv.exists() else pd.DataFrame(columns=REQUIRED)
    rows = complete_rows(df)
    if rows.empty:
        (folder / "comparison.csv").unlink(missing_ok=True)  # an old comparison must not look current
        waiting(folder, "Deney 1 — NEBcutter karşılaştırması",
                f"{args.csv.name} içinde dolu satır yok. Şablon ve sütun açıklamaları: data/EXPERIMENT_TEMPLATES.md.",
                {"senaryo_dosyasi": str(args.csv)})
        return 0
    results = pd.DataFrame([compare_row(r) for _, r in rows.iterrows()])
    (folder / "DURUM.md").unlink(missing_ok=True)  # stale "veri bekleniyor" note from an earlier run
    labels = "+".join(sorted(set(results["veri_etiketi"])))
    write_csv(results, folder / "comparison.csv", labels)
    counts = results["sonuc"].value_counts().to_dict()
    write_params(folder, "Deney 1 — NEB referanslarıyla karşılaştırma (NEBcutter + NEB haritaları)", {
        "senaryo_dosyasi": str(args.csv), "satir": len(results), "sonuc_sayilari": counts,
        "konum_tanimi": "DigestTwin: kesimden önceki son baz, 1 tabanlı (docs/ARCHITECTURE.md); NEB harita koordinatı "
                        "(üst iplikte kesim konumu) elle kontrolle aynı tanım (data/references/neb_harita_kesimleri.yaml)"}, labels,
        notes=["NEB haritaları yalnız 1–2 kez kesen enzimleri (ve bazılarında 'no sites' listesini) gösterir; "
               "haritada olmayan enzim 'referans yok' sayılır, kesim sayısı tahmin edilmez.",
               "λ haritası cI857ind1 Sam7 içindir; 37584 HindIII kesimi NC_001416.1'de yok: 'bilinen tür farkı'."])
    print(f"[{NAME}] {len(results)} senaryo; " + ", ".join(f"{k}: {v}" for k, v in counts.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
