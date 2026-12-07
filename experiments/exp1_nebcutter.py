"""Deney 1 — DigestTwin vs NEBcutter (template-driven).

Reads data/exp1_scenarios.csv (filled by hand from NEBcutter; see
data/EXPERIMENT_TEMPLATES.md). For each complete row the DNA is digested with
DigestTwin and compared with the NEBcutter fragment list (and, when given,
cut positions converted to DigestTwin's definition: last base before the cut,
1-based; docs/ARCHITECTURE.md). Without filled rows: "veri bekleniyor".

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
DEFINITIONS = {"onceki_baz_1": 0, "sonraki_baz_1": -1}  # offset to DigestTwin's "last base before the cut"


def _ints(text: object) -> list[int]:
    return [int(float(v)) for v in str(text).replace(",", ";").split(";") if str(v).strip()]


def complete_rows(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    filled = df[list(REQUIRED)].fillna("").astype(str).apply(lambda c: c.str.strip() != "")
    return df[filled.all(axis=1)]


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


def compare_row(row: pd.Series) -> dict:
    path = ROOT / "data" / "sequences" / str(row["dna_dosyasi"]).strip()
    record = load_fasta(path)
    registered = {e.file.resolve() for e in load_sequence_registry(ROOT / "data" / "sequences" / "sequences.yaml")}
    label = LABEL_REFERENCE if path.resolve() in registered else "kullanıcı girdisi"
    circular = str(row["topoloji"]).strip().lower().startswith("halka")
    enzymes = [e.strip() for e in str(row["enzimler"]).split(";") if e.strip()]
    result = digest(record.sequence, enzymes, circular)
    ours, theirs = sorted(result.fragment_lengths, reverse=True), sorted(_ints(row["nebcutter_parcalar"]), reverse=True)
    common = sum((Counter(ours) & Counter(theirs)).values())
    out = {"senaryo": row["senaryo"], "veri_etiketi": label, "dna": record.name, "uzunluk": len(record.sequence),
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
                    "konum_tam_uyusma": ours_pos == theirs_pos})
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
    write_params(folder, "Deney 1 — NEBcutter karşılaştırması", {
        "senaryo_dosyasi": str(args.csv), "satir": len(results),
        "konum_tanimi": "DigestTwin: kesimden önceki son baz, 1 tabanlı (docs/ARCHITECTURE.md)"}, labels)
    print(f"[{NAME}] {len(results)} senaryo; tam uyuşma {int(results['tam_uyusma'].sum())}/{len(results)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
