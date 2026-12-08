"""Deney 5 — End to end: real labelled gel + known DNA/enzymes → Module 05 comparison.

Reads data/exp5_cases.csv (see data/EXPERIMENT_TEMPLATES.md); the expert
assessment column is filled by hand. Until real cases exist the script runs
ONE SYNTHETIC demonstration (labelled "sentetik — makale bulgusu değil") to
show that the flow works, and reports that real data are awaited.

    python -m experiments.exp5_end_to_end --seed 0
"""

from __future__ import annotations

import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd  # noqa: E402

from digesttwin.compare.comparison import compare  # noqa: E402
from digesttwin.compare.expert import load_rules  # noqa: E402
from digesttwin.compare.fuzzy import load_fuzzy_config  # noqa: E402
from digesttwin.compare.report import collect, to_html  # noqa: E402
from digesttwin.digest import digest  # noqa: E402
from digesttwin.gel.ladders import load_ladders  # noqa: E402
from digesttwin.gel.virtual_gel import load_gel_settings  # noqa: E402
from digesttwin.image.labels import parse_label  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from digesttwin.image.synthetic import SyntheticSettings, generate, load_test_ladder  # noqa: E402
from digesttwin.models import SequenceRecord  # noqa: E402
from digesttwin.enzymes import load_catalog  # noqa: E402
from digesttwin.sequence_io import load_fasta  # noqa: E402
from experiments.common import LABEL_REAL, ROOT, WAITING, out_dir, parser, write_csv, write_params  # noqa: E402
from experiments.gel_common import measure  # noqa: E402

NAME = "exp5"
CSV = ROOT / "data" / "exp5_cases.csv"
REQUIRED = ("vaka", "goruntu", "etiket_dosyasi", "dna_dosyasi", "enzimler", "topoloji", "serit_adi")
SYNTHETIC_TAG = "sentetik — makale bulgusu değil"


def run_case(case: str, png: bytes, image_name: str, label, record: SequenceRecord, enzymes: list[str], circular: bool,
             ladder, lane_name: str, folder: Path, expert_note: str = "", assessor: str = "") -> dict:
    cfg, gel_cfg = load_image_config(), load_gel_settings()[0]
    d = digest(record.sequence, enzymes, circular)
    m = measure(png, image_name, label, ladder, cfg)
    analysis = m.analysis
    pairs = dict(analysis.evaluation.lane_pairs) if analysis.evaluation else {}
    label_index = next((i for i, lane in enumerate(label.lanes) if lane.name == lane_name), None)
    lane_index = pairs.get(label_index) if label_index is not None else None
    base = {"vaka": case, "veri_etiketi": label.label, "dna": record.name, "enzimler": "+".join(enzymes),
            "goruntu": image_name, "merdiven": ladder.name if ladder else None, "uzman_degerlendirmesi": expert_note,
            "degerlendiren": assessor}
    if lane_index is None:
        return {**base, "puan": None, "neden": f"'{lane_name}' şeridi görüntüde bulunamadı."}
    out = compare(fragments=d.fragment_lengths, enzymes=enzymes, source="Modül 01 seçimi", analysis=analysis,
                  lane_index=lane_index, fuzzy_cfg=load_fuzzy_config(), rules=load_rules(),
                  comigration_threshold=gel_cfg.comigration_log10_threshold, sequence=record.sequence, circular=circular,
                  methylation={e.name: e.methylation_map for e in load_catalog().enzymes})
    (folder / f"rapor_{case}.html").write_text(to_html(collect(analysis_id=case, record=record, circular=circular, digest=d,
                                                                real=analysis, outcome=out)), encoding="utf-8")
    m_ = out.match
    return {**base, "puan": out.fuzzy.score, "ham": out.fuzzy.raw_score, "kategori": out.fuzzy.category, "neden": out.fuzzy.reason,
            "basit_esik_puan": out.simple_score, "kapsama": out.coverage,
            "eslesen": None if m_ is None else len(m_.pairs), "eksik": None if m_ is None else len(m_.missing),
            "fazla": None if m_ is None else len(m_.extra), "R2": analysis.calibration.r2 if analysis.calibration else None,
            "uzman_mesaji": out.expert.message if out.expert else None}


def synthetic_demo(seed: int, folder: Path) -> dict:
    bases = ["A"] * 6000  # synthetic DNA: two XbaI sites -> 800 / 1500 / 3700 bp
    for pos in (800, 2300):
        bases[pos - 1:pos + 5] = list("TCTAGA")
    record = SequenceRecord("sentetik_6kb_XbaI", "".join(bases), "sentetik")
    d = digest(record.sequence, ["XbaI"], False)
    gel = generate(SyntheticSettings(seed=seed, noise_sd=0.03, blur_sigma=1.2, gradient=0.10),
                   lanes=[("Örnek", tuple(d.fragment_lengths))], cfg=load_gel_settings()[0], dna=record.name, enzymes=("XbaI",))
    row = run_case("sentetik_demo", gel.png, gel.name, gel.label, record, ["XbaI"], False, load_test_ladder(), "Örnek", folder)
    return {**row, "veri_etiketi": SYNTHETIC_TAG}


def main(argv: list[str] | None = None) -> int:
    ap = parser(__doc__.splitlines()[0])
    ap.add_argument("--csv", type=Path, default=CSV)
    args = ap.parse_args(argv)
    folder = out_dir(args, NAME)
    df = pd.read_csv(args.csv, dtype=str) if args.csv.exists() else pd.DataFrame(columns=REQUIRED)
    if not df.empty:
        df = df[df[list(REQUIRED)].fillna("").astype(str).apply(lambda c: c.str.strip() != "").all(axis=1)]
    rows, notes = [], []
    ladders = load_ladders()
    for _, r in df.iterrows():
        label = parse_label((ROOT / "data" / "gels" / r["etiket_dosyasi"]).read_text(encoding="utf-8"))
        if label.label != LABEL_REAL:
            notes.append(f"{r['vaka']}: etiket 'gerçek' değil, atlandı.")
            continue
        image = ROOT / "data" / "gels" / r["goruntu"]
        record = load_fasta(ROOT / "data" / "sequences" / r["dna_dosyasi"])
        rows.append(run_case(r["vaka"], image.read_bytes(), image.name, label, record,
                             [e.strip() for e in r["enzimler"].split(";") if e.strip()],
                             r["topoloji"].strip().lower().startswith("halka"), ladders.get(label.ladder), r["serit_adi"], folder,
                             str(r.get("uzman_degerlendirmesi") or ""), str(r.get("degerlendiren") or "")))
    if not rows:
        notes.append(f"Gerçek vaka yok ({args.csv.name}): {WAITING}. Akışın çalıştığını göstermek için tek bir SENTETİK örnek "
                     f"işlendi ({SYNTHETIC_TAG}).")
        rows.append(synthetic_demo(args.seed, folder))
        label = SYNTHETIC_TAG
    else:
        label = LABEL_REAL
    write_csv(pd.DataFrame(rows), folder / "cases.csv", label)
    write_params(folder, "Deney 5 — uçtan uca", {"seed": args.seed, "vaka_dosyasi": str(args.csv), "vaka_sayisi": len(rows)},
                 label, notes=notes + ["uzman_degerlendirmesi sütunu elle doldurulur."])
    print(f"[{NAME}] bitti: {folder}. " + " ".join(notes))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
