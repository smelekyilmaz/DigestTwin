"""Write the digest test-case table to results/tab1_cases.csv.

Reads tests/fixtures/digest_cases.yaml (same source as tests/test_digest_cases.py),
runs every case through the real pipeline (parse_input -> digest) and records
input / expected / program output / passed. Encoded as UTF-8 with BOM so that
Excel shows Turkish characters correctly.

Run: .venv\\Scripts\\python.exe scripts\\export_cases.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from digesttwin.digest import digest  # noqa: E402
from digesttwin.exceptions import DigestTwinError  # noqa: E402
from digesttwin.sequence_io import parse_input  # noqa: E402

CASES_FILE = ROOT / "tests" / "fixtures" / "digest_cases.yaml"
OUT_FILE = ROOT / "results" / "tab1_cases.csv"
COLUMNS = [
    "id", "temel_durum", "baslik", "girdi", "topoloji", "enzimler",
    "beklenen", "program_ciktisi", "gecti", "hesap",
]


def _describe(sites: list[dict], fragments: list[int]) -> str:
    cut_text = "; ".join(f"{s['position']} ({'+'.join(s['enzymes'])})" for s in sites) or "yok"
    frag_text = ", ".join(str(f) for f in fragments) or "parça yok"
    return f"kesimler (i = kesimden önceki son baz, 1 tabanlı): {cut_text} | parçalar (bp): {frag_text}"


def evaluate_case(case: dict) -> dict[str, str]:
    """Run one case and return a CSV row."""
    expected_error = case.get("expected_error")
    if expected_error:
        expected_text = f"Hata: {expected_error}"
    else:
        exp = case["expected"]
        expected_text = _describe(exp["cut_sites"], exp["fragments"])
        if exp.get("warning"):
            expected_text += f" | uyarı: {exp['warning']}"

    try:
        record = parse_input(case["input"])
        result = digest(record.sequence, case["enzymes"], circular=case["circular"])
    except DigestTwinError as exc:
        output_text = f"Hata: {exc}"
        passed = bool(expected_error) and expected_error in str(exc)
    else:
        sites = [{"position": s.position, "enzymes": list(s.enzymes)} for s in result.cut_sites]
        output_text = _describe(sites, result.fragment_lengths)
        if result.warnings:
            output_text += " | uyarı: " + " ".join(result.warnings)
        if expected_error:
            passed = False
        else:
            exp = case["expected"]
            passed = (
                sites == exp["cut_sites"]
                and result.fragment_lengths == exp["fragments"]
                and all(f > 0 for f in result.fragment_lengths)
                and (not exp.get("warning") or any(exp["warning"] in w for w in result.warnings))
            )

    return {
        "id": case["id"],
        "temel_durum": "evet" if case.get("core") else "hayır (ek)",
        "baslik": case["title"],
        "girdi": case["input"].replace("\n", "\\n"),
        "topoloji": "halkasal" if case["circular"] else "doğrusal",
        "enzimler": ", ".join(case["enzymes"]),
        "beklenen": expected_text,
        "program_ciktisi": output_text,
        "gecti": "EVET" if passed else "HAYIR",
        "hesap": case["calculation"],
    }


def main() -> int:
    data = yaml.safe_load(CASES_FILE.read_text(encoding="utf-8"))
    rows = [evaluate_case(c) for c in data["cases"]]
    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with OUT_FILE.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    failed = [r["id"] for r in rows if r["gecti"] != "EVET"]
    print(f"{len(rows)} durum yazıldı -> {OUT_FILE.relative_to(ROOT)} (kaynak: {data['source']}, etiket: {data['label']})")
    print("Başarısız durum yok." if not failed else f"BAŞARISIZ: {', '.join(failed)}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
