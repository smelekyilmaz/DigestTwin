"""Expert rules, report safety and the end-to-end chain 01 → 03 lanes → synthetic gel (04) → 05.

The gel images here are SYNTHETIC (Stage 3 model) with the TEST LADDER (fake
values). Expert rules come from tests/fixtures/test_rules.yaml ("sadece
test"); the explanation texts are not biological claims.
"""

from __future__ import annotations

import re
from dataclasses import replace
from pathlib import Path

import pytest

from digesttwin.compare.comparison import compare
from digesttwin.compare.expert import NONE_FIRED, WAITING, Context, load_rules, run_rules
from digesttwin.compare.fuzzy import load_fuzzy_config
from digesttwin.compare.matching import ObservedBand, expected_bands, match_bands
from digesttwin.compare.report import MISSING, collect, to_html, to_markdown
from digesttwin.digest import digest
from digesttwin.gel.virtual_gel import load_gel_settings
from digesttwin.image.analysis import analyse
from digesttwin.image.bands import detect_bands
from digesttwin.image.calibration import fit_calibration
from digesttwin.image.lanes import detect_lanes
from digesttwin.image.loader import load_image
from digesttwin.image.preprocess import preprocess
from digesttwin.image.synthetic import SyntheticSettings, generate, load_test_ladder
from digesttwin.models import SequenceRecord
from tests.image_helpers import CFG as IMAGE_CFG

ROOT = Path(__file__).resolve().parents[1]
TEST_RULES = load_rules(ROOT / "tests" / "fixtures" / "test_rules.yaml")
FUZZY = load_fuzzy_config()
GEL_CFG, _ = load_gel_settings()


def _seq() -> str:
    bases = ["A"] * 6000  # poly-A + two XbaI sites -> 800 / 1500 / 3700 bp (synthetic)
    for pos in (800, 2300):
        bases[pos - 1:pos + 5] = list("TCTAGA")
    return "".join(bases)


def _analysis(lane_fragments, seed: int = 3):
    gel = generate(SyntheticSettings(seed=seed, **IMAGE_CFG.presets["orta"]), lanes=[("01", tuple(lane_fragments))], cfg=GEL_CFG)
    image = load_image(gel.png, gel.name)
    processed = preprocess(image.gray, IMAGE_CFG.preprocess)
    lanes = [replace(lane, is_ladder=(i == 0)) for i, lane in enumerate(detect_lanes(processed.image, IMAGE_CFG.lanes).lanes)]
    bands = detect_bands(processed.image, lanes, IMAGE_CFG.bands, processed.gel_region)
    return analyse(image_name=gel.name, image_sha=image.sha256, processed=processed, lanes=lanes, bands=bands,
                   ladder=load_test_ladder(), mapping=None, label=gel.label, tolerance_px=IMAGE_CFG.tolerance_px)


def _compare(fragments, analysis, rules=TEST_RULES):
    return compare(fragments=fragments, enzymes=("XbaI",), source="Modül 01 seçimi", analysis=analysis, lane_index=1,
                   fuzzy_cfg=FUZZY, rules=rules, comigration_threshold=GEL_CFG.comigration_log10_threshold)


# --- expert system -------------------------------------------------------------

def test_rule_activation_rules() -> None:
    assert [r.id for r in TEST_RULES.active] == ["T1", "T2", "T3", "T4", "T5"]
    inactive = dict(TEST_RULES.inactive)
    assert "TODO" in inactive["T6"]  # source TODO -> not active
    assert "bilinmeyen" in inactive["T7"]  # injected code string is just an unknown name


def test_project_rule_base_is_filled(tmp_path: Path) -> None:
    rules = load_rules()  # DigestTwin team, 2026-12-08
    assert [r.id for r in rules.active] == ["K1", "K2", "K3", "K4", "K4b", "K5", "K6", "K7", "K8a", "K8b", "K9"]
    assert rules.inactive == ()
    assert all(r.source and ("erişim 2026-12-08, kontrol: DigestTwin ekibi" in r.source or r.kind) for r in rules.active)
    match = match_bands(expected_bands([1000], 0.02), [ObservedBand(1000, 1, 1)], 10)
    assert run_rules(rules, Context(match, None)).message != WAITING
    (tmp_path / "empty.yaml").write_text("rules: []\n", encoding="utf-8")
    assert run_rules(load_rules(tmp_path / "empty.yaml"), Context(match, None)).message == WAITING  # empty rule base


def test_rules_fire_on_their_conditions() -> None:
    cal = fit_calibration([(10.0, 10000), (20.0, 1000), (30.0, 150), (40.0, 100)])  # poor fit on purpose
    exp = expected_bands([3000, 2000, 1040, 1000, 500], 0.02)
    obs = [ObservedBand(3200, 1, 1), ObservedBand(2150, 2, 2), ObservedBand(1080, 3, 3), ObservedBand(250, 4, 4)]
    result = run_rules(TEST_RULES, Context(match_bands(exp, obs, 10), cal))
    fired = {f.rule.id: f.evidence for f in result.findings}
    assert set(fired) == {"T1", "T2", "T3", "T4", "T5"}, fired
    assert "500" in fired["T1"] and "250" in fired["T2"] and "1040 + 1000" in fired["T4"]


def test_no_rule_fired_is_stated() -> None:
    match = match_bands(expected_bands([1000], 0.02), [ObservedBand(1000, 1, 1)], 10)
    result = run_rules(TEST_RULES, Context(match, None))
    assert result.findings == () and result.message == NONE_FIRED


def test_no_eval_or_exec_in_package() -> None:
    for path in (ROOT / "digesttwin").rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        assert not re.search(r"\b(eval|exec)\s*\(", text), path


# --- report ------------------------------------------------------------------

def test_report_escapes_user_input_and_marks_missing_sections() -> None:
    evil = '<script>alert("x")</script>'
    record = SequenceRecord(evil, "ACGT" * 10, "kullanıcı girdisi")
    report = collect(analysis_id="test", record=record, circular=False)
    page = to_html(report)
    assert "<script" not in page and "&lt;script&gt;" in page
    assert "http" not in page.replace('lang="tr"', "")  # no external resource
    md = to_markdown(report)
    assert "<script" not in md and "&lt;script&gt;" in md
    assert MISSING in page and MISSING in md
    for title in ("Analiz kimliği ve tarihi", "Uygulama sürümü", "DNA bilgisi", "Enzimler", "Kesimler", "Teorik parçalar (Modül 01)",
                  "GA sonucu", "Sanal jel", "Gerçek jel analizi", "Kalibrasyon", "Beklenen–gözlenen tablosu", "Eşleşme",
                  "Uyum puanı", "Uzman sistem açıklamaları", "Parametreler", "Sınırlılıklar", "Kaynaklar"):
        assert f"<h2>{title}</h2>" in page, title


# --- end to end ----------------------------------------------------------------

def test_end_to_end_synthetic_match_is_high() -> None:
    d = digest(_seq(), ["XbaI"], False)
    assert d.fragment_lengths == [800, 1500, 3700]
    analysis = _analysis(d.fragment_lengths)
    assert analysis.calibration is not None and analysis.calibration.r2 > 0.999
    out = _compare(d.fragment_lengths, analysis)
    assert len(out.match.pairs) == 3 and not out.match.missing and not out.match.extra
    assert out.fuzzy.score >= 85 and out.fuzzy.category == "çok iyi uyum"
    assert out.expert.message == NONE_FIRED and out.data_label == "sentetik"
    assert out.coverage == 1.0 and out.coverage_warning is None
    summary = out.summary()
    assert summary["uyum_puani"] == out.fuzzy.score and summary["ham_agirlik_merkezi"] == out.fuzzy.raw_score
    assert summary["kapsama"]["oran"] == 1.0
    page = to_html(collect(analysis_id="e2e", digest=d, real=analysis, outcome=out))
    assert "çok iyi uyum" in page and "TEST MERDİVENİ — gerçek değil" in page


def test_end_to_end_missing_and_extra_band() -> None:
    d = digest(_seq(), ["XbaI"], False)
    analysis = _analysis((3700, 1500, 300))  # gel shows 300 instead of 800
    out = _compare(d.fragment_lengths, analysis)
    assert len(out.match.pairs) == 2 and len(out.match.missing) == 1 and len(out.match.extra) == 1
    assert out.fuzzy.score < 85
    assert {f.rule.id for f in out.expert.findings} >= {"T1", "T2"}


def test_low_coverage_gives_score_with_warning() -> None:
    analysis = _analysis((3700, 1500, 800))
    out = _compare([20000, 15000, 3700, 50], analysis)  # only 3700 is inside the test ladder range (1/4)
    assert out.coverage == pytest.approx(0.25)
    assert out.fuzzy.score is not None and "Düşük kapsama" in out.coverage_warning
    assert out.summary()["kapsama"]["uyari"] == out.coverage_warning
    page = to_html(collect(analysis_id="cov", real=analysis, outcome=out))
    assert "Düşük kapsama" in page and "Kapsama: 1/4" in page and "Ham ağırlık merkezi" in page


@pytest.mark.parametrize("case", ["no_calibration", "uncut", "out_of_range"])
def test_insufficient_data_gives_no_score(case: str) -> None:
    analysis = _analysis((3700, 1500, 800))
    fragments = [800, 1500, 3700]
    if case == "no_calibration":
        analysis = replace(analysis, calibration=None)
    elif case == "uncut":
        fragments = []
    else:
        fragments = [20000, 50]
    out = _compare(fragments, analysis)
    assert out.fuzzy.score is None and out.fuzzy.reason.startswith("Puan hesaplanamadı")
    if case == "out_of_range":
        assert out.coverage == 0.0 and "kapsama 0" in out.fuzzy.reason and out.coverage_warning is None
    assert out.simple_score is None and out.expert is None


def test_k8b_fires_in_the_real_pipeline_synthetic_example() -> None:
    """SYNTHETIC example (outside the demo): expected 3000 / 1060 / 1000 bp, the gel shows 3000 and ~1030 bp.

    Module 05 defaults: grouping at the gel.yaml threshold (0.02) and the fuzzy.yaml tolerance (10 %).
    1000 vs 1060: |Δlog10| = 0.0253, so they stay separate expected bands; one is missing -> K8b (project rules)."""
    out = _compare([3000, 1060, 1000], _analysis((3000, 1030)), rules=load_rules())
    assert len(out.match.missing) == 1 and len(out.match.pairs) == 2
    ids = [f.rule.id for f in out.expert.explanations]
    assert ids and ids[0] == "K8b", ids
    page = to_html(collect(analysis_id="k8b", real=_analysis((3000, 1030)), outcome=out))
    # UI part 5: the report shows rule names; the codes are listed under "Teknik ayrıntılar"
    assert "Eksik bant – yakın parça" in page and "K8b — Eksik bant – yakın parça (açıklama)" in page
    merged = _compare([3000, 1020, 1000], _analysis((3000, 1010)), rules=load_rules())  # 0.0086 < 0.02: merged
    assert [f.rule.id for f in merged.expert.info] == ["K8a"] and merged.expert.message == NONE_FIRED
    merged_page = to_html(collect(analysis_id="k8a", real=_analysis((3000, 1010)), outcome=merged))
    assert "Bilgi notu (" in merged_page and "K8a — " in merged_page and "(bilgi notu)" in merged_page
