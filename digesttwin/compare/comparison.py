"""Expected (Module 01 / GA) vs observed (Module 04, calibrated) comparison.

Combines band matching, the fuzzy score, the simple threshold score
(ablation baseline) and the expert rules. When data are insufficient no score
is produced and the reason is given.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import pandas as pd

from digesttwin.compare.expert import Context, ExpertResult, RuleBase, run_rules
from digesttwin.compare.fuzzy import FuzzyConfig, FuzzyResult, fuzzy_score, inputs_from, no_score, simple_threshold_score
from digesttwin.compare.matching import ExpectedBand, MatchResult, ObservedBand, expected_bands, match_bands
from digesttwin.digest import digest as run_digest
from digesttwin.exceptions import DigestTwinError
from digesttwin.image.analysis import RealGelAnalysis
from digesttwin.models import DNA_SOURCE_LABELS, DNA_SOURCE_UNKNOWN

STATUS_MATCHED = "eşleşti"
STATUS_MISSING = "eksik"
STATUS_EXTRA = "fazla"
STATUS_EXCLUDED = "karşılaştırma dışı"


@dataclass(frozen=True)
class Outcome:
    expected_source: str  # "Modül 01 seçimi" | "GA önerisi"
    enzymes: tuple[str, ...]
    fragments: tuple[int, ...]
    expected: tuple[ExpectedBand, ...]
    lane_name: str
    observed: tuple[ObservedBand, ...]
    match: MatchResult | None
    fuzzy: FuzzyResult
    simple_score: float | None
    expert: ExpertResult | None
    tolerance_pct: float
    data_label: str
    min_coverage: float = 0.5
    dna_source: str = DNA_SOURCE_UNKNOWN  # Module 01 "DNA kaynağı" (models.DNA_SOURCE_*)

    @property
    def dna_source_label(self) -> str:
        return DNA_SOURCE_LABELS.get(self.dna_source, self.dna_source)

    @property
    def total_expected(self) -> int:
        return len(self.expected)

    @property
    def coverage(self) -> float | None:
        """Comparable expected bands / all expected bands (None without matching)."""
        if self.match is None or not self.expected:
            return None
        return self.match.comparable_expected / len(self.expected)

    @property
    def coverage_warning(self) -> str | None:
        cov = self.coverage
        if cov is not None and self.fuzzy.score is not None and cov < self.min_coverage:
            return (f"Düşük kapsama: beklenen bantların yalnızca {self.match.comparable_expected}/{len(self.expected)} "
                    f"tanesi ({cov:.0%}) kalibrasyon aralığında ve karşılaştırılabildi (eşik {self.min_coverage:.0%}). "
                    "Puan kısmi kanıta dayanır.")
        return None

    def summary(self) -> dict:
        """JSON-ready summary (raw and rescaled score, coverage, inputs, rules)."""
        f = self.fuzzy
        m = self.match
        return {
            "beklenen_kaynak": self.expected_source, "enzimler": list(self.enzymes), "gozlenen_serit": self.lane_name,
            "veri_etiketi": self.data_label, "tolerans_yuzde": self.tolerance_pct, "dna_kaynagi": self.dna_source_label,
            "kapsama": {"karsilastirilabilir": None if m is None else m.comparable_expected,
                        "toplam_beklenen": len(self.expected), "oran": self.coverage, "esik": self.min_coverage,
                        "uyari": self.coverage_warning},
            "eslesme": None if m is None else {"eslesen": len(m.pairs), "eksik": len(m.missing), "fazla": len(m.extra),
                                               "oran": m.match_ratio, "ortalama_mutlak_hata_yuzde": m.mean_abs_error_pct},
            "uyum_puani": f.score, "ham_agirlik_merkezi": f.raw_score, "kategori": f.category, "neden": f.reason,
            "girdiler": None if f.inputs is None else f.inputs.as_dict(),
            "tetiklenen_kurallar": [{"id": r, "derece": d, "cikti": o} for r, d, o in f.fired],
            "basit_esik_puani": self.simple_score,
            "uzman": None if self.expert is None else {
                "mesaj": self.expert.message,
                "bulgular": [{"id": fd.rule.id, "ad": fd.rule.name, "olasi_aciklama": fd.rule.explanation,
                              "gozlem": fd.evidence, "sinirlilik": fd.rule.limitation, "kaynak": fd.rule.source,
                              "tur": fd.rule.kind, "duzey": fd.level, "not": fd.note} for fd in self.expert.findings],
                "pasif_kurallar": [{"id": rid, "neden": why} for rid, why in self.expert.inactive]},
        }

    def table(self) -> pd.DataFrame:
        """Expected–observed table (one row per band, all statuses)."""
        rows = []
        m = self.match
        if m is not None:
            for p in m.pairs:
                rows.append({"Durum": STATUS_MATCHED, "Beklenen bp": round(p.expected.bp),
                             "Beklenen parçalar": " + ".join(map(str, p.expected.members)),
                             "Gözlenen bp": round(p.observed.bp), "Gözlenen bant no": p.observed.number,
                             "% hata": round(p.error_pct, 2), "Not": "birlikte göç" if p.expected.comigrating else ""})
            for e in m.missing:
                rows.append({"Durum": STATUS_MISSING, "Beklenen bp": round(e.bp), "Beklenen parçalar": " + ".join(map(str, e.members)),
                             "Gözlenen bp": None, "Gözlenen bant no": None, "% hata": None,
                             "Not": "tolerans içinde gözlenen bant yok"})
            for o in m.extra:
                rows.append({"Durum": STATUS_EXTRA, "Beklenen bp": None, "Beklenen parçalar": "", "Gözlenen bp": round(o.bp),
                             "Gözlenen bant no": o.number, "% hata": None, "Not": "beklenmeyen bant"})
            for e in m.excluded_expected:
                rows.append({"Durum": STATUS_EXCLUDED, "Beklenen bp": round(e.bp), "Beklenen parçalar": " + ".join(map(str, e.members)),
                             "Gözlenen bp": None, "Gözlenen bant no": None, "% hata": None,
                             "Not": "kalibrasyon aralığı dışında; bu jelde ölçülemez"})
            for o in m.excluded_observed:
                rows.append({"Durum": STATUS_EXCLUDED, "Beklenen bp": None, "Beklenen parçalar": "", "Gözlenen bp": None,
                             "Gözlenen bant no": o.number, "% hata": None, "Not": f"bp yok ({o.status})"})
        return pd.DataFrame(rows, columns=["Durum", "Beklenen bp", "Beklenen parçalar", "Gözlenen bp", "Gözlenen bant no",
                                           "% hata", "Not"])


def observed_from(analysis: RealGelAnalysis, lane_index: int) -> list[ObservedBand]:
    out = []
    for number, band in enumerate(analysis.lane_bands(lane_index), start=1):
        bp, status = analysis.estimate(band)
        out.append(ObservedBand(bp, band.y, number, band.intensity, status))
    return out


def compare(*, fragments: Sequence[int], enzymes: Sequence[str], source: str, analysis: RealGelAnalysis,
            lane_index: int, fuzzy_cfg: FuzzyConfig, rules: RuleBase, comigration_threshold: float,
            tolerance_pct: float | None = None, sequence: str | None = None, circular: bool = False,
            methylation: Mapping[str, Mapping[str, str]] | None = None, dna_source: str = DNA_SOURCE_UNKNOWN) -> Outcome:
    """``sequence``/``circular`` (the DNA behind the expected fragments) and ``methylation`` (enzyme -> dam/dcm/cpg
    from config/enzymes.yaml) are needed by the sequence-aware expert rules (methylation, uncut DNA)."""
    tol = fuzzy_cfg.tolerance_pct if tolerance_pct is None else float(tolerance_pct)
    expected = expected_bands(fragments, comigration_threshold)
    observed = observed_from(analysis, lane_index)
    base = dict(expected_source=source, enzymes=tuple(enzymes), fragments=tuple(int(f) for f in fragments),
                expected=tuple(expected), lane_name=analysis.lanes[lane_index].name, observed=tuple(observed),
                tolerance_pct=tol, data_label=analysis.data_label, min_coverage=fuzzy_cfg.min_coverage, dna_source=dna_source)
    cal = analysis.calibration
    if cal is None:
        return Outcome(match=None, fuzzy=no_score(f"Puan hesaplanamadı: kalibrasyon yok ({analysis.calibration_note})"),
                       simple_score=None, expert=None, **base)
    if not expected:
        return Outcome(match=None, fuzzy=no_score("Puan hesaplanamadı: beklenen bant yok (ör. kesilmemiş halkasal DNA)."),
                       simple_score=None, expert=None, **base)
    match = match_bands(expected, observed, tol, (cal.bp_range[0], cal.bp_range[1]))
    reason = None
    if match.comparable_expected == 0:
        reason = ("Puan hesaplanamadı: karşılaştırılabilir beklenen bant yok (kapsama 0: beklenen bantların hepsi "
                  "kalibrasyon aralığı dışında).")
    elif not any(o.bp is not None for o in observed):
        reason = "Puan hesaplanamadı: seçilen şeritte kalibre edilmiş (bp'si olan) gözlenen bant yok."
    if reason:
        return Outcome(match=match, fuzzy=no_score(reason), simple_score=None, expert=None, **base)
    inputs = inputs_from(match.match_ratio, match.mean_abs_error_pct, len(match.extra), fuzzy_cfg)
    dig = None
    if sequence:
        try:
            dig = run_digest(sequence, list(enzymes), circular)
        except DigestTwinError:
            dig = None
    ctx = Context(match, cal, sequence=sequence, circular=circular, digest=dig, methylation=dict(methylation or {}),
                  dna_source=dna_source)
    return Outcome(match=match, fuzzy=fuzzy_score(inputs, fuzzy_cfg), simple_score=simple_threshold_score(inputs, fuzzy_cfg),
                   expert=run_rules(rules, ctx), **base)
