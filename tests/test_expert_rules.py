"""Project rule base (config/expert_rules.yaml, Merve 2026-12-08): each rule fires on its condition and stays quiet
otherwise. Sequences are SYNTHETIC and hand-built (filler "ACGT" has no GATC, CC(A/T)GG or catalogue site)."""

from __future__ import annotations

import pytest
from Bio import Restriction
from Bio.Seq import Seq

from digesttwin.compare.expert import Context, load_rules, run_rules
from digesttwin.compare.matching import ObservedBand, expected_bands, match_bands
from digesttwin.digest import digest
from digesttwin.enzymes import load_catalog
from digesttwin.image.calibration import fit_calibration
from digesttwin.methylation import DAM, DCM, is_sensitive, overlapping_motifs, site_start

RULES = load_rules()
METH = {e.name: e.methylation_map for e in load_catalog().enzymes}
EXP = [3000, 2000, 1000]


def _fill(n: int) -> str:
    return ("ACGT" * (n // 4 + 1))[:n]


def _fired(observed_bp: list[float], expected=EXP, **ctx) -> dict[str, str]:
    obs = [ObservedBand(bp, i, i) for i, bp in enumerate(observed_bp, start=1)]
    match = match_bands(expected_bands(expected, 0.02), obs, ctx.pop("tol", 10))
    return {f.rule.id: f.evidence for f in run_rules(RULES, Context(match, ctx.pop("cal", None), **ctx)).findings}


# --- K1 / K2 / K3: position of the extra band ------------------------------------------------------------------

def test_k1_partial_digest_extra_between() -> None:
    assert "1 500" in _fired([3000, 2000, 1000, 1500])["K1"]
    assert "K1" not in _fired([3000, 2000, 1000])


def test_k2_star_activity_extra_below_with_expected_seen() -> None:
    assert "400" in _fired([3000, 2000, 1000, 400])["K2"]
    assert "K2" not in _fired([3000, 400])  # only 1/3 of expected bands seen (< 0.8)
    assert "K2" not in _fired([3000, 2000, 1000, 1500])  # extra band not below the smallest


def test_k3_extra_above_largest() -> None:
    assert "5 000" in _fired([5000, 3000, 2000, 1000])["K3"]
    assert "K3" not in _fired([3000, 2000, 1000, 1500])


# --- K4: Dam/Dcm overlap computed from the sequence -------------------------------------------------------------

def _xbai(seq: str) -> dict[str, str]:
    d = digest(seq, ["XbaI"], False)
    big, small = max(d.fragment_lengths), min(d.fragment_lengths)
    return _fired([big], expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH)  # small band missing


def test_k4_fires_when_xbai_site_overlaps_gatc() -> None:
    seq = _fill(500) + "TCTAGATC" + _fill(1000)  # TCTAGA at 501–506, GATC at 505–508
    fired = _xbai(seq)
    assert "K4" in fired and "GATC (Dam)" in fired["K4"] and "505" in fired["K4"] and "501–506" in fired["K4"]


def test_k4_quiet_when_xbai_site_has_no_gatc() -> None:
    seq = _fill(500) + "TCTAGAAA" + _fill(1000)
    assert "K4" not in _xbai(seq)


def test_k4_quiet_for_insensitive_or_unknown_enzyme() -> None:
    seq = _fill(500) + "AAGCTTGATC" + _fill(1000)  # HindIII is not Dam-sensitive (catalogue)
    d = digest(seq, ["HindIII"], False)
    assert "K4" not in _fired([max(d.fragment_lengths)], expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH)
    assert is_sensitive(METH["EcoRI"], DAM) is None  # TODO in the catalogue: unknown, never "sensitive"


@pytest.mark.parametrize("name", ["XbaI", "SmaI", "PstI", "KpnI", "NotI", "HindIII"])
def test_site_start_matches_bio_restriction(name: str) -> None:
    enz = getattr(Restriction, name)
    seq = _fill(40) + str(enz.site) + _fill(40)
    cut = digest(seq, [name], False).cut_sites[0].position
    assert site_start(name, cut, len(seq), False) == 41  # the site was placed at 41
    assert enz.search(Seq(seq), linear=True)[0] == cut + 1


def test_overlap_dcm_and_circular_wrap() -> None:
    seq = _fill(20) + "CCTGGTACC" + _fill(20)  # KpnI GGTACC at 24–29, Dcm CCTGG at 21–25
    assert overlapping_motifs(seq, False, 24, 6, DCM) == [21]
    circ = "TC" + _fill(30) + "TCTAGA"  # site ends at the last base; ...GA | TC... : GATC across the origin
    n = len(circ)
    assert overlapping_motifs(circ, True, n - 5, 6, DAM) == [n - 1]
    assert overlapping_motifs(circ, False, n - 6, 6, DAM) == []  # linear: no wrap


# --- K4b / K5 / K6 / K9 -----------------------------------------------------------------------------------------

def test_k4b_cpg_sensitive_cutter_of_missing_band() -> None:
    seq = _fill(500) + "CCCGGG" + _fill(1000)
    d = digest(seq, ["SmaI"], False)  # SmaI: CpG "engellenir"
    fired = _fired([max(d.fragment_lengths)], expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH)
    assert "SmaI" in fired["K4b"]
    seq2 = _fill(500) + "AAGCTT" + _fill(1000)
    d2 = digest(seq2, ["HindIII"], False)
    assert "K4b" not in _fired([max(d2.fragment_lengths)], expected=d2.fragment_lengths, sequence=seq2, digest=d2,
                               methylation=METH)


def test_k5_single_band_at_uncut_length() -> None:
    seq = _fill(500) + "TCTAGA" + _fill(1494)  # 2 000 bp, one XbaI cut -> 501 + 1499
    d = digest(seq, ["XbaI"], False)
    assert "2 000" in _fired([1990], expected=d.fragment_lengths, sequence=seq, digest=d)["K5"]
    assert "K5" not in _fired([1499], expected=d.fragment_lengths, sequence=seq, digest=d)  # cut band, not uncut
    assert "K5" not in _fired([1990, 501], expected=d.fragment_lengths, sequence=seq, digest=d)  # two bands


def test_k6_circular_extra_band() -> None:
    assert "halkasal" in _fired([3000, 2000, 1000, 1500], circular=True)["K6"]
    assert "K6" not in _fired([3000, 2000, 1000, 1500], circular=False)
    assert "K6" not in _fired([3000, 2000, 1000], circular=True)


def test_k9_model_rule_on_calibration_error() -> None:
    poor = fit_calibration([(10.0, 10000), (20.0, 1000), (30.0, 150), (40.0, 100)])
    good = fit_calibration([(10.0, 10000), (20.0, 5000), (30.0, 2500), (40.0, 1250)])
    assert "LOO" in _fired([3000, 2000, 1000], cal=poor)["K9"]
    assert "K9" not in _fired([3000, 2000, 1000], cal=good)
    assert next(r for r in RULES.active if r.id == "K9").kind == "model kuralı (DigestTwin yöntemi)"


def test_k7_k8_stay_passive() -> None:
    fired = _fired([3300, 2200, 1100])  # systematic +10 %: would fire K7 if it were active
    assert "K7" not in fired and "K8" not in fired
