"""Project rule base (config/expert_rules.yaml, DigestTwin team 2026-12-08): each rule fires on its condition and stays quiet
otherwise. Sequences are SYNTHETIC and hand-built (filler "ACGT" has no GATC, CC(A/T)GG or catalogue site)."""

from __future__ import annotations

import pytest
from Bio import Restriction
from Bio.Seq import Seq

from digesttwin.compare.expert import (
    LEVEL_FULL,
    LEVEL_INFO,
    LEVEL_LOWER,
    LEVEL_NOTE,
    NONE_FIRED,
    Context,
    load_rules,
    run_rules,
)
from digesttwin.compare.matching import ObservedBand, expected_bands, match_bands
from digesttwin.digest import digest
from digesttwin.enzymes import load_catalog
from digesttwin.image.calibration import fit_calibration
from digesttwin.methylation import (
    CLASS_NOT,
    CLASS_PARTIAL,
    CLASS_SENSITIVE,
    CPG,
    DAM,
    DCM,
    is_sensitive,
    overlapping_motifs,
    sensitivity_class,
    site_start,
)
from digesttwin.models import DNA_SOURCE_BACTERIAL, DNA_SOURCE_EUKARYOTIC, DNA_SOURCE_UNKNOWN, DNA_SOURCE_UNKNOWN_SYNTHETIC

RULES = load_rules()
METH = {e.name: e.methylation_map for e in load_catalog().enzymes}
EXP = [3000, 2000, 1000]


def _fill(n: int) -> str:
    return ("ACGT" * (n // 4 + 1))[:n]


def _result(observed_bp: list[float], expected=EXP, grouping: float = 0.02, **ctx):
    obs = [ObservedBand(bp, i, i) for i, bp in enumerate(observed_bp, start=1)]
    match = match_bands(expected_bands(expected, grouping), obs, ctx.pop("tol", 10))
    return run_rules(RULES, Context(match, ctx.pop("cal", None), **ctx))


def _fired(observed_bp: list[float], expected=EXP, **ctx) -> dict[str, str]:
    """Rules shown as full explanations (not notes)."""
    return {f.rule.id: f.evidence for f in _result(observed_bp, expected, **ctx).explanations}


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
    assert is_sensitive(METH["EcoRI"], DAM) is False and is_sensitive({"dam": "TODO: x"}, DAM) is None  # TODO = unknown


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

def test_k4b_cpg_sensitive_cutter_of_missing_band_eukaryotic() -> None:
    seq = _fill(500) + "CCCGGG" + _fill(1000)
    d = digest(seq, ["SmaI"], False)  # SmaI: CpG "engellenir"
    fired = _fired([max(d.fragment_lengths)], expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH,
                   dna_source=DNA_SOURCE_EUKARYOTIC)
    assert "SmaI" in fired["K4b"] and CLASS_SENSITIVE in fired["K4b"]
    seq2 = _fill(500) + "AAGCTT" + _fill(1000)
    d2 = digest(seq2, ["HindIII"], False)
    assert "K4b" not in _fired([max(d2.fragment_lengths)], expected=d2.fragment_lengths, sequence=seq2, digest=d2,
                               methylation=METH, dna_source=DNA_SOURCE_EUKARYOTIC)


def test_ecori_scol_is_partial_not_blocked() -> None:
    assert sensitivity_class(METH["EcoRI"], CPG) == CLASS_PARTIAL and sensitivity_class(METH["SmaI"], CPG) == CLASS_SENSITIVE
    assert sensitivity_class(METH["XhoI"], DAM) == CLASS_NOT and sensitivity_class(METH["XhoI"], DCM) == CLASS_NOT
    seq = _fill(500) + "GAATTC" + _fill(1000)
    d = digest(seq, ["EcoRI"], False)
    fired = _fired([max(d.fragment_lengths)], expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH,
                   dna_source=DNA_SOURCE_EUKARYOTIC)
    assert CLASS_PARTIAL in fired["K4b"]


# --- DNA source switches K4 / K4b -----------------------------------------------------------------------------

def _gatc_and_cpg(source: str):
    """XbaI site overlapping GATC (K4) and a SmaI site (K4b); the XbaI|SmaI middle fragment (1 002 bp) is missing."""
    seq = _fill(500) + "TCTAGATC" + _fill(992) + "CCCGGG" + _fill(1500)
    d = digest(seq, ["XbaI", "SmaI"], False)
    assert d.fragment_lengths == [501, 1002, 1503]
    observed = [501, 1503]
    return _result(observed, expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH, dna_source=source)


@pytest.mark.parametrize("source, k4, k4b", [
    (DNA_SOURCE_BACTERIAL, LEVEL_FULL, None),  # Dam/Dcm shown; CpG hidden
    (DNA_SOURCE_UNKNOWN, LEVEL_FULL, LEVEL_NOTE),  # CpG as a one-line note
    (DNA_SOURCE_UNKNOWN_SYNTHETIC, LEVEL_FULL, LEVEL_NOTE),  # demo data counts as unknown
    (DNA_SOURCE_EUKARYOTIC, None, LEVEL_FULL),  # Dam/Dcm (bacterial) hidden; CpG explanation
])
def test_dna_source_switches_methylation_rules(source: str, k4: str | None, k4b: str | None) -> None:
    levels = {f.rule.id: f.level for f in _gatc_and_cpg(source).findings}
    assert levels.get("K4") == k4 and levels.get("K4b") == k4b, levels
    notes = [f for f in _gatc_and_cpg(source).notes]
    if k4b == LEVEL_NOTE:
        assert notes[0].note == "DNA ökaryotik kaynaklıysa CpG metilasyonu da olası."


def test_k5_single_band_at_uncut_length() -> None:
    seq = _fill(500) + "TCTAGA" + _fill(1494)  # 2 000 bp, one XbaI cut -> 501 + 1499
    d = digest(seq, ["XbaI"], False)
    assert "2 000" in _fired([1990], expected=d.fragment_lengths, sequence=seq, digest=d)["K5"]
    assert "K5" not in _fired([1499], expected=d.fragment_lengths, sequence=seq, digest=d)  # cut band, not uncut
    assert "K5" not in _fired([1990, 501], expected=d.fragment_lengths, sequence=seq, digest=d)  # two bands


def test_k5_linear_one_cut_single_full_length_band_fires() -> None:
    seq = _fill(500) + "TCTAGA" + _fill(1494)  # 2 000 bp linear, one XbaI cut -> 2 fragments expected
    d = digest(seq, ["XbaI"], False)
    assert d.fragment_lengths == [501, 1499]
    assert "K5" in _fired([1995], expected=d.fragment_lengths, sequence=seq, circular=False, digest=d)


def test_k5_circular_one_cut_full_length_band_is_the_expected_result() -> None:
    seq = _fill(500) + "TCTAGA" + _fill(1494)  # 2 000 bp circular, one XbaI cut -> one linear 2 000 bp fragment
    d = digest(seq, ["XbaI"], True)
    assert d.fragment_lengths == [2000]
    result = _result([1995], expected=d.fragment_lengths, sequence=seq, circular=True, digest=d)
    assert "K5" not in {f.rule.id for f in result.findings}
    assert (len(result.findings), len(result.explanations)) == (0, 0)


def test_k5_circular_two_cuts_single_full_length_band_fires() -> None:
    seq = _fill(500) + "TCTAGA" + _fill(694) + "CCCGGG" + _fill(794)  # 2 000 bp circular, XbaI + SmaI -> 2 fragments
    d = digest(seq, ["XbaI", "SmaI"], True)
    assert len(d.fragment_lengths) == 2 and sum(d.fragment_lengths) == 2000
    assert "2 000" in _fired([1995], expected=d.fragment_lengths, sequence=seq, circular=True, digest=d)["K5"]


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


# --- K7 / K8a / K8b and priority ----------------------------------------------------------------------------------------

def test_k7_systematic_deviation() -> None:
    assert "medyan |% hata| %8" in _fired([3240, 2160, 1080])["K7"]  # all +8 %
    assert "K7" not in _fired([3090, 2060, 1030])  # same direction but median 3 % <= 5 %
    assert "K7" not in _fired([3240, 1840, 1080, ], expected=[3000, 2000, 1000])  # 2/3 same direction < 80 %
    assert "K7" not in _fired([3240, 2160])  # fewer than 3 pairs


def test_k8a_merged_expected_band_is_information_not_explanation() -> None:
    # 1000 and 1020 bp: |Δlog10| = 0.0086 < 0.02 (gel.yaml) -> one expected band in Module 05
    res = _result([3000, 1010], expected=[3000, 1020, 1000])
    info = [f for f in res.info if f.rule.id == "K8a"]
    assert info and info[0].level == LEVEL_INFO
    digits = "".join(c for c in info[0].evidence if c.isdigit() or c.isalpha() or c == " ").replace(" ", "")
    assert "10201000bp" in digits.replace("ve", "") and "birleşmesidir" in info[0].evidence  # "1 020 ve 1 000 bp"
    assert info[0].evidence.endswith("jelde tek bant görünebilir (model varsayımı).")
    assert all(f.rule.id != "K8a" for f in res.explanations) and res.message == NONE_FIRED  # info does not count
    assert not _result([3000, 1000], expected=[3000, 1000]).info  # nothing merged -> no note


def test_k8b_missing_band_next_to_near_fragment_with_grouping_on() -> None:
    # 1000 and 1060 bp: |Δlog10| = 0.0253 -> 0.02 <= Δ < log10(1.10) = 0.0414 (tolerance 10 %);
    # not merged by Module 05 (grouping 0.02 on), one observed band at 1030 -> one of them is missing.
    fired = _fired([3000, 1030], expected=[3000, 1060, 1000])
    assert "K8b" in fired and "0.02 ≤ |Δlog10| < 0.0414" in fired["K8b"]
    assert "K8b" not in _fired([3000, 1240], expected=[3000, 1250, 1000])  # Δ = 0.097: far apart
    assert "K8b" not in _fired([3000, 1030], expected=[3000, 1060, 1000], tol=5)  # upper log10(1.05) = 0.0212 < 0.0253


def test_k8b_takes_priority_over_k4_for_the_same_missing_band() -> None:
    # fragments 1000 | 1060 | 3000; the cut at 1000 is an XbaI site overlapping GATC (K4)
    seq = _fill(999) + "TCTAGATC" + _fill(1052) + "TCTAGAAA" + _fill(2993)
    d = digest(seq, ["XbaI"], False)
    assert sorted(d.fragment_lengths) == [1000, 1060, 3000]
    res = _result([3000, 1030], expected=d.fragment_lengths, sequence=seq, digest=d, methylation=METH,
                  dna_source=DNA_SOURCE_BACTERIAL)
    order = [(f.rule.id, f.level) for f in res.findings]
    assert ("K8b", LEVEL_FULL) in order and ("K4", LEVEL_LOWER) in order and ("K4", LEVEL_FULL) not in order
    assert order.index(("K8b", LEVEL_FULL)) < order.index(("K4", LEVEL_LOWER))  # shown later
    assert "K8b daha olası" in next(f.note for f in res.findings if f.rule.id == "K4")
    # without K8b (bands far apart) K4 is a full explanation
    seq2 = _fill(999) + "TCTAGATC" + _fill(1492) + "TCTAGAAA" + _fill(2993)
    d2 = digest(seq2, ["XbaI"], False)
    res2 = _result([3000, 1500], expected=d2.fragment_lengths, sequence=seq2, digest=d2, methylation=METH,
                   dna_source=DNA_SOURCE_BACTERIAL)
    assert ("K4", LEVEL_FULL) in [(f.rule.id, f.level) for f in res2.findings]
