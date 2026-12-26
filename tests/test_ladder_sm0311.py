"""Thermo Scientific GeneRuler 1 kb DNA Ladder (SM0311), added 2026-12-26 from MAN0013004 Rev. D.00, and the existing
manual ladder mapping used when the image shows only part of the ladder (pBAD24 gel: 10000–750 bp, 500 and 250 cut
off). The app never guesses which ladder bands are missing: with a different count there is no automatic mapping."""

from __future__ import annotations

import pytest

from digesttwin.exceptions import CalibrationError
from digesttwin.gel.ladders import load_ladders
from digesttwin.image.calibration import auto_pairs, validate_pairs

NAME = "Thermo Scientific GeneRuler 1 kb DNA Ladder (SM0311)"
MANUAL = [10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750, 500, 250]  # MAN0013004 Rev. D.00


def _ladder():
    return load_ladders().get(NAME)


def test_sm0311_is_in_the_catalogue_with_the_manual_bands_and_source() -> None:
    lad = _ladder()
    assert lad is not None
    assert list(lad.bands_bp) == MANUAL and len(lad.bands_bp) == 14
    assert "MAN0013004 Rev. D.00" in lad.source and "erişim 2026-12-26" in lad.source
    assert "thermofisher.com" in lad.source


def test_twelve_visible_bands_are_not_mapped_automatically() -> None:
    ys = [131.3, 167.7, 226.8, 268.3, 326.5, 366.0, 414.0, 466.7, 536.1, 622.6, 735.0, 806.0]  # 12 bands found
    with pytest.raises(CalibrationError, match="12 bant bulundu, merdivende 14 bant var"):
        auto_pairs(ys, _ladder().bands_bp)


def test_manual_mapping_of_the_visible_range_10000_to_750() -> None:
    ys = [131.3, 167.7, 226.8, 268.3, 326.5, 366.0, 414.0, 466.7, 536.1, 622.6, 735.0, 806.0]
    visible = [bp for bp in _ladder().bands_bp if 750 <= bp <= 10000]
    assert len(visible) == 12
    pairs = validate_pairs(list(zip(ys, visible)), _ladder().bands_bp)
    assert pairs[0] == (131.3, 10000) and pairs[-1] == (806.0, 750)


def test_manual_mapping_refuses_wrong_order_and_unknown_sizes() -> None:
    with pytest.raises(CalibrationError, match="sırası tutarsız"):
        validate_pairs([(100.0, 750), (200.0, 10000)], _ladder().bands_bp)
    with pytest.raises(CalibrationError, match="merdivende olmayan"):
        validate_pairs([(100.0, 7000)], _ladder().bands_bp)  # 7000 bp is not an SM0311 band
