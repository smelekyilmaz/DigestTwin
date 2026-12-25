"""Lanes from a band mask (centre grouping): neighbouring lanes are never joined (bug of 2026-12-26)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from digesttwin.image.settings import BandSettings, LaneSettings, UnetSettings
from digesttwin.image.unet_bands import bands_from_mask, lanes_from_mask

LANES = LaneSettings(merge_gap_px=3, min_width_frac=0.02)
UNET = UnetSettings()
BANDS = BandSettings(ignore_top_frac=0.06, edge_margin_px=10)
PITCH, WIDTH = 25, 20  # lane spacing and band width (px): bands of neighbouring lanes are only 5 px apart


def _touching_gel(n_lanes: int = 8, smile: int = 2) -> np.ndarray:
    """Bands of neighbouring lanes are 1–5 px apart; with the row shifts the lanes' x ranges are 1 px apart."""
    mask = np.zeros((300, 40 + n_lanes * PITCH), np.uint8)
    for lane in range(n_lanes):
        x = 20 + lane * PITCH
        for j, y in enumerate((60, 120, 200)):
            dx = smile if (lane + j) % 2 else -smile  # alternate shifts: neighbours' x ranges come within 1 px
            mask[y:y + 8, x + dx:x + dx + WIDTH] = 1
    return mask


def _no_box_spans_two_lanes(lanes, n_lanes: int) -> bool:
    centres = [20 + i * PITCH + WIDTH / 2 for i in range(n_lanes)]
    return all(sum(lane.x0 <= c < lane.x1 for c in centres) <= 1 for lane in lanes)


def test_touching_neighbour_lanes_stay_separate() -> None:
    mask = _touching_gel()
    old = lanes_from_mask(mask, LANES, replace(UNET, lane_method="column_union"))
    assert len(old.lanes) < 8  # the old column union joins neighbouring lanes (the bug)
    new = lanes_from_mask(mask, LANES, UNET)
    assert len(new.lanes) == 8 and _no_box_spans_two_lanes(new.lanes, 8)
    assert all(a.x1 <= b.x0 for a, b in zip(new.lanes, new.lanes[1:]))  # boxes do not overlap
    bands = bands_from_mask(mask, np.zeros(mask.shape, np.float32), list(new.lanes),
                            BandSettings(ignore_top_frac=0.0, edge_margin_px=0), UNET)
    assert len(bands) == 8 * 3 and {b.lane for b in bands} == set(range(8))


def test_blob_spanning_two_lanes_is_split() -> None:
    mask = _touching_gel(4, smile=0)
    mask[250:258, 20 + PITCH:20 + 3 * PITCH - 5] = 1  # lanes 2 and 3 joined into one blob
    lanes = lanes_from_mask(mask, LANES, UNET).lanes
    assert len(lanes) == 4 and _no_box_spans_two_lanes(lanes, 4)
    only = np.zeros_like(mask)
    only[100:108, 20:20 + 2 * PITCH - 5] = 1  # nothing else: a 45 px blob with typical width 45 stays one lane
    assert len(lanes_from_mask(only, LANES, UNET).lanes) == 1


def test_text_above_the_wells_and_outside_the_gel_makes_no_lane() -> None:
    mask = _touching_gel(4, smile=0)
    mask[2:10, 0:mask.shape[1]] = 1  # writing above the gel (well zone)
    mask[100:108, 2:12] = 1  # blob at the left edge, outside the gel region
    region = (15, 15, mask.shape[1], 290)
    lanes = lanes_from_mask(mask, LANES, UNET, region, BANDS).lanes
    assert len(lanes) == 4 and lanes[0].x0 >= 15
    assert all(lane.x1 - lane.x0 < 2 * PITCH for lane in lanes)


def test_lane_without_mask_bands_stays_empty() -> None:
    mask = _touching_gel(5, smile=0)
    mask[:, 20 + 2 * PITCH:20 + 2 * PITCH + WIDTH] = 0  # the model found nothing in lane 3
    lanes = lanes_from_mask(mask, LANES, UNET).lanes
    assert len(lanes) == 4 and _no_box_spans_two_lanes(lanes, 5)  # not forced to 5, no box covers the gap


def test_lane_method_is_validated() -> None:
    import pytest

    from digesttwin.exceptions import ConfigError

    with pytest.raises(ConfigError):
        UnetSettings(lane_method="guess")
