"""GelGenie mask -> label conversion on small hand-made masks (no GelGenie files needed)."""

from __future__ import annotations

from pathlib import Path

import cv2
import numpy as np

from digesttwin.image.labels import parse_label
from scripts.import_gelgenie import find_pairs, mask_to_lanes, read_mask

EXAMPLE = Path(__file__).resolve().parents[1] / "data" / "gels" / "gelgenie_ornek_etiket.yaml"


def _mask() -> np.ndarray:
    m = np.zeros((100, 80), bool)
    m[10:15, 10:30] = True   # lane 1, band centre y = 12
    m[40:43, 12:28] = True   # lane 1, band centre y = 41
    m[20:25, 29:50] = True   # lane 2: touches lane 1's x range by 2 px only -> separate lane
    m[70, 70] = True         # 1-px speck -> dropped
    return m


def test_bands_and_lanes_from_mask() -> None:
    lanes, dropped = mask_to_lanes(_mask(), min_area=10)
    assert dropped == 1 and len(lanes) == 2
    assert [b.y for b in lanes[0].bands] == [12.0, 41.0] and (lanes[0].x0, lanes[0].x1) == (10.0, 29.0)
    assert [b.y for b in lanes[1].bands] == [22.0] and all(not b.bp for lane in lanes for b in lane.bands)


def test_palette_colours_and_pairing(tmp_path: Path) -> None:
    ds = tmp_path / "set"
    for d in ("test_images", "test_masks", "__MACOSX"):
        (ds / d).mkdir(parents=True)
    rgb = np.full((100, 80, 3), 255, np.uint8)
    rgb[_mask()] = (13, 106, 163)  # GelGenie brown (BGR) on white
    cv2.imwrite(str(ds / "test_masks" / "g1.tif"), rgb)
    cv2.imwrite(str(ds / "test_images" / "g1.jpg"), np.zeros((100, 80), np.uint8))
    (ds / "test_images" / "._g1.jpg").write_bytes(b"mac")  # Mac leftover, ignored
    pairs, problems = find_pairs(tmp_path)
    assert [(p.image.name, p.mask.name) for p in pairs] == [("g1.jpg", "g1.tif")] and problems == []
    assert (read_mask(pairs[0].mask) == _mask()).all()


def test_committed_example_label_is_valid() -> None:
    label = parse_label(EXAMPLE.read_text(encoding="utf-8"))
    assert label.label == "gerçek" and "CC BY 4.0" in label.source and "10.5281/zenodo.14641949" in label.source
    assert label.labeled_by == "GelGenie ekibi (elle segmentasyon)" and not label.expert_checked
    assert all(not b.bp for lane in label.lanes for b in lane.bands)  # ladder product unknown
