"""Settings of the real gel analysis (config/image.yaml).

All numbers are adjustable image-processing defaults, not validated values.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from typing import Any

import yaml

from digesttwin.exceptions import ConfigError

DEFAULT_IMAGE_CONFIG = Path(__file__).resolve().parents[2] / "config" / "image.yaml"
INVERT_OPTIONS = ("auto", "on", "off")


@dataclass(frozen=True)
class ImageLimits:
    max_file_mb: float = 50.0  # gel image upload / read limit
    label_max_mb: float = 5.0  # label (YAML) upload limit
    max_pixels: int = 40_000_000


@dataclass(frozen=True)
class PreprocessSettings:
    crop: tuple[int, int, int, int] | None = None  # (x0, y0, x1, y1) in original pixels; None = whole image
    rotate_deg: float = 0.0  # counter-clockwise, around the (cropped) image centre
    invert: str = "auto"  # auto | on | off
    median_ksize: int = 3  # 0 = off, 3 or 5
    clahe: bool = False
    clahe_clip: float = 2.0
    clahe_tile: int = 8
    gel_region: str = "off"  # auto | off: find the gel slab and blank everything outside it
    gel_min_contrast: float = 0.04  # slab vs outside level difference (0–1) needed to accept a slab edge
    gel_steep_frac: float = 0.03  # the edge must rise within this fraction of the image size (ramps are not edges)
    gel_margin_frac: float = 0.015  # margin removed inside the slab edge (bright rim)
    # "plato": after the step the profile must stay inside (>= gel_plateau_frac of the contrast) for 2 x the steep
    # length, so a row of bands (a narrow bump) is not taken for the slab edge. "eski": first crossing (before
    # 2026-12-26; Deney 6 and older results).
    gel_edge_rule: str = "eski"
    gel_plateau_frac: float = 0.5
    saturation_level: float = 0.98  # raw intensity counted as saturated (0–1)
    saturation_band_frac: float = 0.2  # a band is "saturated" if this share of its centre window is clipped

    def __post_init__(self) -> None:
        if self.invert not in INVERT_OPTIONS:
            raise ConfigError(f"Ters çevirme ayarı geçersiz: {self.invert!r}")
        if self.gel_region not in ("auto", "off"):
            raise ConfigError(f"Jel bölgesi ayarı geçersiz: {self.gel_region!r} (auto | off)")
        if self.gel_edge_rule not in ("plato", "eski"):
            raise ConfigError(f"Jel kenarı kuralı geçersiz: {self.gel_edge_rule!r} (plato | eski)")
        if self.median_ksize not in (0, 3, 5):
            raise ConfigError("Medyan filtre boyutu 0, 3 veya 5 olmalı.")


@dataclass(frozen=True)
class LaneSettings:
    expected: int | None = None  # expected lane count; None = automatic
    baseline_window_frac: float = 0.17
    threshold_frac: float = 0.10
    noise_k: float = 5.0
    abs_floor: float = 0.005
    min_width_frac: float = 0.02
    merge_gap_px: int = 3
    projection: str = "mean"  # mean | percentile: column statistic (percentile keeps single-band lanes visible)
    projection_pct: float = 95.0
    split_spacing_frac: float = 0.0  # > 0: split a region at valleys between peaks at least this far apart (× width)
    split_prominence_frac: float = 0.25  # valley depth needed to split, as a fraction of the region's peak
    split_min_spacing_px: int = 0  # lower bound of the split spacing in pixels


@dataclass(frozen=True)
class BandSettings:
    center_frac: float = 0.6
    ignore_top_frac: float = 0.06
    bg_window_px: int = 41
    savgol_window: int = 7
    savgol_poly: int = 2
    prominence_frac: float = 0.08
    abs_floor: float = 0.02
    min_distance_px: int = 5
    edge_margin_px: int = 0  # peaks closer than this to the gel region's top/bottom edge are not bands


BAND_METHODS = ("unetpp_v16", "unet", "classic")
UNET_INPUTS = ("processed_no_invert", "processed_no_median", "raw")


@dataclass(frozen=True)
class UnetSettings:
    """Band segmentation models (V16.1, v2) and turning their mask into bands (model preferences, not validated values)."""
    default_method: str = "unetpp_v16"  # unetpp_v16 | unet | classic: band detection used by Module 04 by default
    model_file: str = "models/digesttwin_unet_v2.pt"  # DigestTwin U-Net (v2), relative to the project root
    v16_model_file: str = "models/digesttwin_unetpp_v16_1.pt"  # DigestTwin V16.1 (U-Net++), relative to the root
    input: str = "processed_no_invert"  # what the network sees (see config/image.yaml)
    tta: bool = True  # 4 flips averaged (gel_model.predict_probability)
    min_row_cover_frac: float = 0.3  # a row is band if this share of the lane's centre columns is mask
    min_band_rows: int = 2  # shorter runs of band rows are dropped
    lane_min_area_px: int = 30  # mask blobs smaller than this (px) do not make lanes
    lane_method: str = "centres"  # centres: group blob centres (2026-12-26) | column_union: old rule (Deney 6)
    lane_same_frac: float = 0.5  # a blob joins a lane if its centre is within this x typical blob width of it
    lane_wide_factor: float = 1.5  # blobs wider than this x typical width (spanning lanes) do not define lanes

    def __post_init__(self) -> None:
        if self.default_method not in BAND_METHODS:
            raise ConfigError(f"Bant tespit yöntemi geçersiz: {self.default_method!r} (unetpp_v16 | unet | classic)")
        if self.lane_method not in ("centres", "column_union"):
            raise ConfigError(f"Maskeden şerit yöntemi geçersiz: {self.lane_method!r} (centres | column_union)")
        if self.input not in UNET_INPUTS:
            raise ConfigError(f"U-Net girdisi geçersiz: {self.input!r} (processed_no_invert | processed_no_median | raw)")


@dataclass(frozen=True)
class ImageConfig:
    limits: ImageLimits = field(default_factory=ImageLimits)
    preprocess: PreprocessSettings = field(default_factory=PreprocessSettings)
    lanes: LaneSettings = field(default_factory=LaneSettings)
    bands: BandSettings = field(default_factory=BandSettings)
    unet: UnetSettings = field(default_factory=UnetSettings)
    min_points_linear: int = 3
    min_points_quadratic: int = 5
    default_method: str = "local"  # local | linear | quadratic (Modül 04 varsayılanı)
    tolerance_px: float = 4.0
    faint_ladder_band_frac: float = 0.10  # warning only: auto-mapped ladder band fainter than this share of the brightest
    presets: dict[str, dict[str, float]] = field(default_factory=dict)


def _pick(cls: type, data: dict[str, Any] | None) -> Any:
    names = {f.name for f in fields(cls)}
    return cls(**{k: v for k, v in (data or {}).items() if k in names})


def load_image_config(path: str | Path = DEFAULT_IMAGE_CONFIG) -> ImageConfig:
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        cal = data.get("calibration") or {}
        return ImageConfig(
            limits=_pick(ImageLimits, data.get("limits")),
            preprocess=_pick(PreprocessSettings, data.get("preprocess")),
            lanes=_pick(LaneSettings, data.get("lanes")),
            bands=_pick(BandSettings, data.get("bands")),
            unet=_pick(UnetSettings, data.get("unet")),
            min_points_linear=int(cal.get("min_points_linear", 3)),
            min_points_quadratic=int(cal.get("min_points_quadratic", 5)),
            default_method=str(cal.get("default_method", "local")),
            faint_ladder_band_frac=float(cal.get("faint_ladder_band_frac", 0.10)),
            tolerance_px=float((data.get("evaluate") or {}).get("tolerance_px", 4)),
            presets={k: dict(v) for k, v in ((data.get("synthetic") or {}).get("presets") or {}).items()},
        )
    except (OSError, yaml.YAMLError, TypeError, ValueError) as exc:
        raise ConfigError(f"image.yaml okunamadı: {exc}") from exc


def as_dict(obj: Any) -> dict[str, Any]:
    return asdict(obj)
