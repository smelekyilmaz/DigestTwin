"""Helpers for the image tests: run the whole Module 04 pipeline on a synthetic gel."""

from __future__ import annotations

from dataclasses import replace

from digesttwin.image.bands import detect_bands
from digesttwin.image.evaluate import EvalResult, evaluate, transform_label
from digesttwin.image.lanes import detect_lanes
from digesttwin.image.loader import load_image
from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import load_image_config
from digesttwin.image.synthetic import SyntheticGel, SyntheticSettings, generate

CFG = load_image_config()


def synthetic(seed: int = 0, preset: str = "orta", **kw) -> SyntheticGel:
    return generate(SyntheticSettings(seed=seed, **CFG.presets[preset], **kw))


def run_pipeline(gel: SyntheticGel, rotate_back: float = 0.0, expected: bool = True):
    image = load_image(gel.png, gel.name, CFG.limits)
    processed = preprocess(image.gray, replace(CFG.preprocess, rotate_deg=rotate_back))
    lanes = detect_lanes(processed.image, replace(CFG.lanes, expected=len(gel.label.lanes) if expected else None))
    bands = detect_bands(processed.image, lanes.lanes, CFG.bands, processed.gel_region)
    ev: EvalResult = evaluate(transform_label(gel.label, processed.to_processed), lanes.lanes, bands, CFG.tolerance_px)
    return processed, lanes, bands, ev
