"""Example experiments on the start page: every step is really computed with the app's own functions.

* Uyumlu örnek (sentetik): demo DNA + XbaI + SmaI; digest (01), optimisation (02), virtual gel (03), a synthetic
  gel image of the digest (04, analysed with the default model) and the comparison (05).
* Sorunlu örnek (sentetik): the same, but the synthetic gel shows a partial digest: the XbaI cut at base 1400 is
  missing in part of the molecules, so the 698 + 600 bp pieces also run as one 1298 bp band (4 expected bands +
  1 extra band). The score and the explanations are whatever the comparison gives.
* Gerçek jel örneği: opens GelGenie's 1_Thermo.tif in Module 04 (only if the file is on this computer).

No stored or precomputed result is used. Running an example replaces the session (the start page asks first).
"""

from __future__ import annotations

import time
from collections.abc import MutableMapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from digesttwin.demo import load_demo
from digesttwin.digest import digest
from digesttwin.image.labels import parse_label
from digesttwin.image.loader import image_hash
from digesttwin.image.settings import load_image_config
from digesttwin.image.synthetic import SyntheticSettings, generate
from digesttwin.models import DNA_SOURCE_UNKNOWN_SYNTHETIC
from ui import tab2, tab3, tab4, tab5
from ui.session import (
    COMPARISON_RESULT,
    DIGEST_RESULT,
    DNA_CIRCULAR,
    DNA_RECORD,
    DNA_SOURCE,
    GA_RESULT,
    GEL_RESULT,
    REALGEL_RESULT,
    TAB1_ENZYMES,
    digest_fingerprint,
    reset_session,
    store_digest,
)
from ui.sidebar import MODULE_COMPARE, MODULE_REALGEL, NAV_KEY

ROOT = Path(__file__).resolve().parents[1]
REAL_GEL = ROOT / "data" / "gels" / "gelgenie" / "quantitation_ladder_gels" / "test_images" / "1_Thermo.tif"
REAL_LABEL = ROOT / "data" / "gels" / "gelgenie" / "labels" / "quantitation_ladder_gels" / "test" / "1_Thermo.yaml"

EXAMPLE_MATCH = "uyumlu"
EXAMPLE_PARTIAL = "sorunlu"
EXAMPLE_REAL = "gercek"
PENDING = "p_example_pending"  # example waiting for the "delete session data?" confirmation
INFO = "p_example_info"  # {"title", "seconds", "image_sha", "note"} of the example that produced the session
PARTIAL_EXTRA_BP = 698 + 600  # uncut XbaI site at base 1400: the 698 and 600 bp pieces stay joined
SYNTHETIC_SEED = 1  # Module 04 synthetic generator defaults (seed 1, preset "orta", no rotation, no inversion)
SYNTHETIC_PRESET = "orta"

REAL_NOTE = (
    "Gerçek jel örneği: GelGenie veri setinden (Aquilina vd., 2025; CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949) "
    "quantitation_ladder_gels test bölümündeki 1_Thermo.tif. Bant etiketleri GelGenie ekibinin elle çizdiği maskeden "
    "çıkarıldı. Bu görüntü varsayılan model V16.1'in eğitiminde kullanılmadı, ama model seçilirken doğrulama setindeydi "
    "(V16.1 split.csv: role val; DigestTwin U-Net v2'nin eğitiminde ve model seçiminde kullanılmadı). Şerit bulma "
    "düzeltmesi de bu görüntüye bakıldıktan sonra yapıldı. Bu yüzden sonuç bağımsız test sayılmaz. Merdiven ürünü "
    "bilinmediği için bp kalibrasyonu yapılmaz.")
MATCH_NOTE = ("Uyumlu örnek (sentetik): demo DNA + XbaI + SmaI; sentetik jelde beklenen 4 bant (250, 452, 698, 600 bp). "
              "Bütün adımlar bu oturumda hesaplandı.")
PARTIAL_NOTE = (f"Sorunlu örnek (sentetik): demo DNA + XbaI + SmaI; sentetik jel kısmi kesimi gösterir (1400. bazdaki "
                f"XbaI kesimi moleküllerin bir kısmında yok): beklenen 4 bant + {PARTIAL_EXTRA_BP} bp ek bant "
                f"(698 + 600). Puan ve açıklamalar karşılaştırmanın verdiği gibidir; bütün adımlar bu oturumda hesaplandı.")


@dataclass(frozen=True)
class Example:
    key: str
    title: str
    help: str


EXAMPLES = (
    Example(EXAMPLE_MATCH, "Uyumlu örnek (sentetik)",
            "Demo DNA + XbaI + SmaI ile 1–5 adımlarını hesaplar; sentetik jel beklenen bantları gösterir. "
            "Sonra 5. modülü açar."),
    Example(EXAMPLE_PARTIAL, "Sorunlu örnek (sentetik)",
            f"Aynı DNA ve enzimler; sentetik jelde kısmi kesim: 4 beklenen bant + {PARTIAL_EXTRA_BP} bp ek bant. "
            "Sonra 5. modülü açar."),
    Example(EXAMPLE_REAL, "Gerçek jel örneği",
            "GelGenie veri setinden 1_Thermo.tif'i 4. modülde açar ve analiz eder (CC BY 4.0)."),
)
TITLES = {e.key: e.title for e in EXAMPLES}


def real_gel_available() -> bool:
    return REAL_GEL.is_file() and REAL_LABEL.is_file()


def available_examples() -> list[Example]:
    """The real gel example is offered only when its file is on this computer."""
    return [e for e in EXAMPLES if e.key != EXAMPLE_REAL or real_gel_available()]


def has_session_data(state: MutableMapping[str, Any]) -> bool:
    """True if the session holds inputs or results that running an example would delete."""
    if state.get(DNA_RECORD) is not None or state.get(TAB1_ENZYMES) or state.get("p_dna_text"):
        return True
    if state.get(tab4.IMAGE_KEY) is not None:
        return True
    return any(state.get(k) is not None for k in (DIGEST_RESULT, GA_RESULT, GEL_RESULT, REALGEL_RESULT, COMPARISON_RESULT))


def _load_demo_inputs(state: MutableMapping[str, Any]):
    """Module 01 inputs as the 'Demo verisini yükle' button sets them (persistent copies, read by Module 01)."""
    from ui.tab1 import INPUT_DEMO, PERSIST, TOPOLOGIES  # local: tab1 imports are only needed here

    demo = load_demo()
    state[PERSIST["input_mode"]] = INPUT_DEMO
    state[PERSIST["topology"]] = TOPOLOGIES[1] if demo.circular else TOPOLOGIES[0]
    state[PERSIST["dna_source"]] = DNA_SOURCE_UNKNOWN_SYNTHETIC
    state[TAB1_ENZYMES] = list(demo.enzymes)
    state[DNA_RECORD] = demo.record
    state[DNA_CIRCULAR] = demo.circular
    state[DNA_SOURCE] = DNA_SOURCE_UNKNOWN_SYNTHETIC
    return demo


def _synthetic_example(state: MutableMapping[str, Any], partial: bool) -> None:
    demo = _load_demo_inputs(state)
    seq, enzymes = demo.record.sequence, list(demo.enzymes)
    result = digest(seq, enzymes, demo.circular)  # step 1
    store_digest(state, result, digest_fingerprint(seq, demo.circular, enzymes))
    tab2.prepare_default_ga(state)  # step 2
    tab3.prepare_default_gel(state)  # step 3
    fragments = tuple(result.fragment_lengths) + ((PARTIAL_EXTRA_BP,) if partial else ())
    name = f"01: {' + '.join(result.enzymes)}" + (" (kısmi kesim)" if partial else "")
    cfg = load_image_config()
    settings = SyntheticSettings(seed=SYNTHETIC_SEED, rotation_deg=0.0, invert=False,
                                 **cfg.presets.get(SYNTHETIC_PRESET, {}))
    gel = generate(settings, [(name, fragments)], dna=demo.record.name, enzymes=list(result.enzymes))
    origin = (f"örnek deney (sentetik üretici; kısmi kesim, {PARTIAL_EXTRA_BP} bp ek bant)" if partial
              else "örnek deney (sentetik üretici)")
    tab4.set_image(state, gel.png, gel.name, gel.label, origin)
    tab4.prepare_default_analysis(state)  # step 4 (default band model)
    tab5.prepare_default_comparison(state)  # step 5
    state[INFO] = {"title": TITLES[EXAMPLE_PARTIAL if partial else EXAMPLE_MATCH], "image_sha": image_hash(gel.png),
                   "note": PARTIAL_NOTE if partial else MATCH_NOTE}
    state[NAV_KEY] = MODULE_COMPARE


def _real_example(state: MutableMapping[str, Any]) -> None:
    data = REAL_GEL.read_bytes()
    label = parse_label(REAL_LABEL.read_text(encoding="utf-8"))
    tab4.set_image(state, data, REAL_GEL.name, label, "örnek deney (GelGenie, CC BY 4.0)")
    tab4.prepare_default_analysis(state)  # step 4 is computed here; Module 04 shows the same result
    state[INFO] = {"title": TITLES[EXAMPLE_REAL], "image_sha": image_hash(data), "note": REAL_NOTE}
    state[NAV_KEY] = MODULE_REALGEL


def run_example(state: MutableMapping[str, Any], key: str) -> float:
    """Replace the session with the example ``key``, compute it and open its module. Returns the seconds taken."""
    start = time.perf_counter()
    reset_session(state)
    if key == EXAMPLE_REAL:
        if not real_gel_available():
            raise FileNotFoundError("1_Thermo.tif bu bilgisayarda yok.")
        _real_example(state)
    elif key in (EXAMPLE_MATCH, EXAMPLE_PARTIAL):
        _synthetic_example(state, partial=key == EXAMPLE_PARTIAL)
    else:
        raise ValueError(f"Bilinmeyen örnek: {key}")
    seconds = time.perf_counter() - start
    state[INFO]["seconds"] = seconds
    return seconds


def example_info(state: MutableMapping[str, Any]) -> dict | None:
    """Info of the example that produced the session, while its image is still the current Module 04 image."""
    info, current = state.get(INFO), state.get(tab4.IMAGE_KEY)
    if not info or current is None or image_hash(current["data"]) != info.get("image_sha"):
        return None
    return info


def info_text(info: dict) -> str:
    seconds = info.get("seconds")
    took = f" Hesaplama süresi: {seconds:.1f}".replace(".", ",") + " sn." if seconds is not None else ""
    return f"**Örnek deney — {info['title']}.** {info['note']}{took}"
