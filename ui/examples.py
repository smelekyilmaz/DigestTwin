"""Example experiments on the start page: every step is really computed with the app's own functions.

* Uyumlu örnek (sentetik): demo DNA + XbaI + SmaI; digest (01), optimisation (02), virtual gel (03), a synthetic
  gel image of the digest (04, analysed with the default model) and the comparison (05).
* Sorunlu örnek (sentetik): the same, but the synthetic gel shows a partial digest: the XbaI cut at base 1400 is
  missing in part of the molecules, so the 698 + 600 bp pieces also run as one 1298 bp band (4 expected bands +
  1 extra band). The score and the explanations are whatever the comparison gives.
* Gerçek deney (pBAD24): a published experiment (Ilosvai et al., 2023, IJMS 24:14190, Fig. 7, CC BY 4.0). pBAD24
  (NCBI X81837.1, circular) + HindIII + VspI in Modules 01–03; the cropped right half of Fig. 7 in Module 04 with the
  GeneRuler 1 kb ladder (SM0311) mapped by hand to 10000–750 bp (as the user would in the mapping table); Module 05
  compares Şerit 2 (the paper's lane 6).
* Gerçek jel örneği: opens GelGenie's 1_Thermo.tif in Module 04 (only if the file is on this computer).

No stored or precomputed result is used. Running an example replaces the session (the start page asks first).
"""

from __future__ import annotations

import hashlib
import time
from collections.abc import MutableMapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from digesttwin.compare.report import LITERATURE_LABEL, Provenance
from digesttwin.demo import load_demo
from digesttwin.digest import digest
from digesttwin.image.labels import parse_label
from digesttwin.image.loader import image_hash
from digesttwin.image.settings import load_image_config
from digesttwin.image.synthetic import SyntheticSettings, generate
from digesttwin.gel.ladders import load_ladders
from digesttwin.models import DNA_SOURCE_UNKNOWN, LABEL_SYNTHETIC
from digesttwin.sequence_io import parse_input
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

# pBAD24 example (files in the repository, CC BY 4.0 / NCBI GenBank; see data/gels/literature/ilosvai2023_fig7.yaml)
PBAD_FASTA = ROOT / "data" / "sequences" / "pBAD24_X81837.1.fasta"
PBAD_GEL = ROOT / "data" / "gels" / "literature" / "ilosvai2023_fig7_kirpilmis.png"
PBAD_ENZYMES = ["HindIII", "VspI"]
PBAD_LADDER = "Thermo Scientific GeneRuler 1 kb DNA Ladder (SM0311)"
PBAD_LADDER_FROM_TO = (10000, 750)  # the 12 ladder bands found are mapped to these bands of the ladder, top to bottom
PBAD_LANE = "Şerit 2"  # the paper's lane 6
PBAD_DNA_NAME = "pBAD24 (X81837.1)"  # shown name; the FASTA file (header "X81837.1 ...") is not changed

EXAMPLE_PBAD = "pbad24"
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
PBAD_NOTE = ("Yayımlanmış gerçek bir deney: Ilosvai vd., 2023, IJMS 24:14190, Şekil 7 (CC BY 4.0). Şeklin sağ "
             "yarısı, yazıları dışarıda bırakacak şekilde kırpıldı. Şerit 2, makaledeki 6. şerittir.")
PBAD_DETAILS = (
    "Makale merdivenin ürün kodunu vermiyor (Yöntemler: \"1 kb DNA ladder (Thermo Fisher Scientific)\"). SM0311 "
    "(GeneRuler 1 kb), bant sayısına ve parlak bantlara bakarak bizim çıkarımımızdır. Merdiven şeridinde bulunan 12 "
    "bant, üstten 10000–750 bp olarak elle eşlendi (4. modül → Düzeltme ve gelişmiş ayarlar → Kalibrasyon).",
    "Makaledeki 7. şerit (bu görüntüde Şerit 3) aynı kesimdir; model orada fazladan 1 soluk bant buluyor. Gösterim "
    "için Şerit 2 seçildi; bu yüzden sonuç genel bir başarı ölçüsü değildir.",
    "Dizi: NCBI GenBank X81837.1 (pBAD24, 4542 bp, halkasal). Uygulama HindIII + VspI ile 3406 + 1136 bp hesaplar; "
    "makalede 3407 + 1135 bp verilmiş. 1 bp fark büyük olasılıkla makaledeki değerlerin kesim noktası yerine tanıma "
    "dizisi başlangıcından hesaplanmasından kaynaklanıyor.",
    "VspI uygulamanın 10 enzimlik kataloğunda yok; kesim Bio.Restriction'daki tanıma dizisiyle (AT^TAAT) hesaplanır. "
    "Optimizasyon (02) yalnızca katalogdaki enzimleri kullanır.",
)
PBAD_IMAGE_SOURCE = ("Görüntü: Ilosvai vd., 2023, IJMS 24:14190, Şekil 7, DOI 10.3390/ijms241814190, CC BY 4.0; "
                     "şeklin sağ yarısı, yazıları dışarıda bırakacak şekilde kırpılmıştır.")
PBAD_DNA_SOURCE = "DNA: NCBI GenBank X81837.1 (pBAD24, 4542 bp, halkasal)."
NO_HAND_LABEL = "Görüntü için elle çizilmiş bant etiketi yok; bant bulma başarısı bu görüntüde ölçülmedi."
REAL_IMAGE_SOURCE = ("Görüntü: GelGenie veri seti (Aquilina vd., 2025), quantitation_ladder_gels test bölümü, 1_Thermo.tif; "
                     "CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949. Bant etiketleri GelGenie ekibinin elle çizdiği "
                     "maskeden çıkarıldı.")
# one short source line for the Module 04 result card (the full sources stay in the example's details)
PBAD_SHORT_SOURCE = "Jel: Ilosvai vd., 2023, IJMS 24:14190, Şekil 7 (CC BY 4.0), kırpılmıştır."
REAL_SHORT_SOURCE = "Jel: GelGenie veri seti (Aquilina vd., 2025), 1_Thermo.tif (CC BY 4.0)."
SYNTHETIC_SHORT_SOURCE = "Jel: bu oturumda bilgisayarda üretildi (sentetik; gerçek deney değil)."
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
    caption: str  # one sentence shown under the button


EXAMPLES = (
    Example(EXAMPLE_PBAD, "Gerçek deney (pBAD24)",
            "pBAD24 + HindIII + VspI ile 1–5 adımlarını hesaplar; 4. modülde makalenin jel görüntüsü (Ilosvai vd., "
            "2023, CC BY 4.0). Sonra 5. modülü açar.",
            "Makaleden gerçek jel; beklenen bantlarla karşılaştırılır."),
    Example(EXAMPLE_MATCH, "Uyumlu örnek (sentetik)",
            "Demo DNA + XbaI + SmaI ile 1–5 adımlarını hesaplar; sentetik jel beklenen bantları gösterir. "
            "Sonra 5. modülü açar.",
            "Bilgisayarda üretilmiş jel; bütün bantlar beklendiği gibi."),
    Example(EXAMPLE_PARTIAL, "Sorunlu örnek (sentetik)",
            f"Aynı DNA ve enzimler; sentetik jelde kısmi kesim: 4 beklenen bant + {PARTIAL_EXTRA_BP} bp ek bant. "
            "Sonra 5. modülü açar.",
            "Enzim tam kesmemiş; uygulama olası nedeni gösterir."),
    Example(EXAMPLE_REAL, "Gerçek jel örneği",
            "GelGenie veri setinden 1_Thermo.tif'i 4. modülde açar ve analiz eder (CC BY 4.0).",
            "Gerçek laboratuvar fotoğrafı; yalnızca bant bulma."),
)
TITLES = {e.key: e.title for e in EXAMPLES}


def real_gel_available() -> bool:
    return REAL_GEL.is_file() and REAL_LABEL.is_file()


def pbad_available() -> bool:
    return PBAD_FASTA.is_file() and PBAD_GEL.is_file()


def available_examples() -> list[Example]:
    """The image examples are offered only when their files are on this computer."""
    return [e for e in EXAMPLES if (e.key != EXAMPLE_REAL or real_gel_available())
            and (e.key != EXAMPLE_PBAD or pbad_available())]


def has_session_data(state: MutableMapping[str, Any]) -> bool:
    """True if the session holds inputs or results that running an example would delete."""
    if state.get(DNA_RECORD) is not None or state.get(TAB1_ENZYMES) or state.get("p_dna_text"):
        return True
    if state.get(tab4.IMAGE_KEY) is not None:
        return True
    return any(state.get(k) is not None for k in (DIGEST_RESULT, GA_RESULT, GEL_RESULT, REALGEL_RESULT, COMPARISON_RESULT))


def _load_demo_inputs(state: MutableMapping[str, Any]):
    """Module 01 inputs for the synthetic demo DNA (persistent copies, read by Module 01).

    arayuz-sade: Module 01 offers only pasted text and FASTA upload and the DNA source is fixed to "bilinmiyor",
    so the demo FASTA is put in as pasted text (as the pBAD24 example does); the example's provenance keeps the
    label "sentetik" on screen and in the report."""
    from ui.tab1 import INPUT_TEXT, PERSIST, TOPOLOGIES  # local: tab1 imports are only needed here

    demo = load_demo()
    text = f">{demo.record.name} sentetik demo dizisi\n{demo.record.sequence}\n"
    record = parse_input(text)  # what Module 01 makes of the same text
    state[PERSIST["input_mode"]] = INPUT_TEXT
    state["p_dna_text"] = text
    state[PERSIST["topology"]] = TOPOLOGIES[1] if demo.circular else TOPOLOGIES[0]
    state[TAB1_ENZYMES] = list(demo.enzymes)
    state[DNA_RECORD] = record
    state[DNA_CIRCULAR] = demo.circular
    state[DNA_SOURCE] = DNA_SOURCE_UNKNOWN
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
                   "note": PARTIAL_NOTE if partial else MATCH_NOTE, "short_source": SYNTHETIC_SHORT_SOURCE,
                   "provenance": {"dna_label": LABEL_SYNTHETIC, "dna_sha": sequence_hash(seq)}}
    state[NAV_KEY] = MODULE_COMPARE


def pbad_ladder_bp() -> list[int]:
    """Bands of the SM0311 ladder (config/ladders.yaml) from 10000 down to 750 bp, in the ladder's order."""
    ladder = load_ladders().get(PBAD_LADDER)
    if ladder is None:
        raise FileNotFoundError(f"Merdiven config/ladders.yaml'da yok: {PBAD_LADDER}")
    bands = list(ladder.bands_bp)
    first, last = PBAD_LADDER_FROM_TO
    return bands[bands.index(first):bands.index(last) + 1]


def _pbad_example(state: MutableMapping[str, Any]) -> None:
    from ui.tab1 import INPUT_TEXT, PERSIST, TOPOLOGIES  # local: tab1 imports are only needed here

    text = PBAD_FASTA.read_text(encoding="utf-8")
    record = parse_input(text)  # what Module 01 makes of the same text
    # Module 01 inputs (persistent copies, read by Module 01): text input, circular
    state[PERSIST["input_mode"]] = INPUT_TEXT
    state["p_dna_text"] = text
    state[PERSIST["topology"]] = TOPOLOGIES[1]
    state[TAB1_ENZYMES] = list(PBAD_ENZYMES)
    state[DNA_RECORD] = record
    state[DNA_CIRCULAR] = True
    state[DNA_SOURCE] = DNA_SOURCE_UNKNOWN  # arayuz-sade: Module 01 has no source choice; always "bilinmiyor"
    result = digest(record.sequence, PBAD_ENZYMES, True)  # step 1
    store_digest(state, result, digest_fingerprint(record.sequence, True, PBAD_ENZYMES))
    tab2.prepare_default_ga(state)  # step 2
    tab3.prepare_default_gel(state)  # step 3
    data = PBAD_GEL.read_bytes()
    tab4.set_image(state, data, PBAD_GEL.name, None, "örnek deney (Ilosvai vd., 2023, IJMS 24:14190, Şekil 7; CC BY 4.0)")
    tab4.prepare_default_analysis(state, ladder_name=PBAD_LADDER, ladder_bp=pbad_ladder_bp())  # step 4
    tab5.prepare_default_comparison(state)  # step 5 (first sample lane = Şerit 2)
    state[INFO] = {"title": TITLES[EXAMPLE_PBAD], "image_sha": image_hash(data), "note": PBAD_NOTE,
                   "short_source": PBAD_SHORT_SOURCE, "details": list(PBAD_DETAILS),
                   "provenance": {"image_label": LITERATURE_LABEL, "dna_label": LITERATURE_LABEL, "dna_name": PBAD_DNA_NAME,
                                  "dna_sha": sequence_hash(record.sequence), "image_sources": [PBAD_IMAGE_SOURCE, NO_HAND_LABEL],
                                  "dna_sources": [PBAD_DNA_SOURCE], "notes": list(PBAD_DETAILS)}}
    state[NAV_KEY] = MODULE_COMPARE


def _real_example(state: MutableMapping[str, Any]) -> None:
    data = REAL_GEL.read_bytes()
    label = parse_label(REAL_LABEL.read_text(encoding="utf-8"))
    tab4.set_image(state, data, REAL_GEL.name, label, "örnek deney (GelGenie, CC BY 4.0)")
    tab4.prepare_default_analysis(state)  # step 4 is computed here; Module 04 shows the same result
    state[INFO] = {"title": TITLES[EXAMPLE_REAL], "image_sha": image_hash(data), "note": REAL_NOTE,
                   "short_source": REAL_SHORT_SOURCE, "provenance": {"image_sources": [REAL_IMAGE_SOURCE], "notes": [REAL_NOTE]}}
    state[NAV_KEY] = MODULE_REALGEL


def run_example(state: MutableMapping[str, Any], key: str) -> float:
    """Replace the session with the example ``key``, compute it and open its module. Returns the seconds taken."""
    start = time.perf_counter()
    reset_session(state)
    if key == EXAMPLE_PBAD:
        if not pbad_available():
            raise FileNotFoundError("pBAD24 örneğinin dosyaları bu bilgisayarda yok.")
        _pbad_example(state)
    elif key == EXAMPLE_REAL:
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


def sequence_hash(seq: str) -> str:
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def provenance(state: MutableMapping[str, Any]) -> Provenance | None:
    """Origin of the example's data while it is still in use (display only); None for the user's own files.

    The image part holds while the example's image is the current Module 04 image; the DNA part (and, for an
    example with a DNA, its notes) only while Module 01 still holds the example's sequence."""
    info = example_info(state)
    prov = (info or {}).get("provenance")
    if not prov:
        return None
    record = state.get(DNA_RECORD)
    needs_dna = prov.get("dna_sha") is not None
    dna_ok = needs_dna and record is not None and sequence_hash(record.sequence) == prov["dna_sha"]
    return Provenance(
        image_label=prov.get("image_label"),
        dna_label=prov.get("dna_label") if dna_ok else None,
        dna_name=prov.get("dna_name") if dna_ok else None,
        sources=tuple(prov.get("image_sources", [])) + (tuple(prov.get("dna_sources", [])) if dna_ok else ()),
        notes=tuple(prov.get("notes", [])) if (dna_ok or not needs_dna) else (),
    )


def dna_label(state: MutableMapping[str, Any], record) -> str:
    """Shown source label of the Module 01 record (the example's label while its sequence is in use)."""
    prov = provenance(state)
    return prov.dna_label if prov is not None and prov.dna_label else record.source_label


def dna_name(state: MutableMapping[str, Any], record) -> str:
    """Shown name of the Module 01 record (the example's name while its sequence is in use)."""
    prov = provenance(state)
    return prov.dna_name if prov is not None and prov.dna_name else record.name


def image_label(state: MutableMapping[str, Any], plain: str) -> str:
    """Shown data label of the current gel image (the example's label while its image is in use)."""
    prov = provenance(state)
    if prov is None or not prov.image_label:
        return plain
    return f"{prov.image_label}; elle çizilmiş bant etiketi yok" if plain.startswith("etiketsiz") else prov.image_label
