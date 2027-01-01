"""Module 02: AI enzyme combination optimisation screen."""

from __future__ import annotations

import html
from dataclasses import replace

import pandas as pd
import streamlit as st

from digesttwin.enzymes import load_catalog
from digesttwin.exceptions import DigestTwinError, NoCuttingEnzymeError
from digesttwin.optimize.baselines import UI_EXHAUSTIVE_LIMIT, space_size
from digesttwin.optimize.compare import ComparisonResult, compare_methods
from digesttwin.optimize.fitness import (COMPONENTS, FORMULA_TEXT, CutIndex, FitnessConfig, load_fitness_config,
                                        no_cut_message)
from digesttwin.optimize.ga import GAConfig, load_ga_config
from ui.gel_lanes import ga_best_lane_id, send_to_gel
from ui.session import (
    DIGEST,
    DNA_CIRCULAR,
    DNA_RECORD,
    GA,
    GA_DNA_FP,
    TAB1_ENZYMES,
    current_result,
    dna_fingerprint,
    ga_fingerprint,
    invalidate_result,
    remember_widget,
    restore_widget,
    store_result,
)
from ui.sidebar import MODULE_DNA, MODULE_GA, nav_button, set_forward, step_header
from ui.theme import CHART_PRIMARY, CHART_SECOND

ABOUT = ("**Bu modül ne yapar:** Yapay zekâ (genetik algoritma), jelde birbirinden iyi ayrılan parçalar verecek enzim "
         "kombinasyonunu arar.")
TECHNICAL_ABOUT = ("Seçilen katalogdaki enzim kombinasyonlarını bir uygunluk (fitness) fonksiyonuyla puanlar; genetik "
                   "algoritmayı tam arama ve aynı bütçeli rastgele aramayla karşılaştırarak jelde iyi ayrılan parçalar "
                   "veren kombinasyonu önerir.")

COMPONENT_LABELS = {
    "count": "Görünür parça sayısı (hedefe yakınlık)",
    "separation": "Komşu bant ayrımı",
    "enzyme": "Enzim sayısı (az enzim tercihi)",
    "range": "Aralık dışı parça cezası",
}

# On-screen names only (downloaded CSV files keep the original column names).
COMPONENT_NAMES = {"count": "Parça sayısı", "separation": "Bant ayrımı", "enzyme": "Enzim sayısı", "range": "Boy aralığı"}
SCORE_LABEL = "Uygunluk puanı (0–1)"
SCREEN_COLUMNS = {"Fitness": SCORE_LABEL, "En iyi fitness": "En iyi uygunluk puanı", **COMPONENT_NAMES}


def screen_table(df: pd.DataFrame) -> pd.DataFrame:
    """Copy of a result table with Turkish on-screen column names (the CSV download uses ``df`` itself)."""
    return df.rename(columns=SCREEN_COLUMNS)


FORMULA_NOTE = f"""
Her bileşen 0–1 aralığındadır:

- **count** = max(0, 1 − |V − T| / T); V = görünür aralıktaki parça sayısı, T = hedef parça sayısı
- **separation** = min(1, d_min / referans log farkı); d_min = görünür komşu bantlar arasındaki en küçük |log10(bp)| farkı.
  Görünür parça 0 veya 1 ise **tanımsızdır ve 0 alınır** (ödüllendirilmez).
- **enzyme** = 1 − (m − 1) / (k − 1); m = kullanılan enzim sayısı, k = en fazla enzim
- **range** = 1 − (N − V) / N; N = bütün parçalar

**{FORMULA_TEXT}**

Hiç kesim yoksa (halkasal DNA kesilmediyse) toplam = 0 (en düşük puan).

**Gereksiz enzim:** Diziyi hiç kesmeyen ya da bütün kesimleri kombinasyondaki başka bir enzimle aynı konumda olan enzim
yeni kesim katmaz. Böyle bir kombinasyon, o enzim çıkarılmış hâlinden daha yüksek puan alamaz; önerilmez ve
"alternatif en iyi 5" listesinde gösterilmez (GA, rastgele arama ve tam arama için aynı kural).
Ağırlıklar ve aralıklar **ayarlanabilir model tercihleridir**, doğrulanmış bilimsel eşik değildir.
Görünür aralık (100–10 000 bp) tek bir jelin aralığı değil, **model tercihidir**: %0,8–2,0 agaroz jellerin etkin
ayrım aralıklarının birleşimi (Thermo Fisher, Invitrogen School of Molecular Biology, "Nucleic acid electrophoresis
workflow", Tablo 2: %0,8 agaroz 800–10 000 bp; Tablo 3: %2,0 agaroz 100–2 000 bp) ve NEB 1 kb Plus merdiveninin
(100–10 000 bp) aralığıyla uyumlu. Kaynak: config/fitness.yaml.
"""

BUFFER_NOTE = "Bu öneri yalnızca parça boylarına bakar; tampon ve sıcaklık uyumunu ayrıca kontrol edin."
SINGLE_FRAGMENT_NOTE = ("En yüksek puanı tek parça veren bu seçim aldı. Tek parça bant ayrımını göstermez; "
                        "DNA ve enzimler sayfasında başka enzimler deneyebilirsiniz.")
BAR_COLORS = ("#7d5ce6", "#3f6df0", "#6a4fd0", "#5f45c4")
OUTSIDE_COLOR = "#4a4263"  # fragment outside the visible range
SMALL_SEGMENT = 0.08  # share of the bar below which a segment is too narrow for its number (named under the bar)

SCALE_NOTE = (
    "Bu ölçekte tam arama ucuzdur: bütün kombinasyonlar milisaniyeler içinde denenir ve gerçek optimum bulunur. "
    "GA'nın her durumda üstün olduğu iddia edilmez; karşılaştırma tablosu bunu gösterir. "
    "Ölçeklenme: 10 enzim / ≤3 = 175, 25 / ≤3 = 2.625, 40 / ≤5 = 760.098 kombinasyon."
)


def block_reason(n_catalog: int) -> str | None:
    """Why the optimisation button is disabled (None = enabled)."""
    if n_catalog < 2:
        return f"Katalogda {n_catalog} enzim var; optimizasyon için en az 2 enzim gerekir."
    return None


def _num(container: object, label: str, key: str, default: float, **kwargs: object) -> float:
    """Number input that survives navigation: restored from its persistent copy,
    default set through session state only on first draw (no Streamlit warning)."""
    restore_widget(st.session_state, key)
    if key not in st.session_state:
        st.session_state[key] = default
    value = container.number_input(label, key=key, **kwargs)  # type: ignore[attr-defined]
    remember_widget(st.session_state, key, value)
    return value


GA_FITNESS_CFG = "ga_fitness_cfg"  # FitnessConfig of the stored GA result (report score card)


def default_fitness(n_catalog: int, base: FitnessConfig) -> FitnessConfig:
    """Fitness settings exactly as _settings() returns them when no widget was changed (same types)."""
    return replace(base, min_bp=float(base.min_bp), max_bp=float(base.max_bp), target_fragments=int(base.target_fragments),
                   ref_log_diff=float(base.ref_log_diff), max_enzymes=int(min(base.max_enzymes, max(1, n_catalog))),
                   w_count=float(base.w_count), w_separation=float(base.w_separation), w_enzyme=float(base.w_enzyme),
                   w_range=float(base.w_range))


def _dna_name(record) -> str:
    from ui.examples import dna_name  # local import: ui.examples imports this module
    return dna_name(st.session_state, record)


def _dna_label(record) -> str:
    from ui.examples import dna_label  # local import: ui.examples imports this module
    return dna_label(st.session_state, record)


def prepare_default_ga(state) -> ComparisonResult | None:
    """Run the optimisation with the screen's default settings (seed 0, no experiment mode), as the
    'Optimizasyonu çalıştır' button does, and store it. Used by the example experiments."""
    record = state.get(DNA_RECORD)
    if record is None:
        return None
    circular = bool(state.get(DNA_CIRCULAR, False))
    catalog = tuple(load_catalog().names)
    if block_reason(len(catalog)) or not any(CutIndex(record.sequence, circular, catalog).positions):
        return None  # no catalogue enzyme cuts: nothing to recommend (the screen says so)
    cfg, ga_cfg = default_fitness(len(catalog), load_fitness_config()), load_ga_config()
    fp = ga_fingerprint(record.sequence, circular, catalog, cfg.as_dict(), 0, None)
    res = compare_methods(record.sequence, circular, catalog, cfg, 0, ga_cfg, n_seeds=None)
    store_result(state, GA, res, fp)
    state[GA_FITNESS_CFG] = cfg  # the report's score card uses the same weights
    state[GA_DNA_FP] = dna_fingerprint(record.sequence, circular)
    return res


def _settings(n_catalog: int, base: FitnessConfig, ga_cfg: GAConfig,
              slot=None, opt=None) -> tuple[FitnessConfig, int, int | None]:
    """Draw settings; return (fitness config incl. k, seed, n_seeds or None). May raise ConfigError.
    ``slot`` (a container) is created next to k, for the search button; ``opt`` is the option row (the advanced
    settings are drawn under it)."""
    row = opt or st
    k = int(_num(row, "En fazla kaç enzim birlikte kullanılsın?", "ga_k", min(base.max_enzymes, max(1, n_catalog)),
                 min_value=1, max_value=max(1, n_catalog), step=1, width=300))
    if slot is not None:
        slot(row.container(width="content"))
    with st.expander("Gelişmiş ayarlar"):
        seed = int(_num(st, "Seed (tekrarlanabilirlik)", "ga_seed", 0, min_value=0, step=1))
        indpb = "1 / katalog boyutu" if ga_cfg.indpb is None else f"{ga_cfg.indpb}"
        st.caption(f"Genetik algoritma (config/fitness.yaml; arayüzden değiştirilmez): popülasyon {ga_cfg.population}, "
                   f"nesil {ga_cfg.generations}, çaprazlama olasılığı {ga_cfg.cxpb}, mutasyon olasılığı {ga_cfg.mutpb} "
                   f"(bit başına {indpb}), turnuva {ga_cfg.tournament_size}, elit {ga_cfg.elite}.")
        a, b, c = st.columns(3)
        min_bp = _num(a, "Görünür aralık alt sınır (bp)", "ga_min_bp", float(base.min_bp), min_value=1.0, step=50.0)
        max_bp = _num(b, "Görünür aralık üst sınır (bp)", "ga_max_bp", float(base.max_bp), min_value=2.0, step=500.0)
        target = _num(c, "Hedef parça sayısı", "ga_target", int(base.target_fragments), min_value=1, step=1)
        ref = _num(a, "Referans log10 farkı", "ga_ref", float(base.ref_log_diff), min_value=0.001, step=0.01, format="%.3f")
        st.caption("Ağırlıklar (toplam = ağırlıklı ortalama; ağırlık toplamına bölünür)")
        w1, w2, w3, w4 = st.columns(4)
        w_count = _num(w1, COMPONENT_NAMES["count"], "ga_w_count", float(base.w_count), min_value=0.0, step=0.05)
        w_sep = _num(w2, COMPONENT_NAMES["separation"], "ga_w_sep", float(base.w_separation), min_value=0.0, step=0.05)
        w_enz = _num(w3, COMPONENT_NAMES["enzyme"], "ga_w_enz", float(base.w_enzyme), min_value=0.0, step=0.05)
        w_rng = _num(w4, COMPONENT_NAMES["range"], "ga_w_rng", float(base.w_range), min_value=0.0, step=0.05)
        restore_widget(st.session_state, "ga_experiment")
        experiment = st.checkbox("Deney modu: GA ve rastgele aramayı farklı seed'lerle tekrarla", key="ga_experiment")
        remember_widget(st.session_state, "ga_experiment", experiment)
        n_seeds = int(_num(st, "Tekrar sayısı", "ga_n_seeds", 10, min_value=2, max_value=50, step=1)) if experiment else None
    cfg = replace(base, min_bp=float(min_bp), max_bp=float(max_bp), target_fragments=int(target), ref_log_diff=float(ref),
                  max_enzymes=k, w_count=float(w_count), w_separation=float(w_sep), w_enzyme=float(w_enz), w_range=float(w_rng))
    return cfg, seed, n_seeds


def _components_table(res: ComparisonResult, cfg: FitnessConfig) -> pd.DataFrame:
    best = res.ga.best
    total_w = sum(cfg.weights.values())
    rows = [
        {"Bileşen": COMPONENT_NAMES[c], "Açıklama": COMPONENT_LABELS[c], "Değer (0–1)": round(best.components[c], 4),
         "Ağırlık": cfg.weights[c], "Toplama katkı": round(cfg.weights[c] * best.components[c] / total_w, 4)}
        for c in COMPONENTS
    ]
    rows.append({"Bileşen": "Toplam", "Açıklama": "Ağırlıklı ortalama", "Değer (0–1)": round(best.total, 4),
                 "Ağırlık": total_w, "Toplama katkı": round(best.total, 4)})
    return pd.DataFrame(rows)


def score(value: float) -> str:
    """Fitness with two decimals and a decimal comma (0,90)."""
    return f"{value:.2f}".replace(".", ",")


def card_rows(res: ComparisonResult, cfg: FitnessConfig) -> list[list[str]]:
    """Screen rows of the score card: item, value (0–1), contribution to the total; last row the total."""
    best = res.ga.best
    total_w = sum(cfg.weights.values())
    rows = [[COMPONENT_NAMES[c], score(best.components[c]), score(cfg.weights[c] * best.components[c] / total_w)]
            for c in COMPONENTS]
    return rows + [["Toplam", "", score(best.total)]]


def top_rows(res: ComparisonResult) -> list[list[str]]:
    """Screen rows of the five best alternatives: enzymes and score."""
    return [[" + ".join(r.combo), score(r.total)] for r in res.alternative_results]


def _csv(df: pd.DataFrame) -> bytes:
    return df.to_csv(index=False).encode("utf-8-sig")


def _apply_combo(combo: tuple[str, ...]) -> None:
    st.session_state[TAB1_ENZYMES] = list(combo)
    st.session_state.pop("enzymes", None)  # Module 01 widget re-seeds from TAB1_ENZYMES
    invalidate_result(st.session_state, DIGEST, None)  # old Module 01 result is no longer valid
    st.session_state["ga_applied"] = list(combo)


def visible_line(total: int, visible: int) -> str:
    """"4 parça, hepsi görünür" or "5 parça, 3 tanesi görünür"."""
    return f"{total} parça, hepsi görünür" if visible == total else f"{total} parça, {visible} tanesi görünür"


def fragment_bar(fragments: tuple[int, ...] | list[int], visible: tuple[int, ...] | list[int],
                 legend: bool = True) -> str:
    """Bar with one segment per fragment, widths proportional to the length. A narrow segment shows the number
    without "bp"; a still narrower one shows nothing (CSS container queries), so text never spills; the full list is
    in the title and in the caption under the bar."""
    total = sum(fragments) or 1
    shown = set(visible)
    parts = []
    for i, bp in enumerate(fragments):
        color = BAR_COLORS[i % len(BAR_COLORS)] if bp in shown else OUTSIDE_COLOR
        parts.append(f'<div class="dt-seg" style="flex:{bp / total:.6f} 1 0;background:{color}" title="{bp} bp">'
                     f'<span class="dt-l">{bp} bp</span><span class="dt-n">{bp}</span></div>')
    # segments under SMALL_SEGMENT of the bar are too narrow for their number: they are named under the bar
    small = [bp for bp in fragments if bp / total < SMALL_SEGMENT]
    legend = (f'<div class="dt-bar-small">Küçük parçalar: {" · ".join(str(bp) for bp in sorted(small))} bp</div>'
              if small and legend else "")
    return f'<div class="dt-bar">{"".join(parts)}</div>{legend}'


def _show_result(res: ComparisonResult, cfg: FitnessConfig) -> None:
    """The highlighted result area: recommended enzymes, score, fragments; then the short notes and "uygula"."""
    best = res.ga.best
    with st.container(key="dt_hl_ga"):
        left, right = st.columns([1, 1.35], gap="large", vertical_alignment="center")
        with left:
            st.metric("Önerilen enzimler", " + ".join(best.combo))
            st.caption(search_summary(res))
        with right:
            with st.container(horizontal=True, vertical_alignment="bottom"):
                st.html(f'<span class="dt-small">{visible_line(len(best.fragments), len(best.visible))}</span>',
                        width="content")
                st.space("stretch")
                st.metric(SCORE_LABEL, score(best.total), width="content",
                          help="Ayarlanabilir model tercihlerine (ağırlıklar, görünür aralık) göre puan; kesin doğruluk "
                               "değildir.")
            st.html(fragment_bar(best.fragments, best.visible))
            if len(best.visible) < len(best.fragments):
                st.caption("Soluk parça: görünür aralığın dışında.")
    if len(best.visible) == 1:
        st.info(SINGLE_FRAGMENT_NOTE)
    for note in best.notes:
        if len(best.visible) == 1 and "ayrım bileşeni" in note:
            continue  # said in plain words by SINGLE_FRAGMENT_NOTE above; the technical note stays in the report
        st.caption(note)
    with st.container(horizontal=True, vertical_alignment="center", gap="medium"):
        if st.button("Önerilen kombinasyonu uygula", key="apply_ga",
                     help="DNA ve enzimler sayfasındaki enzim seçimini bu kombinasyonla değiştirir; oradaki eski kesim "
                          "sonucu silinir."):
            _apply_combo(best.combo)
        st.caption(BUFFER_NOTE, width="stretch")
    if st.session_state.get("ga_applied") == list(best.combo):
        st.success(f"Enzim seçimi {' + '.join(best.combo)} olarak güncellendi; eski kesim sonucu silindi.")

    lane_id = ga_best_lane_id(st.session_state)
    set_forward(lambda: st.button(  # drawn in the step row at the bottom of the page
        "Sanal jele geç →", key="send_gel", type="primary", disabled=lane_id is None,
        on_click=send_to_gel, args=(st.session_state, lane_id),
        help="Önerilen kombinasyonun şeridini sanal jele ekler ve 3. modüle (sanal jel) geçer."))


def _show_comparison(res: ComparisonResult) -> None:
    """Method comparison (drawn in the closed box that also explains the combination space)."""
    best = res.ga.best
    if res.optimum is not None:
        gap = res.optimum.total - best.total
        st.caption(f"Tam arama optimumu: {' + '.join(res.optimum.combo)} ({res.optimum.total:.4f}); GA farkı {gap:.4f}.")
    else:
        st.caption(res.exhaustive_note)
    st.dataframe(screen_table(res.table), hide_index=True, width="stretch")
    st.caption("Rastgele aramanın bütçesi = GA'nın benzersiz değerlendirme sayısı. Toplam çağrı önbellekten dönenleri de sayar.")


def search_summary(res: ComparisonResult) -> str:
    """One line under the recommendation, with this run's real numbers: how many of the combinations the GA
    evaluated and whether the exhaustive search confirmed the result (else the gap, or that it was not run)."""
    from ui.tab4 import possessive  # Turkish number suffix ("66'sı")

    tried = f"{res.space} kombinasyonun {possessive(res.ga.unique_evaluations)} denenerek bulundu"
    if res.optimum is None:
        return f"{tried}; tam arama yapılmadı ({res.exhaustive_note})."
    gap = res.optimum.total - res.ga.best.total
    if abs(gap) < 1e-9:
        return f"{tried}; tam aramayla doğrulandı."
    return (f"{tried}; tam arama optimumu {' + '.join(res.optimum.combo)} ({res.optimum.total:.2f}), "
            f"fark {gap:.2f}.")


def _show_cards(res: ComparisonResult, cfg: FitnessConfig) -> None:
    """Under the result: the score card of the recommendation and the 5 best alternatives (whole tables)."""
    from ui.tab1 import table_html  # local import: tab1 imports this module

    left, right = st.columns(2, gap="large")
    with left:
        st.subheader("Puan karnesi", anchor=False)
        st.html(table_html("ga_card", ["Madde", "Değer", "Katkı"], card_rows(res, cfg), right=(1, 2)))
    with right:
        st.subheader("En iyi 5 seçenek", anchor=False)
        st.html(table_html("ga_top5", ["Enzimler", "Puan"], top_rows(res), right=(1,)))


def _show_details(res: ComparisonResult, cfg: FitnessConfig) -> None:
    """Closed box under the cards: components, generation chart, alternatives and CSV downloads."""
    history = pd.DataFrame(res.ga.history).rename(columns={"gen": "Nesil", "best": "En iyi", "mean": "Ortalama"})
    with st.expander("Ayrıntılı sonuçlar (bileşenler, nesil grafiği, alternatifler, CSV indirme)"):
        st.markdown("**Uygunluk puanı bileşenleri (önerilen kombinasyon)**")
        st.dataframe(_components_table(res, cfg), hide_index=True, width="stretch")

        st.markdown("**Nesil – uygunluk puanı (GA, seed " + str(res.ga.seed) + ")**")
        st.line_chart(history.set_index("Nesil"), height=220, color=[CHART_PRIMARY, CHART_SECOND])

        st.markdown(f"**Alternatif en iyi 5 kombinasyon** — kaynak: {res.alternatives_source}")
        st.dataframe(screen_table(res.alternatives), hide_index=True, width="stretch")

        d1, d2, d3, d4 = st.columns(4)
        d1.download_button("Karşılaştırma CSV", _csv(res.table), "ga_karsilastirma.csv", "text/csv", key="dl_cmp")
        d2.download_button("Çalıştırmalar CSV", _csv(res.runs), "ga_calistirmalar.csv", "text/csv", key="dl_runs")
        d3.download_button("Alternatifler CSV", _csv(res.alternatives), "ga_alternatifler.csv", "text/csv", key="dl_alt")
        d4.download_button("Nesil geçmişi CSV", _csv(history), "ga_nesil.csv", "text/csv", key="dl_hist")


def render() -> None:
    step_header(MODULE_GA)
    record = st.session_state.get(DNA_RECORD)
    circular = bool(st.session_state.get(DNA_CIRCULAR, False))
    if record is None:
        st.info("Önce DNA ve enzimler sayfasında bir DNA girin; enzim kombinasyonu o DNA ve yapısıyla aranır.")
        nav_button(MODULE_DNA, "goto_dna_tab2", primary=True)
        return

    try:
        catalog = tuple(load_catalog().names)
        base = load_fitness_config()
        ga_cfg = load_ga_config()
    except DigestTwinError as exc:
        st.error(str(exc))
        return
    n = len(catalog)

    name = _dna_name(record)
    st.html(f'<p class="dt-mu">DNA: <b>{html.escape(name)}</b> · {len(record)} bp · '
            f'{"Halkasal" if circular else "Doğrusal"}</p>')
    non_cutting = CutIndex(record.sequence, circular, catalog).non_cutting
    no_cut = bool(catalog) and len(non_cutting) == len(catalog)  # no valid combination at all
    opt = st.container(key="dt_opt_ga", horizontal=True, vertical_alignment="bottom", gap="large")
    st.html(f'<p class="dt-mu">Denenen {n} enzim: {html.escape(", ".join(catalog) or "—")}</p>')
    if non_cutting and not no_cut:
        st.warning(f"Bu DNA'yı kesmiyor: {', '.join(non_cutting)}. Bu enzimler öneriye girmez.")
    slot: dict = {}
    try:
        cfg, seed, n_seeds = _settings(n, base, ga_cfg, slot=lambda c: slot.setdefault("box", c), opt=opt)
    except DigestTwinError as exc:  # invalid advanced settings (e.g. min >= max)
        st.error(f"Ayarlar geçersiz: {exc}")
        invalidate_result(st.session_state, GA, None)
        st.markdown("_Henüz hesaplanmadı._")
        return

    space = space_size(n, cfg.max_enzymes)
    fp = ga_fingerprint(record.sequence, circular, catalog, cfg.as_dict(), seed, n_seeds)
    reason = block_reason(n)
    with slot["box"]:
        clicked = st.button("Kombinasyonu ara", type="primary", disabled=reason is not None, key="run_ga",
                            help="Genetik algoritma, aynı bütçeli rastgele arama ve tam arama birlikte çalışır.")
    st.caption(f"Kombinasyon uzayı: **{space}** ({n} enzim, en fazla {cfg.max_enzymes} birlikte).")
    if space > UI_EXHAUSTIVE_LIMIT:
        st.warning(f"Uzay {UI_EXHAUSTIVE_LIMIT} sınırını aşıyor; tam arama yapılmayacak.")
    if invalidate_result(st.session_state, GA, fp):
        st.info("Girdiler veya ayarlar değişti; önceki sonuç geçersiz sayıldı ve silindi.")
    if clicked:
        with st.spinner("Genetik algoritma, rastgele arama ve tam arama çalışıyor…"):
            try:
                res = compare_methods(record.sequence, circular, catalog, cfg, seed, ga_cfg, n_seeds=n_seeds)
                store_result(st.session_state, GA, res, fp)
                st.session_state[GA_FITNESS_CFG] = cfg  # same weights in the report's score card
                st.session_state[GA_DNA_FP] = dna_fingerprint(record.sequence, circular)
                st.session_state.pop("ga_applied", None)
            except NoCuttingEnzymeError:
                invalidate_result(st.session_state, GA, None)  # shown calmly below
            except DigestTwinError as exc:
                st.error(str(exc))
    if reason:
        st.warning(reason)

    if no_cut:  # nothing to recommend: no old result may stay on screen
        invalidate_result(st.session_state, GA, None)
    res = current_result(st.session_state, GA, fp)
    if no_cut:
        st.info(no_cut_message(n), icon=":material/info:")
    elif res is None:
        st.markdown("_Henüz hesaplanmadı._")
    else:
        _show_result(res, cfg)
        _show_cards(res, cfg)


def _method_box() -> None:
    with st.expander("Yöntem notu: teknik açıklama ve uygunluk (fitness) formülü"):
        st.markdown(ABOUT)
        st.markdown(TECHNICAL_ABOUT)
        st.markdown(FORMULA_NOTE)
