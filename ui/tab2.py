"""Module 02: AI enzyme combination optimisation screen."""

from __future__ import annotations

from dataclasses import replace

import pandas as pd
import streamlit as st

from digesttwin.enzymes import load_catalog
from digesttwin.exceptions import DigestTwinError
from digesttwin.optimize.baselines import UI_EXHAUSTIVE_LIMIT, space_size
from digesttwin.optimize.compare import ComparisonResult, compare_methods
from digesttwin.optimize.fitness import COMPONENTS, FORMULA_TEXT, CutIndex, FitnessConfig, load_fitness_config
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
    if block_reason(len(catalog)):
        return None
    cfg, ga_cfg = default_fitness(len(catalog), load_fitness_config()), load_ga_config()
    fp = ga_fingerprint(record.sequence, circular, catalog, cfg.as_dict(), 0, None)
    res = compare_methods(record.sequence, circular, catalog, cfg, 0, ga_cfg, n_seeds=None)
    store_result(state, GA, res, fp)
    state[GA_DNA_FP] = dna_fingerprint(record.sequence, circular)
    return res


def _settings(n_catalog: int, base: FitnessConfig, ga_cfg: GAConfig) -> tuple[FitnessConfig, int, int | None]:
    """Draw settings; return (fitness config incl. k, seed, n_seeds or None). May raise ConfigError."""
    c1, _ = st.columns(2)
    k = int(_num(c1, "En fazla enzim (k)", "ga_k", min(base.max_enzymes, max(1, n_catalog)),
                 min_value=1, max_value=max(1, n_catalog), step=1))
    with st.expander("Gelişmiş ayarlar (seed, genetik algoritma ve model tercihleri)"):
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


def _csv(df: pd.DataFrame) -> bytes:
    return df.to_csv(index=False).encode("utf-8-sig")


def _apply_combo(combo: tuple[str, ...]) -> None:
    st.session_state[TAB1_ENZYMES] = list(combo)
    st.session_state.pop("enzymes", None)  # Module 01 widget re-seeds from TAB1_ENZYMES
    invalidate_result(st.session_state, DIGEST, None)  # old Module 01 result is no longer valid
    st.session_state["ga_applied"] = list(combo)


def _show_result(res: ComparisonResult, cfg: FitnessConfig) -> None:
    best = res.ga.best
    st.subheader("Sonuç")
    with st.container(key="dt_best_ga"):
        st.markdown("**Önerilen enzimler ve puan**")
        c1, c2, c3 = st.columns([2, 1, 1])
        c1.metric("Önerilen kombinasyon (GA)", " + ".join(best.combo))
        c2.metric(SCORE_LABEL, f"{best.total:.2f}",
                  help="Ayarlanabilir model tercihlerine (ağırlıklar, görünür aralık) göre puan; kesin doğruluk değildir.")
        c3.metric("Görünür parça", f"{len(best.visible)} / {len(best.fragments)}")
        if res.optimum is not None:
            gap = res.optimum.total - best.total
            st.caption(f"Tam arama optimumu: {' + '.join(res.optimum.combo)} ({res.optimum.total:.4f}); GA farkı {gap:.4f}.")
        else:
            st.caption(res.exhaustive_note)
        st.caption("Görünür parçalar (bp): " + (", ".join(str(f) for f in best.visible) or "yok"))
        for note in best.notes:
            st.caption(note)
        if st.button("Önerilen kombinasyonu uygula (01'in enzim seçimi)", key="apply_ga"):
            _apply_combo(best.combo)
    if st.session_state.get("ga_applied") == list(best.combo):
        st.success(f"01'deki enzim seçimi {' + '.join(best.combo)} olarak güncellendi; 01'deki eski kesim sonucu geçersiz sayıldı.")

    st.markdown("**Yöntem karşılaştırması**")
    st.dataframe(screen_table(res.table), hide_index=True, width="stretch")
    st.caption("Rastgele aramanın bütçesi = GA'nın benzersiz değerlendirme sayısı. Toplam çağrı önbellekten dönenleri de sayar.")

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

    lane_id = ga_best_lane_id(st.session_state)
    set_forward(lambda: st.button(  # drawn in the step row at the bottom of the page
        "Sanal jele geç →", key="send_gel", type="primary", disabled=lane_id is None,
        on_click=send_to_gel, args=(st.session_state, lane_id),
        help="Önerilen kombinasyonun şeridini sanal jele ekler ve 3. modüle (sanal jel) geçer."))


def render() -> None:
    step_header(MODULE_GA)
    st.markdown(ABOUT)
    with st.expander("Teknik açıklama, fitness formülü ve yöntem notu"):
        st.markdown(TECHNICAL_ABOUT)
        st.markdown(FORMULA_NOTE)

    record = st.session_state.get(DNA_RECORD)
    circular = bool(st.session_state.get(DNA_CIRCULAR, False))
    if record is None:
        st.info("Önce 01'de DNA yükleyin. Bu modül 01'deki DNA'yı ve topolojiyi kullanır.")
        nav_button(MODULE_DNA, "goto_dna_tab2", primary=True)
        return
    st.markdown(
        f"**DNA:** {_dna_name(record)} · {len(record)} bp · {'halkasal' if circular else 'doğrusal'} · "
        f"kaynak etiketi: `{_dna_label(record)}` (01'den)"
    )

    try:
        catalog = tuple(load_catalog().names)
        base = load_fitness_config()
        ga_cfg = load_ga_config()
    except DigestTwinError as exc:
        st.error(str(exc))
        return
    n = len(catalog)
    st.caption(f"Katalog: {n} enzim ({', '.join(catalog) or '—'}).")
    non_cutting = CutIndex(record.sequence, circular, catalog).non_cutting
    if non_cutting:
        st.warning(f"Bu DNA'yı kesmiyor: {', '.join(non_cutting)}. Bu enzimler kombinasyona yeni kesim katmaz; "
                   "içeren kombinasyonlar 'gereksiz enzim' sayılır ve önerilmez.")

    try:
        cfg, seed, n_seeds = _settings(n, base, ga_cfg)
    except DigestTwinError as exc:  # invalid advanced settings (e.g. min >= max)
        st.error(f"Ayarlar geçersiz: {exc}")
        invalidate_result(st.session_state, GA, None)
        return

    space = space_size(n, cfg.max_enzymes)
    st.info(f"Kombinasyon uzayı: **{space}** (katalog {n} enzim, en fazla {cfg.max_enzymes}). {SCALE_NOTE}")
    if space > UI_EXHAUSTIVE_LIMIT:
        st.warning(f"Uzay {UI_EXHAUSTIVE_LIMIT} sınırını aşıyor; uygulamada tam arama yapılmayacak.")

    fp = ga_fingerprint(record.sequence, circular, catalog, cfg.as_dict(), seed, n_seeds)
    if invalidate_result(st.session_state, GA, fp):
        st.info("Girdiler veya ayarlar değişti; önceki optimizasyon sonucu geçersiz sayıldı ve silindi.")

    reason = block_reason(n)
    if st.button("Optimizasyonu çalıştır", type="primary", disabled=reason is not None, key="run_ga", width="stretch"):
        with st.spinner("GA, rastgele arama ve tam arama çalışıyor…"):
            try:
                res = compare_methods(record.sequence, circular, catalog, cfg, seed, ga_cfg, n_seeds=n_seeds)
                store_result(st.session_state, GA, res, fp)
                st.session_state[GA_DNA_FP] = dna_fingerprint(record.sequence, circular)
                st.session_state.pop("ga_applied", None)
            except DigestTwinError as exc:
                st.error(str(exc))
    if reason:
        st.warning(reason)

    res = current_result(st.session_state, GA, fp)
    if res is None:
        st.markdown("_Henüz hesaplanmadı._")
    else:
        _show_result(res, cfg)
