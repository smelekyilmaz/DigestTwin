"""Module 05: expected vs observed comparison, fuzzy score, expert system, report."""

from __future__ import annotations

import html

import cv2
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

from digesttwin.compare.comparison import STATUS_EXCLUDED, STATUS_EXTRA, STATUS_MATCHED, STATUS_MISSING, Outcome, compare
from digesttwin.compare.expert import LEVEL_LOWER, load_rules
from digesttwin.models import DNA_SOURCE_LABELS, DNA_SOURCE_UNKNOWN
from digesttwin.compare.report import URL_RE
from digesttwin.enzymes import load_catalog
from digesttwin.compare.fuzzy import INPUT_LABELS, INPUT_NAMES, SCALE_FORMULA, SCORE_NOTE, FuzzyConfig, describe_rules, load_fuzzy_config, membership_curves
from digesttwin.compare.report import NO_DIFFERENCE, collect, expert_message, to_html
from digesttwin.exceptions import DigestTwinError
from digesttwin.gel.virtual_gel import (SOURCE_DIGEST, SOURCE_GA, SOURCE_LADDER, GelResult, GelVisual, draw_gel,
                                        load_gel_settings, png_bytes)
from digesttwin.image.analysis import RealGelAnalysis, label_ladder, overlay
from ui.gel_lanes import current_gel_lanes
from ui import pdf_export
from ui.mask_overlay import tint_mask
from ui.session import (
    COMPARISON,
    DNA_CIRCULAR,
    DNA_SOURCE,
    DNA_RECORD,
    GA_FINGERPRINT,
    GA_RESULT,
    GEL_RESULT,
    REALGEL_FINGERPRINT,
    REALGEL_MASK,
    REALGEL_RESULT,
    TAB1_ENZYMES,
    current_digest,
    current_result,
    digest_fingerprint,
    invalidate_dna_dependents,
    invalidate_result,
    payload_fingerprint,
    remember_widget,
    restore_widget,
    store_result,
)
from ui.sidebar import MODULE_COMPARE, MODULE_DNA, MODULE_GA, MODULE_REALGEL, nav_button, step_header

COLORS = {STATUS_MATCHED: "#2ca02c", STATUS_MISSING: "#d62728", STATUS_EXTRA: "#ff7f0e", STATUS_EXCLUDED: "#888888"}
RGB = {k: tuple(int(v[i:i + 2], 16) for i in (1, 3, 5)) for k, v in COLORS.items()}


def _widget(key: str, default, valid=None) -> None:
    restore_widget(st.session_state, key, valid)
    if key not in st.session_state:
        st.session_state[key] = default


def expected_sources(state) -> dict[str, dict]:
    """Available expected sources: {label: {"fragments", "enzymes", "fp", "source"}} (valid results only)."""
    invalidate_dna_dependents(state)
    out: dict[str, dict] = {}
    record = state.get(DNA_RECORD)
    fp = digest_fingerprint(record.sequence if record else None, bool(state.get(DNA_CIRCULAR, False)),
                            state.get(TAB1_ENZYMES) or [])
    digest = current_digest(state, fp)
    if digest is not None:
        out[f"Modül 01 sonucu: {' + '.join(digest.enzymes)}"] = {
            "fragments": list(digest.fragment_lengths), "enzymes": list(digest.enzymes), "fp": fp, "source": SOURCE_DIGEST,
            "digest": digest}
    ga = state.get(GA_RESULT)
    if ga is not None and state.get(GA_FINGERPRINT):
        best = ga.ga.best
        out[f"GA önerisi: {' + '.join(best.combo)}"] = {
            "fragments": list(best.fragments), "enzymes": list(best.combo), "fp": state[GA_FINGERPRINT], "source": SOURCE_GA}
    return out


def current_ga(state):
    """Module 02 result only while it is valid (its fingerprint is set); never a stale recommendation in the report."""
    return state.get(GA_RESULT) if state.get(GA_FINGERPRINT) else None


def current_gel(state) -> GelResult | None:
    """Module 03 result only if it still shows the currently valid lanes (never a stale gel in the report)."""
    gel = state.get(GEL_RESULT)
    if gel is None:
        return None
    shown = [(lay.lane.name, tuple(lay.lane.fragments)) for lay in gel.layouts if lay.lane.source != SOURCE_LADDER]
    current = [(lane.name, tuple(lane.fragments)) for lane in current_gel_lanes(state)]
    return gel if shown == current else None


def _expected_figure(outcome: Outcome) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(2.6, 4.2))
    m = outcome.match
    items = []
    if m is not None:
        items += [(p.expected, STATUS_MATCHED) for p in m.pairs] + [(e, STATUS_MISSING) for e in m.missing]
        items += [(e, STATUS_EXCLUDED) for e in m.excluded_expected]
    else:
        items = [(e, STATUS_EXCLUDED) for e in outcome.expected]
    for band, status in items:
        ax.hlines(band.bp, 0.15, 0.85, color=COLORS[status], linewidth=4)
        ax.text(0.9, band.bp, f"{band.bp:,.0f} bp — {status}".replace(",", " "), va="center", fontsize=7)
    ax.set_yscale("log")
    if items:
        lo, hi = min(b.bp for b, _ in items), max(b.bp for b, _ in items)
        ax.set_ylim(hi * 1.5, lo / 1.5)
    ax.set_xlim(0, 2.4)
    ax.set_xticks([])
    ax.set_ylabel("bp (log)")
    ax.set_title("Beklenen bantlar", fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    return fig


def _observed_image(analysis: RealGelAnalysis, lane_index: int, outcome: Outcome) -> np.ndarray:
    lane = analysis.lanes[lane_index]
    img = np.clip(analysis.processed.image * 255, 0, 255).astype(np.uint8)
    pad = 60
    x0, x1 = max(0, lane.x0 - 4), min(img.shape[1], lane.x1 + 4)
    rgb = cv2.cvtColor(img[:, x0:x1], cv2.COLOR_GRAY2RGB)
    rgb = np.concatenate([rgb, np.zeros((rgb.shape[0], pad, 3), np.uint8)], axis=1)
    status = {}
    if outcome.match is not None:
        status.update({p.observed.number: STATUS_MATCHED for p in outcome.match.pairs})
        status.update({o.number: STATUS_EXTRA for o in outcome.match.extra})
    for obs in outcome.observed:
        st_ = status.get(obs.number, STATUS_EXCLUDED)
        y = int(round(obs.y))
        cv2.line(rgb, (x1 - x0, y), (x1 - x0 + 8, y), RGB[st_], 2)
        label = f"{obs.bp:.0f}" if obs.bp else "-"
        cv2.putText(rgb, label, (x1 - x0 + 10, y + 4), cv2.FONT_HERSHEY_SIMPLEX, 0.33, RGB[st_], 1, cv2.LINE_AA)
    return rgb


def _bp_chart(outcome: Outcome) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(4.5, 3.4))
    m = outcome.match
    if m is not None and m.pairs:
        exp = [p.expected.bp for p in m.pairs]
        obs = [p.observed.bp for p in m.pairs]
        lo, hi = min(exp + obs) / 1.3, max(exp + obs) * 1.3
        grid = np.geomspace(lo, hi, 50)
        tol = outcome.tolerance_pct / 100
        ax.fill_between(grid, grid * (1 - tol), grid * (1 + tol), color="#2ca02c", alpha=0.12, label=f"±{outcome.tolerance_pct:g} % tolerans")
        ax.plot(grid, grid, color="#555", linewidth=1, label="beklenen = gözlenen")
        ax.scatter(exp, obs, color=COLORS[STATUS_MATCHED], zorder=3, label="eşleşen bantlar")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.legend(fontsize=6)
    else:
        ax.text(0.5, 0.5, "Eşleşen çift yok", ha="center", va="center", transform=ax.transAxes)
    ax.set_xlabel("Beklenen bp")
    ax.set_ylabel("Gözlenen bp (kalibrasyon)")
    fig.tight_layout()
    return fig


def _membership_figure(cfg: FuzzyConfig, outcome: Outcome) -> plt.Figure:
    fig, axes = plt.subplots(1, 4, figsize=(11, 2.4))
    values = outcome.fuzzy.inputs.as_dict() if outcome.fuzzy.inputs else {}
    for ax, name in zip(axes, (*INPUT_NAMES, "score")):
        var = cfg.output if name == "score" else cfg.inputs[name]
        x, curves = membership_curves(var)
        for set_name, mu in curves.items():
            ax.plot(x, mu, label=set_name)
        value = outcome.fuzzy.score if name == "score" else values.get(name)
        if value is not None:
            ax.axvline(var.clamp(value), color="k", linestyle="--", linewidth=1)
        ax.set_title("Uyum puanı" if name == "score" else INPUT_LABELS[name], fontsize=8)
        ax.legend(fontsize=5)
        ax.tick_params(labelsize=6)
    fig.tight_layout()
    return fig


STATUS_CLASS = {STATUS_MATCHED: "dt-ok", STATUS_MISSING: "dt-eksik", STATUS_EXTRA: "dt-fazla", STATUS_EXCLUDED: "dt-dis"}


def score_ring(score: float | None) -> str:
    """Ring filled in proportion to the score (0–100; CSS conic-gradient, since st.html removes SVG). Without a
    score: an empty grey ring that says 'hesaplanmadı' (never a 0). The number itself is the st.metric drawn over
    the ring (display only)."""
    if score is None:
        return ('<div class="dt-ring dt-ring-none" role="img" aria-label="Uyum puanı hesaplanmadı"><div class="dt-ring-in">'
                '<b>—</b><span>hesaplanmadı</span></div></div>')
    pct = max(0.0, min(100.0, score))
    return (f'<div class="dt-ring" style="--p:{pct:.2f}%" role="img" aria-label="Uyum puanı {score:.1f} / 100">'
            '<div class="dt-ring-in"><b></b><span>uyum puanı (0–100)</span></div></div>')


def _score_card(outcome: Outcome) -> None:
    """Score card: ring filled by the score, the app's own category and note, matched/missing/extra counts."""
    f = outcome.fuzzy
    m = outcome.match
    with st.container(key="dt_ring"):
        st.html(score_ring(f.score))
        if f.score is not None:
            st.metric("Uyum puanı (0–100)", f"{f.score:.1f}", label_visibility="collapsed")
    with st.container(key="dt_ring_text"):
        if f.score is None:
            st.markdown("**Puan hesaplanmadı.**")
            st.error(f.reason or "Puan hesaplanamadı.")
        else:
            st.markdown(f"**Değerlendirme:** {f.category}")
        st.caption(SCORE_NOTE)
    if m is None:
        st.markdown("_Eşleştirme yapılamadı._")
    else:
        with st.container(key="dt_stats_cmp"):
            k1, k2, k3 = st.columns(3)
            k1.metric("Eşleşen (yeşil)", len(m.pairs))
            k2.metric("Eksik (kırmızı)", len(m.missing))
            k3.metric("Fazla (turuncu)", len(m.extra))
    if outcome.coverage_warning:
        st.warning(outcome.coverage_warning)


def _coverage(outcome: Outcome) -> None:
    m = outcome.match
    cov = outcome.coverage
    if cov is None and m is None:
        return
    with st.expander("Kapsama bilgisi (karşılaştırılabilen bantlar)"):
        if cov is not None:
            st.markdown(f"**Kapsama:** {outcome.match.comparable_expected}/{outcome.total_expected} beklenen bant "
                        f"karşılaştırılabilir ({cov:.0%}; eşik {outcome.min_coverage:.0%}, model tercihi).")
        if m is not None:
            st.caption(f"Karşılaştırma dışı: {len(m.excluded_expected)} beklenen, {len(m.excluded_observed)} gözlenen bant. "
                       "Birlikte göç eden beklenen parçalar tek bant sayılır.")


def _score_details(cfg: FuzzyConfig, outcome: Outcome) -> None:
    f = outcome.fuzzy
    if f.score is None:
        return
    with st.expander("Puan ayrıntıları ve puan nasıl hesaplandı?"):
        st.caption(f"Ham ağırlık merkezi {f.raw_score:.2f}; {SCALE_FORMULA} (c_min = {cfg.centroid_bounds[0]:.2f}, "
                   f"c_max = {cfg.centroid_bounds[1]:.2f}: en düşük ve en yüksek çıktı kümesinin ağırlık merkezi).")
        st.metric("Basit eşik puanı (ablasyon)", f"{outcome.simple_score:.0f}")
        rows = []
        for name in INPUT_NAMES:
            value = f.inputs.as_dict()[name]
            mus = ", ".join(f"{k} {v:.2f}" for k, v in f.memberships[name].items() if v > 0) or "—"
            rows.append({"Girdi": INPUT_LABELS[name], "Değer": round(value, 3), "Üyelik dereceleri": mus})
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        st.markdown("**Tetiklenen kurallar:** " + ", ".join(f"{rid} (derece {deg:.2f} → {out})" for rid, deg, out in f.fired))
        for note in f.inputs.notes:
            st.caption(note)
        st.markdown(
            "Mamdani bulanık çıkarımı: girdiler üçgen/yamuk üyelik fonksiyonlarıyla bulanıklaştırılır; her kuralın derecesi "
            "koşullarının en küçüğüdür (VE = min); kural çıktıları birleştirilir (max) ve ağırlık merkezi puanı verir. "
            f"Parametreler ve kurallar `config/fuzzy.yaml` dosyasındadır (kaynak: {cfg.source}).")
        st.markdown("\n".join(f"- {r}" for r in describe_rules(cfg)))
        fig = _membership_figure(cfg, outcome)
        st.pyplot(fig)
        plt.close(fig)


def _status_style(value: object) -> str:
    return {STATUS_MATCHED: "background-color: #dff3e4; color: #14532d", STATUS_MISSING: "background-color: #fbe0e0; color: #7f1d1d",
            STATUS_EXTRA: "background-color: #ffe9d2; color: #7c2d12"}.get(value, "")


INT_COLUMNS = ("Beklenen bp", "Gözlenen bp", "Gözlenen bant no")
DASH = "—"


def screen_matching_table(table: pd.DataFrame) -> pd.DataFrame:
    """Screen copy of the matching table as text: bp and band numbers as integers ("698"), % error with two
    decimals, empty cells "—". Display only; the computation, the report and the downloads use the table as it is
    (Streamlit's table shows a missing number as "None", so the empty cells are written out here)."""
    def cell(value, fmt) -> str:
        if value is None or (isinstance(value, float) and value != value) or value == "":
            return DASH
        return fmt(value)

    out = table.copy().astype(object)
    for col in out.columns:
        if col in INT_COLUMNS:
            out[col] = [cell(v, lambda x: f"{round(float(x)):d}") for v in table[col]]
        elif col == "% hata":
            out[col] = [cell(v, lambda x: f"{float(x):.2f}") for v in table[col]]
        else:
            out[col] = [cell(v, str) for v in table[col]]
    return out


def _pct(value) -> str:
    """Signed % difference in Turkish style: −%0,96 / +%1,20 (display only)."""
    if value is None or (isinstance(value, float) and value != value):
        return DASH
    v = float(value)
    return f"{'−' if v < 0 else '+'}%{abs(v):.2f}".replace(".", ",")


def compact_matching_html(table: pd.DataFrame) -> str:
    """Short matching table for the result card: status (colour and text), expected bp, found bp, difference %.
    Same rows as the full table; display only."""
    shown = screen_matching_table(table)
    rows = []
    for raw, (_, row) in zip(table.to_dict("records"), shown.iterrows()):
        status = str(raw["Durum"])
        rows.append(f'<tr><td><span class="dt-durum {STATUS_CLASS.get(status, "dt-dis")}">{html.escape(status)}</span></td>'
                    f'<td>{html.escape(row["Beklenen bp"])}</td><td>{html.escape(row["Gözlenen bp"])}</td>'
                    f'<td>{html.escape(_pct(raw["% hata"]))}</td></tr>')
    return ('<table class="dt-t"><tr><th>Durum</th><th>Beklenen (bp)</th><th>Bulunan (bp)</th><th>Fark</th></tr>'
            + "".join(rows) + "</table>")


def _compact_matching(outcome: Outcome) -> None:
    st.subheader("Eşleştirme tablosu", anchor=False)
    table = outcome.table()
    if table.empty:
        st.markdown("_Eşleştirilecek bant yok._")
        return
    st.html(compact_matching_html(table))
    st.caption("Durum: eşleşti (yeşil), eksik (kırmızı: beklenen bant jelde yok), fazla (turuncu: beklenmeyen bant), "
               "karşılaştırma dışı (gri). Fark: (bulunan − beklenen) / beklenen.")


def _matching_table(outcome: Outcome) -> None:
    table = outcome.table()
    if table.empty:
        return
    st.dataframe(screen_matching_table(table).style.map(_status_style, subset=["Durum"]),
                 hide_index=True, width="stretch")
    st.caption("Durum: eşleşti (yeşil), eksik (kırmızı: beklenen bant jelde yok), fazla (turuncu: beklenmeyen bant), "
               "karşılaştırma dışı (renksiz).")


def source_markdown(source: str) -> str:
    """Source text with its http(s) URLs as markdown links (other text unchanged)."""
    return URL_RE.sub(lambda m: f"[{m.group(0)}]({m.group(0)})", source)


def _methylation_table() -> dict[str, dict[str, str]]:
    try:
        return {e.name: e.methylation_map for e in load_catalog().enzymes}
    except DigestTwinError:
        return {}


CIRCULAR_SINGLE_CUT_NOTE = ("Halkasal DNA tek yerden kesilince aynı uzunlukta tek doğrusal parça oluşur. Kesimi "
                            "kesinleştirmek için kesilmemiş kontrol şeridiyle karşılaştırın.")


def circular_single_cut_note(outcome: Outcome, circular: bool) -> str | None:
    """Information line under "no clear difference" when a circular DNA cut once (one fragment of the full length)
    matched its single band: the band alone cannot tell a cut from an uncut DNA (display only)."""
    m = outcome.match
    if (circular and len(outcome.fragments) == 1 and m is not None and len(m.pairs) == 1 and not m.missing
            and not m.extra and expert_message(outcome) == NO_DIFFERENCE):
        return CIRCULAR_SINGLE_CUT_NOTE
    return None


def _expert_section(outcome: Outcome, circular: bool = False) -> None:
    st.subheader("Olası nedenler", anchor=False)
    st.caption("Uzman sistemin (kural tabanı) önerdiği olası açıklamalar; kesin tanı değildir. Her kartta gözlem, "
               "sınırlılık ve kaynak yazar.")
    ex = outcome.expert
    if ex is None:
        st.markdown("_Uzman sistem çalıştırılmadı: veri yetersiz._")
        return
    st.caption(f"DNA kaynağı (01): {outcome.dna_source_label}. Metilasyon kuralları bu seçime göre gösterilir.")
    message = expert_message(outcome)  # no rule fired and no missing/extra band: "no clear difference"
    if message:
        (st.success if not ex.explanations and message != ex.message else st.info)(message)
    note = circular_single_cut_note(outcome, circular)
    if note:
        st.caption(note)
    for finding in ex.explanations:
        r = finding.rule
        kind = f" _({r.kind})_" if r.kind else ""
        lower = f"\n\n_Daha düşük olasılık: {finding.note}._" if finding.level == LEVEL_LOWER else ""
        st.info(f"**[{r.id}] {r.name}**{kind} — Olası açıklama: {r.explanation}{lower}\n\nGözlem: {finding.evidence}\n\n"
                f"Sınırlılık: {r.limitation}\n\nKaynak: {source_markdown(r.source)}")
    for finding in ex.notes:
        st.caption(f"Not ({finding.rule.id}, düşük öncelik): {finding.note} Kaynak: {source_markdown(finding.rule.source)}")
    for finding in ex.info:
        st.caption(f"Bilgi notu ({finding.rule.id}, {finding.rule.name}): {finding.evidence} "
                   f"Sınırlılık: {finding.rule.limitation} Kaynak: {source_markdown(finding.rule.source)}")
    if ex.inactive:
        st.caption(f"Pasif {len(ex.inactive)} kural (kaynak bekleniyor): " + "; ".join(f"{rid} — {why}" for rid, why in ex.inactive))
    st.caption("Açıklamalar olası açıklamalardır, kesin neden değildir.")


def report_mask(state) -> np.ndarray | None:
    """Model band mask stored by Module 04 for the current analysis (None for the classic method or an old mask)."""
    stored = state.get(REALGEL_MASK)
    if stored and state.get(REALGEL_FINGERPRINT) and stored.get("fp") == state.get(REALGEL_FINGERPRINT):
        return stored["mask"]
    return None


def comparison_fingerprint(state, src: dict, lane_index: int, tol: float) -> str:
    # the DNA source is part of the fingerprint: changing it invalidates the expert system result
    dna_source = state.get(DNA_SOURCE) or DNA_SOURCE_UNKNOWN
    return payload_fingerprint([src["fp"], state.get(REALGEL_FINGERPRINT), lane_index, float(tol), dna_source])


def run_comparison(state, src: dict, analysis: RealGelAnalysis, lane_index: int, tol: float, fuzzy_cfg: FuzzyConfig,
                   rules, gel_cfg) -> tuple[str, Outcome]:
    """Stored outcome for these inputs, else compute and store it (used by the screen and the example experiments)."""
    fp = comparison_fingerprint(state, src, lane_index, tol)
    invalidate_result(state, COMPARISON, fp)
    outcome: Outcome | None = current_result(state, COMPARISON, fp)
    if outcome is None:
        record = state.get(DNA_RECORD)
        outcome = compare(fragments=src["fragments"], enzymes=src["enzymes"], source=src["source"], analysis=analysis,
                          lane_index=lane_index, fuzzy_cfg=fuzzy_cfg, rules=rules,
                          comigration_threshold=gel_cfg.comigration_log10_threshold, tolerance_pct=float(tol),
                          sequence=record.sequence if record else None, circular=bool(state.get(DNA_CIRCULAR)),
                          methylation=_methylation_table(), dna_source=state.get(DNA_SOURCE) or DNA_SOURCE_UNKNOWN)
        store_result(state, COMPARISON, outcome, fp)
    return fp, outcome


def prepare_default_comparison(state) -> Outcome | None:
    """Comparison with the screen's default choices (first expected source, first sample lane, YAML tolerance)."""
    sources = expected_sources(state)
    analysis = state.get(REALGEL_RESULT)
    if not sources or analysis is None:
        return None
    lanes = [i for i in range(len(analysis.lanes)) if i != analysis.ladder_lane]
    if not lanes:
        return None
    fuzzy_cfg, rules, (gel_cfg, _) = load_fuzzy_config(), load_rules(), load_gel_settings()
    return run_comparison(state, sources[next(iter(sources))], analysis, lanes[0], float(fuzzy_cfg.tolerance_pct),
                          fuzzy_cfg, rules, gel_cfg)[1]


def _report_images(analysis: RealGelAnalysis) -> tuple[bytes | None, bytes | None]:
    """PNG of the current virtual gel (None if there is no valid gel) and of the marked real gel (drawing only)."""
    gel = current_gel(st.session_state)
    gel_png = None
    if gel is not None:
        fig = draw_gel(gel, GelVisual())
        gel_png = png_bytes(fig, dpi=150)
        plt.close(fig)
    ladder_lane = analysis.ladder_lane if analysis.ladder is not None else None
    rgb = overlay(analysis.processed.image, analysis.lanes, analysis.bands, ladder_lane)
    if ladder_lane is not None:  # mapped bp beside each ladder band, as on the Module 04 screen (drawing only)
        pairs = analysis.calibration.points if analysis.calibration is not None else ()
        rgb = label_ladder(rgb, analysis.lanes[ladder_lane], analysis.lane_bands(ladder_lane), pairs)
    mask = report_mask(st.session_state)
    if mask is not None:  # the model's band mask in colour, as on the Module 04 screen (drawing only)
        rgb = tint_mask(rgb, analysis.processed.image, mask)
    return gel_png, _png(rgb)


def _png(img: np.ndarray) -> bytes | None:
    """PNG of an RGB, grey (uint8) or 0–1 float image, at most 1000 px wide (keeps the report file small)."""
    if img.dtype != np.uint8:
        img = np.clip(img * 255.0, 0, 255).astype(np.uint8)
    if img.shape[1] > 1000:
        scale = 1000 / img.shape[1]
        img = cv2.resize(img, (1000, max(1, round(img.shape[0] * scale))), interpolation=cv2.INTER_AREA)
    ok, buf = cv2.imencode(".png", cv2.cvtColor(img, cv2.COLOR_RGB2BGR) if img.ndim == 3 else img)
    return buf.tobytes() if ok else None


def _figure_png(fig) -> bytes:
    png = png_bytes(fig, dpi=130)
    plt.close(fig)
    return png


def report_extras(state, digest, analysis: RealGelAnalysis) -> dict:
    """Images and tables of the report that the simplified screens no longer show (drawing only; every value comes
    from the results already in the session). Keys are collect()'s arguments; a step that was not run gives None."""
    from digesttwin.image.plots import calibration_figure
    from digesttwin.image.loader import load_image
    from digesttwin.image.settings import load_image_config
    from ui.restriction_map import draw_linear_map
    from ui.tab2 import GA_FITNESS_CFG, _components_table, default_fitness, search_summary
    from ui.tab4 import IMAGE_KEY, _display
    from digesttwin.optimize.fitness import load_fitness_config

    out: dict = {}
    record = state.get(DNA_RECORD)
    if digest is not None and record is not None:
        out["map_png"] = _figure_png(draw_linear_map(len(record.sequence), digest.cut_sites,
                                                     bool(state.get(DNA_CIRCULAR))))
    res = current_ga(state)
    if res is not None:
        cfg = state.get(GA_FITNESS_CFG) or default_fitness(len(load_catalog().names), load_fitness_config())
        comp = _components_table(res, cfg)
        out["ga_components"] = (tuple(comp.columns), tuple(tuple(r) for r in comp.itertuples(index=False)))
        out["search_summary"] = search_summary(res)
        hist = pd.DataFrame(res.ga.history)
        if not hist.empty:
            fig, ax = plt.subplots(figsize=(6, 2.8))
            ax.plot(hist["gen"], hist["best"], label="En iyi", color="#4b3bc8")
            ax.plot(hist["gen"], hist["mean"], label="Ortalama", color="#9aa4b8")
            ax.set_xlabel("Nesil")
            ax.set_ylabel("Uygunluk puanı (0–1)")
            ax.legend(fontsize=8)
            fig.tight_layout()
            out["ga_history_png"] = _figure_png(fig)
    current = state.get(IMAGE_KEY)
    if current is not None and current.get("name") == analysis.image_name:
        try:
            img = load_image(current["data"], current["name"], load_image_config().limits)
            if img.sha256 == analysis.image_sha:
                out["original_png"] = _png(_display(img))
        except DigestTwinError:
            pass
    out["processed_png"] = _png(analysis.processed.image)
    mask = report_mask(state)
    if mask is not None:
        out["mask_png"] = _png(mask.astype(np.float32))
    if analysis.calibration is not None:
        out["calibration_png"] = _figure_png(calibration_figure(analysis))
    return out


ABOUT = ("**Bu modül ne yapar:** Hesaplanan bantları jelde bulunan bantlarla eşleştirir, uyum puanı verir ve farkların "
         "olası nedenlerini gösterir.")
TECHNICAL_ABOUT = ("Beklenen (hesaplanan) bantları gözlenen (gerçek jel) bantlarla Macar algoritmasıyla eşleştirir, bulanık "
                   "mantıkla 0–100 uyum puanı verir ve kural tabanından olası açıklamaları gösterir.")


def _method_box() -> None:
    with st.expander("Yöntem notu (Macar algoritması, bulanık mantık, uzman sistem)"):
        st.markdown(ABOUT)
        st.markdown(TECHNICAL_ABOUT)


def data_chip(data_label: str, shown_label: str) -> str:
    """Always-visible tag: is the observed gel synthetic, real or the user's own (unlabelled) image."""
    if data_label == "sentetik":
        short, full, cls = "Sentetik örnek", "Sentetik örnek (gerçek deney değil)", "dt-chip-syn"
    elif shown_label.startswith("etiketsiz"):
        short, full, cls = "Kullanıcı görüntüsü", "Kullanıcı görüntüsü (etiketsiz)", "dt-chip-user"
    else:
        short, full, cls = "Gerçek jel", f"Gerçek jel ({shown_label})", "dt-chip-real"
    return (f'<span class="dt-cip dt-chip {cls}" title="Gözlenen veri: {html.escape(full)}">'
            f'Gözlenen veri: {html.escape(short)}</span>')


def render() -> None:
    step_header(MODULE_COMPARE)
    try:
        fuzzy_cfg = load_fuzzy_config()
        rules = load_rules()
        gel_cfg, _ = load_gel_settings()
    except DigestTwinError as exc:
        st.error(str(exc))
        return

    sources = expected_sources(st.session_state)
    analysis: RealGelAnalysis | None = st.session_state.get(REALGEL_RESULT)
    if not sources or analysis is None:  # no score: the ring says "hesaplanmadı" and why (never a 0)
        invalidate_result(st.session_state, COMPARISON, None)
        left, right = st.columns([2, 3], gap="medium")
        with left.container(key="dt_card_score"):
            with st.container(key="dt_ring"):
                st.html(score_ring(None))
            with st.container(key="dt_ring_text"):
                st.markdown("**Puan hesaplanmadı.**")
                st.caption(SCORE_NOTE)
        with right.container(key="dt_card_match"):
            st.subheader("Neden hesaplanmadı?", anchor=False)
            if not sources:
                st.info("Beklenen sonuç yok: önce 01'de kesim yapın veya 02'de optimizasyon çalıştırın.")
                b1, b2 = st.columns(2)
                with b1:
                    nav_button(MODULE_DNA, "goto_dna_tab5")
                with b2:
                    nav_button(MODULE_GA, "goto_ga_tab5")
            if analysis is None:
                st.info("Gözlenen sonuç yok: önce 04'te bir jel görüntüsü analiz edin.")
                nav_button(MODULE_REALGEL, "goto_realgel_tab5")
            st.markdown("_Henüz hesaplanmadı._")
        return

    from ui.examples import dna_name, image_label, provenance  # ui.examples imports this module
    shown_label = image_label(st.session_state, analysis.data_label)
    with st.container(key="dt_cmp_bar"):
        c1, c2, c4 = st.columns([4.3, 2.3, 2.1], vertical_alignment="bottom")
    labels = list(sources)
    _widget("cmp_source", labels[0], labels)
    choice = c1.radio("Beklenen kaynak", labels, key="cmp_source", horizontal=True)
    remember_widget(st.session_state, "cmp_source", choice)
    lanes = [i for i in range(len(analysis.lanes)) if i != analysis.ladder_lane]
    if not lanes:
        st.error("Modül 04'te merdiven dışında şerit yok.")
        return
    names = [analysis.lanes[i].name for i in lanes]
    _widget("cmp_lane", names[0], names)
    lane_name = c2.selectbox("Gözlenen şerit (Modül 04)", names, key="cmp_lane")
    remember_widget(st.session_state, "cmp_lane", lane_name)
    tol = float(fuzzy_cfg.tolerance_pct)  # fixed (config/fuzzy.yaml, ±10 %); no screen setting
    src = sources[choice]
    record = st.session_state.get(DNA_RECORD)
    c4.html(data_chip(analysis.data_label, shown_label))
    st.caption(f"DNA: {dna_name(st.session_state, record) if record else '—'} ({len(record.sequence) if record else '—'} bp, "
               f"{'halkasal' if st.session_state.get(DNA_CIRCULAR) else 'doğrusal'}; kaynak: "
               f"{DNA_SOURCE_LABELS.get(st.session_state.get(DNA_SOURCE) or DNA_SOURCE_UNKNOWN)}) · enzimler: {', '.join(src['enzymes'])} · "
               f"görüntü: {analysis.image_name} · veri etiketi: **{shown_label}**")
    if analysis.data_label == "sentetik":
        st.warning("**Sentetik örnek, gerçek deney değildir.** Gözlenen veri SENTETİK: sonuç yazılım testidir, "
                   "gerçek deney sonucu değildir.")

    lane_index = lanes[names.index(lane_name)]
    fp, outcome = run_comparison(st.session_state, src, analysis, lane_index, float(tol), fuzzy_cfg, rules, gel_cfg)

    left, right = st.columns([2, 3], gap="medium")
    with left.container(key="dt_card_score"):
        _score_card(outcome)
    right_card = right.container(key="dt_card_match")
    with right_card:
        _compact_matching(outcome)
        _expert_section(outcome, bool(st.session_state.get(DNA_CIRCULAR)))
        report_slot = st.container()

    with report_slot:
        _widget("cmp_notes", "")
        notes = st.text_area("Notlar", key="cmp_notes", height=90, placeholder="Rapora eklenecek notlar (isteğe bağlı)",
                             help="Raporun 'Notlar' bölümünde aynen görünür.")
        remember_widget(st.session_state, "cmp_notes", notes)

    # the Module 01 result is reported even when the GA recommendation is the expected source
    digest = next((v["digest"] for v in sources.values() if "digest" in v), None)
    gel_png, marked_png = _report_images(analysis)
    report = collect(analysis_id=fp[:12], record=record, circular=bool(st.session_state.get(DNA_CIRCULAR)),
                     digest=digest, ga=current_ga(st.session_state), gel=current_gel(st.session_state),
                     real=analysis, outcome=outcome, gel_png=gel_png, marked_png=marked_png,
                     marked_tinted=report_mask(st.session_state) is not None,
                     parameters={"Tolerans (% bp)": tol, "Birlikte göç eşiği (log10)": gel_cfg.comigration_log10_threshold},
                     technical={"fuzzy.yaml kaynağı": fuzzy_cfg.source, "expert_rules.yaml kaynağı": rules.source or "—",
                                "Etkin uzman kuralı": len(rules.active)},
                     provenance=provenance(st.session_state), notes=notes,
                     **report_extras(st.session_state, digest, analysis))
    page = to_html(report)
    with report_slot:
        b1, b2 = st.columns(2)
        if pdf_export.find_edge() is not None:
            b1.download_button("Raporu indir (PDF)", lambda: pdf_export.pdf_for(page), f"digesttwin_rapor_{fp[:8]}.pdf",
                               "application/pdf", key="dl_report_pdf", type="primary", width="stretch",
                               icon=":material/picture_as_pdf:", on_click="ignore",
                               help="Bilgisayardaki Microsoft Edge ile internetsiz üretilir (birkaç saniye sürebilir).")
        else:
            b1.caption(pdf_export.NO_EDGE)
        b2.download_button("Raporu indir (HTML)", page.encode("utf-8"), f"digesttwin_rapor_{fp[:8]}.html",
                           "text/html", key="dl_report_html", width="stretch", icon=":material/download:",
                           on_click="ignore", help="Tek HTML dosyası; internetsiz açılır, tarayıcıdan yazdırılabilir.")
        failed = pdf_export.failure(page)
        if failed:
            st.warning(failed)
