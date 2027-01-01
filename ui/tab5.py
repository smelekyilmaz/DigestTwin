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
from digesttwin.compare.report import (NO_DIFFERENCE, NO_KNOWN_CAUSE, NO_KNOWN_CAUSE_PARTIAL, collect, expert_message,
                                       to_html)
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
    persist_key,
    remember_widget,
    restore_widget,
    store_result,
)
from ui.sidebar import MODULE_COMPARE, MODULE_DNA, MODULE_GA, MODULE_REALGEL, nav_button, step_header
from ui.theme import data_uri

SCREEN_SCORE_NOTE = "Uyum puanı deneyin doğruluk olasılığı değildir."
NOTES_IMAGE_KEY = "p_cmp_notes_image"  # SHA-256 of the gel photo the notes were written for
NOTES_STALE = ("Bu notlar önceki jel fotoğrafı için yazılmış olabilir. Rapora girmeden önce kontrol edin; gerekirse "
               "temizleyin.")


def _notes_written(sha: str) -> None:
    """The user edited the notes: they now belong to the current photo."""
    st.session_state[NOTES_IMAGE_KEY] = sha


def _clear_notes(sha: str) -> None:
    """'Notu temizle': empty the notes (widget and its persistent copy); nothing is deleted without this click."""
    st.session_state["cmp_notes"] = ""
    st.session_state[persist_key("cmp_notes")] = ""
    st.session_state[NOTES_IMAGE_KEY] = sha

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
        out[" + ".join(digest.enzymes)] = {
            "fragments": list(digest.fragment_lengths), "enzymes": list(digest.enzymes), "fp": fp, "source": SOURCE_DIGEST,
            "digest": digest}
    ga = state.get(GA_RESULT)
    if ga is not None and state.get(GA_FINGERPRINT):
        best = ga.ga.best
        out[f"{' + '.join(best.combo)} (öneri)"] = {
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


def score_text(score: float) -> str:
    """Score as shown: "100" when it is a whole number (to one decimal), else "99,2"."""
    value = round(score, 1)
    return f"{value:.0f}" if value == int(value) else f"{value:.1f}".replace(".", ",")


LANE_PX = 400  # height of the side-by-side lanes


def expected_y(cal, bp: float) -> float | None:
    """Image row (px) at which the current calibration puts ``bp``: the same model the band sizes come from
    (Calibration.bp_at), solved for y by bisection inside the calibration range. None outside the range."""
    if cal is None or not cal.bp_range[0] <= bp <= cal.bp_range[1]:
        return None
    lo, hi = cal.y_range  # bp falls as y grows
    for _ in range(50):
        mid = (lo + hi) / 2
        value = cal.bp_at(mid)
        if value != value:  # a Southern window that cannot be fitted
            return None
        lo, hi = (mid, hi) if value > bp else (lo, mid)
    return (lo + hi) / 2


def _lane_crop_png(analysis: RealGelAnalysis, lane_index: int) -> bytes | None:
    lane = analysis.lanes[lane_index]
    img = np.clip(analysis.processed.image * 255, 0, 255).astype(np.uint8)
    x0, x1 = max(0, lane.x0 - 4), min(img.shape[1], lane.x1 + 4)
    return _png(img[:, x0:x1])


LABEL_GAP_PX = 17  # smallest distance between two band labels (14 px text)


def spread_labels(ys: list[float], gap: float = LABEL_GAP_PX, lo: float = 8.0, hi: float = LANE_PX - 8.0) -> list[float]:
    """Label rows for bands at rows ``ys`` (same order), at least ``gap`` apart and inside [lo, hi]. Only the labels
    move; a moved label is joined to its band by a thin line. The bands themselves stay where they are."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    out = [0.0] * len(ys)
    prev = None
    for i in order:  # push down
        y = max(ys[i], lo) if prev is None else max(ys[i], prev + gap)
        out[i] = prev = y
    over = (out[order[-1]] - hi) if order else 0.0
    if over > 0:  # the last label ran past the bottom: pull the chain back up
        nxt = None
        for i in reversed(order):
            y = out[i] - over if nxt is None else min(out[i], nxt - gap)
            out[i] = nxt = max(y, lo)
    return out


def _leaders(pairs: list[tuple[float, float]], x0: float, x1: float) -> str:
    """Thin lines from each band row to its moved label row (x in a 0–100 box); unmoved labels need none."""
    paths = "".join(f'<path d="M{x0} {yb:.1f}L{x1} {yl:.1f}" stroke="#8d86a8" stroke-width="1" fill="none" '
                    'vector-effect="non-scaling-stroke"/>' for yb, yl in pairs if abs(yb - yl) > 1.5)
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 {LANE_PX}" preserveAspectRatio="none">'
           f"{paths}</svg>")
    return f'<img class="dt-lead-lines" alt="" src="{data_uri("image/svg+xml", svg.encode())}">'


def side_by_side_html(outcome: Outcome, analysis: RealGelAnalysis, lane_index: int) -> str:
    """Expected lane and the lane cut from the photo, side by side and the same size. Observed bands sit at their
    measured row; an expected band sits where the calibration puts its bp (expected_y). Matched pairs are joined by a
    line; missing (expected, not found) and extra (found, not expected) bands are marked and named, never joined.
    Labels that would overlap are spread apart (spread_labels) and joined to their band by a thin line."""
    m = outcome.match
    height = analysis.processed.image.shape[0]

    def top(y: float) -> float:
        return max(0.0, min(LANE_PX, y / height * LANE_PX))

    cal = analysis.calibration
    exp_bands: list[tuple[float, str, str]] = []  # (row, css class, label)
    obs_bands: list[tuple[float, str, str]] = []
    lines, note = [], ""
    if m is not None:
        for pair in m.pairs:
            ye, yo = expected_y(cal, pair.expected.bp), pair.observed.y
            if ye is not None:
                exp_bands.append((top(ye), "dt-cb", f"{pair.expected.bp:.0f}"))
                lines.append(f"M0 {top(ye):.1f}L100 {top(yo):.1f}")
            obs_bands.append((top(yo), "dt-co dt-co-ok", f"{pair.observed.bp:.0f}"))
        for band in m.missing:
            ye = expected_y(cal, band.bp)
            if ye is not None:
                exp_bands.append((top(ye), "dt-cb dt-cb-miss", f"{band.bp:.0f} · eksik"))
        if m.excluded_expected:  # outside the calibrated range: named, not placed
            sizes = ", ".join(f"{b.bp:.0f}" for b in m.excluded_expected)
            note = f'<span class="dt-cmp-out">{sizes} bp: kalibrasyon aralığı dışında</span>'
        for band in m.extra:
            obs_bands.append((top(band.y), "dt-co dt-co-extra", f"fazla · {band.bp:.0f}"))

    def draw(bands: list[tuple[float, str, str]], label_cls: str) -> tuple[str, str, list[tuple[float, float]]]:
        rows = spread_labels([b[0] for b in bands])
        marks = "".join(f'<span class="{cls}" style="top:{y:.1f}px"></span>' for y, cls, _ in bands)
        labels = "".join(f'<span class="{label_cls}{" dt-lab-miss" if "miss" in cls else ""}'
                         f'{" dt-lab-extra" if "extra" in cls else ""}" style="top:{yl:.1f}px">{text}</span>'
                         for (_, cls, text), yl in zip(bands, rows))
        return marks, labels, [(b[0], yl) for b, yl in zip(bands, rows)]

    exp_marks, exp_labels, exp_pairs = draw(exp_bands, "dt-lab dt-lab-exp")
    obs_marks, obs_labels, obs_pairs = draw(obs_bands, "dt-lab dt-lab-obs")
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 {LANE_PX}" preserveAspectRatio="none">'
           + "".join(f'<path d="{d}" stroke="#8fe3bd" stroke-width="2" stroke-dasharray="5 4" fill="none" '
                     'vector-effect="non-scaling-stroke"/>' for d in lines) + "</svg>")
    crop = _lane_crop_png(analysis, lane_index)
    photo = f'<img alt="Gerçek jelden şerit" src="{data_uri("image/png", crop)}">' if crop else ""
    return ('<div class="dt-cap"><span></span><span>Beklenen</span><span></span><span>Gerçek jel</span><span></span></div>'
            f'<div class="dt-cmp" style="height:{LANE_PX}px">'
            f'<div class="dt-cmp-side">{_leaders(exp_pairs, 100, 86)}{exp_labels}</div>'
            f'<div class="dt-cmp-exp">{exp_marks}{note}</div>'
            f'<img class="dt-cmp-lines" alt="" src="{data_uri("image/svg+xml", svg.encode())}">'
            f'<div class="dt-cmp-obs">{photo}{obs_marks}</div>'
            f'<div class="dt-cmp-side">{_leaders(obs_pairs, 0, 14)}{obs_labels}</div></div>')


def _score_card(outcome: Outcome) -> None:
    """Score card: ring filled by the score, the app's own category and note, matched/missing/extra counts."""
    f = outcome.fuzzy
    m = outcome.match
    st.html(f'<span class="dt-small">Uyum puanı · {html.escape(" + ".join(outcome.enzymes))} · '
            f'{html.escape(outcome.lane_name)}</span>')
    with st.container(key="dt_score"):
        if f.score is None:
            st.html('<div class="dt-scn">—</div>')
            st.error(f.reason or "Puan hesaplanamadı.")
        else:
            st.metric("Uyum puanı (0–100)", score_text(f.score), label_visibility="collapsed")
            st.html(f'<div class="dt-cat">{html.escape(f.category[:1].upper() + f.category[1:])}</div>')
    if m is None:
        st.markdown("_Eşleştirme yapılamadı._")
    else:
        with st.container(key="dt_counts", horizontal=True, gap="large"):
            st.metric("eşleşen", len(m.pairs), width="content")
            st.metric("eksik", len(m.missing), width="content")
            st.metric("fazla", len(m.extra), width="content")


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
    return ('<table class="dt-t" data-t="match"><tr><th>Durum</th><th>Beklenen (bp)</th><th>Bulunan (bp)</th>'
            '<th>Fark</th></tr>' + "".join(rows) + "</table>")


def _compact_matching(outcome: Outcome) -> None:
    table = outcome.table()
    if table.empty:
        st.markdown("_Eşleştirilecek bant yok._")
        return
    st.html(compact_matching_html(table))
    st.caption("Eksik: beklenen bant jelde yok. Fazla: beklenmeyen bant. Fark: (bulunan − beklenen) / beklenen.")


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


MERGED_BAND_RULE = "K8a"  # information note: expected bands made of several fragments


def merged_band_note(outcome: Outcome) -> str:
    """Short screen text of the K8a note, from the expected bands of this result: "500, 400 ve 100 bp'lik
    parçalardan birden fazla var; jelde tek bant görünürler." (different sizes merged: "979 ve 943 bp'lik ...")."""
    def joined(values: list[int]) -> str:
        return str(values[0]) if len(values) == 1 else ", ".join(map(str, values[:-1])) + f" ve {values[-1]}"
    merged = [b for b in outcome.expected if b.comigrating]
    same = sorted({b.members[0] for b in merged if len(set(b.members)) == 1}, reverse=True)
    mixed = [sorted(set(b.members), reverse=True) for b in merged if len(set(b.members)) > 1]
    parts = []
    if same:
        parts.append(f"{joined(same)} bp'lik parçalardan birden fazla var")
    parts += [f"{joined(sizes)} bp'lik parçalar çok yakın" for sizes in mixed]
    return "; ".join(parts) + "; jelde tek bant görünürler." if parts else ""


def _expert_section(outcome: Outcome, circular: bool = False) -> None:
    st.subheader("Olası nedenler", anchor=False)
    ex = outcome.expert
    if ex is None:
        st.markdown("_Uzman sistem çalıştırılmadı: veri yetersiz._")
        return
    message = expert_message(outcome)  # no rule fired and no missing/extra band: "no clear difference"
    if message == NO_DIFFERENCE:  # green only when there is no difference
        st.success(message)
    elif message in (NO_KNOWN_CAUSE, NO_KNOWN_CAUSE_PARTIAL):  # a difference without a known cause: neutral box
        st.html(f'<div class="dt-neutral">{html.escape(message)}</div>')
    elif message:
        st.info(message)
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
        short = merged_band_note(outcome) if finding.rule.id == MERGED_BAND_RULE else ""
        if short:  # short on screen; rule code, limitation and source stay in the report
            st.caption(short)
            continue
        st.caption(f"Bilgi notu ({finding.rule.id}, {finding.rule.name}): {finding.evidence} "
                   f"Sınırlılık: {finding.rule.limitation} Kaynak: {source_markdown(finding.rule.source)}")
    if ex.inactive:
        st.caption(f"Pasif {len(ex.inactive)} kural (kaynak bekleniyor): " + "; ".join(f"{rid} — {why}" for rid, why in ex.inactive))
    st.caption("Uzman sistemin olası açıklamalarıdır, kesin neden değildir.")


def _image_details(analysis: RealGelAnalysis) -> dict[str, str]:
    """Image size, loader notes and the model-mask figures that Module 04 keeps off the screen (report only)."""
    from ui.tab4 import IMAGE_INFO_KEY  # local import: ui.tab4 is a sibling screen module

    info = st.session_state.get(IMAGE_INFO_KEY)
    if not info or info.get("sha") != analysis.image_sha:
        return {}
    out = {"Görüntü boyutu": info["size"]}
    if info.get("notes"):
        out["Görüntü notları"] = " ".join(info["notes"])
    if info.get("mask"):
        out["Model maskesi"] = info["mask"]
    return out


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
        with st.container(key="dt_hl_cmp_empty"):
            st.html('<span class="dt-small">Uyum puanı</span><div class="dt-scn">—</div>')
            st.markdown("**Puan hesaplanmadı.**")
            st.caption(SCORE_NOTE)
            st.subheader("Neden hesaplanmadı?", anchor=False)
            if not sources:
                st.info("Beklenen sonuç yok: önce DNA ve enzimler sayfasında kesim yapın veya enzim kombinasyonu "
                        "arayın.")
                b1, b2 = st.columns(2)
                with b1:
                    nav_button(MODULE_DNA, "goto_dna_tab5")
                with b2:
                    nav_button(MODULE_GA, "goto_ga_tab5")
            if analysis is None:
                st.info("Gözlenen sonuç yok: önce Gerçek jel analizi sayfasında bir jel fotoğrafı yükleyin.")
                nav_button(MODULE_REALGEL, "goto_realgel_tab5")
            st.markdown("_Henüz hesaplanmadı._")
        return

    from ui.examples import dna_name, image_label, provenance  # ui.examples imports this module
    shown_label = image_label(st.session_state, analysis.data_label)
    opt = st.container(key="dt_opt_cmp", horizontal=True, vertical_alignment="bottom", gap="large")
    labels = list(sources)
    _widget("cmp_source", labels[0], labels)
    with opt:
        choice = st.radio("Beklenen", labels, key="cmp_source", horizontal=True, width="content")
    remember_widget(st.session_state, "cmp_source", choice)
    lanes = [i for i in range(len(analysis.lanes)) if i != analysis.ladder_lane]
    if not lanes:
        st.error("Gerçek jel analizinde merdiven dışında şerit yok.")
        return
    names = [analysis.lanes[i].name for i in lanes]
    _widget("cmp_lane", names[0], names)
    with opt:
        lane_name = st.selectbox("Jeldeki şerit", names, key="cmp_lane", width=220)
    remember_widget(st.session_state, "cmp_lane", lane_name)
    tol = float(fuzzy_cfg.tolerance_pct)  # fixed (config/fuzzy.yaml, ±10 %); no screen setting
    src = sources[choice]
    record = st.session_state.get(DNA_RECORD)
    if record is not None:
        # the data label is named when it says something (synthetic / reference / literature data)
        says = any(w in shown_label.lower() for w in ("sentetik", "referans", "gerçek", "literatür"))
        tag = f" ({shown_label})" if says else ""
        st.caption(f"DNA: {dna_name(st.session_state, record)} · {len(record.sequence)} bp · "
                   f"{'halkasal' if st.session_state.get(DNA_CIRCULAR) else 'doğrusal'} · jel: {analysis.image_name}{tag}")
    if analysis.data_label == "sentetik":
        st.warning("**Sentetik örnek, gerçek deney değildir.** Gözlenen veri SENTETİK: sonuç yazılım testidir, "
                   "gerçek deney sonucu değildir.")

    lane_index = lanes[names.index(lane_name)]
    fp, outcome = run_comparison(st.session_state, src, analysis, lane_index, float(tol), fuzzy_cfg, rules, gel_cfg)

    with st.container(key="dt_hl_cmp"):
        left, right = st.columns([1, 1.35], gap="large", vertical_alignment="center")
        with left:
            _score_card(outcome)
        with right:
            st.html(side_by_side_html(outcome, analysis, lane_index))
        st.caption(SCREEN_SCORE_NOTE)
    if outcome.coverage_warning:
        st.warning(outcome.coverage_warning)
    _compact_matching(outcome)
    causes, notes_col = st.columns(2, gap="large")
    with causes:
        _expert_section(outcome, bool(st.session_state.get(DNA_CIRCULAR)))
    report_slot = notes_col.container()

    with report_slot:
        st.subheader("Notlar", anchor=False)
        _widget("cmp_notes", "")
        sha = analysis.image_sha
        if st.session_state.get("cmp_notes", "").strip() and NOTES_IMAGE_KEY not in st.session_state:
            st.session_state[NOTES_IMAGE_KEY] = sha  # notes from before this check: taken as written for this photo
        stale = bool(st.session_state.get("cmp_notes", "").strip()) and st.session_state.get(NOTES_IMAGE_KEY) != sha
        if stale:  # a new photo while notes are filled: warn, never delete on its own
            st.warning(NOTES_STALE)
        notes = st.text_area("Notlar", key="cmp_notes", height=110, placeholder="Rapora eklenecek notlar",
                             label_visibility="collapsed", help="Raporun 'Notlar' bölümünde aynen görünür.",
                             on_change=_notes_written, args=(sha,))
        remember_widget(st.session_state, "cmp_notes", notes)
        if stale:
            st.button("Notu temizle", key="cmp_notes_clear", on_click=_clear_notes, args=(sha,))

    # the Module 01 result is reported even when the GA recommendation is the expected source
    digest = next((v["digest"] for v in sources.values() if "digest" in v), None)
    gel_png, marked_png = _report_images(analysis)
    report = collect(analysis_id=fp[:12], record=record, circular=bool(st.session_state.get(DNA_CIRCULAR)),
                     digest=digest, ga=current_ga(st.session_state), gel=current_gel(st.session_state),
                     real=analysis, outcome=outcome, gel_png=gel_png, marked_png=marked_png,
                     marked_tinted=report_mask(st.session_state) is not None,
                     parameters={"Tolerans (% bp)": tol, "Birlikte göç eşiği (log10)": gel_cfg.comigration_log10_threshold},
                     technical={"fuzzy.yaml kaynağı": fuzzy_cfg.source, "expert_rules.yaml kaynağı": rules.source or "—",
                                "Etkin uzman kuralı": len(rules.active), **_image_details(analysis)},
                     provenance=provenance(st.session_state), notes=notes,
                     **report_extras(st.session_state, digest, analysis))
    page = to_html(report)
    with report_slot:
        b1, b2 = st.container(horizontal=True, gap="small"), None
        b2 = b1
        if pdf_export.find_edge() is not None:
            b1.download_button("Raporu indir (PDF)", lambda: pdf_export.pdf_for(page), f"digesttwin_rapor_{fp[:8]}.pdf",
                               "application/pdf", key="dl_report_pdf", type="primary",
                               on_click="ignore",
                               help="Bilgisayardaki Microsoft Edge ile internetsiz üretilir (birkaç saniye sürebilir).")
        else:
            st.caption(pdf_export.NO_EDGE)
        b2.download_button("Raporu indir (HTML)", page.encode("utf-8"), f"digesttwin_rapor_{fp[:8]}.html",
                           "text/html", key="dl_report_html",
                           on_click="ignore", help="Tek HTML dosyası; internetsiz açılır, tarayıcıdan yazdırılabilir.")
        failed = pdf_export.failure(page)
        if failed:
            st.warning(failed)
