"""Module 01: DNA and enzyme analysis screen."""

from __future__ import annotations

import html
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from digesttwin.demo import load_demo
from digesttwin.models import (
    DNA_SOURCE_BACTERIAL,
    DNA_SOURCE_EUKARYOTIC,
    DNA_SOURCE_LABELS,
    DNA_SOURCE_UNKNOWN,
    DNA_SOURCE_UNKNOWN_SYNTHETIC,
)
from digesttwin.digest import digest
from digesttwin.enzymes import enzyme_info, load_catalog
from digesttwin.exceptions import DigestTwinError
from digesttwin.models import DigestResult, EnzymeInfo, SequenceRecord
from digesttwin.sequence_io import load_registered, load_sequence_registry, parse_input, sequence_stats
from ui.gel_lanes import digest_lane_id, send_to_gel
from ui.restriction_map import draw_linear_map
from ui.session import (
    DNA_CIRCULAR,
    DNA_SOURCE,
    DNA_RECORD,
    TAB1_ENZYMES,
    current_digest,
    digest_fingerprint,
    invalidate_dna_dependents,
    invalidate_if_changed,
    remember_widget,
    restore_widget,
    store_digest,
)
from ui.sidebar import MODULE_DNA, MODULE_GA, nav_button, set_forward, step_header
from ui.theme import CHART_PRIMARY

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "data" / "sequences" / "sequences.yaml"
PREVIEW_BASES = 30

INPUT_TEXT = "Metin yapıştır"
INPUT_FILE = "FASTA dosyası yükle"
INPUT_REFERENCE = "Kayıtlı referans dizi"
INPUT_DEMO = "Demo verisi (sentetik)"
ABOUT = ("**Bu modül ne yapar:** DNA dizisini doğrular, seçilen restriksiyon enzimlerinin kesim noktalarını bulur, "
         "parça uzunluklarını hesaplar ve restriksiyon haritasını çizer.")
TOPOLOGIES = ["Doğrusal", "Halkasal"]
SEARCH_KEY = "enz_search"
PICK_PREFIX = "enz_pick_"  # row checkboxes of the enzyme table (mirror of the "enzymes" selection)
MAX_FRAGMENT_BOXES = 12  # more fragments: the rest are listed in the table below

# Persistent (non-widget) copies of Module 01 inputs; see _restore().
PERSIST = {
    "input_mode": "p_input_mode",
    "dna_text": "p_dna_text",
    "dna_reference": "p_dna_reference",
    "topology": "p_topology",
    "dna_source": "p_dna_source",
    "enzymes": TAB1_ENZYMES,
}
UPLOAD_RECORD = "p_upload_record"

COL_CUT_POSITION = "Kesimden önceki son baz (1 tabanlı)"
COL_CUT_BETWEEN = "Kesim (bazlar arası)"
CUT_DEFINITION = (
    "Kesim, üst iplikte i. ve i+1. baz arasındadır (i = kesimden önceki son baz, 1 tabanlı). "
    "Biopython `search()` aynı kesim için i+1 değerini verir. "
    "Halkasal DNA'da i = dizi uzunluğu ise kesim son baz ile 1. baz arasındadır (başlangıç/bitiş birleşimi)."
)

METHOD_NOTE = f"""
- Tanıma dizileri, kesim konumları ve uç tipleri Biopython `Bio.Restriction` (REBASE tabanlı) modülünden okunur; elle yazılmaz.
- **Kesim konumu (i):** {CUT_DEFINITION}
  Örnek: AATCTAGAAAAA + XbaI (T^CTAGA) → i = 3 (kesim 3. ve 4. baz arasında); `search()` = 4.
- Parça uzunlukları üst iplik kesim konumlarına göre hesaplanır. Doğrusal: n kesim → n+1 parça; halkasal: n kesim → n parça;
  halkasal ve kesim yok → parça yok ("kesilmedi").
- Aynı noktayı kesen enzimler tek kesim sayılır; kesen enzim adları korunur. Aynı enzimin tekrar seçilmesi bir kez sayılır.
- Doğrusal DNA'nın tam ucuna düşen kesim, kesim sayılmaz (0 bp parça oluşmaz).

**Sınırlılıklar:** Tek tanıma bölgesinde iki kez kesen enzimler (ör. BaeI) desteklenmez ve katalogda reddedilir.
Metilasyon duyarlılığı, yıldız (star) aktivitesi, kısmi kesim ve enzim tamponu uyumluluğu modellenmez.
Yalnızca A/C/G/T kabul edilir; N gibi belirsiz bazlar desteklenmez.
"""

FASTA_MAX_MB = 5  # FASTA upload limit (unchanged when the global upload limit became 50 MB for gel images)


def preview(seq: str, n: int = PREVIEW_BASES) -> str:
    """Short view of a long sequence: first/last ``n`` bases and the length."""
    if len(seq) <= 2 * n:
        return seq
    return f"{seq[:n]} … {seq[-n:]}  ({len(seq):,} bp)".replace(",", ".")


OUTSIDE_CATALOG = "katalog dışı"


def outside_catalog(selection: list[str], catalog: dict[str, EnzymeInfo]) -> dict[str, EnzymeInfo]:
    """Enzymes of the stored selection (e.g. set by an example experiment) that are not in the catalogue but are
    known to Bio.Restriction: kept selectable so that opening Module 01 does not silently drop them."""
    out: dict[str, EnzymeInfo] = {}
    for name in selection:
        if name in catalog or name in out:
            continue
        try:
            out[name] = enzyme_info(name)
        except DigestTwinError:
            continue  # unknown names are dropped, as before
    return out


def _enzyme_label(info: EnzymeInfo) -> str:
    return f"{info.name} — {info.site} ({info.cut_notation}, {info.end_type})"


def _restore(widget_key: str, valid: list | None = None) -> None:
    restore_widget(st.session_state, widget_key, valid, overrides=PERSIST)


def _remember(widget_key: str, value: object) -> None:
    remember_widget(st.session_state, widget_key, value, overrides=PERSIST)


def _on_upload_change() -> None:
    """User removed the file from the uploader: forget the stored upload."""
    if st.session_state.get("dna_file") is None:
        st.session_state.pop(UPLOAD_RECORD, None)


def _read_input() -> SequenceRecord | None:
    """Draw the input widgets and return a validated record (or None)."""
    registry = load_sequence_registry(REGISTRY)
    options = [INPUT_TEXT, INPUT_FILE] + ([INPUT_REFERENCE] if registry else []) + [INPUT_DEMO]
    _restore("input_mode", options)
    mode = st.radio("Girdi yöntemi", options, horizontal=True, key="input_mode")
    _remember("input_mode", mode)
    try:
        if mode == INPUT_TEXT:
            _restore("dna_text")
            text = st.text_area(
                "DNA dizisi (FASTA veya düz metin)", key="dna_text", height=140,
                placeholder=">ornek\nAAAATCTAGAAAAA",
            )
            _remember("dna_text", text)
            return parse_input(text) if text.strip() else None
        if mode == INPUT_FILE:
            upload = st.file_uploader("FASTA dosyası", type=["fasta", "fa", "fna", "txt"], key="dna_file",
                                      on_change=_on_upload_change, max_upload_size=FASTA_MAX_MB)
            if upload is None:
                stored = st.session_state.get(UPLOAD_RECORD)
                if stored is not None:
                    st.caption(f"Yüklü dizi: {stored.name} ({len(stored)} bp). Değiştirmek için yeni dosya yükleyin.")
                return stored
            try:
                text = upload.getvalue().decode("utf-8")
            except UnicodeDecodeError:
                st.error("Dosya UTF-8 metin olarak okunamadı. Lütfen düz metin FASTA dosyası yükleyin.")
                return None
            record = parse_input(text, name=Path(upload.name).stem)
            st.session_state[UPLOAD_RECORD] = record
            return record
        if mode == INPUT_DEMO:
            demo = load_demo()
            st.caption(f"{demo.note} Önerilen enzimler: {', '.join(demo.enzymes)}; topoloji: "
                       f"{'halkasal' if demo.circular else 'doğrusal'}.")
            return demo.record
        names = [f"{e.name} ({e.accession})" for e in registry]
        _restore("dna_reference", names)
        chosen = st.selectbox("Referans dizi", names, key="dna_reference")
        _remember("dna_reference", chosen)
        entry = registry[names.index(chosen)]
        if entry.info_note:
            st.info(entry.info_note + (f" ({entry.info_source})" if entry.info_source else ""))
        return load_registered(entry)
    except DigestTwinError as exc:
        st.error(str(exc))
        return None


def _load_demo() -> None:
    """Button callback (runs before the widgets are drawn): switch Module 01 to the synthetic demo."""
    try:
        demo = load_demo()
    except DigestTwinError as exc:
        st.session_state["demo_error"] = str(exc)
        return
    values = {"input_mode": INPUT_DEMO, "enzymes": demo.enzymes, "topology": TOPOLOGIES[1] if demo.circular else TOPOLOGIES[0],
              "dna_source": DNA_SOURCE_UNKNOWN_SYNTHETIC}
    for key, value in values.items():
        st.session_state[key] = value
        _remember(key, value)


def _show_dna(record: SequenceRecord) -> None:
    stats = sequence_stats(record.sequence)
    from ui.examples import dna_label, dna_name  # local import: ui.examples imports tab1 lazily too
    st.markdown(f"**{dna_name(st.session_state, record)}** · kaynak etiketi: `{dna_label(st.session_state, record)}`")
    st.code(preview(record.sequence), language=None)
    c1, c2, c3 = st.columns(3)
    c1.metric("Uzunluk", f"{stats.length} bp")
    c2.metric("GC oranı", f"%{stats.gc_percent:.1f}")
    c3.metric("AT oranı", f"%{stats.at_percent:.1f}")
    counts = pd.DataFrame({"Sayı": stats.counts}).rename_axis("Nükleotid")
    st.caption("Nükleotid dağılımı")
    st.bar_chart(counts, height=180, color=CHART_PRIMARY)


def _cut_table(result: DigestResult) -> pd.DataFrame:
    """Cut-site table. ``CutSite.position`` is i = last base before the cut (1-based)."""
    n = result.sequence_length
    columns = ["No", COL_CUT_POSITION, COL_CUT_BETWEEN, "Enzim(ler)"]
    rows = []
    for no, s in enumerate(result.cut_sites, start=1):
        after = 1 if s.position == n else s.position + 1  # circular origin junction: n | 1
        rows.append({"No": no, COL_CUT_POSITION: s.position, COL_CUT_BETWEEN: f"{s.position} | {after}",
                     "Enzim(ler)": ", ".join(s.enzymes)})
    return pd.DataFrame(rows, columns=columns)


def _fragment_table(result: DigestResult) -> pd.DataFrame:
    rows = [
        {"No": i, "Başlangıç": f.start, "Bitiş": f.end, "Uzunluk (bp)": f.length, "Başa sarar": "evet" if f.wraps_origin else "hayır"}
        for i, f in enumerate(result.fragments, start=1)
    ]
    return pd.DataFrame(rows, columns=["No", "Başlangıç", "Bitiş", "Uzunluk (bp)", "Başa sarar"])


@st.cache_data(max_entries=16, show_spinner=False)
def cut_counts(sequence: str, circular: bool, names: tuple[str, ...]) -> dict[str, int | None]:
    """Number of cuts of each enzyme alone, from the app's own digest function (None if it cannot be computed)."""
    counts: dict[str, int | None] = {}
    for name in names:
        try:
            counts[name] = len(digest(sequence, [name], circular).cut_sites)
        except DigestTwinError:
            counts[name] = None
    return counts


def matches(info: EnzymeInfo, query: str) -> bool:
    """Search box filter: enzyme name or recognition site (case-insensitive)."""
    q = query.strip().lower()
    return not q or q in info.name.lower() or q in info.site.lower() or q in info.cut_notation.lower()


def _toggle(name: str) -> None:
    """Row checkbox callback: add/remove ``name`` in the one selection (the "enzymes" widget and its persistent copy).
    The selection lives outside the table, so filtering the table never drops a selected enzyme."""
    current = list(st.session_state.get("enzymes") or st.session_state.get(TAB1_ENZYMES) or [])
    if st.session_state.get(PICK_PREFIX + name):
        if name not in current:
            current.append(name)
    else:
        current = [n for n in current if n != name]
    st.session_state["enzymes"] = current
    _remember("enzymes", current)


def _enzyme_table(infos: dict[str, EnzymeInfo], outside: dict[str, EnzymeInfo], selected: list[str],
                  counts: dict[str, int | None] | None) -> None:
    query = st.text_input("Enzim ara", key=SEARCH_KEY, placeholder="ad veya tanıma dizisi, örn. EcoRI",
                          help="Yalnızca tabloyu süzer; seçili enzimler seçili kalır.")
    rows = [n for n, info in infos.items() if matches(info, query)]
    widths = [1.5, 1.5, 1.3, 1.0]
    head = st.columns(widths, vertical_alignment="center")
    for col, title in zip(head, ("Enzim", "Tanıma dizisi", "Uç", "Kesim sayısı")):
        col.html(f'<span class="dt-th">{title}</span>')
    with st.container(key="dt_enz_table", height=min(28 * max(len(rows), 1) + 8, 236), border=False):
        if not rows:
            st.caption("Aramaya uyan enzim yok.")
        for name in rows:
            info = infos[name]
            st.session_state[PICK_PREFIX + name] = name in selected  # the row shows the current selection
            c1, c2, c3, c4 = st.columns(widths, vertical_alignment="center")
            c1.checkbox(name + (f" ({OUTSIDE_CATALOG})" if name in outside else ""), key=PICK_PREFIX + name,
                        on_change=_toggle, args=(name,))
            c2.html(f'<span class="dt-td">{html.escape(info.cut_notation)}</span>')
            c3.html(f'<span class="dt-td">{html.escape(info.end_type)}</span>')
            n = None if counts is None else counts.get(name)
            c4.html(f'<span class="dt-td">{"—" if n is None else n}</span>')


def _fragment_boxes(result: DigestResult) -> None:
    lengths = result.fragment_lengths
    st.markdown("**Hesaplanan parçalar**")
    if not lengths:
        st.caption("Parça yok (halkasal DNA kesilmedi).")
        return
    boxes = "".join(f'<div>{i}. parça<strong>{bp} bp</strong></div>'
                    for i, bp in enumerate(lengths[:MAX_FRAGMENT_BOXES], start=1))
    st.html(f'<div class="dt-sayi">{boxes}</div>')
    more = len(lengths) - MAX_FRAGMENT_BOXES
    st.caption(f"Kesim noktası: {len(result.cut_sites)} · parça: {len(lengths)}"
               + (f" · {more} parça daha aşağıdaki tabloda." if more > 0 else ""))


def _show_result(result: DigestResult) -> None:
    """Under the cards: total check (always visible) and closed boxes with the map and the tables."""
    lengths = result.fragment_lengths
    total = sum(lengths)
    if result.total_ok is None:
        st.info("Toplam kontrolü: UYGULANAMAZ — halkasal DNA kesilmedi, parça yok.")
    elif result.total_ok:
        st.success(f"Toplam kontrolü: GEÇTİ ✓ — parçaların toplamı {total} bp = DNA uzunluğu {result.sequence_length} bp.")
    else:
        st.error(f"Toplam kontrolü: BAŞARISIZ ✗ — parçaların toplamı {total} bp ≠ DNA uzunluğu {result.sequence_length} bp.")
    for warning in result.warnings:
        st.warning(warning)

    with st.expander("Restriksiyon haritası"):
        fig = draw_linear_map(result.sequence_length, result.cut_sites, circular=result.circular)
        st.pyplot(fig)
        plt.close(fig)

    with st.expander("Kesim noktaları ve parçalar (özet, tablolar, CSV indirme)"):
        with st.container(key="dt_stats_digest"):
            c1, c2, c3 = st.columns(3)
            c1.metric("DNA uzunluğu", f"{result.sequence_length} bp")
            c2.metric("Kesim noktası", len(result.cut_sites))
            c3.metric("Parça sayısı", len(lengths))
        c1, c2 = st.columns(2)
        c1.metric("En büyük parça", f"{max(lengths)} bp" if lengths else "—")
        c2.metric("En küçük parça", f"{min(lengths)} bp" if lengths else "—")
        cuts, frags = _cut_table(result), _fragment_table(result)
        left, right = st.columns(2)
        with left:
            st.markdown("**Kesim noktaları**")
            st.dataframe(cuts, hide_index=True, width="stretch")
            st.caption(CUT_DEFINITION)
            st.download_button("Kesimleri CSV indir", cuts.to_csv(index=False).encode("utf-8-sig"),
                               "kesim_noktalari.csv", "text/csv", key="dl_cuts")
        with right:
            st.markdown("**Parçalar**")
            st.dataframe(frags, hide_index=True, width="stretch")
            st.download_button("Parçaları CSV indir", frags.to_csv(index=False).encode("utf-8-sig"),
                               "parcalar.csv", "text/csv", key="dl_fragments")


def render() -> None:
    step_header(MODULE_DNA)
    left, right = st.columns(2, gap="medium")
    with left.container(key="dt_card_dna"):
        st.subheader("DNA dizisi", anchor=False)
        _restore("topology", TOPOLOGIES)
        topology = st.radio("DNA yapısı", TOPOLOGIES, horizontal=True, key="topology")
        _remember("topology", topology)
        circular = topology == "Halkasal"
        if "demo_error" in st.session_state:
            st.error(st.session_state.pop("demo_error"))
        record = _read_input()
        if record is not None:
            from ui.examples import dna_name  # local import: ui.examples imports tab1 lazily too
            st.html(f'<span class="dt-cip">{html.escape(dna_name(st.session_state, record))}</span>'
                    f'<span class="dt-cip">{len(record)} bp</span><span class="dt-cip">{topology}</span>')
        demo_mode = st.session_state.get("input_mode") == INPUT_DEMO
        sources = ([DNA_SOURCE_UNKNOWN_SYNTHETIC] if demo_mode else [DNA_SOURCE_UNKNOWN]) + [DNA_SOURCE_BACTERIAL, DNA_SOURCE_EUKARYOTIC]
        _restore("dna_source", sources)
        dna_source = st.radio("DNA kaynağı", sources, horizontal=True, key="dna_source", format_func=DNA_SOURCE_LABELS.get,
                              help="Uzman sistem metilasyon açıklamaları için: Dam/Dcm bakteriyel metilasyondur; CpG metilasyonu "
                                   "ökaryotik DNA'da beklenir. Kesim hesabını değiştirmez.")
        _remember("dna_source", dna_source)
        st.button("Demo verisini yükle", key="load_demo", on_click=_load_demo, icon=":material/science:",
                  help="Sentetik 2 000 bp demo dizisini (XbaI ve SmaI siteleri bilinen konumlarda) ve enzimleri yükler.")
        st.caption("Demo verisi **sentetiktir** (yapay 2 000 bp dizi); gerçek bir organizmaya ait değildir.")
    # Published for other modules (02 reads DNA and topology from here; 05 reads the DNA source).
    st.session_state[DNA_RECORD] = record
    st.session_state[DNA_CIRCULAR] = circular
    st.session_state[DNA_SOURCE] = dna_source
    invalidate_dna_dependents(st.session_state)  # a GA result for another DNA is no longer valid

    with right.container(key="dt_card_props"):
        st.subheader("Restriksiyon enzimleri", anchor=False)
        try:
            catalog = load_catalog()
        except DigestTwinError as exc:
            st.error(f"Enzim kataloğu yüklenemedi: {exc}")
            return
        by_name = {e.name: e for e in catalog.enzymes}
        manual = {e.name: e for e in catalog.manual}  # selectable by hand only; not used by Module 02
        outside = {**manual, **outside_catalog(st.session_state.get(TAB1_ENZYMES) or [], {**by_name, **manual})}
        options = [*by_name, *outside]
        _restore("enzymes", options)
        infos = {**by_name, **outside}
        counts = cut_counts(record.sequence, circular, tuple(options)) if record is not None else None
        _enzyme_table(infos, outside, list(st.session_state.get("enzymes") or []), counts)
        selected = st.multiselect(
            "Seçili enzimler", options,
            format_func=lambda n: _enzyme_label(by_name[n]) if n in by_name else f"{_enzyme_label(outside[n])} "
                                  f"— {OUTSIDE_CATALOG}",
            key="enzymes", placeholder="Enzim seçin",
            help="Tablodaki işaretlerle aynı seçimdir; buradan da eklenip çıkarılabilir.",
        )
        if outside:
            st.caption(f"{', '.join(outside)}: {OUTSIDE_CATALOG}. Yalnızca burada elle seçilir; kesim Bio.Restriction'daki "
                       f"tanıma dizisiyle hesaplanır. Optimizasyon (02) yalnızca katalogdaki {len(by_name)} enzimi kullanır; "
                       "metilasyon bilgisi olmadığı için metilasyon kuralı bu enzimler için çalışmaz.")
        _remember("enzymes", selected)
        if catalog.missing_entries:
            st.caption(f"Katalogda {len(catalog.missing_entries)} kayıt eksik veri: TODO: Merve kaynaktan dolduracak.")
        if record is None:
            st.caption("Kesim sayısı DNA girilince hesaplanır (—: DNA yok).")

        fingerprint = digest_fingerprint(record.sequence if record else None, circular, selected)
        if invalidate_if_changed(st.session_state, fingerprint):
            st.info("Girdiler değişti; önceki kesim sonucu geçersiz sayıldı ve silindi.")
        if st.button("Kesim analizi yap", type="primary", disabled=fingerprint is None, key="run_digest", width="stretch"):
            try:
                store_digest(st.session_state, digest(record.sequence, selected, circular), fingerprint)  # type: ignore[union-attr]
            except DigestTwinError as exc:
                st.error(str(exc))
        if fingerprint is None:
            st.caption("Analiz için geçerli bir DNA dizisi ve en az bir enzim gerekir.")
        result = current_digest(st.session_state, fingerprint)
        if result is None:
            st.markdown("_Henüz hesaplanmadı._")
        else:
            _fragment_boxes(result)

    if result is not None:
        _show_result(result)
    if record is not None:
        with st.expander("DNA özeti (dizi, uzunluk, GC oranı, nükleotid dağılımı)"):
            _show_dna(record)
    with st.expander("Yöntem notu ve sınırlılıklar"):
        st.markdown(ABOUT)
        st.markdown(METHOD_NOTE)

    if result is not None:
        lane_id = digest_lane_id(st.session_state)

        def forward() -> None:  # drawn in the step row at the bottom of the page
            nav_button(MODULE_GA, "goto_ga_tab1", "Enzim kombinasyonuna geç →")
            st.button("Sanal jele geç →", key="send_gel_tab1", type="primary", on_click=send_to_gel,
                      args=(st.session_state, lane_id),
                      help="Bu kesim sonucunu 3. modülde (sanal jel) şerit olarak ekler ve sanal jele geçer.")

        set_forward(forward)
