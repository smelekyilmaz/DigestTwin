"""Module 01: DNA and enzyme analysis screen."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from digesttwin.digest import digest
from digesttwin.enzymes import load_catalog
from digesttwin.exceptions import DigestTwinError
from digesttwin.models import DigestResult, EnzymeInfo, SequenceRecord
from digesttwin.sequence_io import load_registered, load_sequence_registry, parse_input, sequence_stats
from ui.restriction_map import draw_linear_map
from ui.session import (
    DNA_CIRCULAR,
    DNA_RECORD,
    TAB1_ENZYMES,
    current_digest,
    digest_fingerprint,
    invalidate_if_changed,
    store_digest,
)

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "data" / "sequences" / "sequences.yaml"
PREVIEW_BASES = 30

INPUT_TEXT = "Metin yapıştır"
INPUT_FILE = "FASTA dosyası yükle"
INPUT_REFERENCE = "Kayıtlı referans dizi"
TOPOLOGIES = ["Doğrusal", "Halkasal"]

# Persistent (non-widget) copies of Module 01 inputs; see _restore().
PERSIST = {
    "input_mode": "p_input_mode",
    "dna_text": "p_dna_text",
    "dna_reference": "p_dna_reference",
    "topology": "p_topology",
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


def preview(seq: str, n: int = PREVIEW_BASES) -> str:
    """Short view of a long sequence: first/last ``n`` bases and the length."""
    if len(seq) <= 2 * n:
        return seq
    return f"{seq[:n]} … {seq[-n:]}  ({len(seq):,} bp)".replace(",", ".")


def _enzyme_label(info: EnzymeInfo) -> str:
    return f"{info.name} — {info.site} ({info.cut_notation}, {info.end_type})"


def _restore(widget_key: str, valid: list | None = None) -> None:
    """Re-seed a widget from its persistent copy.

    Streamlit deletes the state of widgets that are not drawn in a run, so
    Module 01 inputs would be lost after visiting another module. Each widget
    value is mirrored to ``PERSIST[widget_key]`` and restored before drawing.
    """
    persist_key = PERSIST[widget_key]
    if widget_key in st.session_state or persist_key not in st.session_state:
        return
    value = st.session_state[persist_key]
    if valid is not None:  # never restore a value the widget no longer offers
        value = [v for v in value if v in valid] if isinstance(value, list) else value
        if not isinstance(value, list) and value not in valid:
            return
    st.session_state[widget_key] = value


def _remember(widget_key: str, value: object) -> None:
    st.session_state[PERSIST[widget_key]] = value


def _on_upload_change() -> None:
    """User removed the file from the uploader: forget the stored upload."""
    if st.session_state.get("dna_file") is None:
        st.session_state.pop(UPLOAD_RECORD, None)


def _read_input() -> SequenceRecord | None:
    """Draw the input widgets and return a validated record (or None)."""
    registry = load_sequence_registry(REGISTRY)
    options = [INPUT_TEXT, INPUT_FILE] + ([INPUT_REFERENCE] if registry else [])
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
                                      on_change=_on_upload_change)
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
        names = [f"{e.name} ({e.accession})" for e in registry]
        _restore("dna_reference", names)
        chosen = st.selectbox("Referans dizi", names, key="dna_reference")
        _remember("dna_reference", chosen)
        return load_registered(registry[names.index(chosen)])
    except DigestTwinError as exc:
        st.error(str(exc))
        return None


def _show_dna(record: SequenceRecord) -> None:
    stats = sequence_stats(record.sequence)
    st.markdown(f"**{record.name}** · kaynak etiketi: `{record.source_label}`")
    st.code(preview(record.sequence), language=None)
    c1, c2, c3 = st.columns(3)
    c1.metric("Uzunluk", f"{stats.length} bp")
    c2.metric("GC oranı", f"%{stats.gc_percent:.1f}")
    c3.metric("AT oranı", f"%{stats.at_percent:.1f}")
    counts = pd.DataFrame({"Sayı": stats.counts}).rename_axis("Nükleotid")
    st.caption("Nükleotid dağılımı")
    st.bar_chart(counts, height=180)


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


def _show_result(result: DigestResult) -> None:
    lengths = result.fragment_lengths
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Kesim sayısı", len(result.cut_sites))
    c2.metric("Parça sayısı", len(lengths))
    c3.metric("En büyük parça", f"{max(lengths)} bp" if lengths else "—")
    c4.metric("En küçük parça", f"{min(lengths)} bp" if lengths else "—")

    total = sum(lengths)
    if result.total_ok is None:
        st.info("Toplam kontrolü: UYGULANAMAZ — halkasal DNA kesilmedi, parça yok.")
    elif result.total_ok:
        st.success(f"Toplam kontrolü: GEÇTİ ✓ — parçaların toplamı {total} bp = DNA uzunluğu {result.sequence_length} bp.")
    else:
        st.error(f"Toplam kontrolü: BAŞARISIZ ✗ — parçaların toplamı {total} bp ≠ DNA uzunluğu {result.sequence_length} bp.")
    for warning in result.warnings:
        st.warning(warning)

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

    st.markdown("**Doğrusal restriksiyon haritası**")
    fig = draw_linear_map(result.sequence_length, result.cut_sites, circular=result.circular)
    st.pyplot(fig)
    plt.close(fig)
    if result.circular:
        st.caption("Halkasal plazmid haritası: yakında.")


def render() -> None:
    st.title("01 DNA ve Enzim Analizi")
    with st.expander("Yöntem notu ve sınırlılıklar"):
        st.markdown(METHOD_NOTE)

    st.subheader("1. DNA girdisi")
    record = _read_input()
    _restore("topology", TOPOLOGIES)
    topology = st.radio("Topoloji", TOPOLOGIES, horizontal=True, key="topology")
    _remember("topology", topology)
    circular = topology == "Halkasal"
    # Published for other modules (02 reads DNA and topology from here).
    st.session_state[DNA_RECORD] = record
    st.session_state[DNA_CIRCULAR] = circular
    if record is not None:
        _show_dna(record)

    st.subheader("2. Enzim seçimi")
    try:
        catalog = load_catalog()
    except DigestTwinError as exc:
        st.error(f"Enzim kataloğu yüklenemedi: {exc}")
        return
    by_name = {e.name: e for e in catalog.enzymes}
    _restore("enzymes", list(by_name))
    selected = st.multiselect(
        "Enzimler (katalogdaki bütün enzimler seçilebilir)", list(by_name),
        format_func=lambda n: _enzyme_label(by_name[n]), key="enzymes",
    )
    _remember("enzymes", selected)
    if catalog.missing_entries:
        st.caption(f"Katalogda {len(catalog.missing_entries)} kayıt eksik veri: TODO: Merve kaynaktan dolduracak.")

    fingerprint = digest_fingerprint(record.sequence if record else None, circular, selected)
    if invalidate_if_changed(st.session_state, fingerprint):
        st.info("Girdiler değişti; önceki kesim sonucu geçersiz sayıldı ve silindi.")

    st.subheader("3. Kesim analizi")
    if st.button("Kesim analizi yap", type="primary", disabled=fingerprint is None, key="run_digest"):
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
        _show_result(result)
