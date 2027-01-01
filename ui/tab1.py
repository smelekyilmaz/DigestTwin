"""Module 01: DNA and enzyme analysis screen."""

from __future__ import annotations

import html
from pathlib import Path

from collections import Counter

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
from ui.tab2 import fragment_bar

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "data" / "sequences" / "sequences.yaml"
PREVIEW_BASES = 30

INPUT_TEXT = "Metin yapıştır"
INPUT_FILE = "FASTA dosyası yükle"
INPUT_REFERENCE = "Kayıtlı referans dizi"
INPUT_DEMO = "Demo verisi (sentetik)"
ABOUT = ("**Bu modül ne yapar:** DNA dizisini doğrular, seçilen restriksiyon enzimlerinin kesim noktalarını bulur, "
         "parça uzunluklarını hesaplar. Restriksiyon haritası raporda yer alır.")
TOPOLOGIES = ["Doğrusal", "Halkasal"]
TOPOLOGY_HINT = "Plazmitler halkasal, PCR ürünleri doğrusaldır."
SEARCH_KEY = "enz_search"
PICK_PREFIX = "enz_pick_"  # row checkboxes of the enzyme table (mirror of the "enzymes" selection)
MAX_SUMMARY_GROUPS = 6  # result line: at most this many fragment sizes, the rest are counted ("+ 4 parça")
MAX_LISTED_FRAGMENTS = 6  # more fragments than this: big "22 parça" and the grouped sizes in a smaller line
POSITION_NOTE = "Konum: kesimden önceki son baz (1 tabanlı); kesim bu baz ile sonraki baz arasındadır."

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


def _read_input(mode: str) -> SequenceRecord | None:
    """Draw the text box or the uploader of ``mode`` and return a validated record (or None)."""
    # Simplified screen (2026-12-30): only pasted text and FASTA upload. The registered references and the
    # synthetic demo stay in the code (experiments, example functions) but are not offered here.
    try:
        if mode == INPUT_TEXT:
            _restore("dna_text")
            text = st.text_area(
                "DNA dizisi (FASTA veya düz metin)", key="dna_text", height=140,
                placeholder=">ornek\nAAAATCTAGAAAAA",
            )
            _remember("dna_text", text)
            return parse_input(text) if text.strip() else None
        if mode == INPUT_FILE:  # (any other stored mode falls back to the first option above)
            upload = st.file_uploader("FASTA dosyası", type=["fasta", "fa", "fna", "txt"], key="dna_file",
                                      on_change=_on_upload_change, max_upload_size=FASTA_MAX_MB)
            if upload is None:
                stored = st.session_state.get(UPLOAD_RECORD)
                if stored is not None:
                    st.html(f'<div class="dt-up"><b>{html.escape(stored.name)}</b><span>{len(stored)} bp yüklendi. '
                            'Değiştirmek için yeni dosya yükleyin.</span></div>')
                return stored
            try:
                text = upload.getvalue().decode("utf-8")
            except UnicodeDecodeError:
                st.error("Dosya UTF-8 metin olarak okunamadı. Lütfen düz metin FASTA dosyası yükleyin.")
                return None
            record = parse_input(text, name=Path(upload.name).stem)
            st.session_state[UPLOAD_RECORD] = record
            return record
        return None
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


def tr_number(value: float, digits: int = 1) -> str:
    """Decimal comma (51,2)."""
    return f"{value:.{digits}f}".replace(".", ",")


def dna_summary_html(name: str, length: int, gc: float, at: float, label: str | None = None) -> str:
    """"DNA özeti": name, length, GC and AT ratio (the name comes from the user: escaped)."""
    cells = [(html.escape(name), "dizi adı"), (f"{length} bp", "uzunluk"), (f"%{tr_number(gc)}", "GC oranı"),
             (f"%{tr_number(at)}", "AT oranı")]
    tag = f'<span class="dt-tag">{html.escape(label)}</span>' if label else ""
    return ('<div class="dt-nt">' + "".join(f"<div><b>{v}</b><small>{k}</small></div>" for v, k in cells)
            + f"</div>{tag}")


def _show_dna(record: SequenceRecord) -> None:
    stats = sequence_stats(record.sequence)
    from ui.examples import dna_label, dna_name  # local import: ui.examples imports tab1 lazily too
    label = dna_label(st.session_state, record)
    # the data label is shown only when it says something (synthetic / reference / literature data), not for the
    # user's own input
    shown = label if any(w in label.lower() for w in ("sentetik", "referans", "gerçek", "literatür")) else None
    st.html(dna_summary_html(dna_name(st.session_state, record), stats.length, stats.gc_percent, stats.at_percent,
                             shown))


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


def table_html(name: str, headers: list[str], rows: list[list[str]], right: tuple[int, ...] = ()) -> str:
    """Plain screen table (thin row lines). ``rows`` hold text that is escaped here; ``right``: right-aligned
    columns. ``data-t`` names the table (tests read it)."""
    def cls(i: int) -> str:
        return ' class="r"' if i in right else ""
    head = "".join(f"<th{cls(i)}>{html.escape(h)}</th>" for i, h in enumerate(headers))
    body = "".join("<tr>" + "".join(f"<td{cls(i)}>{html.escape(str(v))}</td>" for i, v in enumerate(row)) + "</tr>"
                   for row in rows)
    return f'<div class="dt-scroll"><table class="dt-t" data-t="{name}"><tr>{head}</tr>{body}</table></div>'


def cut_rows(result: DigestResult) -> list[list[str]]:
    """Screen rows of the cut sites: enzyme(s) and position i (last base before the cut, 1-based)."""
    return [[", ".join(s.enzymes), str(s.position)] for s in result.cut_sites]


def fragment_rows(result: DigestResult) -> list[list[str]]:
    """Screen rows of the fragments: start → end and length."""
    return [[f"{f.start} → {f.end}", f"{f.length} bp"] for f in result.fragments]


def grouped_sizes(lengths: list[int] | tuple[int, ...]) -> str:
    """All fragment sizes, largest first, equal sizes grouped: "1151 · 1004 · 500 × 5 · 100 × 5 bp"."""
    groups = sorted(Counter(lengths).items(), key=lambda kv: -kv[0])
    # no-break spaces: "500 × 5" and the closing "bp" never split across lines
    return " · ".join(f"{bp}\u00a0×\u00a0{n}" if n > 1 else str(bp) for bp, n in groups) + "\u00a0bp"


def fragment_summary(lengths: list[int] | tuple[int, ...], limit: int = MAX_SUMMARY_GROUPS) -> str:
    """Fragment sizes for the result line, largest first; equal sizes grouped ("500 bp × 5"). Without repeats:
    "3406 + 1136 bp". More than ``limit`` sizes: the rest are counted."""
    if not lengths:
        return "Parça yok"
    groups = sorted(Counter(lengths).items(), key=lambda kv: -kv[0])
    shown, rest = groups[:limit], groups[limit:]
    if all(n == 1 for _, n in shown):
        text = " + ".join(str(bp) for bp, _ in shown) + " bp"
    else:
        text = " + ".join(f"{bp} bp × {n}" if n > 1 else f"{bp} bp" for bp, n in shown)
    if rest:
        text += f" + {sum(n for _, n in rest)} parça daha"
    return text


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
    with st.container(key="dt_enz_table", border=False):  # every enzyme visible: no inner scrolling, no half row
        if not rows:
            st.caption("Aramaya uyan enzim yok.")
        for name in rows:
            info = infos[name]
            st.session_state[PICK_PREFIX + name] = name in selected  # the row shows the current selection
            c1, c2, c3, c4 = st.columns(widths, vertical_alignment="center")
            c1.checkbox(name, key=PICK_PREFIX + name,
                        on_change=_toggle, args=(name,))
            c2.html(f'<span class="dt-td">{html.escape(info.cut_notation)}</span>')
            c3.html(f'<span class="dt-td">{html.escape(info.end_type)}</span>')
            n = None if counts is None else counts.get(name)
            c4.html(f'<span class="dt-td">{"—" if n is None else n}</span>')


def result_line(result: DigestResult, topology: str) -> str:
    """Small line under the fragment sizes: length, topology, number of cuts and the total check."""
    if result.total_ok is None:
        check = "kesilmedi, parça yok"
    elif result.total_ok:
        check = "toplam tutuyor ✓"
    else:
        check = "toplam tutmuyor ✗"
    return f"{result.sequence_length} bp · {topology} · {len(result.cut_sites)} kesim · {check}"


def _show_result(result: DigestResult, topology: str) -> None:
    """The highlighted result area (fragment sizes and the proportional bar), then the cut-site and fragment tables.
    The restriction map, the CSV downloads and the method note are in the report."""
    lengths = result.fragment_lengths
    total = sum(lengths)
    with st.container(key="dt_hl_digest"):
        left, right = st.columns([1, 1.35], gap="large", vertical_alignment="center")
        many = len(lengths) > MAX_LISTED_FRAGMENTS  # many fragments: count big, grouped sizes below
        big = f"{len(lengths)} parça" if many else fragment_summary(lengths)
        sizes = f'<div class="dt-mid">{grouped_sizes(lengths)}</div>' if many else ""
        left.html(f'<span class="dt-small">Parçalar</span><div class="dt-big">{big}</div>{sizes}'
                  f'<span class="dt-small">{html.escape(result_line(result, topology))}</span>')
        if lengths:
            # grouped sizes are already listed on the left: the bar does not repeat them
            right.html(fragment_bar(sorted(lengths, reverse=True), lengths, legend=not many))
        else:
            right.html('<span class="dt-small">Halkasal DNA kesilmedi: jelde kesilmemiş plazmit görülür.</span>')
    if result.total_ok is False:
        st.error(f"Toplam kontrolü başarısız: parçaların toplamı {total} bp, DNA {result.sequence_length} bp.")
    for warning in result.warnings:
        st.warning(warning)
    left, right = st.columns(2, gap="large")
    with left:
        st.subheader("Kesim noktaları", anchor=False)
        st.html(table_html("cuts", ["Enzim", "Konum"], cut_rows(result), right=(1,)))
        st.caption(POSITION_NOTE)
    with right:
        st.subheader("Parçalar", anchor=False)
        st.html(table_html("fragments", ["Başlangıç ve bitiş", "Boy"], fragment_rows(result), right=(1,)))


def render() -> None:
    step_header(MODULE_DNA)
    with st.container(key="dt_opt_dna", horizontal=True, vertical_alignment="bottom", gap="large"):
        _restore("topology", TOPOLOGIES)
        topology = st.radio("DNA yapısı", TOPOLOGIES, horizontal=True, key="topology", width="content")
        _remember("topology", topology)
        options = [INPUT_TEXT, INPUT_FILE]
        _restore("input_mode", options)
        mode = st.radio("Girdi yöntemi", options, horizontal=True, key="input_mode", width="content")
        _remember("input_mode", mode)
        st.caption(TOPOLOGY_HINT, width="content")
    circular = topology == "Halkasal"
    if "demo_error" in st.session_state:
        st.error(st.session_state.pop("demo_error"))
    record = _read_input(mode)
    dna_source = DNA_SOURCE_UNKNOWN  # simplified screen: no DNA source choice (the expert system gets "bilinmiyor")
    # Published for other modules (02 reads DNA and topology from here; 05 reads the DNA source).
    st.session_state[DNA_RECORD] = record
    st.session_state[DNA_CIRCULAR] = circular
    st.session_state[DNA_SOURCE] = dna_source
    invalidate_dna_dependents(st.session_state)  # a GA result for another DNA is no longer valid

    st.subheader("Enzimler", anchor=False)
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
        "Seçili enzimler", options, key="enzymes", placeholder="Enzim seçin",
        help="Tablodaki işaretlerle aynı seçimdir; buradan da eklenip çıkarılabilir.",
    )
    _remember("enzymes", selected)
    if catalog.missing_entries:
        st.caption(f"Katalogda {len(catalog.missing_entries)} kayıt eksik veri: TODO: ekip kaynaktan dolduracak.")
    if record is None:
        st.caption("Kesim sayısı DNA girilince hesaplanır.")

    fingerprint = digest_fingerprint(record.sequence if record else None, circular, selected)
    if invalidate_if_changed(st.session_state, fingerprint):
        st.info("Girdiler değişti; önceki kesim sonucu geçersiz sayıldı ve silindi.")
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
        _show_result(result, topology)
    if record is not None:
        st.subheader("DNA özeti", anchor=False)
        _show_dna(record)
    # The method note and limitations (METHOD_NOTE), the nucleotide counts and the map are in the report.

    if result is not None:
        lane_id = digest_lane_id(st.session_state)

        def forward() -> None:  # drawn in the step row at the bottom of the page
            st.button("Sanal jele geç →", key="send_gel_tab1", on_click=send_to_gel,
                      args=(st.session_state, lane_id),
                      help="Bu kesim sonucunu 3. modülde (sanal jel) şerit olarak ekler ve sanal jele geçer.")
            nav_button(MODULE_GA, "goto_ga_tab1", "Enzim kombinasyonuna geç →", primary=True)  # the main next step

        set_forward(forward)
