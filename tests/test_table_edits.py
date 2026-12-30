"""Module 04 tables (lanes, bands, ladder mapping): every edit must stay at the first try.

Streamlit keeps a data editor's edits under its widget key; the browser sends the next edit to the editor it is
showing. A key that changes after each edit (it was computed from the table content) makes Streamlit draw a new,
empty-delta editor, so the edit sent to the previous one is lost. The fake Streamlit below behaves the same way:
widget state survives only while the same key is drawn in consecutive runs.
"""

from __future__ import annotations

from types import SimpleNamespace

import pandas as pd
import streamlit as st

from digesttwin.gel.ladders import load_ladders
from ui import tab4


class FakeStreamlit:
    """Enough of streamlit for the table helpers: session_state, data_editor (edit deltas per key), info."""

    def __init__(self) -> None:
        self.session_state: dict = {}
        self.column_config = st.column_config
        self.deltas: dict[str, dict[int, dict]] = {}  # widget key -> {row: {column: value}} (browser side)
        self.shown: str | None = None  # key of the editor drawn in the last run (the one the user sees)
        self.drawn: list[str] = []

    def info(self, *args, **kwargs) -> None:
        pass

    caption = warning = info

    def data_editor(self, df: pd.DataFrame, key: str, **kwargs) -> pd.DataFrame:
        if key not in self.session_state:  # a new widget: no edits yet
            self.deltas[key] = {}
        self.session_state[key] = {"edited_rows": self.deltas[key]}
        self.drawn.append(key)
        out = df.copy()
        for row, values in self.deltas[key].items():
            for column, value in values.items():
                out.at[row, column] = value
        return out

    def run(self, body) -> object:
        """One script run: widgets not drawn in it lose their state, as in Streamlit."""
        self.drawn = []
        result = body()
        for key in [k for k in self.session_state if k.startswith("gel4_") and k not in self.drawn]:
            del self.session_state[key]
        self.shown = self.drawn[-1] if self.drawn else None
        return result

    def edit(self, row: int, column: str, value) -> None:
        """The user edits the editor they see; the change is sent with that editor's key."""
        self.deltas.setdefault(self.shown, {}).setdefault(row, {})[column] = value


def _ladder():
    return load_ladders().get("NEB Quick-Load Purple 1 kb Plus DNA Ladder (N0550)")


def test_sixteen_mapping_choices_in_a_row_all_stay(monkeypatch) -> None:
    fake = FakeStreamlit()
    monkeypatch.setattr(tab4, "st", fake)
    ladder = _ladder()
    ys = [70.0 + 50 * i for i in range(16)]
    base = "taban"
    mapping = fake.run(lambda: tab4._mapping_editor(ladder, ys, base))
    assert all(bp is None for _, bp in mapping)
    bps = list(ladder.bands_bp)[:16]
    for i, bp in enumerate(bps):
        fake.edit(i, "bp", str(bp))
        mapping = fake.run(lambda: tab4._mapping_editor(ladder, ys, base))
        assert [m for _, m in mapping][: i + 1] == bps[: i + 1], f"{i + 1}. seçimden sonra"
    assert [m for _, m in mapping] == bps


def test_mapping_edits_survive_leaving_and_coming_back(monkeypatch) -> None:
    fake = FakeStreamlit()
    monkeypatch.setattr(tab4, "st", fake)
    ladder, ys = _ladder(), [100.0, 200.0, 300.0]
    fake.run(lambda: tab4._mapping_editor(ladder, ys, "taban"))
    fake.edit(0, "bp", "10000")
    fake.run(lambda: tab4._mapping_editor(ladder, ys, "taban"))
    fake.run(lambda: None)  # another module: the editor is not drawn, its widget state is dropped
    mapping = fake.run(lambda: tab4._mapping_editor(ladder, ys, "taban"))
    assert mapping[0][1] == 10000  # kept in the table's own stored rows
    fake.edit(1, "bp", "8000")
    mapping = fake.run(lambda: tab4._mapping_editor(ladder, ys, "taban"))
    assert [m for _, m in mapping] == [10000, 8000, None]


def test_new_photo_or_ladder_still_resets_the_table(monkeypatch) -> None:
    fake = FakeStreamlit()
    monkeypatch.setattr(tab4, "st", fake)
    ladder, ys = _ladder(), [100.0, 200.0]
    fake.run(lambda: tab4._mapping_editor(ladder, ys, "foto-1"))
    fake.edit(0, "bp", "10000")
    assert fake.run(lambda: tab4._mapping_editor(ladder, ys, "foto-1"))[0][1] == 10000
    mapping = fake.run(lambda: tab4._mapping_editor(ladder, ys, "foto-2"))  # base changed (photo/ladder/lane)
    assert all(bp is None for _, bp in mapping)


def test_lane_table_edits_stay(monkeypatch) -> None:
    fake = FakeStreamlit()
    monkeypatch.setattr(tab4, "st", fake)
    rows = [{"Şerit adı": f"Şerit {i}", "x başlangıç": 10 * i, "x bitiş": 10 * i + 8, "Merdiven": i == 1}
            for i in range(1, 5)]
    columns = ["Şerit adı", "x başlangıç", "x bitiş", "Merdiven"]

    def body():
        current = tab4._rows_state(tab4.LANE_ROWS, "taban", rows)
        edited = tab4._editor(tab4.LANE_ROWS, current, columns, "gel4_lanes").to_dict("records")
        tab4._store_rows(tab4.LANE_ROWS, edited)
        return edited

    fake.run(body)
    for i in range(4):
        fake.edit(i, "Şerit adı", f"S{i}")
        out = fake.run(body)
        assert [r["Şerit adı"] for r in out][: i + 1] == [f"S{j}" for j in range(i + 1)]


def test_fake_shows_the_old_behaviour() -> None:
    """Self-check of the fake: a key computed from the content loses every second edit."""
    fake = FakeStreamlit()
    state = SimpleNamespace(rows=[{"bp": "yok"} for _ in range(4)])

    def body():
        key = "gel4_map_" + tab4.payload_fingerprint(state.rows)[:12]
        state.rows = fake.data_editor(pd.DataFrame(state.rows), key=key).to_dict("records")

    fake.run(body)
    for i in range(4):
        fake.edit(i, "bp", "100")
        fake.run(body)
    assert [r["bp"] for r in state.rows] != ["100"] * 4
