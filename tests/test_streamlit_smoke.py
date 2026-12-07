"""Streamlit smoke tests: the app shell runs and pandas tables render.

st.dataframe and st.table serialize DataFrames to Arrow IPC with pyarrow;
reading `.value` back deserializes them with pyarrow again. This exercises
the pyarrow code path Streamlit uses for tables on this machine.
"""

from __future__ import annotations

import sys
from pathlib import Path

from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parents[1]


def _table_app() -> None:
    import pandas as pd
    import streamlit as st

    df = pd.DataFrame({"parca": ["A", "B", "C"], "bp": [4, 8, 1200]})
    st.dataframe(df)
    st.table(df)


def test_dataframe_and_table_render_without_error() -> None:
    at = AppTest.from_function(_table_app).run(timeout=30)

    assert not at.exception, [e.value for e in at.exception]
    assert len(at.dataframe) == 1
    assert len(at.table) == 1
    for element in (at.dataframe[0], at.table[0]):
        df = element.value  # deserialized from Arrow bytes
        assert list(df["bp"]) == [4, 8, 1200]
        assert list(df["parca"]) == ["A", "B", "C"]
    assert "pyarrow" in sys.modules, "pyarrow tablo yolunda kullanılmadı"


def test_app_shell_runs_without_error() -> None:
    at = AppTest.from_file(str(ROOT / "app.py")).run(timeout=30)

    assert not at.exception, [e.value for e in at.exception]
    assert len(at.sidebar.radio) == 1
    assert len(at.sidebar.radio[0].options) == 5
