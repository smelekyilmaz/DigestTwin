"""Stage 0 infrastructure tests: configs parse, architecture rules hold."""

from __future__ import annotations

import ast
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = ROOT / "config"
FIXTURES = ROOT / "tests" / "fixtures"
CONFIG_FILES = ["enzymes.yaml", "ladders.yaml", "fitness.yaml", "gel.yaml", "image.yaml", "fuzzy.yaml", "expert_rules.yaml"]


def _load(path: Path) -> dict:
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    assert isinstance(data, dict), f"{path.name} bir sözlük olmalı"
    return data


def _is_todo(value: object) -> bool:
    return isinstance(value, str) and value.strip().upper().startswith("TODO")


@pytest.mark.parametrize("name", CONFIG_FILES)
def test_config_parses_and_has_source(name: str) -> None:
    data = _load(CONFIG_DIR / name)
    assert "source" in data and data["source"], f"{name}: 'source' alanı eksik"


def test_enzyme_catalog_has_ten_entries_each_with_source() -> None:
    entries = _load(CONFIG_DIR / "enzymes.yaml")["enzymes"]
    assert len(entries) == 10
    for entry in entries:
        assert entry.get("name") and entry.get("source")


def test_known_catalog_enzymes_exist_in_bio_restriction() -> None:
    from Bio import Restriction

    entries = _load(CONFIG_DIR / "enzymes.yaml")["enzymes"]
    real_names = [e["name"] for e in entries if not _is_todo(e["name"])]
    assert {"XbaI", "SmaI"} <= set(real_names)
    for name in real_names:
        assert isinstance(getattr(Restriction, name, None), Restriction.Restriction.RestrictionType), name


def test_expected_digests_fixture_parses_with_required_fields() -> None:
    data = _load(FIXTURES / "expected_digests.yaml")
    required = {"sequence_file", "enzymes", "circular", "expected_fragments", "source"}
    assert data["cases"], "en az bir kayıt (iskelet) olmalı"
    for case in data["cases"]:
        assert required <= set(case), f"eksik alan: {required - set(case)}"


def test_digesttwin_package_never_imports_streamlit() -> None:
    offenders = []
    for py_file in (ROOT / "digesttwin").rglob("*.py"):
        tree = ast.parse(py_file.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            names: list[str] = []
            if isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            if any(n.split(".")[0] == "streamlit" for n in names):
                offenders.append(py_file.relative_to(ROOT).as_posix())
    assert not offenders, f"digesttwin/ içinde streamlit import'u: {offenders}"


def test_check_env_known_blocks_warn_and_unknown_blocks_fail() -> None:
    import importlib.util

    spec = importlib.util.spec_from_file_location("check_env", ROOT / "scripts" / "check_env.py")
    check_env = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check_env)

    site = Path(r"C:\venv\Lib\site-packages")
    known_file = str(site / "pyarrow" / "_fs.cp312-win_amd64.pyd")
    other_file = str(site / "pandas" / "_libs" / "tslibs" / "tzconversion.cp312-win_amd64.pyd")

    known, unexpected = check_env.classify_blocked([known_file, other_file], site)
    assert known == [known_file]
    assert unexpected == [other_file]
    assert len(check_env.KNOWN_BLOCKED) == 3


def test_exception_hierarchy() -> None:
    from digesttwin.exceptions import ConfigError, DigestTwinError, EnzymeError, SequenceError

    for cls in (SequenceError, EnzymeError, ConfigError):
        assert issubclass(cls, DigestTwinError)
