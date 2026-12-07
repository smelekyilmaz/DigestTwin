"""Shared helpers for the experiment scripts: CLI, environment record, output files, figure style."""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
from collections.abc import Sequence
from datetime import datetime
from importlib import metadata
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DPI = 300

LABEL_SYNTHETIC = "sentetik"
LABEL_REAL = "gerçek"
LABEL_REFERENCE = "referans"
WAITING = "veri bekleniyor"
PACKAGES = ("biopython", "deap", "numpy", "scipy", "pandas", "matplotlib", "opencv-python-headless", "scikit-image",
            "pyyaml", "streamlit")


def parser(description: str) -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--seed", type=int, default=0, help="ana seed (alt seed'ler bundan türetilir)")
    p.add_argument("--quick", action="store_true", help="küçük parametrelerle hızlı mod (test için)")
    p.add_argument("--out", type=Path, default=None, help="çıktı klasörü (varsayılan results/<deney>)")
    return p


def out_dir(args: argparse.Namespace, name: str) -> Path:
    path = Path(args.out) if args.out else RESULTS / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def environment() -> dict[str, Any]:
    versions = {}
    for pkg in PACKAGES:
        try:
            versions[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            versions[pkg] = None
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                                timeout=10).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        commit = None
    return {"tarih": datetime.now().isoformat(timespec="seconds"), "python": sys.version.split()[0],
            "platform": platform.platform(), "git_commit": commit, "paketler": versions}


def write_params(folder: Path, experiment: str, params: dict[str, Any], data_label: str, status: str = "tamamlandı",
                 notes: Sequence[str] = ()) -> Path:
    payload = {"deney": experiment, "durum": status, "veri_etiketi": data_label, "parametreler": params,
               "notlar": list(notes), "ortam": environment()}
    path = folder / "params.json"
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    return path


def write_csv(df: pd.DataFrame, path: Path, data_label: str) -> Path:
    """CSV with a 'veri_etiketi' column (every output carries its data label)."""
    df = df.copy()
    if "veri_etiketi" not in df.columns:
        df.insert(0, "veri_etiketi", data_label)
    df.to_csv(path, index=False, encoding="utf-8-sig")
    return path


def waiting(folder: Path, experiment: str, message: str, params: dict[str, Any] | None = None) -> Path:
    """'Veri bekleniyor' report: the script finishes without crashing when its data are missing."""
    write_params(folder, experiment, params or {}, WAITING, status=WAITING, notes=[message])
    path = folder / "DURUM.md"
    path.write_text(f"# {experiment}\n\n**Durum: {WAITING}.**\n\n{message}\n", encoding="utf-8")
    print(f"[{experiment}] {WAITING}: {message}")
    return path


def style() -> None:
    plt.rcParams.update({"figure.dpi": 100, "savefig.dpi": DPI, "font.size": 8, "axes.titlesize": 9,
                         "axes.labelsize": 8, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.3})


def save_fig(fig: plt.Figure, path: Path, data_label: str) -> Path:
    fig.text(0.995, 0.005, f"veri: {data_label}", ha="right", va="bottom", fontsize=6, color="#666")
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    return path
