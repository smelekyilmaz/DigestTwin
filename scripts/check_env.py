"""Environment check for DigestTwin.

Checks: Python version, that the project .venv is active, that required
packages import, that config YAML files parse, and that every catalogue
enzyme in config/enzymes.yaml exists in Bio.Restriction. TODO entries are
listed separately as missing data, never as found enzymes.

Run: .venv\\Scripts\\python.exe scripts\\check_env.py
Exit code 0 = all checks passed, 1 = at least one failure.
"""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = ROOT / "config"
TODO_MARKER = "TODO"

# (import name, display name)
REQUIRED_PACKAGES: list[tuple[str, str]] = [
    ("Bio", "biopython"),
    ("deap", "deap"),
    ("numpy", "numpy"),
    ("pandas", "pandas"),
    ("scipy", "scipy"),
    ("matplotlib", "matplotlib"),
    ("streamlit", "streamlit"),
    ("cv2", "opencv-python-headless"),
    ("skimage", "scikit-image"),
    ("yaml", "pyyaml"),
    ("pytest", "pytest"),
]

CONFIG_FILES = ["enzymes.yaml", "ladders.yaml", "fitness.yaml", "gel.yaml", "image.yaml", "fuzzy.yaml", "expert_rules.yaml"]


def is_todo(value: object) -> bool:
    """Return True if a config value is a TODO placeholder."""
    return isinstance(value, str) and value.strip().upper().startswith(TODO_MARKER)


def check_python() -> bool:
    ok = sys.version_info[:2] in {(3, 11), (3, 12)}
    print(f"[{'OK' if ok else 'HATA'}] Python {sys.version.split()[0]} ({sys.executable})")
    return ok


def check_venv() -> bool:
    expected = (ROOT / ".venv").resolve()
    ok = Path(sys.prefix).resolve() == expected
    msg = "proje .venv ortamı" if ok else f"beklenen {expected}, bulunan {sys.prefix}"
    print(f"[{'OK' if ok else 'HATA'}] Sanal ortam: {msg}")
    return ok


def check_packages() -> bool:
    all_ok = True
    for module_name, display in REQUIRED_PACKAGES:
        try:
            module = importlib.import_module(module_name)
            version = getattr(module, "__version__", "?")
            print(f"[OK] {display} {version}")
        except Exception as exc:  # noqa: BLE001 - report any import failure
            all_ok = False
            print(f"[HATA] {display} import edilemedi: {exc}")
    return all_ok


def check_configs() -> bool:
    import yaml

    all_ok = True
    for name in CONFIG_FILES:
        path = CONFIG_DIR / name
        try:
            data = yaml.safe_load(path.read_text(encoding="utf-8"))
            if not isinstance(data, dict) or "source" not in data:
                raise ValueError("üst düzeyde 'source' alanı yok")
            todo = " (source: TODO)" if is_todo(data["source"]) else ""
            print(f"[OK] config/{name} ayrıştırıldı{todo}")
        except Exception as exc:  # noqa: BLE001
            all_ok = False
            print(f"[HATA] config/{name}: {exc}")
    return all_ok


def check_enzymes() -> bool:
    import yaml
    from Bio import Restriction

    data = yaml.safe_load((CONFIG_DIR / "enzymes.yaml").read_text(encoding="utf-8"))
    entries = data.get("enzymes") or []
    found: list[str] = []
    not_found: list[str] = []
    missing: list[int] = []
    for index, entry in enumerate(entries, start=1):
        name = entry.get("name")
        if is_todo(name) or not name:
            missing.append(index)
            continue
        enzyme = getattr(Restriction, str(name), None)
        if enzyme is not None and isinstance(enzyme, Restriction.Restriction.RestrictionType):
            found.append(f"{name} (tanıma dizisi {enzyme.site})")
        else:
            not_found.append(str(name))

    print(f"\nEnzim kataloğu: {len(entries)} kayıt")
    for item in found:
        print(f"  [bulundu] {item}")
    for item in not_found:
        print(f"  [HATA: Bio.Restriction'da yok] {item}")
    if missing:
        print(f"  Eksik veri (TODO, {len(missing)} kayıt): sıra no {missing}")
        print("    -> TODO: Merve kaynaktan dolduracak")
    return not not_found


def _smoke_matplotlib() -> str:
    import tempfile

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(1, 1))
    ax.plot([0, 1], [0, 1])
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "smoke.png"
        fig.savefig(out)
        size = out.stat().st_size
    plt.close(fig)
    return f"Agg ile PNG kaydedildi ({size} bayt)"


def _smoke_restriction() -> str:
    from Bio.Restriction import XbaI
    from Bio.Seq import Seq

    seq = Seq("AAATCTAGAAAA")  # one XbaI site (TCTAGA)
    fragments = XbaI.catalyse(seq, linear=True)
    lengths = [len(f) for f in fragments]
    if len(lengths) != 2 or sum(lengths) != len(seq):
        raise RuntimeError(f"beklenmeyen parçalar: {lengths}")
    return f"XbaI ile 12 bp dizi kesildi, parçalar {lengths}"


def _smoke_pandas() -> str:
    import pandas as pd

    ts = pd.Timestamp("2026-01-01", tz="UTC").tz_convert("Europe/Istanbul")
    return f"{pd.__version__}, saat dilimi dönüşümü {ts.isoformat()}"


# (label, callable). Each callable imports and lightly exercises a module.
RUNTIME_CHECKS: list[tuple[str, object]] = [
    ("pandas", _smoke_pandas),
    ("numpy", lambda: __import__("numpy").__version__),
    ("scipy.signal", lambda: importlib.import_module("scipy.signal").find_peaks([0, 2, 0])[0].tolist()),
    ("scipy.optimize", lambda: importlib.import_module("scipy.optimize").linear_sum_assignment([[1, 2], [2, 1]])[1].tolist()),
    ("scipy.stats", lambda: round(float(importlib.import_module("scipy.stats").norm.cdf(0)), 3)),
    ("cv2", lambda: importlib.import_module("cv2").__version__),
    ("skimage.filters", lambda: importlib.import_module("skimage.filters").__name__),
    ("skimage.exposure", lambda: importlib.import_module("skimage.exposure").__name__),
    ("skimage.transform", lambda: importlib.import_module("skimage.transform").__name__),
    ("matplotlib", _smoke_matplotlib),
    ("Bio.Restriction", _smoke_restriction),
    ("deap", lambda: importlib.import_module("deap.tools").__name__),
    ("yaml", lambda: importlib.import_module("yaml").__version__),
    ("streamlit", lambda: importlib.import_module("streamlit").__version__),
]

# Packages whose compiled files (.pyd/.dll) are scanned for App Control blocks.
SCAN_PACKAGES = ["pandas", "numpy", "scipy", "cv2", "skimage", "matplotlib", "Bio", "deap", "yaml", "pyarrow", "PIL"]
ERROR_APP_CONTROL_BLOCKED = 4551  # Windows: "Application Control policy has blocked this file"

# Known, accepted App Control blocks (see docs/PROGRESS.md "Bilinen riskler").
# Paths are relative to site-packages. These pyarrow features are not used;
# Streamlit table rendering is verified in tests/test_streamlit_smoke.py.
# Any blocked file NOT in this set makes the check fail.
KNOWN_BLOCKED: frozenset[str] = frozenset(
    {
        r"pyarrow\_feather.cp312-win_amd64.pyd",
        r"pyarrow\_fs.cp312-win_amd64.pyd",
        r"pyarrow\_json.cp312-win_amd64.pyd",
    }
)


def check_runtime_modules() -> bool:
    """Open each module used in later stages one by one and exercise it lightly."""
    print("\nModül açılma kontrolü:")
    all_ok = True
    for label, func in RUNTIME_CHECKS:
        try:
            detail = func()  # type: ignore[operator]
            print(f"  [OK] {label}: {detail}", flush=True)
        except Exception as exc:  # noqa: BLE001
            all_ok = False
            print(f"  [HATA] {label}: {exc}", flush=True)
    return all_ok


def classify_blocked(blocked: list[str], site_packages: Path) -> tuple[list[str], list[str]]:
    """Split blocked file paths into (known accepted risks, unexpected blocks)."""
    known: list[str] = []
    unexpected: list[str] = []
    for item in blocked:
        try:
            relative = str(Path(item).relative_to(site_packages))
        except ValueError:
            relative = item
        (known if relative in KNOWN_BLOCKED else unexpected).append(item)
    return known, unexpected


def scan_blocked_binaries() -> bool:
    """Try to load every compiled file of the scanned packages and list blocked ones.

    A failed import stops at the first blocked file; this scan maps each file
    separately so every blocked file is listed by its full path. Files are
    mapped with DONT_RESOLVE_DLL_REFERENCES: DllMain is not run and
    dependencies are not loaded (no side effects, no loader-lock hangs), but
    Windows still enforces code integrity when the image is mapped.
    Only Windows App Control blocks (error 4551) are reported.
    """
    if sys.platform != "win32":
        return True
    import ctypes
    import importlib.util
    from ctypes import wintypes

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.LoadLibraryExW.argtypes = [wintypes.LPCWSTR, wintypes.HANDLE, wintypes.DWORD]
    kernel32.LoadLibraryExW.restype = wintypes.HMODULE
    kernel32.FreeLibrary.argtypes = [wintypes.HMODULE]
    dont_resolve_dll_references = 0x00000001

    print("\nDerlenmiş dosya taraması (Uygulama Denetimi engeli):", flush=True)
    blocked: list[str] = []
    scanned = 0
    for package in SCAN_PACKAGES:
        spec = importlib.util.find_spec(package)
        if spec is None or not spec.submodule_search_locations:
            continue
        for location in spec.submodule_search_locations:
            for path in sorted(Path(location).rglob("*")):
                if path.suffix.lower() not in {".pyd", ".dll"}:
                    continue
                scanned += 1
                handle = kernel32.LoadLibraryExW(str(path), None, dont_resolve_dll_references)
                if handle:
                    kernel32.FreeLibrary(handle)
                elif ctypes.get_last_error() == ERROR_APP_CONTROL_BLOCKED:
                    blocked.append(str(path))
    site_packages = Path(importlib.util.find_spec("pandas").origin).parents[1]  # type: ignore[union-attr, arg-type]
    known, unexpected = classify_blocked(blocked, site_packages)

    print(f"  Taranan dosya: {scanned}")
    for item in known:
        print(f"    [UYARI: bilinen risk] {item}")
    for item in unexpected:
        print(f"    [ENGELLENDİ] {item}")
    if not blocked:
        print("  Engellenen dosya yok.")
    elif not unexpected:
        print(f"  {len(known)} engelli dosya bilinen risk listesinde (docs/PROGRESS.md).")
    else:
        print(f"  Bilinen risk listesinde OLMAYAN engelli dosya: {len(unexpected)}")
    return not unexpected


def main() -> int:
    print("DigestTwin ortam kontrolü\n")
    results = [
        check_python(),
        check_venv(),
        check_packages(),
        check_configs(),
        check_enzymes(),
        check_runtime_modules(),
        scan_blocked_binaries(),
    ]
    ok = all(results)
    print("\nSonuç:", "TÜM KONTROLLER GEÇTİ" if ok else "BAZI KONTROLLER BAŞARISIZ")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
