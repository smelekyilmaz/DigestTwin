"""Offline PDF of the HTML report, printed by the Microsoft Edge already installed on the computer.

No Python PDF package is installed (and none is added): Edge's headless mode prints the report's HTML file to PDF.
The HTML has inline CSS and base64 images only, so nothing is loaded from the internet. If Edge is missing or fails,
the reason is kept and the screen offers the HTML report (which can be printed to PDF from the browser).
"""

from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

EDGE_CANDIDATES = (
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
)
TIMEOUT_S = 60
NO_EDGE = "Microsoft Edge bulunamadı; PDF üretilemiyor. HTML raporu tarayıcıda Yazdır → 'PDF olarak kaydet' ile PDF yapılabilir."

_cache: dict[str, bytes] = {}  # report hash -> PDF (one report at a time)
_failures: dict[str, str] = {}  # report hash -> reason


def find_edge() -> str | None:
    for path in EDGE_CANDIDATES:
        if Path(path).is_file():
            return path
    return shutil.which("msedge")


def report_key(page: str) -> str:
    return hashlib.sha256(page.encode("utf-8")).hexdigest()


def html_to_pdf(page: str, edge: str | None = None, timeout: float = TIMEOUT_S) -> tuple[bytes | None, str]:
    """(PDF bytes, "") or (None, reason). Runs Edge headless with a temporary profile; no network is needed."""
    edge = edge or find_edge()
    if edge is None:
        return None, NO_EDGE
    with tempfile.TemporaryDirectory(prefix="digesttwin_pdf_", ignore_cleanup_errors=True) as tmp:
        src, out = Path(tmp) / "rapor.html", Path(tmp) / "rapor.pdf"
        src.write_text(page, encoding="utf-8")
        cmd = [edge, "--headless=new", "--disable-gpu", "--no-first-run", "--no-default-browser-check",
               "--disable-extensions", "--no-pdf-header-footer", f"--user-data-dir={Path(tmp) / 'profil'}",
               f"--print-to-pdf={out}", src.as_uri()]
        try:
            subprocess.run(cmd, capture_output=True, timeout=timeout, check=False,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0)
        except (OSError, subprocess.TimeoutExpired) as exc:
            return None, f"Edge ile PDF üretilemedi ({type(exc).__name__}). HTML raporu kullanın."
        if not out.is_file():
            return None, "Edge PDF dosyası üretmedi. HTML raporu kullanın."
        data = out.read_bytes()
    if not data.startswith(b"%PDF"):
        return None, "Edge geçerli bir PDF üretmedi. HTML raporu kullanın."
    return data, ""


def pdf_for(page: str) -> bytes:
    """PDF of this report, made once (cached by the report's hash); used as the download button's deferred data.
    On failure the reason is kept (shown on the next screen run) and an error is raised: no empty or substitute
    file is offered as a PDF. The HTML download stays available in every case."""
    key = report_key(page)
    if key not in _cache:
        data, reason = html_to_pdf(page)
        if data is None:
            _failures[key] = reason
            raise RuntimeError(reason)
        _cache.clear()
        _cache[key] = data
    return _cache[key]


def failure(page: str) -> str | None:
    return _failures.get(report_key(page))
