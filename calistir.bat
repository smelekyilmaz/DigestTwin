@echo off
REM DigestTwin: cift tiklayinca uygulamayi baslatir (PowerShell betik izni gerekmez).
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
    echo [HATA] .venv bulunamadi. Kurulum icin README.md dosyasindaki adimlari uygulayin.
    pause
    exit /b 1
)
echo DigestTwin baslatiliyor... Tarayici kendiliginden acilir (genelde http://localhost:8501; asagidaki URL satirina bakin).
echo Kapatmak icin bu pencerede Ctrl+C veya pencereyi kapatin.
".venv\Scripts\python.exe" -m streamlit run app.py
if errorlevel 1 pause
