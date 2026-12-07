# DigestTwin

Restriksiyon enzimleriyle DNA kesimini simüle eden, genetik algoritmayla enzim kombinasyonu arayan, sanal jel çizen, gerçek jel fotoğrafını analiz eden ve beklenen ile gözlenen bantları bulanık mantık ve uzman sistemle karşılaştıran, çevrimdışı çalışan bir Streamlit uygulaması.

Durum: **Aşama 0 (altyapı)**. Bilimsel modüller henüz uygulanmadı. Ayrıntı için [docs/PROGRESS.md](docs/PROGRESS.md) ve [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Kurulum (Windows, Python 3.12)

Anaconda kullanılmaz. Resmi Python 3.12 gerekir (`py -0` listesinde `-V:3.12` görünmeli).

```powershell
cd C:\dev\DigestTwin
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
```

`--only-binary=:all:` ayarı paketlerin yalnızca hazır wheel'den kurulmasını sağlar; kaynaktan derleme yapılmaz.

## Kontrol ve test

```powershell
.\.venv\Scripts\python.exe scripts\check_env.py
.\.venv\Scripts\python.exe -m pytest
```

## Çalıştırma

```powershell
.\.venv\Scripts\python.exe -m streamlit run app.py
```

Uygulama `http://localhost:8501` adresinde açılır. İnternet bağlantısı gerekmez.

## Ekip

- Kod: Melek
- Literatür, kaynaklı biyolojik veriler, kural tabanı, rapor: Merve
