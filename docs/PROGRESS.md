# İlerleme

## Aşama 0: Altyapı (tamamlandı, 2026-12-07)

- `.venv`: resmi Python 3.12.10 (`py -3.12 -m venv .venv`). Anaconda ve Python 3.14 kullanılmadı.
- 11 kütüphane ve bağımlılıkları hazır wheel ile kuruldu (`--only-binary=:all:`). Kaynaktan derleme yapılmadı.
- `requirements.txt`: ortamdaki gerçek sürümler (`pip freeze` ile karşılaştırıldı). pandas 3.x engellendiği için pandas 2.2.3 (+ bağımlılığı pytz 2026.6).
- Config iskeletleri: `enzymes.yaml` (XbaI, SmaI + 8 TODO), `ladders.yaml`, `fitness.yaml`, `fuzzy.yaml`, `expert_rules.yaml`.
- `tests/fixtures/expected_digests.yaml` iskeleti (değerler TODO).
- `digesttwin/exceptions.py`: temel hata sınıfları.
- `scripts/check_env.py`: ortam, paket, config ve enzim adı kontrolü; modül açılma kontrolü; derlenmiş dosya taraması (engellenen dosyaları tam yoluyla listeler; bilinen riskleri UYARI, diğerlerini HATA sayar).
- `tests/test_env.py`: altyapı testleri. `tests/test_streamlit_smoke.py`: `st.dataframe` ve `st.table` ile pandas tablosu (pyarrow yolu) ve `app.py` kabuğu AppTest ile çalıştırıldı.
- Streamlit headless başlatıldı: `/_stcore/health` → `ok`, ana sayfa HTTP 200; sonra kapatıldı.
- Minimal `app.py` (5 modül "yakında") ve koyu tema; kullanım istatistiği kapalı.
- `docs/ARCHITECTURE.md`, `README.md`.
- Git deposu (`main`), ilk ortak commit, `origin` uzak deposu eklendi (push Melek tarafından yapılacak).

### Windows Uygulama Denetimi engeli (2026-12-07)

- İlke: Policy ID `{0283ac0f-fff1-49ae-ada1-8a933130cad6}`, ilke adı `VerifiedAndReputableDesktop` (Akıllı Uygulama Denetimi). Kod Bütünlüğü olayları 3033/3077.
- Engellenen: `pandas\_libs\tslibs\tzconversion.cp312-win_amd64.pyd` (pandas 3.1.2; 2.2.3 ile açıldı).
- Güvenlik ayarlarına dokunulmadı. pyarrow sürümü değiştirilmedi (Melek'in kararı).

### Bilinen riskler

- Akıllı Uygulama Denetimi (`VerifiedAndReputableDesktop`) bazı `.pyd` dosyalarını engelliyor. Bilinen risk listesindeki 3 pyarrow dosyası (kullanılmayan özellikler; Streamlit tablo gösterimi `st.dataframe` / `st.table` testte çalıştı):
  - `pyarrow\_feather.cp312-win_amd64.pyd`
  - `pyarrow\_fs.cp312-win_amd64.pyd`
  - `pyarrow\_json.cp312-win_amd64.pyd`

  `scripts/check_env.py` bunları engellenirse UYARI olarak gösterir. Listede olmayan bir dosya engellenirse betik BAŞARISIZ der.
- Engel kararı sabit değil: `skimage\filters\rank\core_cy.cp312-win_amd64.pyd` bir çalıştırmada engellendi, sonra açıldı; 3 pyarrow dosyası da sonraki bir taramada engellenmedi. İtibar kontrolü çevrimiçi olabilir. Sergi öncesi internet kapalıyken `scripts/check_env.py` ve uygulama denenmeli.

### Bekleyen veriler (Merve)

- `config/enzymes.yaml`: 8 enzim adı ve kaynağı
- `config/ladders.yaml`: merdiven adları, bp değerleri, kaynakları
- `config/fitness.yaml`, `config/fuzzy.yaml`, `config/expert_rules.yaml`: içerik ve kaynak
- `tests/fixtures/expected_digests.yaml`: referans kesim sonuçları ve kaynakları

## Aşama 1: DNA modülü (başlamadı, Melek'in onayı bekleniyor)
