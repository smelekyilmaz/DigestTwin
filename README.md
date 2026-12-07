# DigestTwin

Restriksiyon enzimleriyle DNA kesimini simüle eden, genetik algoritmayla enzim kombinasyonu arayan, sanal jel çizen, gerçek jel fotoğrafını analiz eden ve beklenen ile gözlenen bantları bulanık mantık ve uzman sistemle karşılaştıran, çevrimdışı çalışan bir Streamlit uygulaması.

Durum: **Aşama 5** — beş bilimsel modülün çekirdeği çalışıyor (01–05). Gerçek jel ve merdiven verisi, kural tabanı bekleniyor. Ayrıntı için [docs/PROGRESS.md](docs/PROGRESS.md) ve [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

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

Kesim test durumları tablosu (Merve'nin test belgesi için):

```powershell
.\.venv\Scripts\python.exe scripts\export_cases.py   # -> results\tab1_cases.csv
```

## Referans dizileri NCBI'dan indirme

Uygulama internete bağlanmaz; referans FASTA dosyaları önceden elle indirilir ve `data/sequences/` klasörüne konur.

1. https://www.ncbi.nlm.nih.gov/nuccore adresinde dizinin **erişim numarasını sürümüyle** arayın (ör. `XX_000000.1` biçiminde; sürüm numarası önemlidir, dizi güncellenirse değişir).
2. Kayıt sayfasında **Send to → File → Format: FASTA → Create File** ile indirin.
3. Dosyayı `data/sequences/<kisa_ad>.fasta` olarak kaydedin. Dosyada **tek bir** FASTA kaydı olmalı; yalnızca A/C/G/T kabul edilir.
4. `data/sequences/sequences.yaml` dosyasına kayıt ekleyin: `file`, `name`, `accession` (sürümüyle), `download_date` (YYYY-MM-DD), `source` (kaydın tam URL'si).
5. Erişim numarası girilmiş ve dosyası bulunan kayıtlar uygulamada "Kayıtlı referans dizi" seçeneğinde **referans** etiketiyle görünür.

Topoloji (doğrusal/halkasal) FASTA dosyasından okunmaz; uygulamada seçilir. Plazmidler genellikle halkasaldır; NCBI kaydındaki `LOCUS` satırında `circular` / `linear` yazar.

## Kaynak etiketleri

| Etiket | Ne zaman |
|---|---|
| kullanıcı girdisi | Yapıştırılan veya yüklenen dizi |
| referans | `sequences.yaml`'da erişim numarası kayıtlı dosya |
| sentetik | Uygulama içi test dizileri (`tests/fixtures/digest_cases.yaml`) |

## Jel görüntüsü etiket dosyaları

Modül 04'te görüntüyle birlikte isteğe bağlı bir etiket dosyası (YAML) yüklenebilir. Biçim ve kurallar:
[data/gels/README.md](data/gels/README.md). Kısaca: `goruntu`, `kaynak`, `etiket` (gerçek/sentetik), `dna`,
`enzimler`, `merdiven`, `merdiven_seridi`, `etiketleyen`, `uzman_kontrolu` (evet/hayır) ve her şerit için
`ad`, `x_baslangic`, `x_bitis`, `bantlar` (`y`, isteğe bağlı `bp`). Koordinatlar orijinal görüntünün pikselleridir.

## Ekip

- Kod: Melek
- Literatür, kaynaklı biyolojik veriler, kural tabanı, rapor: Merve
