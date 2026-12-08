# DigestTwin

Restriksiyon enzimleriyle DNA kesimini simüle eden, genetik algoritmayla enzim kombinasyonu arayan, sanal jel çizen, gerçek jel fotoğrafını analiz eden ve beklenen ile gözlenen bantları bulanık mantık ve uzman sistemle karşılaştıran, çevrimdışı çalışan bir Streamlit uygulaması.

Durum: **Aşama 8 (sergi hazırlığı)** — beş bilimsel modül (01–05), deneyler ve demo verisi hazır. İki gerçek merdiven
(NEB N0550, Thermo 10787018) `config/ladders.yaml`'da; uzman sistem kural tabanı dolu (K7/K8 kaynak bekliyor); bp'si bilinen sindirim jelleri bekleniyor. Ayrıntı: [docs/PROGRESS.md](docs/PROGRESS.md),
[docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), demo akışı: [docs/DEMO.md](docs/DEMO.md).

## Başka bir bilgisayarda kurulum ve çalıştırma (Windows, 5 adım)

İnternet yalnızca kurulumda (adım 1, 4 ve git ile indirirken adım 2) gerekir; uygulama çevrimdışı çalışır. Anaconda kullanılmaz.

1. **Python 3.12'yi kurun:** python.org'daki resmi Windows yükleyicisi (64 bit). Kurulumda "py launcher" seçili
   kalsın. Kontrol: `py -0` çıktısında `-V:3.12` görünmeli.
2. **Proje klasörünü kopyalayın:** ör. `C:\dev\DigestTwin` (`git clone https://github.com/smelekyilmaz/DigestTwin.git`
   veya USB ile). Yolda Türkçe karakter ve boşluk olmaması önerilir.
3. **Sanal ortamı oluşturun** (Komut İstemi veya PowerShell, proje klasöründe):
   ```
   py -3.12 -m venv .venv
   ```
4. **Paketleri kurun** (sürümler `requirements.txt` içinde sabit; yalnızca hazır wheel, derleme yok):
   ```
   .venv\Scripts\python.exe -m pip install --upgrade pip
   .venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
   ```
5. **Kontrol edip çalıştırın:** `.venv\Scripts\python.exe scripts\check_env.py` "TÜM KONTROLLER GEÇTİ" demeli.
   Sonra proje klasöründeki **`calistir.bat`** dosyasına çift tıklayın; tarayıcıda `http://localhost:8501` açılır.
   Kapatmak için siyah pencerede Ctrl+C veya pencereyi kapatın.

`calistir.bat` PowerShell betiği değildir; PowerShell yürütme ilkesi (ExecutionPolicy) değiştirmek gerekmez.

**Windows Akıllı Uygulama Denetimi (Smart App Control) notu:** Windows 11'de bu özellik açıksa, imzasız bazı
paket dosyalarını (DLL/.pyd) engelleyebilir. Bu projede pandas 3.x engellendiği için `pandas==2.2.3` sabitlendi.
`check_env.py` engellenen dosyaları tarar ve listeler. Engel görülürse güvenlik ayarını kapatmayın; sürümü
değiştirmeden önce engellenen dosyanın adını not edip ekibe bildirin. Sergi bilgisayarında kurulumu sergiden
önce deneyin.

## Kontrol ve test

```powershell
.\.venv\Scripts\python.exe scripts\check_env.py
.\.venv\Scripts\python.exe -m pytest
```

## Çalıştırma

```powershell
.\.venv\Scripts\python.exe -m streamlit run app.py
```

Uygulama `http://localhost:8501` adresinde açılır. İnternet bağlantısı gerekmez. Kolay yol: `calistir.bat` dosyasına çift tıklamak (aynı komutu çalıştırır).
Sergi demosu (sentetik veriyle 01→05 tıklama sırası): [docs/DEMO.md](docs/DEMO.md).

Kesim test durumları tablosu (Merve'nin test belgesi için):

```powershell
.\.venv\Scripts\python.exe scripts\export_cases.py   # -> results\tab1_cases.csv
```

## Akademik deneyler (Aşama 6)

Her betik tek komutla çalışır, `--seed` alır (varsayılan 0), sonuçları `results/<deney>/` altına yazar
(`params.json`: parametreler + ortam/sürümler/tarih/git commit; CSV; 300 dpi PNG). Her çıktıda veri etiketi
(sentetik / gerçek / referans) bulunur. Veri yoksa betik çökmez, `DURUM.md` içine "veri bekleniyor" yazar.
`--quick` hızlı (küçük) sürüm, `--out` farklı klasör.

```powershell
.\.venv\Scripts\python.exe -m experiments.exp4_ga_scaling --seed 0       # Deney 4: GA ölçeklenmesi (~16 dk)
.\.venv\Scripts\python.exe -m experiments.exp23_gel_detection --seed 0   # Deney 2–3: bant tespiti + kalibrasyon (~15 sn)
.\.venv\Scripts\python.exe -m experiments.ablation --seed 0              # Ablasyon: bulanık/eşik, kalibrasyonlu/kalibrasyonsuz
.\.venv\Scripts\python.exe -m experiments.exp3_real_calibration          # Deney 3 (gerçek): GelGenie merdivene karşı merdiven
.\.venv\Scripts\python.exe -m experiments.exp1_nebcutter                 # Deney 1: data/exp1_scenarios.csv
.\.venv\Scripts\python.exe -m experiments.exp5_end_to_end --seed 0       # Deney 5: data/exp5_cases.csv
.\.venv\Scripts\python.exe -m experiments.make_figures                   # makale tabloları/şekilleri -> results/paper
```

Deney 1 ve 5 şablonlarının sütunları: [data/EXPERIMENT_TEMPLATES.md](data/EXPERIMENT_TEMPLATES.md).
Deney 4 katalogları (`experiments/catalogs/`) **deney kataloğudur, proje kataloğu değildir**; kuralı
`experiments/catalogs.py` içinde belgelidir.

## Enzim kataloğu

Katalog `config/enzymes.yaml`'dadır; enzim eklemek/çıkarmak için bu dosya düzenlenir (adlar Bio.Restriction'da
bulunmalı). Şu anki katalog 10 enzimlik prototip kataloğudur (ekip kararı, 2026-12-08) ve ileride değişebilir.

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

## Dış veri: GelGenie jel görüntüleri (atıf ve lisans)

Gerçek jel tespit testleri için GelGenie veri setinin bir bölümü kullanılır:
**Aquilina vd. (2025), GelGenie veri seti, Zenodo, DOI [10.5281/zenodo.14641949](https://doi.org/10.5281/zenodo.14641949),
lisans [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).** Görüntüler ve el ile çizilmiş bant maskeleri
GelGenie ekibine aittir; DigestTwin bunları değiştirmeden okur. Maskelerden üretilen etiket dosyaları türetilmiş
veridir ve aynı atfı taşır (`kaynak` alanı).

- Görüntüler depoya **eklenmez** (`.gitignore`). Kurulum: Zenodo'dan indirip `quantitation_ladder_gels/`,
  `nathan_gels/` ve `readme.txt`'yi `data/gels/gelgenie/` altına açın (`__MACOSX`, `._*` yok sayılır).
- Etiketleri üretmek: `.\.venv\Scripts\python.exe scripts\import_gelgenie.py` → `data/gels/gelgenie/labels/`.
  Modül 04 tespitini merdivensiz denemek: `... scripts\import_gelgenie.py --evaluate 5` → `results/tmp/gelgenie/`.
- Depodaki tek örnek: [data/gels/gelgenie_ornek_etiket.yaml](data/gels/gelgenie_ornek_etiket.yaml).
- bp değerleri boştur (merdiven ürünü veri setinde belirtilmemiş); bu görüntülerle kalibrasyon yapılmaz.
- **Etiket notu:** Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir.
- Deney 2 (gerçek, merdivensiz): `python -m experiments.exp2_gelgenie --set dev|test --tag once|sonra`, tablo:
  `--table` → `results/exp2_gelgenie/once_sonra.md`. Geliştirme (ayar) kümesi `nathan_gels`, test kümesi
  `quantitation_ladder_gels` (ayar için kullanılmaz; her test koşusu `test_kumesi_kosulari.log`'a yazılır).

## Ekip

- Kod: Melek
- Literatür, kaynaklı biyolojik veriler, kural tabanı, rapor: Merve
