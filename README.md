# DigestTwin

DigestTwin, restriksiyon enzimleriyle DNA kesimini hesaplayan, genetik algoritmayla enzim kombinasyonu öneren,
sanal jel çizen, gerçek jel fotoğrafındaki bantları derin öğrenmeyle bulan ve beklenen ile gözlenen bantları
bulanık mantık ve kural tabanlı uzman sistemle karşılaştıran, çevrimdışı çalışan bir Streamlit uygulamasıdır.

**Ekip:** Merve Sude Kaya · Sümeyye Melek Yılmaz
**Ders:** Yapay Zekâ ve Uzman Sistemler

Ayrıntılar: [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), [docs/PROGRESS.md](docs/PROGRESS.md),
sergi akışı: [docs/DEMO.md](docs/DEMO.md).

## Beş adım ve kullanılan yöntemler

| Adım | Ne yapar | Yöntem |
|---|---|---|
| 1. DNA ve enzimler | Dizi yapıştırılır veya FASTA yüklenir; doğrusal/halkasal seçilir; kesim yerleri ve parça boyları çıkar (restriksiyon haritası raporda) | Kesim hesabı (Bio.Restriction). Doğrusal DNA: n kesim → n+1 parça; halkasal: n kesim → n parça; parça toplamı = DNA uzunluğu |
| 2. Enzim kombinasyonu | En ayırt edici bant deseni veren enzim kombinasyonunu önerir | Genetik algoritma (DEAP); rastgele arama ve tam aramayla karşılaştırılır. 10 enzim / en fazla 3 seçim = 175 kombinasyon |
| 3. Sanal jel | Beklenen parçaları jelde çizer, DNA merdiveniyle birlikte | Göç modeli d = a − b·log10(bp) |
| 4. Gerçek jel analizi | Jel fotoğrafında şerit ve bantları bulur, merdivenle bp tahmini yapar | Derin öğrenme: DigestTwin V16.1 (U-Net++), ekibin eğittiği bant bölütleme modeli; merdivenle kalibrasyon (yerel interpolasyon, doğrusal, 2. derece veya Southern) |
| 5. Karşılaştırma | Beklenen ve gözlenen bantları eşleştirir, uyum puanı ve olası açıklamalar verir | Macar algoritmasıyla bant eşleştirme; bulanık mantık (`config/fuzzy.yaml`, 8 kural); kural tabanlı uzman sistem (`config/expert_rules.yaml`, 11 kural) |

Kural sayıları dosyalardan okunmuştur (`load_fuzzy_config().rules` ve `load_rules().active`). Fitness ağırlıkları,
bulanık üyelik aralıkları ve kurallar ayarlanabilir model tercihleridir; doğrulanmış bilimsel eşik değildir.

Enzim kataloğu `config/enzymes.yaml` içindedir. Optimizasyon 10 enzimlik prototip kataloğuyla çalışır; ayrıca
yalnızca 1. adımda elle seçilebilen 6 enzim vardır (AleI, BsmI, ClaI, NcoI, SduI, VspI). Enzim adları
Bio.Restriction'da bulunmalıdır.

## Sonuçlar

- **6 gerçek jel deneyi, 49 şerit:** beklenen 162 bandın 117'si eşleşti (%72), ortalama uyum puanı 62.
- **Sergide kullanılan 4 deney:** beklenen 81 bandın 73'ü eşleşti (%90), ortalama uyum puanı 83,5.
- **Sergiye alınmayan 2 deney:** AKR1C3 (ortalama 30,7) ve lambda (ortalama 31,2). Bu iki deneyde yöntem
  başarısız oldu; bu yüzden sergiye alınmadı. Başarısız sonuçlar gizlenmez, burada açıkça belirtilir.

Şerit şerit puanlar, deney özetleri ve yanlış DNA/enzim kontrolleri: [docs/DENEY_SONUCLARI.md](docs/DENEY_SONUCLARI.md).

## Sınırlılıklar

- Uyum puanı bir doğruluk olasılığı değildir. Uzman sistemin açıklamaları "olası açıklama"dır.
- Merdiven eşlemesi bazı jellerde elle yapılıp kaydedildi; bu jellerde merdiven bantlarının bp eşlemesi otomatik yapılmadı.
- Sanal jel bir modeldir: agaroz %, voltaj, süre, DNA miktarı, süper sarmal form ve bant yoğunluğu modellenmez.
- Kalibrasyon aralığı dışındaki bp tahminleri güvenilir ölçüm değildir.
- DigestTwin laboratuvar doğrulamasının yerini almaz.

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

Komutla çalıştırmak için: `.\.venv\Scripts\python.exe -m streamlit run app.py`. `calistir.bat` PowerShell betiği
değildir; PowerShell yürütme ilkesini (ExecutionPolicy) değiştirmek gerekmez. 8501 portu doluysa Streamlit sonraki
boş portu kullanır.

**Ek gereksinimler**

- **V16.1 model dosyası:** `models/digesttwin_unetpp_v16_1.pt` depoda yoktur (boyutu nedeniyle `.gitignore`'da);
  ekipten alınıp `models/` klasörüne konur. Dosya yoksa 4. adım sırayla DigestTwin U-Net (v2) modeline
  (`models/digesttwin_unet_v2.pt`, depoda) ve klasik yönteme düşer, ekranda hangi yöntemin kullanıldığı yazar.
- **PDF rapor:** Microsoft Edge gerekir (rapor, Edge'in başsız (headless) yazdırmasıyla çevrimdışı PDF'e çevrilir).
  Edge yoksa rapor HTML olarak indirilebilir.

**Windows Akıllı Uygulama Denetimi (Smart App Control) notu:** Windows 11'de bu özellik açıksa, imzasız bazı
paket dosyalarını (DLL/.pyd) engelleyebilir. Bu projede pandas 3.x engellendiği için `pandas==2.2.3` sabitlendi.
`check_env.py` engellenen dosyaları tarar ve listeler. Engel görülürse güvenlik ayarını kapatmayın; sürümü
değiştirmeden önce engellenen dosyanın adını not edip ekibe bildirin. Sergi bilgisayarında kurulumu sergiden
önce deneyin.

## Testler

```powershell
.\.venv\Scripts\python.exe scripts\check_env.py
.\.venv\Scripts\python.exe -m pytest
```

Sergi jeli testleri, görüntüler depoda olmadığı için `DIGESTTWIN_SERGI_DIR` ortam değişkeni sergi görüntülerinin
klasörünü göstermezse gerekçesiyle atlanır (`pytest.skip`).

## Deney betikleri

Her betik tek komutla çalışır, `--seed` alır (varsayılan 0) ve sonuçları `results/<deney>/` altına yazar
(`params.json`, CSV, 300 dpi PNG). Her çıktıda veri etiketi (sentetik / gerçek / referans) bulunur. Veri yoksa betik
çökmez, `DURUM.md` içine "veri bekleniyor" yazar. `--quick` hızlı sürüm, `--out` farklı klasör içindir.

```powershell
.\.venv\Scripts\python.exe -m experiments.exp1_nebcutter                 # Deney 1: data/exp1_scenarios.csv
.\.venv\Scripts\python.exe -m experiments.exp23_gel_detection --seed 0   # Deney 2–3: bant tespiti + kalibrasyon
.\.venv\Scripts\python.exe -m experiments.exp3_real_calibration          # Deney 3 (gerçek): GelGenie merdivenleri
.\.venv\Scripts\python.exe -m experiments.exp4_ga_scaling --seed 0       # Deney 4: GA ölçeklenmesi (~16 dk)
.\.venv\Scripts\python.exe -m experiments.exp5_end_to_end --seed 0       # Deney 5: data/exp5_cases.csv
.\.venv\Scripts\python.exe -m experiments.ablation --seed 0              # Ablasyon
.\.venv\Scripts\python.exe -m experiments.make_figures                   # makale tabloları/şekilleri -> results/paper
.\.venv\Scripts\python.exe scripts\export_cases.py                       # kesim test durumları -> results\tab1_cases.csv
```

Deney şablonlarının sütunları: [data/EXPERIMENT_TEMPLATES.md](data/EXPERIMENT_TEMPLATES.md). Deney 4 katalogları
(`experiments/catalogs/`) deney kataloğudur, proje kataloğu değildir. U-Net, eğitim verisi olduğu için Deney 2–3
kümelerinde (nathan_gels, quantitation_ladder_gels) değerlendirilmez.

## Klasör yapısı

```
app.py            Streamlit giriş noktası (calistir.bat bunu başlatır)
config/           enzimler, merdivenler, fitness, bulanık mantık, uzman kuralları (kaynaklarıyla)
digesttwin/       hesaplama paketi (Streamlit kullanmaz): kesim, optimize/, gel/, image/, compare/
ui/               arayüz; digesttwin/ fonksiyonlarını çağırır
gel_model_v16.py  V16.1 (U-Net++) model tanımı
models/           model dosyaları
data/             diziler (sequences/), literatür jelleri, deney tabloları
experiments/      deney betikleri       scripts/  yardımcı betikler
tests/            pytest testleri       results/  deney çıktıları      docs/  belgeler
```

## Veri ve görsel kaynakları

**DNA dizileri (NCBI Nucleotide; erişim numarası sürümüyle, `data/sequences/sequences.yaml`):**

| Dizi | Erişim |
|---|---|
| Lambda faj | NC_001416.1 |
| pBAD24 | X81837.1 |
| TSP | MW286254.1 |
| pHAPE | OQ538031.1 |
| VDR (BsmI bölgesi) | NG_008731.1:63335-64156 (b tipi; B tipi = g.63980G>A) |
| BCO2 (SduI bölgesi) | NC_052555.1:6172353-6172795, ters zincir (G tipi; A tipi = 259. baz G>A) |
| AKR1C3 (AleI bölgesi) | NC_000010.11:5094273-5094722, ileri zincir (C tipi; G tipi = 187. baz C>G) |
| pUC19, pBR322 | NEB dizi dosyaları (pUC19: GenBank L09137, NEB'e göre) |

Uygulama internete bağlanmaz; FASTA dosyaları NCBI'dan önceden indirilir (Send to → File → FASTA) ve
`data/sequences/` klasörüne konur. Topoloji FASTA'dan okunmaz, 1. adımda seçilir.

**Jel görüntüleri:**

- **GelGenie veri seti:** Aquilina vd. (2025), Zenodo, DOI
  [10.5281/zenodo.14641949](https://doi.org/10.5281/zenodo.14641949), lisans
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Görüntüler ve bant maskeleri GelGenie ekibine aittir;
  depoya eklenmez (`data/gels/gelgenie/`, `.gitignore`). Kurulum: Zenodo'dan indirip `data/gels/gelgenie/` altına
  açın; etiketler `scripts\import_gelgenie.py` ile üretilir. Maskelerden üretilen etiketler türetilmiş veridir ve
  aynı atfı taşır. DigestTwin U-Net (v2) bu verinin eğitim kümeleriyle eğitildi; dış test için external_gels kullanıldı.
- **Ilosvai vd. 2023:** Ilosvai ÁM ve ark., *Int. J. Mol. Sci.* 2023, 24(18), 14190,
  doi [10.3390/ijms241814190](https://doi.org/10.3390/ijms241814190), Şekil 7 (sağ yarısı kırpıldı:
  `data/gels/literature/ilosvai2023_fig7_kirpilmis.png`). Lisans
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); © 2023 by the authors, Licensee MDPI, Basel, Switzerland.
- **DiBartolomeis 2011:** DiBartolomeis SM, *CBE—Life Sciences Education* 2011;10(1):95–110,
  doi [10.1187/cbe.10-07-0098](https://doi.org/10.1187/cbe.10-07-0098), PMCID PMC3046893, Şekil 3
  (`data/gels/literature/dibartolomeis2011_fig3.jpg`). Lisans
  [CC BY-NC-SA 3.0](https://creativecommons.org/licenses/by-nc-sa/3.0/) (atıf, ticari olmayan kullanım, aynı lisansla paylaşım).

**Deney jelleri** (6 gerçek jel deneyi; AKR1C3 ve lambda sergide kullanılmıyor). Görüntüler yayınlardaki
şekillerden kırpıldı; pHAPE görüntüleri ayrıca büyütüldü. pBAD24 jelinin sağ yarısı depodadır
(`data/gels/literature/ilosvai2023_fig7_kirpilmis.png`); diğer deney jeli görüntüleri depoya eklenmez.

| Deney | Kaynak | Lisans |
|---|---|---|
| pBAD24 | Ilosvai vd. 2023, *Int. J. Mol. Sci.* 24(18):14190, Şekil 7, DOI [10.3390/ijms241814190](https://doi.org/10.3390/ijms241814190) | CC BY 4.0 |
| pHAPE | Allen vd. 2023, *Biology Methods and Protocols*, DOI [10.1093/biomethods/bpad015](https://doi.org/10.1093/biomethods/bpad015) | Görüntü lisansı doğrulanmadı; depoya eklenmez |
| VDR | Fondjo vd. 2024, *PLoS ONE*, Şekil 2, DOI [10.1371/journal.pone.0303778](https://doi.org/10.1371/journal.pone.0303778) | CC BY |
| BCO2 | Wang vd. 2023, *Genes* 14(3):671, Şekil 4, DOI [10.3390/genes14030671](https://doi.org/10.3390/genes14030671) | CC BY 4.0 |
| AKR1C3 | Shaon vd. 2025, *PLoS ONE*, Şekil 1 ve S1, DOI [10.1371/journal.pone.0318079](https://doi.org/10.1371/journal.pone.0318079) | CC BY |
| Lambda | Western Washington University, Biol/Chem 475 ders notu (2007), s. 6 | Kullanım izni belirtilmemiş; depoya eklenmez |

Merdiven bp değerleri üretici belgelerinden alınmıştır; kaynakları `config/ladders.yaml` içindeki `source`
alanlarındadır.

**Yazı tipi ve arayüz görseli:** Arayüzde Manrope yazı tipi kullanılır (Regular ve Bold,
`ui/assets/Manrope-Regular.ttf`, `ui/assets/Manrope-Bold.ttf`; sürüm 4.505). Kaynak: The Manrope Project
Authors, [github.com/googlefonts/manrope](https://github.com/googlefonts/manrope). Lisans: SIL Open Font
License 1.1 (lisans metni `ui/assets/OFL.txt`). Dosyalar ekibin onayladığı arayüz örneğinden alındı ve
uygulamaya gömülüdür; internetten yüklenmez (`.streamlit/config.toml` ve `ui/theme.py` içindeki `@font-face`). Başlangıç sayfasındaki DNA görseli (`ui/assets/dna_hero.webp`)
aynı arayüz örneğinden alınıp WebP'ye küçültüldü.

## Ekip

Merve Sude Kaya · Sümeyye Melek Yılmaz

Tasarım, kod, literatür, deneyler ve rapor ortak yürütülmüştür.

## Telif

© 2026 Merve Sude Kaya, Sümeyye Melek Yılmaz. Tüm hakları saklıdır.

Üçüncü taraf görseller, veriler ve yazı tipi (GelGenie, Ilosvai vd. 2023, DiBartolomeis 2011, NCBI dizileri, Manrope) kendi
lisanslarına tabidir ve yukarıda belirtilen koşullarla kullanılır.
