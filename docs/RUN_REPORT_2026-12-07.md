# Çalışma raporu — 2026-12-07 (Melek yokken yapılan iş)

## Özet

| | Durum | Commit |
|---|---|---|
| CLAUDE.md: varsayılan commit kuralı Kural 1 | tamamlandı | `094a35f` |
| Aşama 4 — Gerçek Jel Analizi | tamamlandı | `6af6224` |
| Aşama 5 — Karşılaştırma, bulanık mantık, uzman sistem, rapor | tamamlandı | `4e3687c` |

- Bütün commit'ler Kural 1 (Co-authored-by: Merve). Push yapılmadı.
- Windows Güvenliği engeli çıkmadı (`check_env`: 287 dosya, engellenen yok). Güvenlik ayarına dokunulmadı.
- Yeni bağımlılık eklenmedi (OpenCV, scikit-image, SciPy zaten kuruluydu).
- Beş bilimsel modülün çekirdeği uçtan uca çalışıyor: 01 → 03 → 04 (sentetik jel) → 05.
- Bu akış yalnızca **sentetik** görüntü ve **test merdiveni** ile denendi; gerçek fotoğraf ve gerçek merdiven verisi yok.

## Ne kaldı

- Gerçek jel fotoğrafları ve etiket dosyaları (Merve). Bunlar gelince Modül 04 gerçek veriyle denenmeli; sentetikteki P/R değerleri gerçek başarı değildir.
- `config/ladders.yaml`: gerçek merdiven verisi. Gelene kadar gerçek görüntüde kalibrasyon pasif, bp tahmini yok.
- `config/expert_rules.yaml`: 6 kural iskeleti var, açıklama/sınırlılık/kaynak TODO. Hepsi pasif; ekranda "Kural tabanı bekleniyor (Merve)" yazıyor.
- Aşama 6 (deneyler/ablasyon), 7 (arayüz cilası), 8 (final). Başlanmadı; Melek'in onayı bekleniyor.
- Tarayıcıda elle deneme yapılmadı. Arayüz AppTest ve headless sağlık kontrolüyle doğrulandı. Özellikle `st.data_editor` ile satır ekleme/silme gerçek tarayıcıda denenmeli.

## Verdiğim kararlar

### Aşama 4

1. **Test merdiveni (Melek'in kararı 1a).** `tests/fixtures/test_ladder.yaml` içine yeni kayıt: "TEST MERDİVENİ — gerçek değil (8 bant)". Değerler 100 / 200 / 300 / 500 / 1 000 / 2 000 / 5 000 / 10 000 bp, bilerek yuvarlak ve sahte.
   - Yalnızca etiketi "sentetik" olan görüntüde seçilebilir.
   - "TEST MERDİVENİ — gerçek değil" ifadesi şuralarda geçer: ad, kaynak, seçim listesi (⚠ işaretli), ekran uyarısı, kalibrasyon grafiği, işaretli PNG alt yazısı, CSV ("Merdiven" sütunu), JSON (`test_merdiveni: true`).
   - Gerçek etiketli ve etiketsiz görüntüde listede görünmediği testle sabitlendi.
   - İşlenmiş görüntü PNG'sine yazılmadı: kalibrasyon içermez.
2. **İç gösterim** "açık bant / koyu zemin", 0–1 float. Otomatik ters çevirme medyan ile 1./99. yüzdelik uç farklarını karşılaştırır; gerekçesi ekranda ve JSON'da yazar.
3. **CLAHE varsayılanı kapalı**, çünkü yoğunluğu bozar. Medyan 3×3 açık.
4. **Şerit tespiti eşik tabanlıdır, tepe tabanlı değil.** Düz tepeli şeritlerde tepe arama çok sayıda yalancı tepe veriyordu.
   - Eşik, şu üç değerden büyük olanıdır: en güçlü şerit sinyalinin %10'u, arka plan gürültüsünün 5 katı, 0,005.
5. **Bant yoğunluğu**, yarı yükseklikteki arka planı çıkarılmış alandır; en güçlü banda göre normalize edilir. Ekranda "göreli yoğunluk" diye gösterilir, DNA miktarı değildir.
6. **Kuyucuk bölgesi:** görüntünün üst %6'sı bant aramasına girmez (ayarlanabilir).
7. **Kalibrasyon:**
   - Doğrusal için en az 3 nokta gerekir, çünkü LOO (her noktayı sırayla dışarıda bırakıp kalanlarla fit) 2 noktayla anlamsız.
   - 2. derece için en az 5 nokta gerekir.
   - Eğri monoton olmalı.
   - Aralık dışındaki banda bp hiç yazılmaz (Aşama 3'teki ölçek dışı kuralıyla aynı).
8. **Varsayılan merdiven şeridi** soldaki ilk şerittir (tablodan değiştirilebilir). Etiket dosyasında merdiven adı varsa o merdiven seçili gelir.
9. **Değerlendirme toleransı 4 px.** Kabul eşiği, "orta" ön ayarda P ≥ 0,95 ve R ≥ 0,95; "zor" ön ayarda R ≥ 0,80.
   - Gerekçe: sentetik bantlar dedektörün beklediği Gauss profiliyle aynı modelden üretiliyor. Bu bir regresyon kontrolüdür, gerçek jel başarısı değildir.
10. **Dosya sınırları:** 5 MB ve 40 megapiksel. PNG'de piksel sayısı çözmeden önce kontrol edilir; JPEG ve TIFF'te çözdükten sonra.
11. **Elle düzeltmeler** (şerit, bant, eşleme tabloları) otomatik sonucun parmak izine bağlıdır. Görüntü veya otomatik sonuç değişince sıfırlanır ve ekranda bildirilir. Sürükle-bırak yok.
12. **Sentetik üretici** varsa Modül 03'te seçili şeritleri kullanır, yoksa seed'li rastgele parçaları.
    - Ölçek dışındaki parçalar çizilmez; bu, etiket notuna yazılır.
    - Birlikte göç eden parçalar tek etiketli bant olur.

### Aşama 5

13. **Beklenen bandın boyu**, birlikte göç eden üyelerin **geometrik ortalamasıdır** (log ölçeğine uygun).
14. **Kalibrasyon aralığı dışındaki beklenen bantlar** eşleştirmeye girmez ve "eksik" sayılmaz; "karşılaştırma dışı" olarak listelenir. Gerekçe: bu jelde ölçülemezler.
15. **"Eşleşmeme" seçeneği**, maliyet matrisine kukla satır ve sütun eklenerek uygulandı; atlama maliyeti log10(1 + tol).
    - Tolerans dışındaki çiftin maliyeti yasak düzeyindedir, bu yüzden asla zorla eşlenmez.
    - Tolerans sınırındaki (%−10) çift de eşleşmeye tercih edilir.
16. **`config/fuzzy.yaml` varsayılanları** (hepsi model tercihi, her biri dosyada yorumla gerekçelendirildi):

    | Ayar | Değer |
    |---|---|
    | Tolerans | %10 |
    | Eşleşme oranı kümeleri | düşük < 0,6 / orta 0,4–0,9 / yüksek > 0,75 |
    | % hata kümeleri | düşük ≤ 5 / orta 3–12 / yüksek ≥ 9 |
    | Fazla bant kümeleri | yok 0–1 / az 0–3 / çok ≥ 2 |
    | Kurallar | 8 kural |
    | Kategoriler | ≥ 85 çok iyi, ≥ 65 iyi, ≥ 40 orta, altı zayıf |

17. **Eşleşen çift yoksa** ortalama hata "en kötü değer" (20 %) kabul edilir ve bu not ekranda gösterilir.
18. **En yüksek puan ≈ 92,6.** Bu, ağırlık merkezi yönteminin doğal sonucudur. Sınırlılık olarak yazıldı.
19. **Uzman sistem:**
    - Proje kural dosyasına 6 kural iskeleti eklendi. Açıklama, sınırlılık ve kaynak TODO olduğu için hepsi pasif.
    - Biyolojik açıklama metni yazılmadı.
    - Bilinmeyen fonksiyon adı (ör. kod parçası) kuralı pasif yapar; hiçbir şey çalıştırılmaz.
20. **Rapor:** HTML ve Markdown, satır içi CSS, script ve dış kaynak yok, her değer kaçışlanır (escape).
    - Sanal jel bölümü, yalnızca Modül 03 sonucu güncel şeritleri gösteriyorsa eklenir (eski jelin rapora girmemesi için).
21. **Modül 05'te gözlenen şerit varsayılanı** merdiven dışındaki ilk şerittir (seçilebilir).

## Test çıktıları (gerçek)

```
pytest -q -rs
SKIPPED [1] tests\test_reference_digests.py:33: Referans değerler henüz kaynaktan girilmedi (TODO alanlar: sequence_file, enzymes, circular, expected_fragments, source).
274 passed, 1 skipped in 17.24s
```

- Atlanan tek test, referans kesim testidir; `expected_digests.yaml` değerleri hâlâ TODO. Bu test "doğrulandı" sayılmaz.
- Arayüz testleri `-W error` ile: Aşama 4 sonrası `5 passed`, Aşama 5 sonrası `8 passed` (tab4 + tab5).

```
check_env.py
[OK] config/gel.yaml ayrıştırıldı
[OK] config/image.yaml ayrıştırıldı
[OK] config/fuzzy.yaml ayrıştırıldı
[OK] config/expert_rules.yaml ayrıştırıldı (source: TODO)
  Taranan dosya: 287
  Engellenen dosya yok.
Sonuç: TÜM KONTROLLER GEÇTİ
```

- Headless Streamlit (port 8599, her iki aşamadan sonra): `/_stcore/health` → `ok`, ana sayfa HTTP 200. Test sunucusu kapatıldı.

**Sentetik ölçüm** (geliştirme sırasında; 10 seed × koşul, tolerans 4 px):

| Ön ayar | Koşul | Bant (bulunan / toplam) | P | R |
|---|---|---|---|---|
| kolay | düz, ters renk, 2° döndürme + düzeltme | 199 / 199 | 1,000 | 1,000 |
| orta | düz, ters renk, 2° döndürme + düzeltme | 199 / 199 | 1,000 | 1,000 |
| zor | düz / ters renk | 186 / 199 | 0,903 | 0,935 |
| zor | 2° döndürme + düzeltme | 189 / 199 | 0,945 | 0,950 |

- "Zor" ön ayarda 10 görüntünün 3'ünde şerit sayısı yanlış çıktı.
- Kalibrasyon ("orta", 20 seed): R² ≈ 1,0000; LOO < %0,1; örnek bantlarda bp hatası ortalama %0,03, en büyük %0,16.
- Uçtan uca ölçüm: XbaI → 800 / 1 500 / 3 700 bp → 05'te 3/3 eşleşme, uyum puanı 92,6 ("çok iyi uyum").
- Bu değerler modelden üretilen verinin yeniden ölçümüdür; **gerçek jel başarısı değildir.**

## Merve'den beklenen veriler

1. Gerçek jel fotoğrafları ve `data/gels/README.md` biçiminde etiket dosyaları: etiketleyen, uzman kontrolü, merdiven şeridi, bant y konumları.
2. `config/ladders.yaml`: kullanılan merdivenin adı, bp değerleri ve kaynağı (üretici belgesi / katalog no).
3. `config/expert_rules.yaml`: K1–K6 kuralları için açıklama, sınırlılık ve kaynak. Gerekirse yeni kural; koşul fonksiyonları dosyanın başında listeli.
4. `config/fuzzy.yaml`: %10 tolerans ve üyelik aralıkları için literatür desteği, varsa.
5. `config/image.yaml`: görüntü işleme varsayılanları için literatür desteği, varsa.
6. Önceki aşamalardan bekleyenler:
   - `config/enzymes.yaml`: 8 enzim
   - `tests/fixtures/expected_digests.yaml`: referans kesimler
   - `fitness.yaml`: görünür aralığın kaynağı
   - birlikte göç eşiği (0,02) için kaynak

---

# Aşama 4 raporu: Gerçek Jel Analizi

## 1. Tamamlanan özellikler
- **Görüntü okuma:** PNG, JPG, JPEG ve TIFF. Desteklenmeyen, bozuk, boş, çok büyük ve çok küçük dosyada Türkçe hata verilir. Orijinal görüntü hiç değiştirilmez.
- **Ön işleme:** kırpma, döndürme, otomatik veya elle ters çevirme, medyan filtre, isteğe bağlı CLAHE. Orijinal ve işlenmiş görüntü yan yana gösterilir.
- **Şerit tespiti:** dikey izdüşümle bulunur. Beklenen şerit sayısı verilebilir. Şerit tablosundan elle düzeltilir: x sınırları, ad, merdiven işareti, satır ekleme/silme.
- **Bant tespiti:**
  - Şeridin orta kısmından yatay profil çıkarılır, arka plan çıkarılır, Savitzky–Golay ile yumuşatılır, `find_peaks` ile tepeler bulunur.
  - Bant konumu alt piksel hassasiyetindedir; yoğunluk göreli verilir.
  - Bant tablosundan elle ekleme/silme yapılır ("Manuel" işaretiyle).
- **Kalibrasyon:**
  - Merdiven bantları yukarıdan aşağı otomatik eşlenir. Sayılar tutmazsa sessiz eşleme yapılmaz, elle eşleme tablosu açılır.
  - Model doğrusal veya 2. derece. Sonuçlar: R², LOO hatası ve kalibrasyon aralığı; hepsi grafikte de görünür.
  - Aralık dışındaki banda bp yazılmaz.
- **Etiket dosyası:** YAML biçimi tanımlandı (README ve `data/gels/README.md`).
- **Değerlendirme:** Macar eşleştirmeyle precision, recall ve F1; veri etiketi (gerçek/sentetik) sonuçla birlikte gösterilir.
- **Sentetik üretici:** seed'li; gürültü, bulanıklık, eğim, döndürme ve ters renk ayarlanabilir; kolay/orta/zor ön ayarları var. Modül 03 şeritleri veya rastgele parçalar kullanılır. Test merdiveni yalnızca sentetik görüntüde seçilebilir.
- **İndirmeler (5):** işlenmiş PNG, işaretli PNG, bant CSV, kalibrasyon PNG, ayarlar JSON.
- **Geçersiz kılma:** Görüntü değişince eski şerit/bant düzeltmeleri ve sonuç silinir.

## 2. Oluşturulan / değiştirilen dosyalar
- **Yeni:**
  - `config/image.yaml`
  - `digesttwin/image/`: `__init__`, `settings`, `loader`, `preprocess`, `lanes`, `bands`, `calibration`, `evaluate`, `labels`, `synthetic`, `analysis`, `plots`
  - `ui/tab4.py`
  - `data/gels/README.md`
  - Testler: `tests/image_helpers.py`, `test_image_io.py`, `test_preprocess.py`, `test_lanes_bands.py`, `test_calibration.py`, `test_evaluate_labels_synthetic.py`, `test_ui_tab4.py`
- **Değişen:**
  - `digesttwin/exceptions.py` (`ImageError`, `CalibrationError`)
  - `ui/session.py`, `ui/sidebar.py`, `ui/gel_lanes.py` (`current_gel_lanes`), `app.py`
  - `scripts/check_env.py`, `tests/test_env.py` (gel.yaml ve image.yaml kontrolü)
  - `tests/fixtures/test_ladder.yaml`, `tests/test_ladders.py`
  - `README.md`, `docs/PROGRESS.md`, `docs/ARCHITECTURE.md`

## 3. Test sonuçları (gerçek çıktı)
- `244 passed, 1 skipped in 17.83s` (atlanan: referans kesim, değerler TODO).
- `tests/test_ui_tab4.py -W error`: `5 passed`.
- `check_env`: TÜM KONTROLLER GEÇTİ.
- Headless: `ok`, ana sayfa 200.

## 4. Eksik veya bekleyen bilimsel veriler (Merve)
- Gerçek jel fotoğrafları ve etiketleri.
- `config/ladders.yaml`: gerçek merdiven bp değerleri ve kaynağı.
- Görüntü işleme varsayılanları için kaynak, varsa.

## 5. Bilimsel sınırlılıklar
- Gerçek fotoğrafla doğrulanmadı. Gerçek jelde beklenen sorunlar: gülümseme etkisi, smear, doygun bant, leke.
- Şeritlerin dikey ve paralel olduğu varsayılır; otomatik eğim düzeltme yok, döndürme elle yapılır.
- Yoğunluk göreli bir ölçüdür; DNA miktarı tahmin edilmez.
- Kalibrasyon log-doğrusal (isteğe bağlı 2. derece) bir modeldir; aralık dışına tahmin verilmez.
- U-Net yok (Future Work).

## 6. Sade Türkçe açıklama
Modül 04, jel fotoğrafını gri tona çevirir ve gerekirse renklerini ters çevirir; böylece bantlar her zaman koyu zeminde açık renk görünür. Sonra sütunların ortalama parlaklığına bakarak şeritleri bulur. Her şeritte yukarıdan aşağı parlaklık eğrisi çıkarıp tepe noktalarını bant olarak işaretler. Merdiven şeridindeki bantlar bilinen boylarla eşlenir ve "konum → bp" eğrisi kurulur. Örnek bantların boyu bu eğriden okunur, ama yalnızca merdivenin kapsadığı aralıkta; dışında kalan banda sayı yazılmaz. Etiketli bir görüntüde program bulduğu bantları doğru cevaplarla karşılaştırıp başarı oranını gösterir. Gerçek fotoğraf henüz olmadığı için, modelden üretilen ve "sentetik" diye işaretlenen görüntülerle test edildi.

## 7. Jürinin sorabileceği 3 soru
1. **"Sentetik görüntüde %100 başarı neyi kanıtlıyor?"**
   - Yalnızca kodun doğru çalıştığını (regresyon kontrolü). Görüntüler dedektörün varsaydığı modelden üretildi.
   - Gerçek jel başarısını göstermez; sonuçlar ayrı etiketle raporlanıyor.
2. **"Merdiven bantları otomatik eşlenemezse ne oluyor?"**
   - Bant sayıları tutmazsa program eşleme yapmaz, hata verir ve elle eşleme tablosu ister.
   - Yanlış bir kalibrasyon sessizce üretilmez.
3. **"Kalibrasyonun güvenilirliğini nasıl gösteriyorsunuz?"**
   - R² ve LOO yüzde bp hatası raporlanıyor. LOO: her merdiven bandı dışarıda bırakılıp kalanlarla tahmin ediliyor.
   - Aralık dışındaki bantlara bp verilmiyor.

## 8. Materials and Methods için teknik notlar
- Görüntüler OpenCV ile okundu ve gri tona çevrildi. Zemin medyanı ile parlaklık uçları karşılaştırılarak gerekirse ters çevrildi (açık bant / koyu zemin). 3×3 medyan filtre uygulandı.
- Şeritler, sütun ortalaması izdüşümünden kayan minimum arka plan çıkarılıp eşiklenerek belirlendi.
- Bantlar, her şeridin orta %60'ından alınan profilde arka plan çıkarımı, Savitzky–Golay (pencere 7, derece 2) ve `scipy.signal.find_peaks` (belirginlik ≥ dinamik aralığın %8'i, en az 5 px aralık) ile tespit edildi.
- Kalibrasyon log10(bp) = f(y) doğrusal en küçük kareler ile yapıldı (≥ 5 noktada isteğe bağlı 2. derece). R² ve leave-one-out yüzde bp hatası raporlandı; kalibrasyon aralığı dışına tahmin yapılmadı.
- Tespit başarısı, etiketlerle 4 px toleransta Macar algoritması eşleştirmesiyle (precision, recall, F1) ölçüldü. Sentetik ve gerçek veri ayrı raporlandı.

---

# Aşama 5 raporu: Karşılaştırma, Bulanık Mantık, Uzman Sistem, Rapor

## 1. Tamamlanan özellikler
- **Beklenen bantlar:** kaynak Modül 01 sonucu veya GA önerisi (seçilebilir). Parçalar, Aşama 3'teki birlikte göç kuralıyla bantlara çevrilir; eşleştirme bant düzeyinde yapılır.
- **Gözlenen bantlar:** Modül 04'ün kalibre edilmiş bantları. bp'si olmayan bantlar ile aralık dışındaki beklenen bantlar ayrı listelenir.
- **Eşleştirme:**
  - Macar algoritması; maliyet |Δlog10 bp|; maliyet matrisinde "eşleşmeme" seçeneği; % tolerans ayarlanabilir.
  - Çıktılar: eşleşen çiftler (% hatasıyla), eksik bantlar, fazla bantlar.
- **Bulanık uyum puanı:**
  - Üçgen ve yamuk üyelik fonksiyonları, Mamdani çıkarımı, ağırlık merkezi.
  - Çıktılar: 0–100 puan, kategori, tetiklenen kurallar ve dereceleri.
  - Veri yetersizse "Puan hesaplanamadı" ve nedeni yazılır.
  - Ablasyon için basit eşik puanı da hesaplanır.
- **Uzman sistem:** 5 sabit koşul fonksiyonu; eval/exec yok. Kaynağı TODO olan kural pasif kalır. Proje kural dosyası henüz dolmadığı için ekranda "Kural tabanı bekleniyor (Merve)" yazar.
- **Rapor:** HTML ve Markdown; çevrimdışı açılır, kullanıcı girdileri kaçışlanır, 17 bölüm içerir; olmayan bölümde "mevcut değil" yazar.
- **Modül 05 ekranı:**
  - Kaynak, şerit ve tolerans seçimi.
  - Üç sütun (beklenen, gözlenen, özet), durumlar hem renkle hem metinle.
  - bp grafiği; büyük puan göstergesi; bileşenler; puanın nasıl hesaplandığı; üyelik grafikleri; uzman açıklamaları; rapor indirme.
  - Sabit not: "Uyum puanı model çıktısıdır; deneyin doğruluk olasılığı değildir."
- **Modül 04 bağlantısı:** "Karşılaştırmaya gönder" etkin.
- **Geçersiz kılma:** Karşılaştırma sonucu 01, GA veya 04 sonucu değişince silinir.

## 2. Oluşturulan / değiştirilen dosyalar
- **Yeni:**
  - `digesttwin/compare/`: `__init__`, `matching`, `fuzzy`, `expert`, `comparison`, `report`
  - `ui/tab5.py`
  - `tests/fixtures/test_rules.yaml`
  - Testler: `test_matching.py`, `test_fuzzy.py`, `test_compare_e2e.py`, `test_ui_tab5.py`
- **Değişen:**
  - `config/fuzzy.yaml` (içerik), `config/expert_rules.yaml` (iskelet)
  - `ui/session.py`, `ui/sidebar.py`, `ui/tab4.py`, `app.py`
  - `tests/test_ui_tab4.py`
  - `README.md`, `docs/PROGRESS.md`, `docs/ARCHITECTURE.md`

## 3. Test sonuçları (gerçek çıktı)
- `274 passed, 1 skipped in 17.24s` (atlanan: referans kesim, değerler TODO).
- `tests/test_ui_tab5.py tests/test_ui_tab4.py -W error`: `8 passed`.
- `check_env`: TÜM KONTROLLER GEÇTİ.
- Headless: `ok`, ana sayfa 200.

## 4. Eksik veya bekleyen bilimsel veriler (Merve)
- Kural açıklamaları, sınırlılıkları ve kaynakları (K1–K6).
- Tolerans ve üyelik aralıkları için kaynak, varsa.
- Gerçek jel ve merdiven verisi: gerçek karşılaştırma bunlar olmadan yapılamıyor.

## 5. Bilimsel sınırlılıklar
- Bulanık parametreler model tercihidir; doğrulanmış eşik değildir.
- En yüksek puan ≈ 92,6 (ağırlık merkezi yönteminin doğası).
- Puan bir olasılık değildir.
- Aralık dışındaki beklenen bantlar puanı etkilemez.
- Bant yoğunluğu karşılaştırmada kullanılmaz.
- Uzman açıklamaları kesin neden değil, olası açıklamadır.
- Gerçek veriyle doğrulanmadı.

## 6. Sade Türkçe açıklama
Modül 05, DNA kesiminden beklenen bant boylarını jel fotoğrafında ölçülen boylarla karşılaştırır. Boyları çok yakın parçalar jelde ayrılamadığı için önce tek bant sayılır. Ardından her beklenen bant, en uygun gözlenen bantla eşleştirilir. Eşleştirme toplam farkı en küçük yapacak şekilde yapılır ve tolerans dışındaki çiftler zorla eşlenmez. Eşleşme oranı, ortalama hata ve fazla bant sayısı bulanık mantık kurallarına girer ve 0–100 arası bir uyum puanı çıkar. Bu puan bir olasılık değil, modelin özetidir. Merve'nin kaynaklı kuralları dolduğunda uzman sistem, "eksik bant var" gibi durumlar için olası açıklamaları gösterecek. Bütün sonuç, internetsiz açılan bir rapor olarak indirilebilir.

## 7. Jürinin sorabileceği 3 soru
1. **"Neden basit bir eşik yerine bulanık mantık?"**
   - Sınırdaki değerlerde (ör. %4,9 ile %5,1 hata) puan aniden sıçramaz.
   - Karşılaştırma için basit eşik puanı da hesaplanıyor; ablasyon deneyinde ikisi kıyaslanacak.
2. **"Eşleştirmede neden Macar algoritması?"**
   - En yakın bandı tek tek seçmek (açgözlü yöntem) bazı durumlarda eşleşme kaçırıyor; bunu test ediyoruz.
   - Macar algoritması toplam farkı en küçük yapan eşleştirmeyi garanti eder.
   - "Eşleşmeme" seçeneği sayesinde tolerans dışındaki çiftler zorla eşlenmez.
3. **"Uzman sistemin kuralları nereden geliyor?"**
   - Kurallar, literatürden kaynaklı biçimde Merve tarafından yazılacak; kaynağı olmayan kural çalışmaz.
   - Kod yalnızca koşulları denetler. Açıklamalar "olası açıklama" olarak sunulur.

## 8. Materials and Methods için teknik notlar
- Teorik parçalar, |Δlog10 bp| < 0,02 olan komşular birleştirilerek bantlara çevrildi; bant boyu üyelerin geometrik ortalamasıdır.
- Beklenen ve gözlenen bantlar `scipy.optimize.linear_sum_assignment` ile eşleştirildi.
  - Maliyet |Δlog10 bp|; maliyet matrisi "eşleşmeme" kukla satır/sütunlarıyla genişletildi (atlama maliyeti log10(1 + tol)).
  - ±%10'un dışındaki çiftlere izin verilmedi.
- Uyum puanı Mamdani bulanık çıkarımıyla hesaplandı: üçgen/yamuk üyelik, min–max birleştirme, ağırlık merkezi ile netleştirme, 8 kural. Girdiler eşleşme oranı, ortalama mutlak % bp hatası ve fazla bant sayısıdır.
- Ablasyon için aynı girdilerle keskin eşikli bir puan tanımlandı.
- Uzman sistem kuralları YAML'da tanımlandı; koşullar sabit fonksiyonlarla değerlendirildi (dinamik kod yürütme yok). Yalnızca kaynaklı kurallar etkinleştirildi.
