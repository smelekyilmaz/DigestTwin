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

## Aşama 1: DNA ve Enzim Analizi + uygulama kabuğu (tamamlandı, 2026-12-07)

- `digesttwin/models.py`: `SequenceRecord`, `EnzymeInfo`, `CutSite`, `Fragment`, `DigestResult`. Kaynak etiketleri: "kullanıcı girdisi", "referans", "sentetik" ("gerçek" şimdilik kullanılmıyor).
- `digesttwin/sequence_io.py`: FASTA/düz metin okuma, doğrulama (geçersiz karakter ve 1 tabanlı konum), birden çok FASTA kaydını reddetme, istatistikler, `data/sequences/sequences.yaml` kayıt defteri.
- `digesttwin/enzymes.py`: katalog `config/enzymes.yaml`'dan; özellikler Bio.Restriction'dan; TODO kayıtları atlanır ve listelenir; bilinmeyen ad veya tek bölgede iki kez kesen enzim → `ConfigError`.
- `digesttwin/digest.py`: benzersiz kesimler (aynı noktayı kesen enzimler tek kesim), doğrusal n+1 / halkasal n parça, halkasal 0 kesim → "kesilmedi", başa sarma, toplam kontrolü, 0 bp parça koruması.
- Konum kuralı `tests/test_restriction_convention.py` ile doğrulandı: `search()` kesimden sonraki ilk bazın 1 tabanlı indeksini döndürür.
- Test durumları tek kaynakta: `tests/fixtures/digest_cases.yaml` (8 temel durum D1–D8 + ek durumlar). `scripts/export_cases.py` → `results/tab1_cases.csv` (18 durum, hepsi geçti).
- `ui/session.py` (girdi parmak izi ile geçersiz kılma), `ui/sidebar.py` (01–05, 02–05 "yakında", oturumu sıfırla), `ui/tab1.py`, `ui/restriction_map.py` (çakışmayan etiketler; 60'tan fazla kesimde etiketler tabloda).
- Testler: 85 geçti, 1 atlandı (referans kesim: `expected_digests.yaml` değerleri TODO).
- Düzeltme: kesim tablosu ve CSV'de belirsiz "Konum" sütunu → "Kesimden önceki son baz (1 tabanlı)". Tanım ("Kesim, üst iplikte i. ve i+1. baz arasındadır"; Biopython `search()` = i+1) tablonun altında, yöntem notunda ve `docs/ARCHITECTURE.md`'de. Değer değişmedi, yalnızca adlandırma ve açıklama.

### Sınırlılıklar (Aşama 1)

- Tek tanıma bölgesinde iki kez kesen enzimler (ör. BaeI) desteklenmez; katalogda `ConfigError` ile reddedilir. Aynı not Modül 01'deki yöntem notunda.
- Parça uzunlukları üst iplik kesim konumlarına göre; yapışkan uç çıkıntıları uzunluğa ayrıca eklenmez.
- Metilasyon duyarlılığı, yıldız aktivitesi, kısmi kesim ve tampon uyumluluğu modellenmez.
- Yalnızca A/C/G/T; N gibi belirsiz bazlar reddedilir.
- Halkasal DNA haritası bu aşamada başlangıç noktasından açılmış doğrusal gösterimdir; halkasal plazmid haritası "İyi olur" kapsamında.
- Arayüzde şimdilik yalnızca XbaI ve SmaI seçilebilir (8 katalog kaydı TODO).

### Aşama 1 sonrası düzeltme (2026-12-07)

- Modüller arası geçişte Modül 01 girdileri kayboluyordu (Streamlit çizilmeyen bileşenlerin durumunu siler). Bileşen değerleri kalıcı anahtarlara yansıtılıp geri yükleniyor; DNA kaydı ve topoloji `dna_record` / `dna_circular` olarak diğer modüllere açık.

## Aşama 2: AI Enzim Optimizasyonu (tamamlandı, 2026-12-07)

- `digesttwin/optimize/fitness.py`: 4 bileşen (count, separation, enzyme, range; her biri 0–1), ağırlıklı ortalama; kesim yoksa 0. Görünür parça 0/1 ise separation = 0 (tanımsız). Katalog parametre; kesim konumları enzim başına bir kez (`CutIndex`) ve `digest.fragments()` ile — Modül 01 ile aynı kurallar (testle doğrulandı). Önbellek: benzersiz değerlendirme ve toplam çağrı ayrı sayılır.
- `digesttwin/optimize/ga.py` (DEAP): popülasyon 30, 20 nesil, turnuva (3), tek noktalı çaprazlama (0.7), bit-flip (birey 0.2, bit 1/n), elitizm (2), repair (1 ≤ enzim ≤ k). Tekrarlanabilirlik: kilit altında global `random` durumu kaydedilir → seed → geri yüklenir. DEAP sınıfları bir kez oluşturulur.
- `digesttwin/optimize/baselines.py`: tam arama (sınır parametre; `limit=None` ile sınırsız), bütçeli rastgele arama (kendi `random.Random(seed)`).
- `digesttwin/optimize/compare.py`: yöntem tablosu, optimuma fark, deney modu (n seed, ortalama ± SS, optimumu bulma oranı), alternatif en iyi 5.
- `config/fitness.yaml`: ağırlıklar, aralık (varsayım), hedef, ref log farkı, GA parametreleri, arayüz tam arama sınırı 200 000.
- `ui/tab2.py`: 01'deki DNA/topoloji; k, seed, gelişmiş ayarlar; uzay büyüklüğü ve "tam arama ucuzdur" notu; sonuç, bileşenler, nesil grafiği, karşılaştırma, alternatifler, CSV; "uygula" 01'in enzim seçimini günceller ve 01 sonucunu geçersiz kılar; "Sanal jele gönder" Aşama 3'te etkinleşti.
- `ui/session.py`: genel sonuç saklama/geçersiz kılma; `ga_result` DNA, topoloji, katalog, fitness ayarları (k dahil), seed ve deney moduna bağlı.
- `tests/fixtures/test_catalog.yaml`: sadece test amaçlı 10 enzimlik katalog (10/≤3 = 175).
- `scripts/estimate_exhaustive_time.py`: 40/≤5 = 760 098 tam arama süresi: tahmin 11.0 s, gerçek çalıştırma 10.4–11.0 s (10 kb sentetik DNA, bu makine).
- Testler: 157 geçti, 1 atlandı (referans kesim: değerler TODO).

### Sınırlılıklar (Aşama 2)

- Fitness ağırlıkları, görünür aralık (100–10 000 bp, varsayım), hedef parça sayısı ve referans log farkı model tercihleridir; Deney 4/ablasyonda incelenecek.
- ~~Hiç kesmeyen bir enzim yalnızca enzim maliyetiyle cezalandırılır~~ → düzeltildi (aşağıda "Aşama 2 düzeltmesi"). Kalan sınırlılık: gereksiz enzim içeren kombinasyon hâlâ değerlendirilir ve sayaçlara girer; yalnızca önerilmez ve listelenmez. Ağırlıklar `w_enzyme = 0` yapılırsa gereksiz kombinasyon indirgenmiş hâliyle aynı puanı alır (daha yüksek değil); sıralamada az enzimli olan öne geçer.
- Bu ölçekte (10/≤3 = 175) tam arama GA'dan hızlıdır (≈2 ms ve ≈8 ms); GA'nın üstün olduğu iddia edilmez.
- Proje kataloğunda şimdilik 2 enzim var (3 kombinasyon); anlamlı optimizasyon için Merve'nin katalog verisi gerekiyor.

### Aşama 2 düzeltmesi: gereksiz enzimler (2026-12-07)

- Tanım: kombinasyona yeni kesim katmayan enzim (diziyi hiç kesmeyen ya da bütün kesimleri kombinasyondaki başka bir enzimle aynı konumda olan) "gereksiz enzim"dir. `FitnessResult.redundant_enzymes` alanı.
- Gereksiz enzim çıkarılınca parçalar değişmez, yalnızca enzim sayısı azalır; bu yüzden gereksiz enzim içeren kombinasyon indirgenmiş hâlinden yüksek puan alamaz (test: bütün kombinasyonlar, üç ağırlık ayarı).
- Gereksiz kombinasyonlar önerilmez ve "alternatif en iyi 5" listesinde gösterilmez (GA, rastgele arama, tam arama için aynı kural). Tam arama yine bütün kombinasyonları değerlendirir (175); optimum değeri değişmez.
- Aynı konumda kesen iki enzimde (Acc65I + Asp718I) indirgeme katalog sırasında ilk enzimi tutar.
- Modül 02, seçilen DNA'yı hiç kesmeyen katalog enzimlerini "Bu DNA'yı kesmiyor" diye listeler.
- Testler: 166 geçti, 1 atlandı.

## Aşama 3: Sanal Jel (tamamlandı, 2026-12-07)

- `config/gel.yaml` (kaynak: "Görselleştirme modeli — fiziksel jel parametresi değil"): d_top 0.08, d_bottom 0.92, birlikte göç eşiği |Δlog10| < 0.02 ("görselleştirme varsayımı", ayarlanabilir), görünüm ayarları (300 dpi).
- `digesttwin/gel/virtual_gel.py`: d = a − b·log10(bp); ölçeğin en büyük bp'si d_top'a, en küçüğü d_bottom'a oturur. Ölçek kaynağı: seçilen merdivenin uçları, merdiven yoksa `fitness.yaml` visible_range **temel değeri** (02'deki geçici "Gelişmiş" ayarları jel ölçeğini değiştirmez). Ölçek kaynağı ekranda, tabloda ve JSON'da görünür.
- Ölçek dışı parçalar tabloda "aralık dışı" diye işaretlenir, göç mesafesi verilmez; çizimde kenarda ▲/▼ ve sayı.
- Birlikte göç: aynı şeritte komşu parçalar (zincir kuralı) tek bant; konum üyelerin ortalaması; tabloda "birlikte göç edebilir" notu. Bant yoğunluğu modellenmez.
- Kesilmemiş halkasal DNA: bant yok, yalnızca "kesilmemiş halkasal DNA — süper sarmal göç modellenmiyor" notu.
- `digesttwin/gel/ladders.py`: merdivenler yalnızca `config/ladders.yaml`'dan; adı, kaynağı (TODO olmayan) ve en az iki pozitif tam sayı bandı olan kayıt seçilebilir, diğerleri gerekçesiyle listelenir. Proje dosyası boş → arayüzde "Merdiven verisi bekleniyor (Merve)" ve jel merdivensiz çizilir.
- `tests/fixtures/test_ladder.yaml`: "sadece test, gerçek merdiven değil" (100 / 1 000 / 10 000 bp, bilerek yapay) + geçersiz kayıt örnekleri.
- `ui/tab3.py`: sürekli görünen sınırlılık notu, merdiven seçimi, şerit seçimi (01 sonucu, GA önerisi, alternatifler; en fazla 10 şerit, merdiven dahil), "Sıra" ve "Şerit adı" düzenleme tablosu (sürükle-bırak yok), otomatik yeniden hesap, görünüm ayarları (yalnızca çizim), PNG (300 dpi) / CSV / JSON indirme, şerit özeti ve göç tablosu.
- `ui/gel_lanes.py`: şerit adayları yalnızca geçerli sonuçlardan; "Sanal jel oluştur" (01) ve "Sanal jele gönder" (02) şeridi ekler ve 03'e geçer.
- `ui/session.py`: `gel_result` bağımlılıkları; `ga_dna_fp` + `invalidate_dna_dependents` (01'de DNA/topoloji değişince GA sonucu 02 açılmadan da silinir — bu aşamada bulunan açık).
- `digesttwin/optimize/compare.py`: `alternative_results` (alternatif şeritler için parçalar).
- Testler: 197 geçti, 1 atlandı (referans kesim: değerler TODO). `check_env`: TÜM KONTROLLER GEÇTİ. Headless sağlık kontrolü (port 8599): `ok`.

### Sınırlılıklar (Aşama 3)

- Sanal jel bir görselleştirme modelidir: agaroz %, voltaj, süre, DNA miktarı, süper sarmal form ve bant yoğunluğu modellenmez (arayüzde hep görünür).
- d göreli bir mesafedir (mm değil). Log-doğrusal model, gerçek jelde aralığın uçlarında sapar; bu yüzden ölçek dışı parçalara konum verilmez.
- Birlikte göç eşiği (0.02) ve d_top/d_bottom görselleştirme varsayımıdır; doğrulanmış çözünürlük değildir.
- Merdivensiz ölçek `fitness.yaml` visible_range varsayımına (100–10 000 bp, kaynak bekliyor) dayanır.
- Sanal jelde merdiven de aynı modelle çizilir: boy referansıdır, ölçüm değildir (kalibrasyon Modül 04'te).
- Gerçek merdiven verisi yok (Merve); merdivenli akış yalnızca test merdiveniyle birim testte denendi.

## Aşama 4: Gerçek Jel Analizi (tamamlandı, 2026-12-07)

Gerçek jel fotoğrafı ve merdiven verisi henüz yok; modül **sentetik** görüntülerle geliştirildi ve test edildi.

- `config/image.yaml` (kaynak: "Görüntü işleme varsayılanları — ayarlanabilir, doğrulanmış değer değil").
- `digesttwin/image/loader.py`: PNG/JPG/JPEG/TIFF bayttan okunur; uzantı, imza, boyut (5 MB), piksel sayısı (40 MP; PNG'de çözmeden önce), bozuk dosya için Türkçe hata. Orijinal dizi salt okunur.
- `preprocess.py`: kırp → döndür → otomatik/elle ters çevir → medyan → isteğe bağlı CLAHE. Orijinal → işlenmiş koordinat matrisi tutulur (etiket karşılaştırması için).
- `lanes.py`: sütun izdüşümü, kayan minimum arka plan, eşik (en güçlü şeridin %10'u veya 5×gürültü), beklenen şerit sayısı, elle düzeltme.
- `bands.py`: şeridin orta %60'ı, arka plan çıkarma, Savitzky–Golay, `find_peaks` (belirginlik, mesafe), alt piksel konum, göreli yoğunluk (en güçlü bant = 1), manuel bant ölçümü.
- `calibration.py`: bant sayıları eşitse yukarıdan aşağı eşleme; değilse `CalibrationError` ve elle eşleme tablosu (sessiz eşleme yok). log10(bp) ~ y doğrusal (≥ 3 nokta) veya 2. derece (≥ 5 nokta), monotonluk kontrolü, R², LOO % bp hatası, kalibrasyon aralığı; aralık dışı bantta bp yok ("kalibrasyon dışı").
- `evaluate.py`: şerit ve bant düzeyinde Macar eşleştirme, tolerans 4 px, TP/FP/FN, precision/recall/F1; veri etiketi (gerçek/sentetik) sonuçla birlikte tutulur.
- `labels.py`: etiket YAML biçimi (`data/gels/README.md`, README).
- `synthetic.py`: Aşama 3 göç modelinden seed'li sentetik jel + otomatik etiket (gürültü, bulanıklık, arka plan eğimi, döndürme, ters renk; kolay/orta/zor). Modül 03 şeritleri veya seed'li rastgele parçalar.
- Test merdiveni (karar 1a): `tests/fixtures/test_ladder.yaml` → "TEST MERDİVENİ — gerçek değil (8 bant)" (100, 200, 300, 500, 1 000, 2 000, 5 000, 10 000 bp; sahte). Yalnızca sentetik görüntüde seçilebilir; ad, kaynak, seçim listesi, uyarı, kalibrasyon grafiği, işaretli PNG, CSV ("Merdiven" sütunu) ve JSON'da yazar. Gerçek veya etiketsiz görüntüde listede yok (testle sabit).
- `analysis.py` + `plots.py`: analiz sonucu, sonuç tablosu, işaretli görüntü, kalibrasyon grafiği.
- `ui/tab4.py`: yükleme + etiket yükleme, "Sentetik örnek üret", orijinal/işlenmiş yan yana, ön işleme ayarları, şerit ve bant tabloları (`st.data_editor`, satır ekle/sil), merdiven/kalibrasyon, sonuç tablosu, precision/recall/F1, 5 indirme. "Karşılaştırmaya gönder" yakında (Aşama 5).
- Testler: 244 geçti, 1 atlandı (referans kesim: değerler TODO). `check_env`: TÜM KONTROLLER GEÇTİ. Headless sağlık kontrolü: `ok`, ana sayfa 200.
- Oturum: `realgel_result` görüntü SHA-256'sı, ön işleme, şerit/bant listeleri (elle düzeltmeler dahil), merdiven, eşleme, derece ve etikete bağlı. Yeni görüntü → elle düzeltmeler ve eski sonuç silinir.
- Sentetik performans (tolerans 4 px, Aşama 4 geliştirme ölçümü; 10 seed × koşul): kolay/orta 199/199 bant, P = R = 1,000 (düz, ters renk, 2° döndürme + düzeltme); zor P = 0,90–0,95, R = 0,94–0,95. Kalibrasyon (orta, 20 seed): R² ≈ 1,0000, LOO < 0,1 %, örnek bant bp hatası ort. 0,03 %. Bu değerler modelden üretilen verinin yeniden ölçümüdür; gerçek jel başarısı DEĞİLDİR.

### Sınırlılıklar (Aşama 4)

- Gerçek fotoğrafla doğrulanmadı. Sentetik bantlar dedektörün varsaydığı Gauss profilindedir; gerçek jelde gülümseme etkisi, eğik şerit, smear, doygun bant, toz/leke beklenir.
- Şerit tespiti dikey, birbirine paralel şerit varsayar; büyük eğimde önce elle döndürme gerekir (otomatik eğim düzeltme yok).
- Yoğunluk göreli ölçüdür; doygunluk ve doğrusal olmayan kamera yanıtı düzeltilmez; DNA miktarı tahmin edilmez.
- Kalibrasyon log-doğrusal (isteğe bağlı 2. derece) modeldir; aralık dışına tahmin verilmez.
- JPEG/TIFF için piksel sınırı görüntü çözüldükten sonra kontrol edilir (PNG'de önce).
- U-Net / derin öğrenme yok (Future Work).

## Aşama 5: Karşılaştırma, bulanık mantık, uzman sistem, rapor (tamamlandı, 2026-12-07)

- `digesttwin/compare/matching.py`: beklenen parçalar önce Aşama 3 birlikte göç kuralıyla (|Δlog10| < 0,02) BANTLARA çevrilir (boy = üyelerin geometrik ortalaması); eşleştirme bant düzeyinde. Gözlenen: Modül 04'ün kalibre bantları; bp'si olmayan / kalibrasyon dışı bantlar ve kalibrasyon aralığı dışındaki beklenen bantlar ayrı listelenir ("karşılaştırma dışı"; eksik sayılmaz). Macar algoritması, maliyet |Δlog10 bp|, maliyet matrisinde "eşleşmeme" seçeneği; % tolerans dışı çift asla eşlenmez.
- `fuzzy.py`: üçgen/yamuk üyelik, Mamdani (min/max, ağırlık merkezi), girdiler eşleşme oranı, ortalama mutlak % hata, fazla bant sayısı; çıktı 0–100, kategori, tetiklenen kurallar ve dereceleri. Veri yetersizse puan yok ve neden yazılır. `simple_threshold_score` (ablasyon). Ek kütüphane yok.
- `config/fuzzy.yaml` (kaynak: "Model tercihi — doğrulanmış eşik değil"): tolerans %10, üyelik aralıkları, 8 kural, kategoriler, basit eşik; her biri yorumla gerekçeli.
- `expert.py`: sabit koşul fonksiyonları (eksik_bant_var, fazla_bant_var, sistematik_kayma, birlikte_goc_adayi, kalibrasyon_hatasi_yuksek); eval/exec yok (testle taranır). Kural yalnızca kaynağı ve açıklaması dolu/TODO değilse etkin; bilinmeyen fonksiyon adı kuralı pasif yapar.
- `config/expert_rules.yaml`: 6 kural iskeleti, açıklama/sınırlılık/kaynak TODO → hepsi pasif; ekranda "Kural tabanı bekleniyor (Merve)". Biyolojik açıklama metni yazılmadı.
- `tests/fixtures/test_rules.yaml`: "sadece test" kuralları (metinler biyolojik iddia değil).
- `report.py`: HTML ve Markdown rapor; satır içi CSS, script/dış kaynak yok; bütün metinler `html.escape`; 17 bölüm, olmayan bölüm "mevcut değil".
- `comparison.py`: eşleştirme + bulanık puan + basit puan + uzman sistemi birleştirir; beklenen–gözlenen tablosu.
- `ui/tab5.py`: beklenen kaynak (01 sonucu / GA önerisi), gözlenen şerit, tolerans; DNA, enzim, görüntü ve veri etiketi görünür; üç sütun (beklenen bantlar, işaretli gözlenen şerit, özet; renk + metin); beklenen–gözlenen bp grafiği; büyük uyum puanı, bileşenler, hesap açıklaması, üyelik grafikleri; uzman açıklamaları; rapor indirme. Sabit not: "Uyum puanı model çıktısıdır; deneyin doğruluk olasılığı değildir."
- Modül 04 "Karşılaştırmaya gönder" etkin (05'e geçer). Oturum: `comparison_result` beklenen kaynağın parmak izine, `realgel` parmak izine, şeride ve toleransa bağlı; 01 kesimi, GA sonucu veya 04 analizi değişince birlikte silinir. Rapordaki sanal jel bölümü yalnızca 03 sonucu güncel şeritleri gösteriyorsa eklenir.
- Uçtan uca (sentetik, test merdiveni): 6 000 bp sentetik dizi + XbaI → 800/1 500/3 700 bp → 03 şeridi → 04 sentetik jel → kalibrasyon R² ≈ 1 → 05: 3/3 eşleşme, puan 92,6 ("çok iyi uyum"). Eksik + fazla bant senaryosunda puan düşer ve test kuralları tetiklenir.
- Testler: 274 geçti, 1 atlandı (referans kesim: değerler TODO). `check_env`: TÜM KONTROLLER GEÇTİ. Headless sağlık kontrolü: `ok`, ana sayfa 200.

### Aşama 5 düzeltmeleri (2026-12-07)

- Bulanık puan yeniden ölçeklendi: puan = 100 · (ham − c_min) / (c_max − c_min), [0, 100]'e kırpılır; c_min/c_max en düşük ve en yüksek çıktı kümesinin tam üyelikteki ağırlık merkezi (≈ 17,7 ve ≈ 92,6). Mükemmel eşleşme 100, en kötü 0. Ham ağırlık merkezi arayüzde, raporda ve JSON'da da var; formül arayüzde ve docstring'de.
- Kapsama = karşılaştırılabilir beklenen bant / toplam beklenen bant; ekranda, raporda ve JSON'da (yeni "Sonuç özeti (JSON)" indirmesi). `fuzzy.yaml` coverage.min_ratio = 0,5 (model tercihi) altında puan "Düşük kapsama" uyarısıyla verilir; kapsama 0 ise puan üretilmez.
- Kategori eşikleri (85/65/40) yeniden ölçeklenmiş puana uygulanır.
- Testler: 276 geçti, 1 atlandı.

### Sınırlılıklar (Aşama 5)

- Üyelik aralıkları, kurallar, kategoriler ve %10 tolerans model tercihidir; literatür/uzman doğrulaması yok.
- ~~En yüksek puan ≈ 92,6~~ → düzeltildi (yeniden ölçekleme). Kalan sınırlılık: ölçekleme doğrusal; kategori eşikleri model tercihidir.
- Uzman sistem kural tabanı boş (Merve); yalnızca test kurallarıyla denendi.
- Eşleşme oranı yalnızca kalibrasyon aralığındaki beklenen bantlar üzerinden hesaplanır; aralık dışı parçalar puanı etkilemez (ayrıca listelenir).
- Bant yoğunluğu (ör. birlikte göç eden bandın daha parlak olması) karşılaştırmada kullanılmaz.
- Gerçek jel verisiyle doğrulanmadı; uçtan uca sonuç sentetik veriyle yazılım testidir.

## Aşama 6: Akademik deneyler ve ablasyon (tamamlandı, 2026-12-07)

- `experiments/common.py`: ortak `--seed/--quick/--out`, `params.json` (parametreler + ortam: Python, platform, paket sürümleri, tarih, git commit), veri etiketli CSV, 300 dpi PNG ("veri: <etiket>" damgası), "veri bekleniyor" durumu.
- `experiments/catalogs.py` + `experiments/catalogs/catalog_{10,25,40}.yaml`: Bio.Restriction CommOnly → 6 bazlık ACGT palindromik site → DigestTwin'in desteklediği enzim → site başına alfabetik ilk enzim (56 uygun) → `random.Random(0).sample(40)`; 25 ve 10 iç içe (ilk 25/10). "deney kataloğu, proje kataloğu değil".
- Deney 4 (`exp4_ga_scaling.py`): 10/≤3, 25/≤3, 40/≤5; sentetik DNA 5/10/48 kb × 3 seed (+ kayıtlı referans FASTA, şu an yok); tam arama (optimum) + GA + aynı bütçeli rastgele arama (bütçe = GA'nın benzersiz değerlendirme sayısı), 10 seed; ortalama ± SS, optimuma fark, optimum bulma oranı, benzersiz değerlendirme, süre; Wilcoxon işaretli sıra (eşit çiftler çıkarılır; yön ayrıca yazılır); yakınsama şekli; 40/≤5 duyarlılık: popülasyon 50, 40 nesil.
- Deney 2–3 (`exp23_gel_detection.py`, `gel_common.py`): gürültü (0,01–0,12) × bulanıklık (0,8–2,5) × 5 seed = 125 sentetik jel; P/R/F1/TP/FP/FN, şerit sayısı doğruluğu, R², ortalama/medyan % bp hatası, LOO; ısı haritaları ve gürbüzlük şekli. Gerçek veri yok → `real_DURUM.md` "gerçek veri bekleniyor".
- Ablasyon (`ablation.py`): (A) bulanık mantık – basit eşik; eksik bant 0–4, fazla bant 0–4, kayma %0–20; 20 seed; Spearman ve ayırt edicilik (ardışık düzey ortalamaları ≥ 1 puan farklı olanların oranı). Sabit puanda Spearman "tanımsız" diye not edilir. (B) kalibrasyonlu – kalibrasyonsuz (Aşama 3 göç ölçeği, d = y/H) % bp hatası, koşu uzunluğu çarpanı f = 0,8/0,9/1,0 (dikey sıkıştırma), 10 seed.
- Deney 1 (`exp1_nebcutter.py`): `data/exp1_scenarios.csv` şablonu (yalnız başlık); parça çoklu-küme uyumu, farklar; konumlar ARCHITECTURE tanımına çevrilir. Şu an "veri bekleniyor".
- Deney 5 (`exp5_end_to_end.py`): `data/exp5_cases.csv` şablonu, uzman sütunu elle; gerçek vaka yokken tek sentetik demo ("sentetik — makale bulgusu değil").
- `make_figures.py`: `results/paper/` tablo (MD + CSV) ve şekiller; tek stil, 300 dpi; eksik girdiler `params.json`'da listelenir.
- `data/EXPERIMENT_TEMPLATES.md`: şablon sütunları.
- Testler: 284 geçti, 1 atlandı; `check_env` geçti.
- `tests/test_experiments.py`: her betik hızlı modda dosyalarını üretir; veri yokken "veri bekleniyor" yazar, çökmez; katalog kuralı deterministik ve iç içe; Deney 1 konum dönüşümü elle hesaplanabilir dizi ile.

### Sonuçlar (Aşama 6, seed 0, hepsi sentetik)

- Deney 2–3: gürültü ≤ 0,05'te F1 = 1,0 (tek istisna 0,05/σ 2,5: 0,979); 0,08'de F1 0,85–0,97; 0,12'de F1 0,55–0,84 ve kalibrasyon başarısı 0,2–0,4. Kalibrasyon başarılıysa medyan |% bp hatası| ≤ 0,14.
- Ablasyon A (ayırt edicilik, bulanık / eşik): eksik bant 1,0 / 0,5; fazla bant 0,5 / 0,25; kayma 0,625 / 0,375. Spearman (bulanık / eşik): −1,0 / −0,95; −0,87 / −0,87; −0,96 / −0,94.
- Ablasyon B (medyan |% bp hatası|, kalibrasyonlu / kalibrasyonsuz): f 0,8: 0,022 / 69,6; f 0,9: 0,018 / 27,5; f 1,0: 0,026 / 6,3.
- Deney 5 (sentetik demo): 3/3 eşleşme, puan 100 (ham 92,6), R² ≈ 1.
- Deney 1: veri bekleniyor.
- Deney 4 (9 sentetik DNA × 10 seed; ortalama fark = optimum − en iyi; "optimum oranı" = optimumu bulan koşu oranı):
  - 10/≤3 (175): GA fark 0,000, optimum oranı 1,00, 61 benzersiz değerlendirme (uzayın %34,9'u); rastgele fark 0,086, oran 0,54. Tam arama 0,007 s'de bitiyor → bu ölçekte tam arama yeterli ve en ucuz yol.
  - 25/≤3 (2 625): GA fark 0,028, oran 0,78 (94 değerlendirme, %3,6); rastgele fark 0,164, oran 0,29.
  - 40/≤5 (760 098): GA fark 0,061, oran 0,59 (114 değerlendirme, %0,015); rastgele fark 0,468, oran 0,01; tam arama ortalama 51 s.
  - Duyarlılık 40/≤5, pop 50 / 40 nesil: GA fark 0,030, oran 0,70 (247 değerlendirme); rastgele fark 0,392, oran 0,03.
  - Wilcoxon işaretli sıra (iki yönlü): çift = aynı DNA × aynı seed'deki GA ve aynı bütçeli rastgele arama; senaryo başına 9 DNA × 10 seed = 90 çift; eşit çiftler çıkarılır (n_test). Etki büyüklüğü: eşleştirilmiş sıra-iki serili r_rb = (R⁺ − R⁻)/(R⁺ + R⁻).
    10/≤3: n_test 41 (41 GA iyi / 0 / 49 eşit), W 0, p = 2,4e−8, r_rb 1,00; 25/≤3: n_test 62 (60/2/28), W 3,5, p = 8,8e−12, r_rb 0,996; 40/≤5: n_test 89 (89/0/1), W 0, p = 2,6e−16, r_rb 1,00; duyarlılık: n_test 87 (87/0/3), p = 5,5e−16, r_rb 1,00. Yön: hepsinde GA > rastgele.
    10/≤3'te çiftlerin 49/90'ı eşit; pratik fark küçük (ortalama 0,086, medyan 0). Aynı DNA'nın seed'leri bağımsız değil; p iyimser okunmalı. r_rb `--stats-only` ile aynı runs.csv'den hesaplandı.
  - GA hiçbir ölçekte optimumu her koşuda garanti etmedi (25/≤3 ve 40/≤5'te).

### Sınırlılıklar (Aşama 6)

- Deney 2–3 ve kalibrasyon ablasyonu **yöntem doğrulamasıdır, makale bulgusu değildir**: sentetik görüntüdeki bant konumları ve kalibrasyon aynı log-doğrusal modelden (d = a − b·log10 bp) gelir, bantlar dedektörün varsaydığı Gauss profilindedir; düşük bp hatası beklenir ve gerçek jel başarısını göstermez.
- Bulanık/eşik ablasyonu: basit eşik puanı basamaklıdır (az sayıda sabit değer); düzeyler arasında bağ oluşur, bu Spearman korelasyonunu ve ayırt edicilik ölçüsünü eşik aleyhine düşürebilir. Karşılaştırma kısmen ölçüt seçimine bağlıdır.
- Ablasyon B'deki "kalibrasyonsuz" model Aşama 3 sanal jel ölçeğidir; gerçek jelde koşu uzunluğu bilinmediği için hata çok daha büyük olabilir. f = 1,0'daki %6 hata da modelin kendi görüntü geometrisiyle uyuşmazlığından gelir.
- Kayma bozulmasında tolerans dışına çıkan bant eksik + fazla sayıldığı için puan büyük kaymalarda tam monoton değildir (0,0 → 0,9).
- Deney 4 sentetik rastgele DNA ve deney kataloglarıyla yapıldı; fitness ağırlıkları model tercihidir. 10/≤3 ölçeğinde tam arama ucuzdur; GA'nın üstünlüğü iddia edilmez.
- Deney 1 ve 5 gerçek veri bekliyor.

## Aşama 7: Arayüz cilası — kısaltılmış (tamamlandı, 2026-12-07)

Kapsam Melek'in kararıyla daraltıldı: Genel Bakış, Bilimsel Yöntemler ve Deneyler ekranları, halkasal plazmid haritası ve özel CSS **yapılmadı**.

- Kenar çubuğu yalnızca 01–05 modüllerini gösterir; "yakında" yedeği ve `implemented` bayrağı kaldırıldı (`ui/sidebar.py`, `app.py`). 01'deki "Halkasal plazmid haritası: yakında" notu kaldırıldı (harita ekseni zaten "halkasal DNA doğrusal gösterildi" diyor).
- Her modülün başında 1–2 cümlelik "Bu modül ne yapar" açıklaması (`ui/tab1.py`–`tab5.py`).
- Demo verisi: `scripts/make_demo.py` (seed 0) → `data/demo/ornek_dna_2000bp.fasta` + `demo.yaml` (etiket "sentetik"). Rastgele ACGT; kazara XbaI/SmaI siteleri giderilir; XbaI (TCTAGA) 250 ve 1400'de, SmaI (CCCGGG) 700'de başlar. Elle hesaplanan parçalar (doğrusal): XbaI 250/1150/600, SmaI 702/1298, XbaI+SmaI 250/452/698/600.
- `digesttwin/demo.py` (Streamlit'siz yükleyici); Modül 01 "Demo verisini yükle" düğmesi: girdi yöntemini "Demo verisi (sentetik)" yapar, XbaI + SmaI ve doğrusal topolojiyi seçer.
- Testler (`tests/test_demo.py`): dosya = seed'li üretici, siteler bilinen konumlarda, parçalar elle hesapla aynı, kenar çubuğunda tam 5 modül, her modülde açıklama, düğme 01'i doldurur ve kesim 250/452/698/600 verir. Toplam: 291 geçti, 1 atlandı.

## Aşama 8: Sergi hazırlığı (tamamlandı, 2026-12-07)

- `calistir.bat` (proje kökü): çift tıklayınca `.venv\Scripts\python.exe -m streamlit run app.py`; PowerShell betik izni gerekmez; `.venv` yoksa README'ye yönlendirir. `.gitattributes`: `*.bat` her zaman CRLF. Deneme: headless, port 8597 → sağlık `ok` (2 sn), ana sayfa 200; sunucu sonra kapatıldı.
- README: başka bilgisayarda 5 adımda kurulum ve çalıştırma (Python 3.12, venv, `requirements.txt`, check_env, `calistir.bat`) ve Windows Akıllı Uygulama Denetimi notu.
- `docs/DEMO.md`: demo verisiyle 01→05 tıklama sırası (beklenen sayılar: parçalar 250/452/698/600; 05'te 4/4 eşleşme, puan 100; GA önerisi XbaI ile karşılaştırınca 2 eşleşen / 1 eksik / 2 fazla, puan 42,9). Akış `tests/test_demo.py::test_full_demo_flow_01_to_05` ile otomatik denenir.
- Testler: 292 geçti, 1 atlandı (referans kesim değerleri TODO). `check_env`: TÜM KONTROLLER GEÇTİ.
- Sergi öncesi Melek/Merve: sergi bilgisayarında README 5 adımını deneyin; gerçek veri (jel, merdiven, kurallar) gelirse demo akışı değişmez, ek seçenekler görünür.

## Dış veri: GelGenie içe aktarma (2026-12-07)

- Veri: GelGenie (Aquilina vd., 2025), Zenodo 10.5281/zenodo.14641949, CC BY 4.0; `quantitation_ladder_gels` (35) ve `nathan_gels` (37) `data/gels/gelgenie/` altında, depoya eklenmez (`.gitignore`).
- `scripts/import_gelgenie.py`: görüntü–maske eşleştirme (aynı ad, uzantı farklı olabilir), maske → etiket YAML (bant = bağlı bileşen, y = ağırlık merkezi; şerit = x aralığı ≥ %50 örtüşen bantlar; bp boş). 72 etiket dosyası. `--evaluate N`: Modül 04 tespiti (merdivensiz) → `results/tmp/gelgenie/` (commit'lenmez).
- Gerçek veri, merdivensiz tespit (test bölümü, 5 görüntü; sentetikten AYRI, tolerans 4 px):

  | görüntü | şerit etiket/bulunan/eşlenen | TP | FP | FN | P | R | F1 |
  |---|---|---|---|---|---|---|---|
  | UVP01944May172019.jpg | 4 / 2 / 0 | 0 | 5 | 9 | 0,00 | 0,00 | 0,00 |
  | 1_Thermo.tif | 12 / 5 / 5 | 90 | 0 | 126 | 1,00 | 0,42 | 0,59 |
  | UVP01947May172019.jpg | 4 / 4 / 0 | 0 | 1 | 10 | 0,00 | 0,00 | 0,00 |
  | 25_NEB.tif | 12 / 2 / 2 | 12 | 2 | 108 | 0,86 | 0,10 | 0,18 |
  | UVP01949May172019.jpg | 3 / 2 / 1 | 5 | 4 | 5 | 0,56 | 0,50 | 0,53 |

  Toplam: TP 107, FP 12, FN 258 → P 0,90, R 0,29, F1 0,44. Ana hata şerit tespitinde (bkz. öneriler, kod henüz değiştirilmedi).
- Test: `tests/test_import_gelgenie.py` (elle yapılmış küçük maske; GelGenie dosyası gerekmez). Toplam 295 geçti, 1 atlandı.

## Modül 04 iyileştirmesi — GelGenie geliştirme/test protokolü (2026-12-07)

- Ayrıntı ve önce/sonra tablosu: `docs/RUN_REPORT_2026-12-07c.md`, `results/exp2_gelgenie/once_sonra.md`.
- Etiket notu: Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir.
- a) jel bölgesi, b) 97. yüzdelik şerit profili + vadi derinliğiyle bölme, c) bölge içinden zemin çıkarılmış ters çevirme kararı, d) doygun bant işareti/uyarısı. Ayar yalnız `nathan_gels`'te; `quantitation_ladder_gels` bir kez çalıştırıldı.
- Şerit tabanlı ölçüt aynen kaldı; ek olarak şeritten bağımsız bant ölçütü (`evaluate.match_bands_free`), Modül 04 ekranında da.
- F1 (şerit / bant): geliştirme 0,326 / 0,496 → 0,559 / 0,603; test 0,370 / 0,418 → 0,757 / 0,765. Sentetik Deney 2–3 ortalama F1 0,921 → 0,951 (deney ve ablasyon çıktıları yeniden üretildi).
- Not: test kümesinden 2 görüntü protokolden önceki tanı adımında görüldü (raporda yazılı).
- Testler: 303 geçti, 1 atlandı.

## Referans dizi: λ (NC_001416.1) ve Deney 1 ilk senaryosu (2026-12-07)

- `data/sequences/lambda_NC_001416.1.fasta` (NCBI, indirme 2026-12-07), `sequences.yaml`'a kayıtlı; doğrusal kabul edildi.
- Deney 1 S1 (λ + HindIII, doğrusal): NEBcutter V3 v3.0.23 (erişim 2026-12-07, giren: Melek) ile parça ve kesim
  konumları birebir uyuştu (7/7 parça, 6/6 konum). `results/exp1/comparison.csv`.
- Referans testi `lambda_HindIII` artık çalışıyor (beklenen değer kaynağı: NEBcutter V3 — bağımsız yazılım, ıslak
  laboratuvar değeri değil). pUC19 kaydı TODO; test atlanıyor.
- exp1: veri gelince eski "veri bekleniyor" DURUM.md silinir; veri yoksa eski comparison.csv silinir.
- **Not:** NC_001416.1'de HindIII 6 kesim/7 parça verir; ticari λ/HindIII belgelerinde 8 bant listelenir
  (6682 bp ≈ 6557 + 125). ~~Fark açıklaması ve kaynağı Merve'den bekleniyor.~~ Çözüldü (2026-12-08, aşağıda).

## Enzim kataloğu 10 enzime tamamlandı (2026-12-08)

- `config/enzymes.yaml`: XbaI, SmaI + EcoRI, BamHI, HindIII, PstI, SalI, XhoI, NotI, KpnI (kaynak: ekip kararı, Merve,
  2026-12-08; prototip kataloğu, ileride değişebilir). 10'u da Bio.Restriction'da var; tanıma dizileri oradan okunur.
- Uzay 175 kombinasyon (k ≤ 3). Demo dizisinde 7 enzim kesmez (uyarı gösterilir).
- Demo sayıları yeniden hesaplandı (seed 0): GA önerisi XbaI + EcoRI, fitness 0,95 (tam arama ile aynı); 05'te GA
  önerisi + Şerit 2 → 2/2/2, uyum puanı 17,8 (basit eşik 0). Eski değerler (XbaI, 0,90; 42,9) 2 enzimlik katalogdandı.
  Yeni test: `test_demo.py::test_demo_ga_steps_with_ten_enzyme_catalog`.
- DEMO.md 4. adım düzeltildi: GA şeridi 03'e yalnız kenar çubuğundan açılınca varsayılan seçili gelir.

## Gerçek merdivenler ve Deney 3 (gerçek) kalibrasyon ölçümü (2026-12-08)

- `config/ladders.yaml`: NEB Quick-Load Purple 1 kb Plus (N0550, 19 bant) ve Invitrogen 1 Kb Plus (10787018,
  18 bant, 2017 sonrası); bp değerleri üretici belgelerinden, Merve 2026-12-08 kontrol etti. 03 ve 04'te seçilebilir.
- `experiments/exp3_real_calibration.py` → `results/exp3_real/` (etiket: gerçek veri (GelGenie, CC BY 4.0)).
  Test kümesi (`quantitation_ladder_gels`): yalnız ölçüm, ayar yok; koşular `test_kumesi_kosulari.log`'da.
  Seçim kuralı (önceden): her üreticinin en küçük numaralı görüntüsü (0_Thermo, 13_NEB).
- 0_Thermo (doğrusal, birincil): 11 şeridin 9'unda 18 bant; kalibrasyon R² 0,983, LOO ort. %18,0; başka merdiven
  şeridi "bilinmeyen" ölçülünce 17 bant: ort. |hata| %13,1, medyan %12,7, maks. %31,8 (15 000 bp); 100 bp
  kalibrasyon dışı. Hata sistematik (S biçimi): tek doğrusal log–y modeli 100–15 000 bp'yi kapsamıyor.
  2. derece (ikincil, sonradan eklendi): ort. %13,3, medyan %14,3 — iyileşme yok.
- 13_NEB: 4 şeridin hepsinde 14 bant (merdivende 19) → eşleme yapılmadı, sayı raporlanmadı. GelGenie maskesinde
  de şerit başına 18–19 bant var; yani kayıp bizim bant tespitimizde (birleşen/kaçan bantlar).
- Sınırlılık: merdivene karşı merdiven en iyi durumdur; sindirim örneği başarısını göstermez. İki görüntü, genelleme
  için yetersiz. Merdiven ürünü makale + dosya adından çıkarıldı.

## Kalibrasyon: yerel interpolasyon ve Deney 3 (gerçek) değerlendirmesi (2026-12-08)

- Yeni yöntem `local` (yerel interpolasyon, noktadan noktaya): bandın bp'si, onu çevreleyen iki komşu merdiven bandı
  arasında log10(bp)–konum doğrusal interpolasyonuyla bulunur; merdiven aralığı dışında tahmin yok; R² tanımsız
  (noktalardan geçer), LOO yalnız iç bantlarda. Doğrusal ve 2. derece kaldı. Modül 04'te seçilebilir; varsayılan
  `local` (`config/image.yaml` → `calibration.default_method`). Deney 2–3, ablasyon ve Deney 5 betikleri
  karşılaştırılabilirlik için doğrusal yöntemde kaldı (kayıtlı sonuçlar değişmedi).
- Deney 3 (gerçek), `results/exp3_real/` (summary/per_image/bands.csv, fig_eval_errors.png, fig_pred_vs_true.png).
  Kurallar koşudan önce sabitlendi; test kümesi, ayar yok; koşu `test_kumesi_kosulari.log`'da.
  "Ön deneme" satırları (0_Thermo, 13_NEB) önceki koşuyla aynı değerlerle ayrı duruyor.
- Değerlendirme: kalan 33 görüntü, 3 yöntem, 2 seviye. Bant başına |% bp hatası| (ort. / medyan / maks.):

  | seviye | ölçülen görüntü | yerel interpolasyon | doğrusal | 2. derece |
  |---|---|---|---|---|
  | a) maske konumları | 13/33 (231 bant) | 2,40 / 1,58 / 23,3 | 12,75 / 12,21 / 68,6 | 12,43 / 11,26 / 56,8 |
  | b) uçtan uca | 6/33 (107 bant) | 6,22 / 1,41 / 97,1 | 21,23 / 15,92 / 140,4 | 20,43 / 14,69 / 129,1 |

  Eşlenemeyen: a) 20, b) 27 görüntü; tek neden "bant sayısı merdivenle eşleşen şerit 2'den az". Maskede de 20
  görüntü uyuşmuyor (ör. 25–28_NEB'de şerit başına 4–10 bant: tam merdiven görünmüyor veya bantlar birleşik).
- Dikkat: b) seviyesindeki büyük hatalar 10_Thermo'dan (görüntü medyanı %24,8): bant sayısı tesadüfen 18 tuttu
  (birleşme + fazladan bant), üstten alta eşleme kaydı. Sayı eşitliği doğru eşlemeyi garanti etmez.
- Sınırlılık: merdivene karşı merdiven en iyi durumdur (aynı jel, komşu şerit); sindirim örneği başarısını
  göstermez. Ölçülen görüntü sayısı küçük (b: 6).
- ~~**Merve için:** Yerel interpolasyon yöntemi için literatür kaynağı bulunmalı.~~ Kapandı (2026-12-08): yöntem
  kaynakları aşağıdaki "yerel ters ilişki (Southern)" bölümünde.

## Uzman sistem kural tabanı (2026-12-08)

- `config/expert_rules.yaml` (Merve, 2026-12-08; her kaynak Merve tarafından açılıp kontrol edildi): etkin K1 kısmi
  kesim, K2 yıldız aktivitesi, K3 enzimin DNA'ya bağlı kalması, K4 Dam/Dcm metilasyon engeli, K4b CpG notu, K5 kesim
  gerçekleşmemiş, K6 plazmit formları, K9 kalibrasyon hatası (model kuralı, DigestTwin yöntemi). (K7/K8: aşağıdaki
  bölümde etkinleştirildi.)
- Yeni sabit koşul fonksiyonları (`digesttwin/compare/expert.py`, eval yok): fazla bandın konumu (arada / altta /
  üstte), metilasyon örtüşmesi (diziden: `digesttwin/methylation.py`, GATC / CC(A/T)GG tanıma bölgesiyle en az bir
  baz paylaşıyor mu), CpG duyarlı kesici, kesilmemiş tek bant, halkasal + fazla bant.
- `config/enzymes.yaml`: her enzime `metilasyon: {dam, dcm, cpg}` (NEB tablosu, erişim 2026-12-08). XhoI ve EcoRI'nin
  dam/dcm değerleri sonradan girildi (aşağıya bakın).
- 05 ekranında açıklamalar kaynak bağlantısıyla; HTML raporda bağlantılı; JSON özette sınırlılık ve pasif kurallar.
  "Kural tabanı bekleniyor" mesajı artık çıkmıyor (yalnız kural dosyası boşsa).
- K1, K2, K3, K4b, K5 için sınırlılık verilmedi; yazılımın koşul tanımıyla ilgili "Yöntem sınırlılığı (DigestTwin)"
  metinleri eklendi (biyolojik iddia değil) — **Merve kontrol etmeli.**
- K2 eşleşme oranı eşiği 0,8 (model tercihi, config'te).
- Deney 5 sentetik örneği yeniden üretildi (rapor: "Hiçbir kural tetiklenmedi").
- **Merve için:** K1–K5 sınırlılık metinlerinin kontrolü.

## Uzman sistem: DNA kaynağı, K7/K8 ve öncelik (2026-12-08)

- Düzeltmeler (Merve): XhoI ve EcoRI dam = dcm = "duyarlı değil". EcoRI CpG "bazı çakışan kombinasyonlarda
  engellenir (scol)" → **kısmi/belirsiz** sınıfı ("engellenir" ile aynı sayılmaz; açıklamada sınıf yazılır).
- 01'e **DNA kaynağı**: bilinmiyor (varsayılan) / bakteri / plazmit / faj / ökaryotik; demo verisinde
  "bilinmiyor (sentetik)". Oturumda tutulur, 05'in parmak izine girer (değişince uzman sistem sonucu yeniden
  hesaplanır, eskisi kullanılmaz), 05 başlığında, HTML/Markdown raporda ve JSON özette görünür. Kesim hesabını değiştirmez.
- Gösterim kural dosyasından (`dna_kaynagi`): K4 (Dam/Dcm) ökaryotik iken gizli, diğerlerinde tam; K4b ökaryotik
  iken tam, bilinmiyor iken tek satır düşük öncelikli not, bakteri iken gizli.
- K7 sistematik bp sapması (Thermo MAN0000898 kaynağı): eşleşmelerin ≥ %80'i aynı yönde VE medyan |% hata| > %5
  (eşikler model tercihi, config'te). K8 birlikte göç (model kuralı): eksik bant başka bir beklenen parçayla
  |Δlog10 bp| < gel.yaml eşiği (0,02). K8 bir eksik bant için tetiklenirse aynı bant için K4/K4b "daha düşük olasılık"
  olarak sonra gösterilir (`oncelikli_oldugu`).
- **Önemli (K8):** Modül 05, eşleştirmeden önce 0,02'den yakın parçaları zaten tek beklenen bant olarak birleştiriyor
  (aynı gel.yaml eşiği). Bu yüzden ilk K8 varsayılan akışta tetiklenemiyordu → aşağıda K8a/K8b olarak ayrıldı.
- Demo (GA önerisi + Şerit 2): K1 tam açıklama + "Not (K4b, düşük öncelik)". 01 + Şerit 2: hiçbir kural.
- Testler: DNA kaynağının K4/K4b'yi açıp kapatması (4 durum), K7/K8 tetiklenme/tetiklenmeme, K8 → K4 önceliği,
  01'de kaynak değişince 05 sonucunun yeniden hesaplanması.

## Uzman sistem: K8 ikiye ayrıldı, K3/K5 metinleri (Merve kontrolü, 2026-12-08)

- **K8a "Birleşmiş beklenen bant"** (model kuralı, `gosterim: bilgi`): bir beklenen bant birlikte göç eşiği
  (gel.yaml, 0,02) nedeniyle birden çok parçanın birleşmesiyse "Bu beklenen bant X ve Y bp'lik parçaların
  birleşmesidir; jelde tek bant görünebilir (model varsayımı)." (metin Merve onayıyla düzeltildi) Uyumsuzluk açıklaması değil **bilgi notu**: 05'te ve raporda
  "Bilgi notu (K8a, …)" satırı; "Hiçbir kural tetiklenmedi" mesajını değiştirmez. JSON özette `duzey: bilgi notu`.
- **K8b "Eksik bant – yakın parça"** (model kuralı): eksik beklenen bant başka bir beklenen parçayla
  0,02 ≤ |Δlog10 bp| < log10(1 + % tolerans) (varsayılan %10 → 0,0414). Öncelik K4/K4b üzerinde. Eşikler
  YAML'da parametre (`alt_esik: "gel.yaml"`, `ust_esik: "tolerans"`); model tercihi, doğrulanmış jel çözünürlüğü değil.
- **K8b uygulamada tetikleniyor** (birleştirme açık, varsayılan ayarlar). Sentetik örnek (demo dışı, testte):
  beklenen 3000 / 1060 / 1000 bp, sentetik jel 3000 ve ~1030 bp gösteriyor → 1000 ile 1060 arası |Δlog10| = 0,0253;
  biri eşleşir, diğeri eksik → K8b ilk açıklama (`test_k8b_fires_in_the_real_pipeline_synthetic_example`).
  Aynı akışta 1000 / 1020 bp (0,0086 < 0,02) tek beklenen banttır → yalnız K8a bilgi notu.
- K3 ve K5 sınırlılık metinleri Merve'nin verdiği hâliyle güncellendi (K5: NEB kaynak bağlantısı).
- Kural dosyası başlığı: `kalibrasyon_hatasi_yuksek` koşul listesine taşındı; yeni fonksiyonlar ve `gosterim: bilgi`
  belgelendi. Demo çıktısı değişmedi (demo parçalarında birleşen/yakın parça yok).

## Kalibrasyon: yerel ters ilişki (Southern) ve Deney 3 (gerçek) dört yöntem (2026-12-08)

- Yeni seçilebilir yöntem `southern` ("yerel ters ilişki (Southern)"), Modül 04'te dördüncü seçenek.
  **Varsayılan değişmedi** (`local`, yerel interpolasyon).
- Formülasyon (docstring, 04 açıklaması ve rapor notunda aynı): Southern ilişkisi (L − L0)(m − m0) = c; m yerine
  bant konumu y (px) kullanılır (kuyu kayması m0'a katılır). Her bant için çevreleyen iki merdiven bandı + her iki
  yanda birer komşu (4 nokta), doğrusallaştırılmış biçim L·m = m0·L + L0·m + k (k = c − L0·m0) ile normalize
  değerlerde en küçük kareler (cebirsel; Schaffer ve Sederoff'un ağırlıklandırmasıyla aynı olduğu iddia edilmez).
  Kenarda: çevreleyen iki bant + iç taraftaki komşu (3 nokta, tam çözüm).
- Merdiven aralığı dışında tahmin yok. Uyum reddedilirse bant "tahmin yok (Southern uyumu başarısız): neden":
  tekil / kötü koşullu sistem, c ≤ 0, m0 pencerenin üstünde değil, tahmin çevreleyen merdiven bantları arasında
  değil. Bu ret ölçütleri koşudan önce sabitlendi (model tercihi). En az 4 merdiven bandı gerekir (LOO için);
  LOO'da reddedilen bantlar sayılır (`loo_failed`), ortalamaya katılmaz.
- Testler (`tests/test_calibration.py`): Southern ilişkisinden üretilmiş sentetik veride hata ≈ 0 (1e-9 göreli);
  pencere seçimi (4 / kenarda 3 nokta); uzak bant değişince tahmin değişmiyor, pencere bandı değişince değişiyor;
  aralık dışı; tekil (doğrusal) ve içbükey pencerede "tahmin yok" + neden; < 4 bant ve tamamen kararsız LOO hatası.
- **Deney 3 (gerçek), dört yöntem** — önceden belirlenmiş, ayar yok; aynı 33 görüntü, aynı iki seviye; koşu
  `test_kumesi_kosulari.log`'da. Not (params.json'da da): "Yöntem literatüre (Elder ve Southern 1983) dayanarak
  seçildi; görüntüler daha önce diğer yöntemlerin değerlendirmesinde kullanıldı; varsayılan yöntem değiştirilmedi."
  Önceki üç yöntemin sayıları değişmedi. Bant başına |% bp hatası| (ort. / medyan / maks.):

  | seviye | yerel interpolasyon | doğrusal | 2. derece | yerel ters ilişki (Southern) |
  |---|---|---|---|---|
  | a) maske (13 görüntü) | 2,40 / 1,58 / 23,3 (231 bant) | 12,75 / 12,21 / 68,6 | 12,43 / 11,26 / 56,8 | 2,40 / 1,62 / 23,1 (215 bant, **16 tahmin yok**) |
  | b) uçtan uca (6 görüntü) | 6,22 / 1,41 / 97,1 (107 bant) | 21,23 / 15,92 / 140,4 | 20,43 / 14,69 / 129,1 | 5,46 / 1,71 / 94,2 (78 bant, **29 tahmin yok**) |

- Dikkat: Southern satırı daha az bantla hesaplandı (reddedilen uyumlar puanlanmadı), bu yüzden satırlar doğrudan
  kıyaslanamaz. Ek betimsel bakış (önceden belirlenmemiş, sonradan eklendi; ayar değil): dört yöntemin de tahmin
  verdiği aynı bantlarda medyan |% hata| a) 215 bant: yerel interp. 1,62, Southern 1,62, doğrusal 12,12, 2. derece
  11,27; b) 78 bant: yerel interp. 1,42, Southern 1,72, doğrusal 13,53, 2. derece 14,27.
- Ret nedenleri: a) 9 "tahmin çevreleyen bantlar arasında değil", 7 "m0 pencerenin üstünde değil"; b) 19 m0, 10
  arada değil. b)'deki retlerin 21'i 10_Thermo (12) ve 4_Thermo (9) görüntülerinden. Bu veride Southern, yerel
  interpolasyondan daha doğru değil.
- **Rapor notu:** "Elder ve Southern (1983) bulgusu bu küçük, yalnız merdivenden oluşan veri kümesinde tekrarlanmadı. Olası nedenler (hipotez, test edilmedi): piksel tabanlı konum ölçümünün gürültüsüne 4 noktalı uyumun duyarlılığı; kullanılan merdivenlerin sık bant yapısında yerel yarı logaritmik interpolasyonun yeterli olması."
- **Yöntem kaynakları** (Merve, PubMed'den doğrulandı, 2026-12-08):
  - Southern EM. Measurement of DNA length by gel electrophoresis. Anal Biochem. 1979;100(2):319–323.
    doi:10.1016/0003-2697(79)90235-5. PMID 525781.
  - Schaffer HE, Sederoff RR. Anal Biochem. 1981;115(1):113–122. doi:10.1016/0003-2697(81)90533-9. PMID 6272600
    (Southern ilişkisinin en küçük kareler uygulaması).
  - Elder JK, Southern EM. Measurement of DNA length by gel electrophoresis II. Anal Biochem. 1983;128(1):227–231.
    doi:10.1016/0003-2697(83)90369-X. PMID 6303153 (yerel tahminler küresel tahminlerden daha doğru).
  - Raghava GP. Improved estimation of DNA fragment length from gel electrophoresis data using a graphical method.
    BioTechniques. 1994;17(1):100–104. PMID 7946291.
- K8a metni (Merve onayı): "...jelde tek bant görünebilir (model varsayımı)."

## Deney 3 (literatür jeli) — aşama 1 (2026-12-08)

- Veri: DiBartolomeis 2011, CBE—Life Sci Educ 10(1):95–110, Figure 3 (DOI 10.1187/cbe.10-07-0098, PMC3046893;
  CC BY-NC-SA 3.0). `data/gels/literature/dibartolomeis2011_fig3.jpg` (Merve; orijinal değiştirilmedi). **TEST
  verisi**: hiçbir algoritma parametresi bu görsele göre değiştirilmez; dev set (nathan_gels) ile karıştırılmaz.
- `dibartolomeis2011_fig3.yaml`: kaynak, lisans, figür açıklaması (%1,2 agaroz, 1× TAE, EtBr/UV, Photoshop
  kontrast ayarı), M1 kullanılmaz (boyutları kaynakta yok), `lane_assignment: Merve tarafından onaylanacak`.
- Beklenen bantlar 01 ile (`experiments/exp3_literature.py`, kaynak "digesttwin 01 + NC_001416.1", doğrusal):
  M2 λ/HindIII 7 parça (23130, 9416, 6682, 4361, 2322, 2027, 564); M3 λ/HindIII+EcoRI 12 parça (21226, 5148, 4973,
  4268, 3530, 2027, 1904, 1709, 1375, 947, 831, 564). Ticari belgelerdeki 125 bp ve 6557 / 1584 bp yerine bu dizide
  6682 / 1709 bp çıkıyor (yukarıdaki λ/HindIII notu; çözüldü 2026-12-08, aşağıda).
- 04 kuyu tespiti, mevcut ayarlar: kırpmasız görüntüde **0 şerit** ("Şerit bulunamadı"; cetvel/yazı). İzin verilen
  tek değişiklik olarak jel alanına kırpıldı (x 30–436, y 25–516; satır/sütun ortalama parlaklığından, cetvel ve
  yazı dışarıda): **9 şerit** bulundu, figürde 26 kuyu var (her yarıda 13). Tespit kısmi; parametre değiştirilmedi.
  Bindirme: `results/exp3_literature/lanes_overlay.png`.
- Test: `tests/test_literature_gel.py` (YAML yükleniyor; beklenen bantlar 01 çıktısıyla aynı). Sonuç eşiği testi yok.
- ~~**Bekleyen (Merve):** M2 ve M3 hangi kuyu numaraları?~~ Merve atadı ve onayladı (aşağıda).

## Deney 3 (literatür jeli) — kuyu ataması ve aşama 2 (2026-12-08)

- Kuyu ataması (Merve, bant desenine göre; etiketler kayık): M3 sol = otomatik şerit 5, M3 sağ = şerit 9. M2 sol
  otomatik bulunamadı (**şerit sınırı hatası**: şerit 1 iki kuyuyu kapsıyor, M2 + komşu R); M2 sağ otomatik
  bulunamadı. M2 aralıkları Merve'nin okumasından, yalnız 04 şerit profilinin tepesine hizalandı (sol 57–69 → 56–68,
  sağ 255–268 → 253–266); kontrol görseli `lanes_manual_check.png` Merve onaylı. Aralıklar YAML'da donduruldu.
- **Resmi (otomatik) sonuç:** M2 kuyuları tespit edilemedi (2/2), M3 bulundu (2/2); otomatik uçtan uca
  karşılaştırma yapılamadı.
- **Yarı-manuel** (ayrı etiket), koşudan önce sabitlenen kurallar: merdiven bp = 01 parçaları 05 birlikte göç
  kuralıyla birleştirilmiş (M3: 5148 + 4973 → 5060); bant sayısı eşit değilse eşleme yok (elle eşleme yok); DNA
  kaynağı bakteri / plazmit / faj; 04/05 ayarları değişmedi. Test A (M2 merdiven → M3 örnek) ve Test B (tersi),
  sol/sağ, yerel interpolasyon + doğrusal:
  - Test A sağ (6/7 bant), Test B sol ve sağ (10/11): kalibrasyon kurulamadı → puan yok.
  - Test A sol: kalibrasyon kuruldu (7/7), yerel 73,8 ("iyi uyum", 9 eşleşen / 1 eksik / 1 fazla, kapsama 0,91),
    doğrusal 15,2. **Ancak 7/7 tesadüf:** 7. tespit y = 482,2 px (görüntü alt kenarı, 491 px) ve 564 bp ile
    eşlendi; 564 bp iki yarıda da tespit edilmedi. 2 027 bp altı tahminler bu noktaya dayanır → bu puan güvenilir
    sayılmamalı. Kenar artefaktı olması hipotez. Betimsel (sonradan, resmi değil): ≥ 2 027 bp eşleşmelerde % hata
    +8,9 / +3,4 / +2,8 / +4,5 / −1,0.
  - Uzman sistem (Test A sol): K1 (fazla 2 119 bp), K9 (LOO %8,3 yerel / %38,8 doğrusal), K8a bilgi notu (5 060 bp).
- Bulgu (yazılım): kuyu tespiti bu jelde zayıf (9/26), merdivende küçük/silik bantlar (564 bp) tespit edilmiyor, alt
  kenar tespit olarak sayılabiliyor. TEST verisi olduğu için hiçbir parametre değiştirilmedi.
- Çıktılar `results/exp3_literature/`: ozet.md, karsilastirmalar.csv, test*_bantlar.csv / _ozet.json, test*_overlay.png.

## Merve'nin manuel testlerinden 2 hata (2026-12-08)

Manuel testler 37, 38, 40, 41 geçti (Merve). Çıkan hatalar:

- **HATA 1 — jel kenarı bant sanılıyor.** Kanıt (geliştirme kümesi): nathan_gels/train UVP01941May142019.jpg,
  04'te elle şerit x 820–880 → y = 1018,54'te "bant" (yükseklik 1024; FP 2 → 4). Literatür testinde de y = 482,2.
  - Düzeltme (`digesttwin/image/bands.py`): jel bölgesinin (`Processed.gel_region`; yoksa görüntü) üst/alt
    kenarına `edge_margin_px` (k) pikselden yakın tepe bant sayılmaz. `detect_bands(..., region)`; 04, deney
    betikleri ve test yardımcıları bölgeyi geçiriyor.
  - k seçimi YALNIZ geliştirme kümesinde (`experiments/exp2_edge_margin.py --set dev`), kural koşudan önce:
    ızgara {0, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30}, en yüksek şeritten bağımsız bant F1, eşitlikte en küçük k.
    Seçilen **k = 30** (`config/image.yaml`). Dev bant F1 0,6025 → 0,6043 (FP 361 → 357, TP 426 aynı);
    şerit tabanlı F1 0,5587 → 0,5603. **Dikkat:** 30 ızgaranın üst sınırı ve F1 hâlâ hafif artıyordu; ızgara
    sonuç görüldükten sonra genişletilmedi (sonradan ayar olurdu). Kazanç küçük.
  - Test kümesi (quantitation_ladder_gels) bir kez, önce/sonra aynı koşuda (log'da): bant F1 0,767 → 0,771
    (FP 668 → 606, TP 3788 → 3781: 7 gerçek bant kaybedildi); şerit F1 0,758 → 0,762.
    `results/exp2_gelgenie/kenar_marji/`.
  - Literatür testinin resmi sonucu değişmedi (resmi koşu k = 0; `--asama2` k = 0'ı sabit tutar). Bir kez
    "düzeltme sonrası, post-hoc, resmi değil" koşusu (`results/exp3_literature/posthoc_kenar_marji/`): y = 482,2
    kenar tespiti kalktı → Test A sol 6/7 bant, artık hiçbir karşılaştırmada kalibrasyon kurulamıyor; sağ M3'te alt
    kenara 25,8 px uzaklıktaki y = 465,2 tespiti de düştü (gerçek bant olup olmadığı bilinmiyor; hipotez).
  - Önceden kayıtlı deney sonuçları (Deney 2 önce/sonra, Deney 3 gerçek, Deney 2–3 sentetik) k = 0 ile
    üretildi; yeniden koşulmadı (test kümesini tekrar koşmamak için).
- **HATA 2 — 04 sonuç görselinde şerit numarası tablodaki adla uyuşmuyor** (elle eklenen "Şerit 4" görselde "3").
  Düzeltme: `overlay` şerit tablosundaki adı yazar (`lane_tag`: "Şerit 4" → "4"; diğer adlar ASCII'ye çevrilir,
  OpenCV yazı tipinde Türkçe harf yok; en çok 12 karakter).
- Testler: `tests/test_band_edge_and_overlay.py` (kenar tepesi k = 0'da bant, k > 0'da değil; kenar jel bölgesinden
  ölçülür; dev kanıt görüntüsünde y > 1010 bandı kalkıyor; görselde tablo adları).

## Deneyler nihai ayarla yeniden üretildi: bant kenar kuralı k = 30 (2026-12-08)

Karar (Melek/Merve): Deney 2 ve Deney 3 (gerçek + sentetik) ve results/paper/ nihai ayarla (`edge_margin_px: 30`);
başka parametre değişmedi. k = 0 çıktıları silinmedi: `results/<deney>/k0_kenar_oncesi/` (exp23, exp3_real,
ablation, exp5, paper). Paper tablolarında "kenar kuralı öncesi (k=0)" satırları (`kenar_kurali` sütunu) veya
"(k=0)" sütunları (Deney 2–3); şekil Deney 2–3'te k = 0 kesikli çizgi. Deney 4 ve bulanık ablasyon bant tespitine
bağlı değil, yeniden koşulmadı. Test kümesi koşuları log'da (exp2 test kenar30, exp3_real).

- Deney 2 (gerçek, `once_sonra.md`, paper `tablo_deney2_gelgenie`): dev bant F1 0,603 → 0,604; test 0,765 → 0,771
  (FP 689 → 606, TP 3788 → 3781). Eski koşular kural yokken yapıldı → k = 0 sayıldı.
- Deney 2–3 (sentetik, 125 görüntü): 25 hücreden 8'i değişti (yüksek gürültü); TP 2425 aynı, FP 321 → 283,
  ortalama F1 0,951 → 0,955; bp hatası değişmedi.
- **Deney 3 (gerçek) — kötüleşme:** maske seviyesi (a) aynı. Uçtan uca (b), yerel interpolasyon medyan |% hata|
  1,41 → 1,86, ortalama 6,22 → 11,78 (104 bant). Neden: 4_Thermo'da kenar kuralı 8 şeritten toplam 13 bant
  düşürdü (şerit başına 1–3; düzeltme: önceki raporda "şerit başına bir" yazıyordu; k = 0'da bu görüntünün medyanı %0,17 idi → düşen bantlar büyük olasılıkla gerçek merdiven bantları);
  bant sayısı eşleşen şeritler değişti, üstten alta eşleme kaydı (medyan %21,9). 10_Thermo'da da şerit seçimi
  değişti (%24,8 → %35,1). Parametre değiştirilmedi; sonuç olduğu gibi raporlandı.
- Ablasyon (kalibrasyon) ve Deney 5 (sentetik örnek): sayılar k = 0 ile aynı.
- Paper'a yeni tablolar: `tablo_deney2_gelgenie`, `tablo_deney3_gercek` (ve önceden eksik olan `tablo_deney1`
  artık üretiliyor; Deney 1 verisi daha önce girilmişti).
- İstisna: literatür jeli testi resmi sonucu k = 0 (kör, tek seferlik); k = 30 koşusu `posthoc_kenar_marji/`
  ("düzeltme sonrası, post-hoc, resmi değil").

### Gelecek çalışma (kenar kuralı)

1. k piksel yerine görüntü (veya jel bölgesi) yüksekliğinin yüzdesi olarak tanımlanabilir (30 px: 491 px'lik
   literatür görüntüsünde %6, 1024 px'te %3).
2. k ızgarası üst sınırda (30) bitti; daha geniş ızgara YENİ bir geliştirme kümesiyle denenmeli (mevcut kümede
   genişletmek sonradan ayar olur). Deney 3'teki 4_Thermo durumu (kenara yakın gerçek bantların düşmesi) bu
   denemede ölçüt olarak izlenmeli.

## Deney 3 (gerçek) görüntü başına döküm (2026-12-08; yeni koşu yok)

- Karar: kenar kuralı (k = 30) korunuyor. `results/paper/tablo_deney3_gercek_goruntu` (uçtan uca, yerel
  interpolasyon; k = 0 / k = 30 medyan ve ortalama |% hata|, kaybolan bant, seçilen şerit çifti). Ölçülen 6
  görüntünün 4'ü değişmedi; kötüleşme 4_Thermo (%0,17 → %21,92; 13 bant kayboldu; şerit çifti 2/3 → 4/6) ve
  10_Thermo'dan (zaten hatalı: %24,81 → %35,12; şerit çifti 7/8 → 8/11).
- Makale notu `tablo_deney3_gercek.md` ve görüntü tablosunun altında (ödünleşim; etkinin bant sayısına dayanan
  otomatik şerit seçimiyle büyüdüğü; maske seviyesinin etkilenmediği).

## λ/HindIII 7 / 8 parça farkı çözüldü (Merve, kaynaklı, 2026-12-08)

- Kaynak: NEB, Lambda haritası (Technical Reference Appendix),
  https://www.neb.com/-/media/nebus/page-images/tools-and-resources/interactive-tools/dna-sequences-and-maps/lambda_map.pdf
  ("…The ind1 mutation in the cI gene creates a new HindIII site at 37584 not present in the wild type. All lambda
  products sold by NEB are λ cI857ind1 Sam7."). Harita GenBank NC_001416 numaralamasını kullanır; koordinatlar üst
  iplikteki kesim yeri (bizim "kesimden önceki son baz" kuralımızla aynı).
- Açıklama: NC_001416.1 yabani tip → 6 HindIII kesimi, 7 parça. Ticari λ/HindIII (cI857ind1 Sam7) → 37584'te ek
  kesim → 6682 = 125 + 6557, 8 parça.
- Kodla doğrulandı (01, dizi değiştirilmedi, mutant dizi üretilmedi; `tests/test_lambda_strain_note.py`): kesimler
  23130, 25157, 27479, 36895, 37459, 44141; 6682 bp parça 37460–44141; 37584 içinde; 37460–37584 = 125 bp,
  37585–44141 = 6557 bp. Ek gözlem: dizide 37584–37589 = AAGCTC (HindIII AAGCTT'den tek baz farklı) — kaynakla
  tutarlı görünüyor, ancak hangi bazın değiştiği kaynakta yazmıyor (çıkarım).
- Yazıldığı yerler: `tests/fixtures/expected_digests.yaml` (not + kaynak; beklenen değerler yabani tip için,
  değişmedi), `data/gels/literature/dibartolomeis2011_fig3.yaml` (`lambda_suj_notu`: jeldeki M2/M3 büyük olasılıkla
  ticari marker; fark 6682 ↔ 6557 + 125, M3'te 1709 ↔ 1584 + 125; Δlog10 ≈ 0,008 < 0,02; 125 bp bu jelde görünmüyor;
  resmi sonuç değişmedi), `data/sequences/sequences.yaml` (`bilgi_notu`).
- 01: kayıtlı referans dizi olarak λ seçilince bilgi notu gösterilir (kaynak bağlantısıyla).
- Not: `results/exp3_literature/ozet.md` (resmi çıktı) içindeki "açıklama ve kaynak Merve'den bekleniyor" satırı
  resmi koşunun metnidir; resmi sonuca dokunulmadığı için değiştirilmedi.

## Deney 1 genişletme: NEB referanslarıyla 01 doğrulaması (2026-12-08)

- Dosyalar (Merve, NEB "DNA Sequences and Maps Tool"): `data/references/neb/` — `puc19fsa.txt`, `pBR322fsa.txt`,
  `Lambda_map.pdf`, `N3041-pUC19_Map.webp`, `pBR322_Map.webp` (orijinaller değiştirilmedi). **Not:** pUC19 ve pBR322
  haritaları PDF değil WEBP görsel olarak geldi; metin katmanı yok, koordinatlar görselden elle okundu (Merve
  görselle karşılaştırıp onaylamalı). Bu görsellerde "no sites" listesi yok.
- Diziler: `data/sequences/pUC19_NEB.fasta` (2686 bp) ve `pBR322_NEB.fasta` (4361 bp), orijinallerin bayt bayt
  aynı kopyaları; uzunluk ve halkasal topoloji FASTA başlığından (`[length=…] [topology=circular]`) ve haritadan.
  `sequences.yaml`'a NEB kaynağıyla eklendi. pUC19 için L09137 atfı: indirilen FASTA başlığında bulunamadı →
  `genbank_notu` + TODO (Merve atfın yerini doğrulayacak).
- Harita çıkarımı: `data/references/neb_harita_kesimleri.yaml` (10 enzim × 3 dizi; `koordinat` / `kesim_yok` /
  `harita_listelemiyor`; dosya sha256'ları). Koordinat tanımı elle kontrol edildi (λ XbaI 24508, λ SalI 32745,
  pUC19 HindIII 447, pUC19 SmaI 414, pBR322 EcoRI 4359 halka eklemi): NEB "üst iplikte kesim konumu" = bizim
  "kesimden önceki son baz"; **fark yok**, dönüşüm gerekmedi.
- Senaryolar: 43 harita senaryosu (3 dizi × 10 tekli + 13 ikili) + mevcut S1 (NEBcutter) = 44. Sonuç: 29 uyuşuyor
  (S1 + 28 harita senaryosu: 27 koordinat, 1 kesim yok), 0 uyuşmuyor, 13 referans yok (haritada listelenmeyen
  enzim), 2 "referans yok; bilinen tür farkı" (λ HindIII ve λ EcoRI+HindIII: NEB λ haritası cI857ind1 Sam7 için).
  `results/exp1/comparison.csv`, `results/paper/tablo_deney1.md/.csv` (kaynak sütunu: "NEBcutter V3" / "NEB harita …").
- `experiments/exp1_nebcutter.py`: NEB harita satırları (`kaynak`, `harita_*`, `bilinen_fark`); her satıra
  `referans_durumu` ve `sonuc`. NEBcutter satırlarının davranışı değişmedi.
- `tests/fixtures/expected_digests.yaml`: pUC19 TODO'su NEB haritasından dolduruldu (EcoRI 396 + HindIII 447,
  halkasal → 2635 + 51); daha önce atlanan referans testi artık çalışıyor.
- Test: `tests/test_neb_maps.py` (pUC19 ve pBR322 tekil kesimleri = 01; λ tekil/ikili kesimleri; harita kesim_yok;
  her haritada 10 enzimin durumu; FASTA kopyası/uzunluk/topoloji; CSV ↔ yaml tutarlılığı; harita satırı mantığı).
- Sınırlılık: NEB haritaları 3+ kesimli enzimleri vermediği için λ'da SmaI, EcoRI, BamHI, HindIII, PstI harita ile
  doğrulanamadı (λ HindIII yalnız NEBcutter S1 ile doğrulandı). Kayıt sayısı arttığı için Deney 4'ün referans
  dizileri de artar (koşulmadı; mevcut `results/exp4` önceki kayıtlarla üretildi).
- Telif notu: NEB harita PDF/görselleri NEB'e aittir; `data/references/neb/` commit'e eklenmedi (çıkarım yaml'ında
  sha256 var). Depoya eklenip eklenmeyeceğine Melek karar verecek.

## Deney 1: NEB harita PDF'leri ve "Location of Sites" belgeleri (2026-12-08)

- Yeni NEB dosyaları (Merve; `data/references/neb/`, commit'e EKLENMEDİ — telif; URL + sha256
  `data/references/neb_harita_kesimleri.yaml`'da): `pUC19_map.pdf`, `pBR322_map.pdf`, `pUC19_sites.pdf`,
  `pBR322_sites.pdf`, `puc19gbk.txt.txt` (indirilen dosyanın adı çift uzantılı).
- Harita PDF'leri pdftotext ile okundu: görselden elle okunan 13 pUC19/pBR322 koordinatının hepsi PDF metniyle
  aynı (**fark yok**). PDF'lerde "no restriction sites" listesi var: pUC19'da XhoI, NotI; pBR322'de XbaI, SmaI,
  XhoI, NotI, KpnI → "kesim_yok" (önceden "harita_listelemiyor"). Kaynak sütunu: "NEB harita PDF".
- "Location of Sites" (pdftotext -raw): 10 enzimimizin tüm kesim yerleri. Belgede konvansiyon açıklaması yok; elle
  kontrol (pUC19 KpnI 408 = "GGTACC" başı, SmaI 412 = "CCCGGG" başı, PstI 435 = "CTGCAG" başı; pBR322 PstI 3607):
  koordinat = **tanıma dizisinin 5' ilk bazı** (eski konvansiyon). Dönüşüm: kesimden önceki son baz = ilk baz +
  fst5 − 1 (Bio.Restriction). Dönüşümden sonra 20 enzim–plazmid çiftinin hepsi 01 ve harita PDF'iyle aynı. EcoRI,
  BamHI, XbaI, SalI, HindIII'te ilk baz zaten kesimden önceki baz (fst5 = 1).
- pUC19 L09137: `puc19gbk.txt` COMMENT satırı "See also GenBank accession L09137." (harita başlığında da
  "GenBank Accession #: L09137"); GenBank ORIGIN dizisi `pUC19_NEB.fasta` ile birebir aynı. TODO kapatıldı.
  pBR322 haritası başlığı: "GenBank Accession #: J01749" (not olarak eklendi).
- Deney 1: 73 senaryo (S1 NEBcutter + 43 harita PDF + 29 Location of Sites). Sonuç: 67 uyuşuyor, 0 uyuşmuyor,
  4 referans yok (λ SmaI, EcoRI, BamHI, PstI: λ için sites belgesi yok, harita 3+ kesimlileri listelemiyor),
  2 "referans yok; bilinen tür farkı" (λ HindIII, λ EcoRI+HindIII). λ'nın durumu değişmedi.
- Testler: `tests/test_neb_maps.py` genişletildi (sites dönüşümü ve 01 ile eşleşme, iki NEB belgesinin uyumu,
  konvansiyon örnekleri, L09137 notu; GenBank dosyası yoksa ilgili kısım gerekçesiyle atlanır).

## Deney 2 tekrarlanabilirlik kontrolü ve test k = 0 kararı (2026-12-08)

- Nihai (k = 30) satırları "dc5bf33 + kaydedilmemiş değişiklik" ile üretilmişti. Commit'lenmiş kodla (8cd9b90, temiz
  çalışma ağacı, parametre değişmedi) geliştirme ve test kümesinde yeniden koşuldu; çıktılar geçici klasöre yazıldı.
  `summary.csv` ve `per_image.csv` birebir aynı (dev bant F1 0,6043 / FP 357; test 0,7710 / FP 606).
- Test koşusu `test_kumesi_kosulari.log`'a "tekrarlanabilirlik kontrolü" notuyla eklendi.
- `dev_kenar30` / `test_kenar30` `summary.csv` dosyalarında `kod` alanı "8cd9b90 (tekrarlanabilirlik kontrolü;
  ilk koşu: dc5bf33 + kaydedilmemiş değişiklik)" olarak güncellendi. Sayılar değişmedi; `params.json`'a not eklendi.
- Karar: test k = 0 için Deney 2 tablosunda 689 (ec592f6, iyileştirme sonrası). Kenar kuralı karşılaştırmasında
  668 → 606 (ebc2779, aynı kod sürümüyle tek seferlik). Not `once_sonra.md` ve `tablo_deney2_gelgenie.md` altında
  (`experiments/exp2_gelgenie.py` `TEST_K0_NOTE`). Deney 3 makale notu 689 → 606'dan 668 → 606'ya düzeltildi.
  Yukarıdaki eski PROGRESS satırı ("FP 689 → 606") tarihsel kayıttır.

## İki model tercihinin kaynağı (Merve, 2026-12-08; değerler değişmedi)

- `config/fitness.yaml` görünür aralık 100–10 000 bp: kaynak Thermo Fisher, Invitrogen School of Molecular Biology,
  "Nucleic acid electrophoresis workflow", Tablo 2 (%0,8 agaroz 800–10 000 bp) ve Tablo 3 (%2,0 agaroz
  100–2 000 bp). Gerekçe: %0,8–2,0 agaroz ayrım aralıklarının birleşimi, NEB 1 kb Plus (100–10 000 bp) ile uyumlu;
  model tercihi. "VARSAYIMDIR / kaynak TODO" notu kaldırıldı.
- `config/fuzzy.yaml` eşleşme toleransı %10: kaynak Elder & Southern 1983 (Anal Biochem 128:227–231, PMID 6303153;
  yerel tahminde en büyük hata "almost 5%", λ parçalarında "up to 3%"). Gerekçe: ~%5'in yaklaşık iki katı, fotoğraf
  tabanlı ölçüm için bilinçli geniş tutulmuş model tercihi.
- Güncellenen notlar: 02 yöntem metni (`ui/tab2.py`), 03 ölçek kaynağı (`ui/tab3.py`), `docs/RAPOR_SAYILARI.md`.
  Yeni test: `tests/test_config_sources.py` (değerler aynı, kaynaklar yazılı).

## Modül 04: DigestTwin U-Net (v2) bant tespiti (2026-12-13; commit yok)

- Önceki durum: uygulamada GelGenie modeli yoktu. GelGenie yalnızca veri kümesi ve etiket kaynağıydı; 04 bantları
  klasik yöntemle buluyordu (profil, Savitzky–Golay, `find_peaks`).
- Yeni: ekibin Colab'da eğittiği U-Net (`gel_model.py` birebir, `models/digesttwin_unet_v2.pt`, CPU) 04'ün varsayılan
  bant tespiti oldu. Ekranda "Bant tespit yöntemi" seçimi var: DigestTwin U-Net (v2) / Klasik. torch veya model
  dosyası yoksa ya da model hata verirse uyarıyla klasik yönteme geçilir.
- Maskeden banda dönüşüm `digesttwin/image/unet_bands.py` dosyasında (torch import etmez). Şerit bulma, kalibrasyon,
  05 ve rapor değişmedi. Rapor, JSON ve görsel altyazısı "Bant tespiti: …" satırını taşır.
- Ağın girdisi (`config/image.yaml` `unet.input`): kırpma, döndürme ve jel bölgesi uygulanır; ters çevirme, medyan
  filtre ve CLAHE uygulanmaz. Seçimi belirleyen kontrol U-Net'in görmediği 4 görüntüde yapıldı; Dice değerleri
  yaml'da. Uygulamanın ters çevirdiği görüntülerde ters çevrilmiş girdi başarısız oldu (Dice 0,02).
- Uçtan uca deneme (AppTest; U-Net'in görmediği görüntüler):
  - matthew_gels test 105: 4 şerit, 17 bant, hata yok (klasik yöntem de 17).
  - external_gels Picture3: maske iyi (bant pikseli %4,0), ama klasik şerit bulma tek şerit buldu ve 1 bant çıktı.
- Sınırlılıklar:
  - Kenarları birbirine değen bantlar tek bant sayılır (ör. 105 merdiven şeridinde 11 bant).
  - Şerit bulma hâlâ klasik yöntemle yapılıyor.
  - U-Net ile klasik yöntemin karşılaştırması yapılmadı. Ayrı iş; yalnızca görülmemiş görüntülerde yapılacak
    (CLAUDE.md notu).
- Bağımlılık: `torch==2.15.0` (CPU) ve `pillow==13.0.0`. torch güncel Visual C++ Redistributable ister; eski
  (14.28) sürümle `shm.dll` WinError 126 hatası verdi.
- Testler: `tests/test_unet_bands.py` (8 test; model testi torch yoksa atlanır). Tam takım 384 passed.

## Modül 04: U-Net seçiliyken şeritler de maskeden (2026-12-13; commit yok)

- Sorun (elle deneme, matthew 105): 13 kuyulu jelde klasik şerit bulma yalnızca 4 şerit buldu. x ≈ 600'daki soluk
  bant hiçbir şeride girmedi; x 860–1227 aralığı birkaç şeridi tek şerit yaptı.
- Yeni: `unet_bands.lanes_from_mask` şeritleri maskeden çıkarır.
  - `unet.lane_min_area_px` (30) değerinden küçük lekeler atılır.
  - Kalan bant lekelerinin x aralıkları sütun bazında birleştirilir.
  - Klasik yöntemin `merge_gap_px`, `min_width_frac` ve beklenen şerit sayısı kuralları uygulanır.
  - Genişlik bölme eklenmedi.
  - Ayar test görüntülerine göre yapılmadı.
- Arayüz: yöntem seçimi "Şerit ve bant tespit yöntemi" adıyla "3. Şeritler" bölümünün başına taşındı. Klasik yöntem
  seçenek olarak duruyor. Yöntem değişince şerit tablosu ve sonuçlar geçersiz olur. Rapor, JSON ve altyazıda
  "Şerit ve bant tespiti: …" yazar.
- Önce/sonra (uygulama içinde AppTest; U-Net'in görmediği görüntüler; kıyas: GelGenie el çizimi maskesi):
  - matthew 105: şerit 4 → 8, bant 17 → 26 (el çizimi: 9 şerit, 28 bant).
  - external Picture3: şerit 3 → 7, bant 1 → 49 (el çizimi: 8 şerit, 64 bant).
  - Klasik seçenek aynı kaldı: 105'te 4 şerit / 17 bant, Picture3'te 3 şerit / 6 bant.
  - Bu iki görüntülük kontrol bir başarı ölçümü değildir.
- Sınırlılıklar:
  - Maskede hiç bant olmayan şerit bulunmaz (105'te x 426–483).
  - Smile veya smear olan jellerde komşu şeritler birleşebilir (Picture3'te x 64–192 ve 285–433).
  - Bu durumlar şerit tablosundan elle düzeltilir.
- Testler: `tests/test_unet_bands.py` 11 test. Tam takım 387 passed.

## Deney 6: klasik yöntem ile DigestTwin U-Net (v2) karşılaştırması (2026-12-13/14)

- Veri: U-Net'in eğitimde ve model seçiminde görmediği GelGenie görüntüleri. 5 klasörün test_images kısmı (50) ve
  external_gels (25). Etiketler el çizimi maskelerinden Deney 2 kurallarıyla türetildi; repodaki 8 etiketle birebir
  aynı (`--etiket-kontrol`).
- Yöntemler (config değişmedi):
  - a) klasik şerit + klasik bant
  - b) U-Net şerit + U-Net bant (uygulamanın varsayılanı)
  - c) klasik şerit + U-Net bant (ablasyon)
- Ölçütler: Deney 2 ölçütleri, U-Net için Dice ve görüntü başına süre.
- Betik ve sürüm: `experiments/exp6_unet_klasik.py`; betik koşudan önce commit'lendi (`48a6c61`).
- İlk koşu (48a6c61) GEÇERSİZ:
  - Uygulamanın 5 MB dosya sınırı 14 görüntüyü okutmadı.
  - Sonuçları `results/exp6_unet_klasik/gecersiz_ilk_kosu_48a6c61/` klasöründe; `kosular.log`'da not var.
  - Düzeltme: sınır yalnızca deney betiğinde kaldırıldı (`0238968`); uygulamadaki sınır değişmedi.
- Resmî koşu `0238968`: 75 görüntü, 0 hata, 2 664 sn.
- Toplam bant F1: a 0,511 / b 0,613 / c 0,634. 8 görüntü hariç: 0,527 / 0,614 / 0,647.
  - GelGenie test: 0,597 / 0,626 / 0,730.
  - external: 0,315 / 0,590 / 0,417.
- Dice (toplam): GelGenie test 0,796, external 0,715.
- Süre medyanı: klasik 0,2 sn, U-Net 22,8 sn (CPU, TTA).
- Wilcoxon (görüntü başına bant F1, Holm 9 test; `--istatistik` 55f9633, yeni koşu yok; sonuç commit'lenmemiş
  koddan alınan ilk hesapla birebir aynı):
  - U-Net bantları (b, c) klasik yöntemden her alt kümede anlamlı olarak iyi (Holm p ≤ 0,032).
  - b–c: GelGenie test'te fark yok (p 0,82); external'de b iyi (Holm p 0,002); toplamda c iyi (Holm p 0,041).
- Notlar (`ozet.md`):
  - (i) Şerit kaynağının etkisi alt kümeye göre değişiyor. Klasik şerit ayarları Dunn Lab görüntülerinde
    (nathan_gels) seçildi; GelGenie test kümesinin 43/50 görüntüsü Dunn Lab'den.
  - (ii) Düşük recall kısmen etiketteki birleşik bantlardan kaynaklanabilir; incelenmedi.
  - (iii) Varsayılan b kaldı (ekip değerlendirmesi).
- Açık nokta: uygulamada 04'e 5 MB'tan büyük fotoğraf yüklenemiyor (Streamlit `maxUploadSize` ve
  `limits.max_file_mb`); sonra konuşulacak.

## Yükleme sınırı: jel görüntüsü 50 MB (2026-12-14)

- Gerçek laboratuvar TIFF'leri (GelGenie) 7–31 MB büyüklüğünde ve 04'e yüklenemiyordu.
- Değişiklikler:
  - `.streamlit/config.toml` `maxUploadSize` 5 → 50.
  - `config/image.yaml` `limits.max_file_mb` 5 → 50.
  - Piksel sınırı 40 MP aynı kaldı.
- Etiket (YAML) ve FASTA yükleme kutularının ayrı bir sınırı yoktu; genel sınırı kullanıyorlardı. Değişmemeleri için
  kutu başına `max_upload_size` ile 5 MB'ta tutuldular (Streamlit 1.68): `limits.label_max_mb: 5`, `ui/tab1.py`
  `FASTA_MAX_MB = 5`.
- Jel yükleme kutusunun yardım metninde sınır yazıyor: 50 MB ve 40 MP.
- Deney 6 betiği ve sonuçları değişmedi. Deney 6 testindeki "uygulama sınırı = 5" kontrolü "uygulamada sonlu bir
  sınır var" olarak güncellendi.
- AppTest: external `20210131-[Cy2].tif` (19,1 MiB, 10 MP) 04'te hatasız işlendi; U-Net ile 7 şerit, 8 bant,
  113 sn (CPU, TTA). AppTest tarayıcıdaki yükleme kutusunu değil, uygulamanın okuma kontrollerini sınar.
- Not: 10 MP'lik görüntüde U-Net süresi (yaklaşık 2 dk) sergide canlı gösterim için uzun.

## U-Net maske son işleme: val üzerinde ayar seçimi (2026-12-15)

- Amaç: model (v2) değişmeden, U-Net maskesine iki son işleme adımı denemek.
  - Küçük lekeleri silmek (`min_area_px`).
  - Birbirine değen bantları olasılık profilindeki çukurdan bölmek (`find_peaks`).
  - Kod: `digesttwin/image/unet_post.py`. Son işleme kapalıyken bant tespiti eskisiyle birebir aynı.
- Veri: 5 klasörün val_images + val_masks kısmı (47 görüntü), Deney 6'da yok.
  - Bu görüntüler U-Net'in eğitiminde kullanılmadı, ama MODEL SEÇİMİNDE kullanıldı. Ağ için tamamen görülmemiş
    değil; son işleme ayarı yalnızca bunlarda seçildi.
  - Deney 6'nın test ve external görüntülerine bakılmadı.
- Izgara ve kural koşudan önce sabitlendi (betik ve testler `6ac2454`).
  - Izgara: 50 ayar.
  - Kural: en yüksek val bant F1. Son işlemesizden kazanç < 0,005 ise "son işleme yok". Eşitlikte daha basit ayar.
- Koşu `6ac2454`: 47 görüntü, 0 hata, 865 sn (`results/unet_son_isleme/digesttwin_unet_v2/`).
  - Son işleme yok: bant P 0,794, R 0,616, F1 0,6935.
  - En iyi: bölme (belirginlik 0,1), F1 0,6981, P 0,787, R 0,627. Bu F1'e 4 ayar eşit olarak sahip (aralık 3 ve
    5 px; "leke < 10 px" ile ve onsuz; TP/FP/FN aynı). Kurala göre en basiti aralık 5 px.
  - Küçük leke silme neredeyse etkisiz: 10 px'te F1 değişmiyor, 80 px'te 0,6928.
- **Sonuç: v2 için son işleme anlamlı katkı sağlamadı (+0,0046 < 0,005); "son işleme yok" seçildi.**
  - Bölme recall'u biraz artırıyor (+0,011), precision'ı düşürüyor (−0,007).
- Deney 6d (a/b/c + d) koşulmadı: seçim "son işleme yok" olduğu için d, b ile birebir aynı olurdu. Betik
  (`experiments/exp6d_son_isleme.py`) hazır; Holm 15 test üzerinden (a–b, a–c, b–c, b–d, a–d × 3 satır).
- Uygulama değişmedi.
- `ozet.md` düzeltmesi: tablo F1'e göre sıralanıyor, gerekçe ise kurala göre en basit ayarı (5 px) yazıyordu; tabloda
  3 px öndeydi. Tablo artık kuralın sırasıyla (F1, sonra sadelik) veriliyor ve eşit F1'li ayarlar işaretleniyor.
  - Gerekçe ve `ozet.md` kayıtlı `izgara.csv`'den yeniden yazıldı (`--yeniden-yaz`). Koşu tekrarlanmadı, seçim
    değişmedi; `izgara.csv`, `per_image.csv` ve `params.json` aynı kaldı.
- Sonraki adım: v5 bitince aynı seçim `--model models/<v5>.pt` ile v5 için yapılacak. Seçim "son işleme var" çıkarsa
  Deney 6d o model için koşulacak.

## Modül 04: DigestTwin V16.1 (U-Net++) varsayılan bant tespiti (2026-12-26; dal `v16-entegrasyon`)

- Başlangıç noktası: etiket `v16-oncesi` (`f9e297b`). Dal `v16-entegrasyon`; ana dala birleştirilmedi.
- Model: Melek'in eğittiği Residual U-Net++ (`gel_model_v16.py`, verildiği gibi; mimari ve hesap değiştirilmedi).
  - Ağırlıklar `models/digesttwin_unetpp_v16_1.pt`, SHA-256 `04cdff47…6b21`; yükleme SHA-256'yı denetler.
  - Dosya ~100 MB, depoya eklenmedi (commit dışında; `.gitignore`'da da yok).
- Yöntem seçimi (04): DigestTwin V16.1 (U-Net++) [varsayılan] / DigestTwin U-Net (v2) / Klasik.
  - Model çalıştırılamazsa (torch veya dosya yok, ya da çalışma hatası) V16.1 → v2 → klasik; ekranda hangi
    yöntemin kullanıldığı yazıyor.
  - Eşikler modellerin kendi kodundan: V16.1 olasılık ≥ 0,55, v2 olasılık > 0,5; birbirini etkilemiyor.
  - Olasılık önbelleği modele (yöntem, dosya, boyut, değişme zamanı) göre ayrı.
  - Analiz sürerken "Jel analiz ediliyor: <model> (CPU…)" göstergesi var.
- V16.1 girdisi: dosyadaki değerler (renkli ise kanal ortalaması), yalnız kırpma ve döndürme (`preprocess` ile
  aynı kutu, matris ve enterpolasyon; maske koordinatları işlenmiş görüntüyle aynı). Ters çevirme, jel bölgesi
  doldurma, medyan, CLAHE ve uygulamanın 0–1 ölçeklemesi uygulanmıyor; ölçeklemeyi modelin `prepare_image`'ı yapıyor.
  v2'nin girdisi değişmedi.
- `lanes_from_mask` / `bands_from_mask` ayarları değişmedi. Deney betikleri v2 (`model_file`) ile çalışmaya devam ediyor.
- Kontrol testi (sentetik görüntü, Melek'in referansı): maske 29 891 px, ortalama olasılık 0,03585, 40 ayrı parça;
  referansla birebir aynı (`tests/test_gel_model_v16.py`; model dosyası yoksa atlanır).
- Süre / şerit / bant (uygulama ayarlarıyla, CPU, TTA; V16.1'in ilk satırı model yüklemeyi de içerir):

  | Görüntü | Boyut | v2: s / şerit / bant | V16.1: s / şerit / bant |
  |---|---|---|---|
  | literature/dibartolomeis2011_fig3.jpg | 480×516 | 2,8 / 2 / 2 | 6,1 / 3 / 9 |
  | gelgenie nathan_gels test UVP01944May172019.jpg | 1360×1024 | 15,5 / 4 / 9 | 15,2 / 4 / 10 |
  | gelgenie quantitation_ladder_gels test 1_Thermo.tif | 1360×1024 | 17,4 / 4 / 72 | 15,2 / 4 / 73 |

  Sayılar doğruluk ölçüsü değildir. İki GelGenie görüntüsü v2'nin eğitim verisinden; V16.1'in eğitim verisi bu
  kayıtta yok.
- external_gels (25 görüntü, GelGenie maskeleri), V16.1 Dice: görüntü başına ortalama 0,779 (beklenen 0,779),
  toplam 0,770; görüntü başına 0,597–0,928. 10 MP görüntülerde süre ~2 dk.
- Testler: 428 geçti (önceki 413 + 15 yeni). Önceki testlerden yalnız `test_unet_bands.py::test_config_and_labels`
  içindeki varsayılan yöntem beklentisi `unet` → `unetpp_v16` olarak güncellendi.
- Açık noktalar:
  - CLAUDE.md'deki U-Net eğitim verisi notu yalnız v2'yi anlatıyor; V16.1'in eğitim/val/test ayrımı yazılmalı
    (CLAUDE.md'yi Melek günceller).
  - V16.1'e jel bölgesi doldurma uygulanmıyor (v2'ye uygulanıyor). Bant tespiti jel bölgesini yine sınırlıyor;
    şerit bulma sınırlamıyor.
  - Küçük literatür görüntüsünde V16.1 v2'den çok daha fazla bant buldu (9 / 2); doğruluğu incelenmedi.

## Modül 04: maskeden şerit bulma düzeltmesi (2026-12-26; dal `v16-entegrasyon`)

- Hata: `lanes_from_mask` lekelerin x aralıklarını sütun sütun birleştiriyordu. Komşu şeritlerin bantları 3 px'ten
  yakın olunca veya x aralıkları örtüşünce (eğik bant, "gülümseme") şeritler tek kutuda birleşiyordu.
  - dibartolomeis2011_fig3 (26 şerit): V16.1 ile 3 şerit, 9 bant.
  - 1_Thermo (12 şerit): 4 şerit; 4.–12. şeritler tek kutudaydı.
  - Literatür jelinde üstteki yazı ("Orientation A/B") maskede leke olarak çıkıyor ve şerit bulmaya giriyordu
    (jel bölgesi bulunamadı).
- Düzeltme (`unet.lane_method: centres`):
  - Lekelerin merkezleri gruplanır. Tipik genişlik = alan ağırlıklı medyan leke genişliği.
  - Tipik genişliğin 1,5 katından geniş leke (yapışmış bantlar) k = yuvarla(genişlik / tipik) eşit parçaya bölünür.
  - Komşu kutular örtüşürse iki şerit merkezinin ortasından kesilir; bir kutu iki şeridi kapsamaz.
  - Yalnız bant olabilecek yerdeki lekeler sayılır: jel bölgesi içi, kuyucuk bölgesi altı, kenar payı içi.
  - Şerit sayısı zorlanmaz; modelin bant bulmadığı şerit kutusuz kalır.
  - Model, `gel_model_v16.py` ve eşikler değişmedi.
  - Eski kural `lane_method: column_union` olarak duruyor. Deney 6 ve son işleme seçimi bu kuralla koşuldu; tekrar
    için bu değer verilmeli (betikler config'i okuyor).
- Önce / sonra (V16.1, şerit / bant):

  | Jel | Önce | Sonra |
  |---|---|---|
  | dibartolomeis2011_fig3 | 3 / 9 | 21 / 52 |
  | UVP01944May172019 | 4 / 10 | 4 / 10 |
  | 1_Thermo | 4 / 73 | 12 / 218 |

  - Literatür jelinde 5 şeritte (M1'ler, M3'ler, sağdaki M2 gibi) modelin maskesinde hiç bant yok; bu şeritler
    kutusuz. Kontrol resimleri Melek tarafından incelenip onaylandı.
- **Makale jeli (dibartolomeis2011_fig3) bu düzeltmede kullanıldı; şerit bulma için artık bağımsız test sayılmaz.**
  - Etiket dosyası onu "parametre ayarında kullanılmaz" diye işaretliyor.
  - `lane_same_frac` 0,5 ve `lane_wide_factor` 1,5 önceden seçildi, değiştirilmedi. Ama alan ağırlıklı medyan ve
    geniş lekeyi bölme, bu jeldeki ilk sonuç görüldükten sonra eklendi.
  - Bu jeldeki şerit sonuçları başarı ölçüsü olarak raporlanmamalı.
- Testler:
  - Yeni `tests/test_mask_lanes.py` (5 test).
  - `test_unet_bands.py::test_small_blobs_close_gaps_and_narrow_runs` güncellendi (Melek'in onayıyla): yeni kural iki
    şerit (20–60, 62–100); eski beklenti (20–100) `column_union` ile ayrıca test ediliyor.
- `.gitignore`: `models/digesttwin_unetpp_v16_1.pt` eklendi (~100 MB, depoya girmez).
- Sınırlılık: şerit bulma, kuyucuk payı ve kenar payı için config'teki bant ayarlarını kullanır. Arayüzdeki "Üst
  bölgeyi atla" kaydırıcısı şerit bulmaya yansımaz.

## Arayüz yenileme, 1. parça (dal: `arayuz-yenileme`)

- Açık tema (`.streamlit/config.toml`), tek CSS dosyası `ui/theme.py`. Deploy düğmesi ve Streamlit karşılama kutusu
  gizlendi.
- Yan menü: Başlangıç + 5 modül için tam genişlik düğmeler, seçili düğme mor. Sonucu hazır ve geçerli adımın yanında ✓
  var (`ui/progress.py`); sonuç geçersiz olunca ✓ kalkıyor. "Oturumu sıfırla" Başlangıç'a döner.
- Yeni Başlangıç sayfası (`ui/home.py`), uygulama onunla açılır. "Yeni deney başlat →" veriyi silmeden 1. modüle gider.
- Hesaplar, `digesttwin/`, modeller, eşikler ve `config/image.yaml` değişmedi.
- Testler (Melek'in onayıyla): arayüz testlerinin gezinmesi menü düğmelerine uyarlandı (`tests/nav.py`); kontrol
  koşullarında yalnızca okunan yer değişti (sayfa bilgisi oturumdan, modül listesi menü düğmelerinden). Sıfırlama
  testinde sıfırlamadan sonra 1. modüle gitme adımı eklendi. Yeni `tests/test_ui_menu.py` (6 test). 439 test geçti.

## Arayüz yenileme, 2. parça (dal: `arayuz-yenileme`)

- Başlangıç: üç kart tek HTML ızgarada (beyaz, eşit boy); "Kimler için?" kısaltıldı.
- Modül başlıkları menü etiketleriyle aynı (`MENU_LABELS`). "Önce 01'de..." yazılarının altında ilgili modüle götüren
  düğmeler (`nav_button`). Enzim seçme kutusunda "Enzim seçin", şerit seçme kutusunda "Şerit seçin".
- Modül 1: iki beyaz kart (DNA girdisi | özellikler ve enzimler), büyük "Kesim analizi yap", sonuçta büyük sayılar →
  harita → tablolar, sonra "Enzim kombinasyonuna geç →" ve "Sanal jele geç →" (eski "Sanal jel oluştur" düğmesi, aynı key).
- Modül 2: sade açıklama (teknik açıklama ve formül kapalı bölümde), seed ve model tercihleri "Gelişmiş ayarlar"da;
  GA parametreleri orada yazı olarak (arayüzden değiştirilmez). Önerilen kombinasyon büyük kartta; sonda "Sanal jele geç →".
- Yükleme kutusunun İngilizce yazıları ("Upload", "per file") değişmedi: Streamlit'te ayarı yok.
- Testler: `test_ui_menu.py` başlık beklentisi güncellendi, 3 yeni test. 442 test geçti.

## Arayüz yenileme, 3. parça (dal: `arayuz-yenileme`)

- Açıklama yazıları koyulaştırıldı (#55627a); arayüz grafiklerinde mavi yerine #6453e6 / #17ad9a.
- Modül 1: "DNA özeti" kapalı gelir.
- Modül 2: ekranda "Uygunluk puanı (0–1)" (iki ondalık) ve Türkçe bileşen adları; indirilen CSV'ler değişmedi.
  Bileşenler, nesil grafiği, alternatifler ve CSV düğmeleri kapalı "Ayrıntılı sonuçlar" bölümünde.
- Modül 3: solda jel, sağda kartta merdiven, şeritler ve indirmeler; sonda "Gerçek jel analizine geç →".
- Modül 4: boşken büyük yükleme kartı; analizden sonra üstte işaretli jel + sonuç kartı (şerit/bant sayısı, yöntem,
  kalibrasyon, merdiven) ve büyük "Karşılaştırmaya gönder →". Ayarlar ve düzeltme tabloları kapalı "Düzeltme ve gelişmiş
  ayarlar" bölümünde (aynı çalıştırmada sonuca yansır). Yeni "Modelin bulduğu bantları renklendir" seçeneği
  (`ui/mask_overlay.py`; yalnızca çizim, model yeniden çalışmaz; klasik yöntemde görünmez).
- 1_Thermo.tif: 12 şerit / 218 bant (değişmedi).
- Testler: `test_demo.py` puan etiketi beklentisi güncellendi ("Uygunluk puanı (0–1)" = "0.95"); 4 yeni test. 446 test geçti.

## Arayüz yenileme, 4. parça (dal: `arayuz-yenileme`)

- Modül 3: sanal jelde şeritler ortalı, şerit adları kuyucuğun üstünde, merdiven yokken bantların yanında bp
  (`draw_gel`, yalnızca çizim; göç hesabı, konumlar ve CSV değişmedi). 01 kesimi ve GA önerisi ikisi de varsayılan seçili
  (`with_new_primaries`; kullanıcının kaldırdığı şerit geri gelmez).
- Modül 4: renklendirme varsayılan açık; "Merdiven seçilmedi" yalnızca kartta; merdiven yokken 1. şerit mavi çizilir
  (analiz aynı); bant tablosu kapalı bölümde, boş hücrede "—".
- Modül 5: büyük puan kartı (uygulamanın kendi kategorisi, eşiksiz renk çubuğu, puan notu, eşleşen/eksik/fazla),
  renkli + yazılı eşleştirme tablosu, "Olası nedenler", sentetik uyarısı, tolerans "Gelişmiş ayarlar"da.
- Rapor (`digesttwin/compare/report.py`): gömülü sanal jel ve işaretli jel (base64 PNG), yazdırma CSS'i, eksik bölümde
  "hesaplanmadı", kalibrasyon durumu, beklenen parçalar, veri kaynağı, sentetik bandı. "Raporu indir (HTML)".
- Testler: `test_ui_tab5.py` düğme etiketi güncellendi; yeni `tests/test_report.py` (4) ve 4 arayüz testi. 454 test geçti.

## Arayüz yenileme — 5. parça (örnek deneyler; commit edilmedi, ekran incelemesi bekleniyor)

- Başlangıç "ÖRNEK DENEYLER": Uyumlu örnek (sentetik), Sorunlu örnek (sentetik), Gerçek jel örneği (`ui/examples.py`).
  Hazır sonuç yok; 1–5 adımları uygulamanın kendi fonksiyonlarıyla ekranların varsayılan ayarlarıyla hesaplanır
  (`tab2.prepare_default_ga`, `tab3.prepare_default_gel`, `tab4.prepare_default_analysis`, `tab5.prepare_default_comparison`).
  Test: örnekten sonra bütün modüller açılınca hiçbir parmak izi değişmiyor (ekranlarla aynı hesap).
  Oturumda veri varsa silmeden önce onay sorulur. Bekleme göstergesi (spinner) görünür.
- Sorunlu örnek: sentetik jel şeridi 250/452/698/600 + 1298 bp (1400. bazdaki XbaI kesimi kısmen yok). Üreticide değişiklik
  gerekmedi (parça listesi verildi). Sonuç (kural/eşik değişmeden): 4 eşleşen, 0 eksik, 1 fazla (1301 bp), uyum puanı 74,0
  "iyi uyum"; uzman sistem K3 (enzimin DNA'ya bağlı kalması) gösterdi, K1 (kısmi kesim) tetiklenmedi.
- Gerçek jel örneği: GelGenie quantitation_ladder_gels/test_images/1_Thermo.tif (CC BY 4.0, atıf gerekli; Zenodo
  10.5281/zenodo.14641949). Dosya .gitignore'da (data/gels/gelgenie/), depoya girmez; yoksa düğme gizlenir. 12 şerit / 218 bant.
  V16.1 ayrımı (Melek, 2026-12-26): V16.1'in split.csv'si SHA-256 050e94f302db3fc9a7235e32a1a1dd18535e6f737281ae65c70bb9fbff4229a8
  (V16.1 notebook'undaki SPLIT değeriyle aynı); satır uid quantitation_ladder_gels/test/1_thermo, role val,
  original_role test, image_sha256 d2339601b59223b73ca35baa5e0fd87f2adb9a5308d3fb008c149f55467b4743. Bilgisayardaki
  1_Thermo.tif'in SHA-256'sı bu değerle aynı (kontrol 2026-12-26). split.csv bu bilgisayarda bulunmadığı için satırın kendisi
  burada açılıp okunmadı; satır bilgisi Melek'ten. Sonuç: 1_Thermo V16.1'in eğitiminde kullanılmadı, ama model seçilirken
  doğrulama setindeydi; şerit bulma düzeltmesi de bu görüntüye bakıldıktan sonra yapıldı → V16.1 için bağımsız test
  değildir. (U-Net v2 için: eğitim ve model seçiminde kullanılmadı.) Ekrandaki not buna göre düzeltildi.
- Modül 04: 03'te şerit seçilmediyse sentetik örnek 01 kesimini kullanır; kalibrasyon grafiği ve "Etikete göre başarı" kapalı
  bölümde; uzun jeller en fazla 760 px yükseklikte gösterilir; model maskesi rapor için oturumda saklanır.
- Modül 05: puan çubuğunda işaret; metrik oku kaldırıldı ("Değerlendirme:" metni); kural yoksa ve eksik/fazla bant yoksa
  "Belirgin bir fark bulunmadı; açıklama gerekmiyor."; eşleştirme tablosu ekranda metin kopyasıyla gösterilir: bp tam
  sayı ("698"), boş hücre "—" (Streamlit tablosu boş sayıyı "None" yazıyordu). Yalnız görünüm; rapor ve indirmeler aynı.
- Rapor: üstte Özet kartı; işaretli jelde model maskesi renkli; bulanık küme kodları Türkçe; ham ağırlık merkezi, kural
  kodları ve YAML bilgileri en sondaki "Teknik ayrıntılar" bölümünde.
- Testler: 467 geçti (13 yeni: tests/test_examples.py; tablo görünümü için 2 test dahil). Metin değişikliği nedeniyle güncellenen 4 assert: test_compare_e2e (K8b, K8a
  kodları), test_demo (K1/K4b kodları), test_ui_tab5 (yeni "fark bulunmadı" metni).
- Tarayıcı (soğuk sunucu): uyumlu 7,0 sn, sorunlu 5,9 sn, gerçek jel 11,1 sn. Ağ: 186 isteğin hepsi localhost.

### K1 / K3 incelemesi (2026-12-26; yalnız inceleme, kural ve eşik değişmedi)

- K1 (kısmi kesim) koşulu `fazla_bant_arada`: fazla bant, beklenen en küçük ile en büyük bant arasında. K3 (enzimin DNA'ya
  bağlı kalması) koşulu `fazla_bant_ustte`: fazla bant, beklenen en büyük banttan büyük.
- Sorunlu örnek: beklenen 250 / 452 / 698 / 600 bp, fazla bant 1 301,4 bp (698 + 600 = 1 298; fark %0,26). K1: 250 < 1 301,4 < 698
  yanlış → tetiklenmedi; K3: 1 301,4 > 698 doğru → tetiklendi.
- Koşulun kaynağı: commit 1ab4294'te (2026-12-08) yazılan DigestTwin koşul fonksiyonu; NEB kaynağı açıklama metni için
  verilmiş. K1'in kendi sınırlılık metni "Yöntem sınırlılığı (DigestTwin): koşul yalnız fazla bandın boyuna bakar" diyor.
  "Arada" koşulunu öneren bir kaynak kaydı yok.
- Olası değişiklik ("fazla bant komşu iki parçanın toplamına tolerans içinde yakınsa K1") için etki listesi Melek'e
  raporlandı; karar aşağıda.

### K1 kural değişikliği (2026-12-26)

- **Ne zaman ve neden:** Bu değişiklik, 5. parçadaki sorunlu örnek (sentetik kısmi kesim) incelenirken yapıldı. Örnekte
  kısmi kesim ürünü (698 + 600 = 1 298 bp) beklenen en büyük banttan büyük olduğu için eski K1 ("arada") tetiklenmiyor,
  yalnız K3 çıkıyordu. Gerekçe (Melek'in kararı): kısmi kesim ürünü komşu iki parçanın toplamıdır, iki parçadan da büyüktür.
  Kural, sonucu görüldükten sonra bu örnek için değiştirildi; sorunlu örnekteki K1 sonucu bağımsız bir doğrulama sayılmaz.
- **Kural:** K1 = eski "arada" koşulu VEYA fazla bant, haritada komşu İKİ parçanın toplamına Modül 05 bant eşleştirme
  toleransı içinde yakın (yeni sayı yok; varsayılan %10, config/fuzzy.yaml). Halkasal DNA'da son ve ilk parça da komşu;
  doğrusalda değil. Parça sırası (kesim) yoksa yalnız eski koşul. Üç ve daha fazla parçanın toplamı kapsam dışı; "toplam
  tesadüfen de tutabilir" uyarısı K1 sınırlılığında. Toplam koşulu tutunca K1 önce, K3 aynı fazla bant için "daha düşük
  olasılık" (`oncelikli_oldugu: [K3]`); K3'ün koşulu ve metni değişmedi. Gözlem metni toplanan parçaları ve aradaki kesimi
  yazar (ör. "1 301 bp ≈ 698 + 600 = 1 298 bp (aradaki kesim: 1400. baz, XbaI); aradaki kesim bazı moleküllerde olmamış
  olabilir"; cümle config'te `toplam_metni`).
- **Değişen dosyalar:** `digesttwin/compare/expert.py` (yeni koşul fonksiyonu `fazla_bant_arada_veya_komsu_toplam`,
  `adjacent_pairs`; `Evidence` bant alt kümesine metin üretebilir; K3 kanıtı bant bazında ama metni aynı; "aynı fazla bant"
  notu), `config/expert_rules.yaml` (K1), rapor teknik ayrıntılarda alt olasılık etiketi. Kesim, göç, eşleştirme, puan,
  modeller ve eşikler değişmedi.
- **Testler:** mevcut testlerin hiçbiri kırılmadı, beklentileri değişmedi. Yeni: `tests/test_k1_adjacent_sum.py` (7) ve
  `tests/test_examples.py` içinde sorunlu örnekte K1 önce K3 sonra (1). Toplam 473 test geçti.
- **Eski sonuçların yeniden hesabı** (geçici klasör, eski dosyalara yazılmadı):
  - Deney 3 literatür jeli (`--asama2` ve `--posthoc-kenar`): bütün puanlar aynı (Test A sol yerel 73,8 / eşik 100; doğrusal
    15,2 / eşik 0; diğerleri kalibrasyon yok). Değişen yalnız K1 metni: Test A sol yerel 2 119 bp için ek toplam satırı
    (564 + 1 709 = 2 273 veya 947 + 1 375 = 2 322 bp); doğrusal 6 442, 5 643 ve 2 785 bp için toplam satırları. K1 zaten
    tetikleniyordu; yeni tetiklenen ya da kaybolan kural yok. Not: λ DNA'da çok parça olduğu ve tolerans %10 olduğu için
    toplamlar tesadüfen de tutuyor (2 119 bp ≈ 2 273 bp %7, ≈ 2 322 bp %9,6); bu, sınırlılık notunun örneğidir.
  - GA demosu (docs/DEMO.md): puanlar aynı (17,8 ve 100); açıklamalar değişmedi (fazla bantlar 703, 453, 994 bp hiçbir komşu
    toplamına %10 içinde değil).
  - Sorunlu örnek: puan aynı (74,0); açıklama K3 → K1 (önce) + K3 (daha düşük olasılık).

## GeneRuler 1 kb DNA Ladder (SM0311) eklendi (2026-12-26)

- `config/ladders.yaml`: Thermo Scientific GeneRuler 1 kb DNA Ladder (SM0311); 14 bant 10000, 8000, 6000, 5000, 4000, 3500,
  3000, 2500, 2000, 1500, 1000, 750, 500, 250 bp; referans bantlar 6000, 3000, 1000. Kaynak: Thermo kılavuzu MAN0013004
  Rev. D.00 (26 Temmuz 2019), documents.thermofisher.com; erişim 2026-12-26 (kılavuz metni okunarak doğrulandı).
- Merdivenin yalnız bir kısmı görünüyorsa (ör. pBAD24 jeli, 10000–750; 500 ve 250 kırpılmış): yeni özellik eklenmedi.
  Bulunan bant sayısı merdivenle uyuşmayınca otomatik eşleme yapılmaz ve mevcut elle eşleme tablosu açılır (Modül 04 →
  "Düzeltme ve gelişmiş ayarlar" → Kalibrasyon). Uygulama eksik bantları tahmin etmez.
- pBAD24 (pbad24_kirpilmis.png, varsayılan ayarlar, V16.1): merdivende 12 bant, 10000–750 elle eşleme, yerel interpolasyon,
  LOO ort %1,19 / en büyük %2,90. Şerit 2: 3 373, 1 114 bp; Şerit 3: 3 851 (çok soluk), 3 355, 1 111 bp.
- Testler: `tests/test_ladder_sm0311.py` (4); `tests/test_ui_tab4.py` merdiven listesi SM0311'i de içerecek şekilde
  güncellendi (test merdiveni kontrolü aynı). 479 test geçti.

## Başlangıç: "Gerçek deney (pBAD24)" örneği (2026-12-26)

- Yayımlanmış gerçek deney: Ilosvai vd., 2023, IJMS 24:14190, Şekil 7 (CC BY 4.0; lisans makale sayfasından
  doğrulandı). Görüntü (şeklin sağ yarısı, yazılar kırpılmış) `data/gels/literature/ilosvai2023_fig7_kirpilmis.png`,
  kaynak ve lisans bilgisi `data/gels/literature/ilosvai2023_fig7.yaml`.
- Dizi: NCBI GenBank X81837.1 (pBAD24, 4542 bp, halkasal), değiştirilmeden `data/sequences/pBAD24_X81837.1.fasta`.
  `sequences.yaml`'a bilerek kaydedilmedi (kayıtlı diziler Deney 1 ve 4'e girer).
- Kesim (uygulamanın kendi `digest()` fonksiyonu): HindIII 1361, VspI 2497 → 3406 + 1136 bp. Makale 3407 + 1135 bp
  veriyor. 1 bp fark büyük olasılıkla makaledeki değerlerin kesim noktası yerine tanıma dizisi başlangıcından
  hesaplanmasından kaynaklanıyor (2496 − 1361 = 1135). Değerlerde düzeltme yapılmadı; not ekranda.
- Düğme 01–05 adımlarını ekranların varsayılan yollarıyla hesaplar. 04: SM0311 merdiveni, bulunan 12 merdiven bandı
  üstten 10000–750 bp olarak ekrandaki elle eşleme tablosuna yazılır (kullanıcının yapacağı işin aynısı). 05: Şerit 2
  (makaledeki 6. şerit). Eşik, model, kural ve puan ayarı değişmedi.
- VspI 10 enzimlik katalogda yok. Katalog değiştirilmedi (175 kombinasyon, GA aynı). Modül 01 yalnızca arayüzde:
  kayıtlı seçimde katalog dışı ama Bio.Restriction'ın bildiği bir enzim varsa seçim kutusunda "katalog dışı" diye
  kalır (önceden sessizce düşerdi ve kesim sonucu geçersiz sayılırdı).
- `tab4.prepare_default_analysis` isteğe bağlı `ladder_name` ve `ladder_bp` aldı (varsayılan yol aynı).
- Dört örnek düğmesinin altına birer cümlelik açıklama eklendi.
- Sonuç: Şerit 2'de 2 bant (3373 ve 1114 bp), ikisi de eşleşti (−%0,96, −%1,92); uyum puanı 100,0 "çok iyi uyum";
  hiçbir uzman kuralı tetiklenmedi. Makaledeki 7. şeritte (Şerit 3) model fazladan 1 soluk bant buluyor; gösterim için
  Şerit 2 seçildiği için sonuç genel bir başarı ölçüsü değildir.
- Testler: yeni `test_pbad24_example_is_first_and_computes_every_step`. `test_real_gel_button_hidden_without_the_file`
  beklenen listesi Melek'in onayıyla [pbad24, uyumlu, sorunlu] yapıldı (gizleme kontrolü aynı).
- Modül 04 uyarısı: merdiven bant sayısı uyuşmasa da elle eşleme tamamsa ve kalibrasyon yapıldıysa kırmızı uyarı yerine
  bilgi yazısı çıkar ("Görüntüde merdivenin 14 bandından 12'si var; eşleme elle yapıldı (10000–750 bp)."; sayılar
  merdivenden ve eşlemeden gelir). Eşleme eksik, hatalı veya hiç yapılmamışsa kırmızı uyarı aynen kalır.
- Raporda kaynak: `report.collect(..., provenance=)` (yalnızca gösterim). pBAD24 örneğinde HTML/Markdown raporun
  "Veri kaynağı" bölümünde görüntü (Ilosvai vd., 2023, DOI, CC BY 4.0, kırpılmış), DNA (NCBI GenBank X81837.1) ve
  notun ayrıntıları yazar; DNA ve görüntü etiketi ekranda ve raporda "literatür (yayımlanmış makale)" (görüntü için
  "elle çizilmiş bant etiketi yok" bilgisi kalır). 1_Thermo.tif örneğinde GelGenie kaynağı yazar. Kullanıcının kendi
  dosyalarında provenance yoktur, davranış aynı. Kayıtlı sonuçlardaki etiketler değişmedi.
- Tam test: 485 geçti. pBAD24: 100,0, 2/0/0; 1_Thermo 12 / 218. Tarayıcıda düğme 13,8 sn; bütün istekler localhost.
- Görünüm: "Bu örnek hakkında ayrıntılar" kutusu 4. ve 5. modülde kapalı başlar (zaten öyleydi; testle kontrol).
  pBAD24'te DNA adı ekranda ve raporda "pBAD24 (X81837.1)" (yalnızca gösterim; FASTA dosyası ve kayıt adı "X81837.1"
  aynı). Tam test: 485 geçti.

## Jel bölgesi: bir sıra bant "jel kenarı" sanılıyordu (2026-12-26)

- Hata (pPSU jeli, ppsu_kirpilmis.png; dosya depoda değil): işlenmiş görüntünün alttaki %22'si zemin rengine
  boyanıyor, oradaki bantlar sayılmıyordu (Şerit 2: 4, Şerit 3: 3, merdiven: 14).
- Teşhis (`preprocess._edges`): kenar, satır medyan profilinin dış düzeyden orta düzeye %25 → %75 geçişinin 17 px
  (gel_steep_frac × yükseklik) içinde olduğu ilk yer sayılıyordu. pPSU'da arka plan yukarıdan aşağı kararıyor (orta
  medyan 0,284; alttaki 17 satır 0,217; fark 0,067 > gel_min_contrast 0,04). y≈452'deki bir sıra bant satır medyanını
  birkaç satırlığına 0,243'ten 0,271'e çıkarıyor; %75 düzeyi (0,267) ilk orada geçiliyor, rampa 15 px ≤ 17 → "kenar".
  Bölge y 0–444 oldu (kenar 453 − pay 9). V16.1 ham görüntüyü gördüğü için alttaki bantları buluyordu; bantlar
  `edge_limits` (bölge alt sınırı − edge_margin_px) adımında, hem bant hem şerit bileşeni filtresinde düşüyordu.
- Düzeltme: `gel_edge_rule: "plato"` (config/image.yaml). Kenar sayılması için geçişten sonraki 2 × 17 px boyunca
  profil karşıtlığın en az `gel_plateau_frac` (0,5) kadarında kalmalı; dar tümsek (bir sıra bant) kenar değil. Gerçek
  kenarlar (koyu/açık çerçeve) eskisi gibi bulunur. `gel_edge_rule: "eski"` eski davranıştır (kod varsayılanı da
  "eski"; Deney 6 ve önceki sonuçlar eski kuralla üretildi, yeniden üretmek için config'te "eski" seçilir).
- Etki (25 external_gels + 1_Thermo + pBAD24 + pPSU): yalnızca pPSU'nun sayıları değişti (7 şerit / 51 → 63 bant;
  şerit başına 7 4 3 7 9 7 14 → 11 5 3 8 11 8 17). 20200904 G15 görüntüsünde silinen alan %35,7 → %17,9, sayılar aynı.
  1_Thermo 12 / 218, pBAD24 100,0 (2/0/0) aynı.
- Bilinen sınırlılık (Melek'in kararı: bölge sınırına dokunulmadı): gerçek bir jel kenarı bulunduğunda bölge sınırı
  (kenar + gel_margin_frac payı) kenara yakın bantların içinden geçebilir; V16.1'in bulduğu bu bantlar sayılmaz.
  - GelGenie external_gels/Picture5.jpg: en soldaki merdiven şeridi sol sınırın (x 68) dışında; 8 V16.1 bileşeni
    (uyarıdaki sayım, ≥ 30 px: 7).
  - GelGenie external_gels/CB 2022-04-07_18h15m13sAE.tif: jelin en altındaki bantlar ve alt kenar çizgisi alt sınırın
    (y 1605) dışında (13 bileşen); sağ üstteki 4 bileşen tarak bölgesinde (jel dışı).
- Modül 04 uyarısı (yalnızca bilgi): bölge sınırı yüzünden elenen model bileşeni varsa sarı uyarı: "Modelin bulduğu N
  parça jel kenarının dışında kaldığı için sayılmadı. Kenara yakın bant varsa fotoğrafı daha geniş çekin veya bandı
  elle ekleyin." N = `unet_bands.region_dropped_components`: bölge olmasa geçecek ama bölge sınırında (sütun dışı veya
  bölge üst/alt kenarına edge_margin_px'ten yakın) elenen, en az lane_min_area_px (30) büyüklüğündeki, kuyucuk
  bölgesinin altındaki bileşen sayısı. Sayım ve hesap değişmedi.
- Sergi sonrası yapılacak iş (seçenek B, model koruması): bölgenin bir kenarı V16.1 bant bileşenini kesiyorsa o kenar
  bileşeni içine alacak kadar dışa kaydırılsın. Risk: modelin cetvel, yazı veya taraktaki yanlış bileşenleri de kenarı
  genişletebilir (CB 2022-04-07 sağ üst); boyut sınırı gerekebilir (yeni eşik). Aynı 28 görüntüde önce/sonra
  ölçülerek karar verilecek.
- Testler: `tests/test_gel_region_plateau.py` (4), `tests/test_region_warning.py` (8; Picture5, pPSU ve 1_Thermo
  testleri dosya yoksa atlanır). Tam test: 497 geçti (atlanan yok).

## Arayüz lila, 1. parça (dal: `arayuz-lila`; onaylandı)

- Lila açık tema: `.streamlit/config.toml` (#6d55e8, zemin #f6f5fc) ve `ui/theme.py`. Simgeler Streamlit'in kendi
  paketindeki "Material Symbols Rounded" fontundan gelir. DNA görseli `ui/assets/dna.svg` dosyasında durur ve sayfaya
  veri olarak gömülür. Tarayıcı denetiminde bütün istekler localhost'a gitti.
- Sol menü kaldırıldı, yerine üst menü geldi (`ui/sidebar.py: render_topbar`). Menüde logo, Başlangıç, 1–5. modüller ve
  "Sıfırla" var; açık sayfa vurgulanır, hazır adımlarda ✓ kalır. Sayfa kayınca menü üstte kalır, dar ekranda alt satıra
  iner. Eski menü altındaki "Çevrimdışı çalışır…" notu artık Başlangıç ve Sıfırla düğmelerinin ipucunda, ayrıca
  Başlangıç'taki kapalı bölümde.
- Her modülün üstünde "Adım N / 5" etiketi, başlık ve tek cümlelik açıklama var (`step_header`). Altta "← Geri" ve
  modülün kendi ileri düğmeleri duruyor (`set_forward` / `render_step_nav`). İleri düğmeleri, anahtarları ve koşulları
  aynı kaldı: `goto_ga_tab1`, `send_gel_tab1`, `send_gel`, `goto_realgel_tab3`, `send_compare`.
- Başlangıç'ta DNA görselli üst bölüm, 5 adım kartı ve 4 örnek kartı ("Çalıştır" düğmesi, Gerçek/Sentetik etiketi)
  var. "Hazır sonuç yoktur…" ile Kimler için / Ne gerekir / Ne elde edilir bilgileri kapalı bölüme taşındı. Altbilgide
  ekip adları ve "Eğitim ve araştırma amaçlıdır…" yazıyor.
- Eskiden kalan bir hata düzeltildi (46d9065'ten beri vardı): 4. modülden çıkıp geri dönünce yöntem seçimi geri
  yüklenirken TypeError çıkıyordu. Sebebi, `restore_widget`'a seçenek listesi yerine fonksiyon verilmesiydi. Yeni test:
  `test_returning_to_module_04_restores_the_method`.
- Yalnızca menü, metin veya yer değişikliği yüzünden güncellenen testler: `tests/nav.py` (menü düğmeleri artık ana
  sayfada), `test_ui_menu.py` (Sıfırla etiketi, modül başlıkları), `test_ui_tab1.py` (sıfırlama düğmesinin yeri),
  `test_examples.py` (örnek düğmesi "Çalıştır", "Örnek deneyler" başlığı).

## Arayüz lila, 2. parça: Modül 1–3'ün içleri (dal: `arayuz-lila`; onaylandı)

- Modül 1: sol kart "DNA dizisi" (DNA yapısı, girdi yöntemi, dizi/dosya, ad·uzunluk·yapı etiketleri, DNA kaynağı, demo).
  Sağ kart "Restriksiyon enzimleri": arama kutusu ve satır onay kutulu tablo (Enzim, Tanıma dizisi, Uç, Kesim sayısı).
  Kesim sayısı her enzim için `digest()` ile hesaplanır (`ui/tab1.py: cut_counts`); DNA yoksa "—", kesmeyen enzimde 0.
  Seçim tek yerde tutulur (`enzymes` seçim kutusu + kalıcı kopyası); tablo satırları bu seçimi gösterir ve değiştirir,
  bu yüzden arama süzerken seçim kaybolmaz. "Seçili enzimler" kutusu kaldı (seçimin özeti; testler de onu kullanır).
  Hesaplanan parçalar sağ kartın altında (en çok 12 kutu; fazlası tabloda). Toplam kontrolü görünür; harita, tablolar,
  DNA özeti ve yöntem notu ("Bu modül ne yapar" dahil) kapalı kutularda.
- Modül 2: sol kart "Arama ayarları" (DNA etiketleri, k, "Kombinasyonu ara", kapalı Gelişmiş ayarlar). Sağ kart
  "Önerilen kombinasyon" (enzimler, uygunluk puanı, görünür parça, boylarla orantılı parça çubuğu, "Önerilen
  kombinasyonu uygula", tampon/sıcaklık notu; tek görünür parçada açıklama). Karşılaştırma ve kombinasyon uzayı kapalı
  kutuda.
- Modül 3: sol kart "Sanal jel", sağ kart "Beklenen bantlar" (tablo, model uyarısı, PNG indir, merdiven ve şerit seçimi).
  Ekrandaki jel kısaltıldı (`config/gel.yaml: screen_height_in`; indirilen PNG `height_in` ile aynı boyda); bant
  konumları aynı `d` değerlerinden çizilir. Sol kenara aynı modelden (d = a − b·log10(bp)) bp ölçeği eklendi. Jelin
  altında "SİMÜLASYON" ile ölçek yazısı ayrı satırlara alındı (ekranda ve PNG'de).
- 1. parçadan: logo ile menü arasına boşluk; dar ekranda örnek kartı simgeleri yuvarlak kalıyor.
- Yeni testler: `tests/test_ui_lila2.py` (7). Metin/yer nedeniyle güncellenen: `test_examples.py` (Modül 2'de DNA adı
  artık etikette, kaynak etiketi açıklama satırında).

## Arayüz lila: küçük düzeltmeler ve 3. parça (Modül 4–5'in içleri; dal: `arayuz-lila`, commit yok)

- Küçük düzeltmeler: pasif ana düğmeler açık lila zemin ve koyu gri yazıyla (bütün sayfalar). DNA etiketleri
  arasında boşluk. Enzim tablosunda satır 55 → 28 px (aynı yükseklikte yaklaşık 8 enzim). Modül 2 parça çubuğunda dar
  kutuda yalnızca sayı, o da sığmazsa yazı yok (CSS container query). Modül 3'te ekrandaki jel kartı dolduruyor
  (`digesttwin/gel/virtual_gel.py: screen_visual`; yükseklik, `d` değerleri ve ylim aynı); ölçek yazısı "Yöntem notu
  ve ölçek" kutusunda. 900 px'de dört örnek kartı aynı yükseklikte.
- Modül 4: fotoğraf yokken yükleme kartı sayfanın ana öğesi. Fotoğraf varken sol kart "İşaretli jel" (görüntü,
  renklendirme kutusu, "Fotoğrafı değiştir"); görüntü karttan taşmaz, en-boy oranı korunur, uzun jeller en çok 520 px.
  Sağ kart "Sonuç": şerit/bant sayısı, merdiven, kalibrasyon (yapıldı + aralık ya da açıkça "yapılmadı" ve nedeni),
  merdiven eşleme notu, yöntem, kısa kaynak satırı, örnek ayrıntıları kapalı kutuda. Üstteki mavi bilgi kutuları
  kaldırıldı (yöntem notu kutusuna ve örnek ayrıntılarına taşındı). Gerçek uyarılar üstte görünür kaldı. Bant tablosu,
  düzeltme ayarları, kalibrasyon grafiği (R²/LOO metniyle), maske ve indirmeler alt tarafta tam genişlik kapalı kutularda.
- Modül 5: üst satırda beklenen kaynak, gözlenen şerit, tolerans (kapalı) ve veri etiketi (sentetik / gerçek /
  kullanıcı görüntüsü). Sol kart: puana göre dolan halka (CSS conic-gradient; st.html SVG'yi siliyor), değerlendirme,
  not, Eşleşen/Eksik/Fazla. Puan yoksa halka boş ve "hesaplanmadı" + neden. Sağ kart: kısa eşleştirme tablosu (renkli
  ve yazılı durum, Fark %), olası nedenler (açık), "Raporu indir (HTML)". Tam tablo, puan ayrıntıları, kapsama, bant
  çizimleri, Markdown/JSON indirmeleri ve yöntem notu kapalı kutularda. Eski renkli puan çubuğu (`_score_bar`) kaldırıldı.
  Rapor içeriği değişmedi (aynı `collect` çağrısı).
- Yeni testler: `tests/test_ui_lila3.py` (3). Metin/yer nedeniyle güncellenen: `test_examples.py` (puan çubuğu testi
  halka testine çevrildi).

## Uzman sistem: K5 halkasal DNA'nın tek kesiminde tetiklenmiyor (dal: `arayuz-lila`, commit yok)

- Hata: pBAD24 (halkasal) + yalnızca HindIII + Şerit 5 → puan 100.0 (1/0/0, 4542 ↔ 4492 bp) ama "[K5] Kesim
  gerçekleşmemiş" kartı çıkıyordu. Halkasal DNA tek yerden kesilince beklenen sonuç zaten tüm boyda tek doğrusal banttır.
- Düzeltme (`digesttwin/compare/expert.py: uncut`, `config/expert_rules.yaml` K5): K5 yalnız birden çok parça
  beklenirken tetiklenir: doğrusal DNA'da en az 1, halkasal DNA'da en az 2 kesim. Sayılar n kesim → n+1 / n parça
  kuralından gelir. Puan, model ve eşikler değişmedi.
- Modül 5: halkasal DNA + 1 kesim eşleşince "Belirgin bir fark bulunmadı" altında bilgi satırı (yalnız ekranda; rapor
  içeriği değişmedi). Kural belgesi (`docs/RAPOR_SAYILARI.md`) K5 satırı güncellendi.
- Yeni testler: `test_expert_rules.py` (3: halkasal 1 kesim → K5 yok; halkasal 2 kesim + tüm boyda tek bant → K5;
  doğrusal 1 kesim + tüm boyda tek bant → K5), `test_ui_lila3.py` (1: bilgi satırının koşulu).

## Eksik veriler: elle seçilen enzimler, pBAD24/TSP referans dizileri, λ/HindIII merdiveni (dal: `arayuz-lila`)

- `config/enzymes.yaml`: yeni `elle_secilebilir` listesi (ClaI, NcoI, VspI). Yalnızca Modül 1'de "katalog dışı"
  etiketiyle aranır ve seçilir; tanıma dizisi ve kesim Bio.Restriction'dan (VspI AT^TAAT, ClaI AT^CGAT, NcoI C^CATGG).
  Optimizasyon (Modül 2) 10 enzimle kalır (`Catalog.names` değişmedi; uzay 175). Metilasyon: NEB tablosu açılamadı
  (403) → TODO: Merve kaynaktan dolduracak; metilasyon kuralı bu enzimlerde çalışmaz.
- `data/sequences/sequences.yaml`: pBAD24 (X81837.1, 4542 bp, halkasal; indirme tarihi TODO) ve Staphylococcus phage
  TSP (MW286254.1, 17 987 bp, GenBank LOCUS: linear; NCBI efetch, 2026-12-28) eklendi.
- `config/ladders.yaml`: "Lambda DNA/HindIII (λ cI857ind1 Sam7)" 23130…125 bp (8 bant). Üretici bp listesi bu
  oturumda okunamadı; kaynak alanı türetmeyi yazar (NC_001416.1 HindIII + NEB haritasındaki 37584 ek kesimi; kodla
  hesaplandı, birebir uyuşuyor). TODO: Merve üretici belgesiyle doğrulayacak.
- Kontroller: pBAD24 HindIII+VspI 3406 + 1136; ClaI ve VspI tek başına 1 parça (4542). TSP NcoI+EcoRI 9111, 5724,
  3072, 80 bp (makale ≈ 9.1, 5.7, 3.0, 0.1 kb). Örnekler 100 / 100 / 74.0; GA EcoRI 0.40, XbaI+EcoRI 0.95.
- Menü testi güncellendi: `test_ui_tab4.py` (Modül 4 merdiven listesi 4 → 5 seçenek). Testler: 513 passed.

## pHAPE referans dizisi ve Promega 100 bp merdiveni (dal: `arayuz-lila`)

- `data/sequences/sequences.yaml`: pHAPE (OQ538031.1, 10 000 bp, GenBank LOCUS: circular; NCBI efetch, 2026-12-28;
  makale Allen vd., 2023, DOI 10.1093/biomethods/bpad015). GenBank kaydı "UNVERIFIED" etiketli; Modül 1 bilgi notunda yazar.
- `config/ladders.yaml`: "Promega 100 bp DNA Ladder (G2101)" 1500…100 bp (11 bant). Promega belgesi açılamadı (404);
  değerler kullanıcıdan, doğrulanmadı. TODO: Merve üretici belgesiyle doğrulayacak.
- Kontrol (halkasal): EcoRI, PstI, HindIII (22 parça), BamHI (28 parça) makaledeki listelerle birebir aynı; toplam 10 000.
  Örnekler 100 / 100 / 74.0; GA değişmedi. Kullanıcının uygulamada denemesi: pHAPE HindIII 99.2 (9/1/0).
- Menü testi güncellendi: `test_ui_tab4.py` (Modül 4 merdiven listesi 5 → 6). Testler: 513 passed.

## Beyaz zeminli (koyu bantlı) jeller: "Bantlar koyu renkli" kutusu (dal: `arayuz-lila`)

- Sorun: V16.1'e her zaman dosyadaki ham değerler gidiyordu; "Ters çevirme" ayarı yalnız ekran görüntüsünü ve bant
  ölçümünü etkiliyordu. Koyu bantlı fotoğrafta (pHAPE) maske bantların arasını işaretliyordu.
- Denenen ve geri alınan: otomatik ters çevirme kararını modele de uygulamak. 47 val + 25 harici GelGenie jelinde
  toplam F1 0,7995 → 0,7734 (val 0,855 → 0,850; harici 0,706 → 0,641). 72 jelin hepsi gerçekte açık bantlı (maskeye göre);
  otomatik karar 4'ünü koyu sandı (matthew_gels/237.tif, 262.tif; external_gels/Picture3.jpg, Picture5.jpg) ve bu 4'te
  F1 0,682 → 0. Karar kuralı gereği uygulanmadı.
- Uygulanan (seçenek A, `digesttwin/image/unet_bands.py: network_input`): model ters çevrilmiş görüntüyü (dosyanın değer
  aralığında, max + min − değer) YALNIZ kullanıcı "Ters çevir"i seçince alır. "Otomatik" ve "Çevirme"de girdi aynı.
- Modül 4 (`ui/tab4.py`): jelin altında "Bantlar koyu renkli (beyaz zemin)" kutusu = gelişmiş ayardaki "Ters çevirme:
  Ters çevir" (ikisi aynı değeri gösterir). Yeni fotoğrafta "Ters çevir" seçiliyse kalkar. Otomatik tespit "koyu bant"
  derse ve kutu işaretli değilse jelin üstünde bilgi notu; kendiliğinden bir şey değiştirmez.
- Kontrol: yanılan 4 jel + rastgele 4 jelde (seed 0) model girdisi ve bant listesi eskisiyle birebir aynı. pHAPE kırpılmış
  + kutu = pHAPE ters + kutusuz (HindIII 2 şerit 10 + 9; BamHI 4 şerit 54; konumlar aynı). Örnekler 100 / 100 / 74.0;
  pBAD24 6/21, 1_Thermo 12/218, ppsu 7/63.
- Yeni testler: `tests/test_dark_bands.py` (5).

## VDR BsmI (rs1544410) gerçek jel verileri (dal: `arayuz-lila`)

- Kaynak: Fondjo vd., 2024, PLoS ONE, DOI 10.1371/journal.pone.0303778 (CC BY). Hesaplama, model, eşik, puan değişmedi.
- `config/enzymes.yaml` `elle_secilebilir`: BsmI (GAATGC, GAATG_CN^N; Bio.Restriction). GA 10 enzimle kalır (uzay 175).
  Metilasyon: TODO: Merve kaynaktan dolduracak.
- Dizi: NCBI RefSeqGene NG_008731.1 (efetch, 2026-12-29). R primeri 63335–63364 birebir; F primerinin ters tümleyeni
  64135–64156'da bir baz farkla (primerde fazladan bir C). Amplikon dizideki gibi: 63335–64156 = 822 bp.
  rs1544410 = NG_008731.1:g.63980 (dbSNP), amplikonda 646. baz. Veri tabanı bazı G → BsmI yeri var → b tipi.
- `data/sequences/`: "VDR BsmI, b tipi (kesilir)" = veri tabanı dizisi (değiştirilmedi); "VDR BsmI, B tipi (kesilmez)" =
  aynı dizide yalnız 646. baz G → A (üretilmiş dizi). Bu ayrım kayıtta ve Modül 1 bilgi notunda yazar. İkisi doğrusal.
- `config/ladders.yaml`: "Meridian 100 bp (1000-100 arası)" 1000…100. Makale yalnızca "100 bp molecular ladder (Meridian
  Bioscience)" diyor; 1000'in üstündeki iki bandın boyu bilinmediği için kullanılmıyor. Üretici belgesi doğrulanmadı.
- Kontrol: B tipi 822 (makale 825); b tipi 646 + 176 (makale 650 + 175). Örnekler 100 / 100 / 74.0; GA değişmedi.
- Menü testi güncellendi: `test_ui_tab4.py` (Modül 4 merdiven listesi 6 → 7).
- Sergi dizileri deneylerden ayrıldı: `sequences.yaml`'da pBAD24, TSP, pHAPE ve iki VDR kaydı `deneylerde_kullan: false`.
  Modül 1 listesinde seçilebilir kalırlar; deney betikleri (`exp1_nebcutter`, `exp4_ga_scaling`) yeni
  `sequence_io.experiment_sequences` ile yalnızca λ, pUC19 ve pBR322'yi okur (28 Aralık öncesiyle aynı girdi).
  Sebep: exp4 kayıtlı dizilerin hepsini kullanıyordu; deneyin 10 enzimlik kataloğundaki hiçbir enzim VDR B tipini
  kesmediği için tam arama boş dönüp çöküyordu. Test: `test_sequence_and_enzymes.py` (1).
- `test_dark_bands.py`: AppTest süre sınırı 60 → 180 s (yavaş bilgisayarda zaman aşımı; kontrol edilen şey aynı).

## Tavuk BCO2 SduI (c.890A>G) gerçek jel verileri, 4. sergi deneyi (dal: `arayuz-lila`)

- Kaynak: Wang vd., 2023, Genes 14(3):671, DOI 10.3390/genes14030671, Şekil 4. Hesaplama, model, eşik, puan değişmedi.
- Dizi: NCBI NC_052555.1 (Gallus gallus kromozom 24, GRCg7b; efetch, 2026-12-29). YSD-R 6172353–6172374 (+) birebir;
  YSD-F 6172772–6172795 (−) bir baz farkla (primerin 21. bazı C, dizide G). Kromozom 24'te her primerin tek eşleşmesi.
  Amplikon F → R yönünde (− zincir) 443 bp (makale 444).
- Varyant: amplikonun 259. bazı = XM_417929.6'nın 890. bazı (makaledeki "c.890" transkript numarasıyla uyuşuyor; CDS'e
  göre c.813). XM'de A, genomda G; SduI yerinin (GDGCHC) ilk bazı. Veri tabanı dizisi G tipi (kesilir): 263 + 180
  (makale 263 + 181). A tipi yalnız bu baz G → A yapılarak üretildi: 443, kesilmez. İkisi `deneylerde_kullan: false`.
- `config/enzymes.yaml` `elle_secilebilir`: SduI (GDGCHC, G_DGCH^C; Bio.Restriction). GA 10 enzimle kalır. Metilasyon TODO.
- `config/ladders.yaml`: "Takara DL2000 (2000-100 arası)" 2000, 1000, 750, 500, 250, 100. Takara sayfaları açılamadı;
  değerler kullanıcıdan, doğrulanmadı (TODO: Merve).
- Not: bu çalışmada geçici bir betikte `Bio.SeqIO` çağrılınca Windows Uygulama Denetimi `Bio.Align._aligncore` DLL'ini
  engelledi. Proje bu modülleri kullanmıyor (uygulama ve testler yüklemiyor); güvenlik ayarlarına dokunulmadı.
- Testler: `tests/test_exhibition_bco2.py` (4); menü testi `test_ui_tab4.py` (merdiven listesi 7 → 8).

## Modül 4: merdiven eşlemesi sergi için güvenli hale getirildi (dal: `arayuz-lila`)

- Sorun: bco2_tam.png + Takara DL2000'de model merdivende silik bir lekeyi bant saydı (y 66.31, göreli yoğunluk 0.03),
  100 bp bandını kaçırdı. Sayılar tesadüfen 6 = 6 olduğu için otomatik eşleme bir satır kaydı; ekran yine yeşil
  "Kalibrasyon yapıldı" gösterdi. Hesaplama, model, eşikler, eşleme kuralı ve puanlama DEĞİŞMEDİ.
- Uyarı (yalnız gösterim): otomatik eşlemede merdiven şeridindeki bir bandın alanı en parlak merdiven bandının
  `calibration.faint_ladder_band_frac` (config/image.yaml, 0.10; model tercihi) katından azsa yeşil kutu yerine
  turuncu "Merdiven otomatik eşlendi ama bir bant çok silik, eşlemeyi kontrol et." çıkar. Eşleme değiştirilmez.
  Çıktığı yerler: bco2_tam ve pbad24_sol_kirpilmis (ikisi de kayıtlı eşleme olmadan, merdiven ve şerit elle seçilip
  otomatik eşlenince). Çıkmadığı yerler: pBAD24 / uyumlu / sorunlu örnekleri, 1_Thermo (merdiven seçili değil),
  pHAPE BamHI, pHAPE HindIII, VDR (sayılar farklı: otomatik eşleme yapılmıyor), kayıtlı eşlemeyle açılan 5 sergi jeli.
- Merdiven etiketi (yalnız çizim, `analysis.label_ladder`): işaretli jelde her merdiven bandının yanına kalibrasyonda
  kullanılan bp; eşlenmeyen banda çizgi (–). Model girdisi ve ölçümler değişmez.
- Kayıtlı eşlemeler: `config/sergi_jelleri.yaml` + `digesttwin/image/exhibit.py`. Dosyanın SHA-256'sı listedeyse ilk
  açılışta merdiven adı, merdiven şeridi, "Bantlar koyu renkli" kutusu ve elle eşleme tablosu doldurulur; kullanıcı
  hepsini değiştirebilir. Eşleme y'ye göre en yakın BULUNAN banda (en fazla 5 px); karşılığı yoksa atlanır ve ekranda
  yazılır; bant eklenmez. Dosyada puan, beklenen bant, DNA veya enzim yok.
- SHA-256: kullanıcının verdiği 5 değer bu bilgisayardaki hiçbir dosyayla eşleşmedi. Aynı adlı dosyalarda (İndirilenler)
  uygulamanın bulduğu merdiven y değerleri verilen listelerle birebir aynıydı; listeye önce bu dosyaların SHA-256'sı,
  sonra kullanıcının değeri (doğrulanmadı) yazıldı.
- pbad24_kirpilmis.png (sağ yarı) = pBAD24 hazır örneğinin görüntüsü (ilosvai2023_fig7_kirpilmis.png, aynı SHA-256).
  Eşleme 12 bant, 10000…750 sırayla: 131.28→10000, 167.68→8000, 226.83→6000, 268.30→5000, 326.54→4000, 366.03→3500,
  414.04→3000, 466.68→2500, 536.08→2000, 622.59→1500, 734.98→1000, 806.01→750. Sol yarının kullanıcı eşlemesiyle her
  bant ~6 px sabit kaymayla örtüşüyor (sol yarıdaki 606.51 ve 713.65 lekeleri sağda bulunmadı); tutarlı.
- Takara DL2000 kaynağı: Takara Bio 3427A veri sayfası (100, 250, 500, 750, 1000, 2000 bp), kullanıcı doğruladı;
  TODO kaldırıldı. `test_exhibition_bco2.py::test_takara_dl2000_ladder_values` kaynak denetimi buna göre değişti.
- Kontrol (ekran yolu, AppTest; kayıtlı eşlemeyle): pBAD24 sol Şerit 2 HindIII+VspI 100.0 (2/0/0), pHAPE HindIII
  Şerit 2 99.2 (9/1/0), pHAPE BamHI Şerit 2 52.6 (11/3/3), VDR Şerit 9 b tipi BsmI 100.0 (1/0/0), BCO2 Şerit 3 A tipi
  SduI 81.3 (1/0/0); atlanan değer yok. Örnekler 100 / 100 / 74.0; GA değişmedi.
- Testler: `tests/test_exhibit_gels.py` (10; görüntü isteyen 2 test görüntü yoksa atlanır).

## İnsan AKR1C3 AleI (rs12529 C/G) gerçek jel verileri, 5. sergi deneyi (dal: `arayuz-lila`)

- Kaynak: Shaon vd., 2025, PLoS ONE, DOI 10.1371/journal.pone.0318079, Şekil 1 ve S1 ham jel. Hesaplama, model, eşik,
  puan değişmedi.
- Dizi: NCBI NC_000010.11 (GRCh38.p14, kromozom 10; efetch 4500001–5600000, 2026-12-30). F 5094273–5094293 (+) ve
  R 5094702–5094722 (−) birebir. Ürün 5094273–5094722, + zincir, 450 bp (makale 450). Ürün AKR1C3 geninin içinde
  (NCBI Gene 8644: 5048781–5107686). AKR1C1, AKR1C2 ve AKR1C4 de indirilen bölgede; ≤3 uyumsuzlukla başka F eşleşmesi
  yok, R'nin tek başka eşleşmesi 5134935 (+, 3 uyumsuzluk, gen dışı, karşısında F yok). Kromozomun geri kalanı ve
  başka kromozomlar aranmadı.
- Varyant: rs12529 = NC_000010.11:g.5094459 (dbSNP, referans C), ürünün 187. bazı, AleI yerinin (CACNNNNGTG) 3. bazı.
  Veri tabanı dizisi C tipi: AleI 189 + 261 (makale 261 + 189). G tipi yalnız bu baz C → G yapılarak üretildi: 450,
  kesilmez. İkisi doğrusal, `deneylerde_kullan: false`.
- `config/enzymes.yaml` `elle_secilebilir`: AleI (CACNNNNGTG; Bio.Restriction; makalede AleI-v2). GA 10 enzimle kalır.
  Metilasyon TODO.
- `config/ladders.yaml`: "100 bp merdiven, markası yazılmamış (1000-100 arası)" 1000…100. Makale markayı belirtmiyor;
  Şekil 1'de yalnızca 700, 500 ve 100 yazılı, diğer boylar 100 bp aralığından çıkarıldı.
- `config/sergi_jelleri.yaml`: akr1c3_ham.png (1215×680, SHA-256 bu bilgisayardaki dosyadan), Şerit 1, koyu değil,
  9 bant 900…100 (248.46…380.00). Uygulama Şerit 1'de tam bu 9 bandı buluyor; 1000 bp bandı bulunmadı, eklenmedi.
- Kontrol: önceki puanlar 100 / 99.2 / 52.6 / 100 / 81.3, örnekler 100 / 100 / 74.0 değişmedi.
- Testler: `tests/test_exhibition_akr1c3.py` (5), `test_exhibit_gels.py` (+1 görüntü testi; görüntü yoksa atlanır),
  menü testi `test_ui_tab4.py` (merdiven listesi 8 → 9).

## Sergi öncesi 4 arayüz düzeltmesi (dal: `arayuz-lila`)

- Hesaplama, model, eşikler, %10 boy toleransı ve puanlama değişmedi.
- 2. sekme çökmesi: katalogdaki 10 enzimin hiçbiri DNA'yı kesmiyorsa (ör. AKR1C3 ürünü) tam arama `results[0]`'da
  IndexError veriyordu; GA ve rastgele arama ise kesmeyen bir enzimi "en iyi" diye döndürüyordu. Şimdi üç yol da
  (`run_ga`, `random_search`, `exhaustive_search`) ve `compare_methods` başta `require_a_cut` ile denetler ve yeni
  `NoCuttingEnzymeError` verir. En az bir enzim kesiyorsa hiçbir şey değişmez. Ekran sonuç kartında sakin bilgi
  kutusu gösterir ("Katalogdaki 10 enzimin hiçbiri bu DNA'yı kesmiyor; …"), önceki DNA'nın sonucunu siler; düğme
  çökmez. Kayıtlı 12 dizi, k = 1, 2, 3: öneri var: λ, pUC19, pBR322, pBAD24, TSP, pHAPE; öneri yok (bilgi kutusu):
  VDR ×2, BCO2 ×2, AKR1C3 ×2. Hiçbirinde çökme yok.
- `test_ga_baselines.py::test_ga_catalog_of_one_enzyme_and_k_larger_than_catalog`: tek enzimlik katalog EcoRI'ydi ve
  EcoRI test dizisini hiç kesmiyordu (GA onu yine de öneriyordu). Testin amacı (k > katalog → k = 1) kesen BamHI ile
  korundu; EcoRI tek başına artık `NoCuttingEnzymeError` veriyor (aynı testte denetleniyor).
- 4. sekme merdiven sayıları: sık bantlarda etiketler aşağı kaydırılıyor (en az bir yazı satırı arayla; alt kenarda
  yukarı), kaydırılanlar ince çizgiyle banda bağlanıyor (`analysis.spread_labels`). Yalnız çizim.
- 3. sekme merdiven adı: `config/ladders.yaml`'a isteğe bağlı `kisa_ad`; sanal jel merdiven şeridinde kısa adı yazar,
  menü tam adı korur. Yarım kalan 5 ad: "100 bp merdiven", "NEB 1 kb Plus (N0550)", "Invitrogen 1 Kb Plus",
  "GeneRuler 1 kb (SM0311)", "λ DNA/HindIII".
- 4. sekme bilgi yazısı: "Model, merdivenin 10 bandından 9'unu buldu; eşleme elle yapıldı / kayıtlı eşleme
  kullanıldı (… bp)." Kayıtlı eşlemedeki "eşleme yok" satırları bilerek bırakıldığı için artık eşlemeyi eksik
  saydırmıyor: önceden VDR, pBAD24 sol gibi jellerde kalibrasyon yapılmış olsa da kırmızı "eşlemeyi yapın" uyarısı
  çıkabiliyordu. Elle eşlemede eski kural aynı (eksik satır → kırmızı uyarı).
- Kontrol: 100 / 99.2 / 52.6 / 100 / 81.3; örnekler 100 / 100 / 74.0; GA EcoRI 0.40, XbaI+EcoRI 0.95, 175.
- Testler: `tests/test_ga_no_cut.py` (6), `test_exhibit_gels.py` (+2), `test_ladders.py` (+1), `test_examples.py`
  (yazı güncellendi, +1 denetim), `test_ga_baselines.py` (yukarıdaki değişiklik).

## Modül 4 tablo seçimleri ilk seferde kalıyor; lambda jeli kayıtlı eşlemesi (dal: `arayuz-lila`)

- Hata: elle eşleme tablosunda (ve aynı yardımcıyı kullanan Şeritler / Bantlar tablolarında) her iki seçimden biri
  kayboluyordu. Neden: `_editor` tablonun widget anahtarını tablonun İÇERİĞİNDEN hesaplıyordu. Her seçim içeriği,
  dolayısıyla anahtarı değiştiriyordu; Streamlit yeni anahtarı yeni, boş bir tablo sayıyordu ve tarayıcının ekrandaki
  (eski anahtarlı) tabloya gönderdiği sonraki seçim yok sayılıyordu. "Elle eşle" kutusu veya taban değişmiyordu.
- Düzeltme (yalnız arayüz): anahtar ve tabloya verilen veri, tablo ekrandayken sabit; seçimleri Streamlit kendi
  tutar. Yeni anahtar yalnız widget durumu yoksa yapılır: yeni tablo (fotoğraf, merdiven, merdiven şeridi veya ayar
  değişti, sıfırlama aynen kalır) ya da modülden çıkıp dönünce (düzeltmeler kayıtlı satırlardan geri gelir). Üç tablo
  da aynı yolu kullanır. Bilinen küçük etki: Bantlar tablosuna yeni eklenen satırın "Manuel" kutusu, modülden çıkıp
  dönene kadar boş görünür (bant yine manuel sayılır).
- `config/sergi_jelleri.yaml`: lambda_tam.png (772×1016), N0550, Şerit 10, bantlar koyu, 16 bant 10000…400. Kaynak:
  Western Washington University, Biol/Chem 475 ders notu (2007), s. 6; kullanım izni yazmıyor, görüntü depoda değil.
  Jelde NEB 2-Log kullanılmış; 2-Log bant listesi N0550 ile kaynaktan karşılaştırılamadı (NEB sayfası 403). Eşlemede
  kullanılan 16 değer N0550 listesinin 10000–400 aralığındaki ardışık 16 bandıdır. TODO: Merve.
- Kontrol: 100 / 99.2 / 52.6 / 100 / 81.3; örnekler 100 / 100 / 74.0; GA değişmedi.
- Testler: `tests/test_table_edits.py` (5; Streamlit'in widget davranışını taklit eden sahte nesneyle 16 ardışık
  seçim), `test_exhibit_gels.py` (+2; görüntü testi görüntü yoksa atlanır).

## pbad24_kirpilmis.png kayıtlı merdiven eşlemesi (dal: `arayuz-lila`)

- Kontrol: dosya 4. sekmeye yüklenince kayıtlı eşleme gelmiyordu (listede yoktu; merdiven seçili gelmiyordu).
- `config/sergi_jelleri.yaml`: pbad24_kirpilmis.png (SHA-256 bu bilgisayardaki dosyadan), SM0311, Şerit 1, koyu değil,
  12 bant 10000…750 (örneğin eşlemesiyle aynı). Bu dosya başlangıç sayfasındaki "Gerçek deney (pBAD24)" örneğinin
  görüntüsüdür (aynı SHA-256). Örneğin ekranı değişmesin diye `ui/tab4.py` kayıtlı ayarları hazır örnek açıkken
  uygulamaz; kullanıcı dosyayı kendisi yükleyince uygular.
- Kontrol: Şerit 2, pBAD24 halkasal, HindIII+VspI 100.0 (2/0/0); yalnız HindIII 0.0 (0/1/2). 6 sergi dosyasında
  (pbad24_kirpilmis, pbad24_sol, pHAPE HindIII, pHAPE BamHI, VDR, BCO2) kayıtlı eşleme geliyor, kırmızı uyarı yok.
  Eski puanlar 100 / 99.2 / 52.6 / 100 / 81.3; örnekler 100 / 100 / 74.0; GA değişmedi.
- Testler: `test_exhibit_gels.py` (+2; görüntü testi görüntü yoksa atlanır). Örneğin kendi ayarlarını koruduğunu
  mevcut `test_examples.py::test_pbad24_module_04_calm_note_and_red_warning_when_the_mapping_is_emptied` denetliyor.

## Arayüz sadeleştirme: ekran sade, rapor ayrıntılı (dal: `arayuz-sade`, `arayuz-lila` e785397'den)

- İlke: kaldırılan bölümlerin hesap kodu silinmedi, yalnızca ekrandan kalktı; ayrıntılar rapora taşındı. Renk, yazı
  tipi ve tasarım değişmedi. Uyarı ve hata mesajları duruyor.
- Başlangıç: "Örnek deneyler" ve "Bu uygulama hakkında" kalktı; karşılama, 5 adım, "Yeni deney başlat" duruyor.
  Örnekler `ui/examples.py` içinde aynen duruyor ve testlerde çalıştırılıyor (artık 1. sekmeyle uyumlu: metin girişi,
  DNA kaynağı "bilinmiyor"; sentetik demo DNA'sı ekranda ve raporda yine "sentetik" etiketli).
- 1. sekme: girdi yalnız "Metin yapıştır" ve "FASTA dosyası yükle"; DNA kaynağı seçimi kalktı (değer sabit
  "bilinmiyor"); "Plazmitler halkasal, PCR ürünleri doğrusaldır." ipucu; "(katalog dışı)" ve uzun açıklama kalktı
  (enzimler aynen seçilebilir); harita ve CSV indirme ekrandan kalktı; DNA özeti ile kesim/parça tabloları kart.
- 2. sekme: yöntem karşılaştırması, nesil grafiği, CSV ve yöntem notu ekrandan kalktı; "Puan karnesi" ve "Alternatif en
  iyi 5 kombinasyon" kart; önerinin altında o çalıştırmanın sayılarıyla tek satır ("175 kombinasyonun 66'sı denenerek
  bulundu; tam aramayla doğrulandı." — optimuma fark 0 değilse "doğrulandı" yazmaz, farkı yazar); 10 enzim listeleniyor.
- 3. sekme: şerit sırası/adları, görünüm ayarları, ayrıntılı tablolar, diğer indirmeler ve yöntem notu kalktı;
  merdiven ve şerit seçimi, sanal jel ("SİMÜLASYON" yazısı) ve PNG indirme duruyor.
- 4. sekme: bant tablosu ve "Yapay zekânın gördüğü" (maske) kart; kalibrasyon grafiği, orijinal/işlenmiş görüntü,
  indirmeler, yöntem notu, "Etiket dosyası" ve "Sentetik örnek üret" ekrandan kalktı. "Düzeltme ve gelişmiş ayarlar"
  "Ayarlar" düğmesinin arkasında (içindekiler aynen çalışıyor); elle eşleme isteyen uyarılar bu düğmeyi gösteriyor;
  fotoğraf "Fotoğrafı değiştir" düğmesiyle değiştiriliyor.
- 5. sekme: tolerans ayarı kalktı (±%10 sabit, config/fuzzy.yaml); puan, eşleştirme tablosu, olası nedenler ve "Uyum
  puanı deneyin doğruluk olasılığı değildir" duruyor; "Notlar" metin kutusu; "Raporu indir (PDF)" ve "(HTML)".
- Rapor (`digesttwin/compare/report.py`): kapak (DigestTwin, tarih, Merve Sude Kaya · Sümeyye Melek Yılmaz); sıra:
  DNA bilgisi (GC dahil), restriksiyon haritası, kesimler/parçalar; GA sonucu (arama satırı), puan karnesi, yöntem
  karşılaştırması, nesil grafiği; sanal jel; orijinal ve işlenmiş görüntü, işaretli jel (merdiven bp etiketleri),
  maske, bant tablosu, kalibrasyon (grafik); beklenen parçalar, uyum puanı, eşleştirme, olası nedenler; notlar;
  kısa yöntemler; sınırlılıklar; veri kaynağı, parametreler, kaynaklar, teknik ayrıntılar. Çalıştırılmamış adım
  "Bu adım çalıştırılmadı" der. Notlar satır satır, kaçışlanarak yazılır. Puan ve bant tablosu ekrandaki nesnelerin
  aynısından gelir.
- PDF: hiçbir Python PDF kütüphanesi kurulu değil (weasyprint, xhtml2pdf, reportlab, fpdf, pdfkit, fitz yok); yeni
  paket kurulmadı. `ui/pdf_export.py` bilgisayardaki Microsoft Edge'in başsız yazdırmasını (`--headless --print-to-pdf`,
  geçici profil) kullanır; rapor HTML'i yalnız gömülü görüntü ve satır içi CSS içerdiği için internet gerekmez. PDF
  düğmeye basınca üretilir (birkaç saniye) ve rapor değişmedikçe yeniden üretilmez. Edge yoksa düğme yerine neden
  yazılır; HTML indirme her durumda var.
- Kontrol: 100 / 99.2 / 52.6 / 100 / 81.3; pBAD24 sağ Şerit 2 = 100, yalnız HindIII = 0; altı sergi jelinde kayıtlı
  eşleme geliyor; örnekler 100 / 100 / 74.0; GA EcoRI 0.40, XbaI+EcoRI 0.95 (175). pBAD24 FASTA (halkasal,
  HindIII+VspI) → 3406 + 1136.
- Testler: yeni `tests/test_ui_sade.py` (7). Kaldırılan öğelere dayanan arayüz testleri güncellendi (hesap testleri
  değişmedi); demo/örnek/sentetik görüntü artık `tests/nav.py` yardımcılarıyla oturuma konuyor. Kaldırılan test:
  `test_example_asks_before_deleting_session_data` (onay penceresi başlangıçtaki örnek düğmeleriyle birlikte kalktı).
- Bilinen etki: kayıtlı λ referansının "cI857ind1 Sam7" notu artık 1. sekmede görünmüyor (kayıtlı referans girişi
  kalktı); not kayıt dosyasında duruyor.

## 2026-12-31 — Belgeler ve ortak ekip bilgisi (dal: belgeler-ortak)

- README yeniden yazıldı: tanıtım, beş adım ve yöntemler (kural sayıları dosyadan: 11 uzman kuralı, 8 bulanık
  kural), sonuçlar (ekibin verdiği sayılar; AKR1C3 ve lambda başarısız, sergiye alınmadı), sınırlılıklar, kurulum
  (V16.1 model dosyası depoda yok, PDF için Microsoft Edge), testler, deney betikleri, klasör yapısı, veri/görsel
  kaynakları ve lisansları, telif.
- docs/DEMO.md sade ekrana göre: pBAD24 FASTA ile 5 adım, ardından VDR Şerit 7 kanıtı (b tipi 0, B tipi 99,8).
- Ekip bilgisi ortaklaştırıldı (CLAUDE.md dahil, Melek onayıyla): tek kişiye ait "kontrol / TODO / bekleniyor"
  metinleri "DigestTwin ekibi" / "ekip" oldu. Yalnız metin değişti; hesap, model, eşik ve puanlama aynı.
- Testler: 563 geçti (DIGESTTWIN_SERGI_DIR ile). Kontrol puanları 100 / 99,2 / 52,6 / 100 / 81,3.

## 2026-12-31 — Belge kaynakları ve deney sonuçları (dal: belgeler-kaynak)

- README: "Deney jelleri" tablosu (pBAD24, pHAPE, VDR, BCO2, AKR1C3, lambda kaynakları ve lisansları; TODO kaldırıldı),
  restriksiyon haritasının raporda olduğu notu, Sonuçlar'dan docs/DENEY_SONUCLARI.md bağlantısı.
- Yeni docs/DENEY_SONUCLARI.md: ekibin elle test kayıtları (28–31 Aralık 2026), şerit puanları, özet, yanlış
  DNA/enzim kontrolleri. Ortalamalar şerit puanlarından yeniden hesaplandı ve ekibin değerleriyle tuttu.
- docs/DEMO.md güncel ekrana göre: Sıfırla üst menüde, harita raporda, göç formülü ekranda değil (raporda ve
  Parametreler JSON'da), 5. adım bölüm adları.

## 2027-01-02 — Arayüz siyah: onaylı örnek siteye göre yeni görünüm (dal: arayuz-siyah, main efe1f0a'dan)

- Yalnız arayüz değişti; hesap, model, eşikler, ±%10 tolerans, puanlama, kayıtlı merdiven eşlemeleri, oturum
  davranışı ve geçersiz kılma kuralları aynı. Düğme ve giriş anahtarları korundu.
- Tema: koyu (#0b0914, vurgu #c2a5ff), stil tek yerde (`ui/theme.py`), Manrope yazı tipi `ui/assets` içinde (OFL,
  internetsiz), sabit ve opak üst menü (✓ mantığı aynı), üç sütunlu alt bölüm.
- Başlangıç: DNA görselli giriş (yavaş salınım, fareyi izler), 5 adım + "Örnek görünüm" ön izlemeleri, altta dönen
  DNA (canvas; ekran dışında ve "hareketi azalt"ta durur).
- Sekmeler: her sayfada tek vurgulu sonuç alanı ve ince çizgili sade tablolar. 1: parça boyları + oranlı çubuk, kesim
  ve parça tabloları, DNA özeti. 2: öneri + puan, puan karnesi, en iyi 5. 3: HTML sanal jel (bantlar mevcut göç
  modelinin konumlarına kuyudan iner), varsayılan merdiven (jel henüz yoksa). 4: işaretli jel, bant tablosu
  (merdiven satırları sonda, merdiven bandında eşlenen boy). 5: büyük puan ("100" / "99,2"), beklenen şerit ile
  fotoğraftan kesilen şerit yan yana; beklenen bantlar mevcut kalibrasyonun tersiyle (bp_at, ikiye bölme) yerleşir,
  eşleşenler çizgiyle bağlı, eksik/fazla ayrı işaretli.
- Küçük düzeltmeler: "Hiçbir kural tetiklenmedi" yerine "Bilinen bir neden bulunamadı. DNA'yı ve enzimi kontrol
  edin." (yalnız gösterim; kural motoru sabiti aynı). Yeni jel fotoğrafında notlar doluysa uyarı + "Notu temizle"
  (kendiliğinden silinmez). Teknik metinler sadeleşti ("01'de", "Modül 01 sonucu:", "DNA kaynağı (01)").
- Rapor (beyaz kaldı): ayrı kapak sayfası, bant tablosunda merdiven adı bir kez, Evet/Hayır, başlık ve görsel aynı
  sayfada.
- Testler: arayüz testleri yeni ekrana göre güncellendi (tablolar HTML: `tests/nav.py` `screen_table`,
  `fragment_lengths`, `gel4_counts`); hesap testleri değişmedi. Yeni: not uyarısı testi, rapor kapak/Evet-Hayır testi.
- Kontrol: 100 / 99,2 / 52,6 / 100 / 81,3; pBAD24 sağ Şerit 2 = 100; VDR Şerit 7 yanlış DNA 0, doğru DNA 99,8;
  BCO2 Şerit 8 0 / 74,1; GA pBAD24 0,40, pHAPE 0,90. 1366 ve 1920 genişlikte altı sayfada yatay taşma yok; dış
  istek yok.

### Arayüz kusur düzeltmeleri (arayuz-siyah, 2027-01-02) — yalnız görünüm

- Sayfa değişince (menü, alt bağlantılar, Geri/İleri, başlangıç düğmeleri) yeni sayfa en üstten açılır; aynı sayfada
  ayar değişince ya da analiz bitince kaydırma yeri korunur. Logo Başlangıç'ı açar; girdi ve sonuçlar silinmez.
- Başlangıç: DNA görselinin sol kenarı koyu zemine yumuşak geçer (maske); "DIGESTTWIN" (marka adına Türkçe büyük harf
  uygulanmaz); "Tasarla" ön izlemesinde küçük parçaların boyu altta yazılır (180 · 432 bp).
- DNA ve enzimler: enzim listesi iç kaydırmasız; seçili enzim etiketleri koyu yazılı; tek ana düğme "Enzim
  kombinasyonuna geç", "Sanal jele geç" ikincil.
- Sanal jel: merdiven seçim kutusu genişledi (ad kesilmez); yakın bant etiketleri aralanır (bantlar yerinde kalır).
- Gerçek jel: işaretli jel ve maske kutu genişliğinde, oran korunur, ekrana sığar ve ortalanır. Bant tablosu şerit
  başına tek satır (Şerit | Bant sayısı | Boylar; ölçülemeyen bant sayılır); merdiven satırları, olasılık eşiği, piksel
  oranı, gri ton notu ve piksel boyutu yalnız raporda ("Teknik ayrıntılar"). Kısa jel ve maske açıklamaları.
- Karşılaştırma: beklenen ve gerçek şerit aynı boyda; beklenen bantlar beyaz-mor; bp yazıları büyük; yakın etiketler
  aralanıp ince çizgiyle bandına bağlanır (bant yerleri değişmez); eşleşen/eksik/fazla sayıları büyüdü.
- Testler: `tests/test_ui_tab4.py` bant tablosu yardımcı fonksiyonu yeni tek satırlık tabloya göre güncellendi (merdiven
  satırı ekrandan kalktı); yeni test: şerit başına tek satır. Hesap testleri değişmedi. 566 test geçti.
- Kontrol: 100 / 99,2 / 52,6 / 100 / 81,3; pBAD24 sağ Şerit 2 = 100; VDR Şerit 7 0 / 99,8; BCO2 Şerit 8 0 / 74,1;
  GA 0,40 / 0,90. Altı sergi jeliyle 1366 ve 1920 genişlikte tarayıcıda bakıldı: yatay taşma yok, dış istek yok.

### Son arayüz düzeltmeleri (arayuz-siyah, 2027-01-02) — yalnız görünüm ve metin

- DNA ve enzimler: 6'dan fazla parçada büyük yazı "N parça", altında aynı boylar gruplu liste ("500 × 5"); çubuğun
  "Küçük parçalar" satırı bu durumda gösterilmez.
- Enzim kombinasyonu: "4 parça, hepsi görünür" / "N parça, M tanesi görünür".
- Sanal jel: bantlar beyaz-mor (turuncu kalktı), merdiven soluk mor; aynı boydaki parçalar "500 bp × 5"; şerit adları
  "Seçimin: …" ve "Öneri: …" (seçim kutusunda da; anahtarlar aynı); kayan etiketler ince çizgiyle bandına bağlanır,
  bant yerleri değişmez; kısa sarı not, uzun sınırlılık metni raporda.
- Gerçek jel: doygun bant uyarısı kısa ("N bant fotoğrafta çok parlak; …", sayı analizden); 'Doygun' sütunu ifadesi
  yalnız raporda. Kayıtlı eşleme ve bulunan merdiven bantları tek kutuda.
- Karşılaştırma: kural çıkmadığında metin duruma göre (en az bir eşleşme: "Kalan fark için bilinen bir neden
  bulunamadı. …"; hiç eşleşme yok: "Bilinen bir neden bulunamadı. …"); bu iki durumda kutu nötr, yeşil yalnız fark
  yokken. Ekran ve rapor aynı metni kullanır (`report.expert_message`). K8a ekranda kısa, kural kodu/sınırlılık/kaynak
  raporda.
- Belgeler: README adım adları ekranla aynı; DEMO.md yeni ekrana göre (düğme ve bölüm adları).
- Testler: `tests/test_ui_tab3.py` kısa sarı notu, `tests/test_exhibit_gels.py` tek birleşik kutuyu denetler (arayüz
  metni değiştiği için). Hesap testleri değişmedi. 566 test geçti.
- Kontrol: 100 / 99,2 / 52,6 / 100 / 81,3; pBAD24 sağ Şerit 2 = 100; VDR Şerit 7 0 / 99,8; BCO2 Şerit 8 0 / 74,1;
  GA 0,40 / 0,90. pBAD24, pHAPE HindIII ve pHAPE BamHI ile 5 sekme 1366 ve 1920'de açıldı; yatay taşma yok, dış istek
  yok; üç PDF rapor indirilip kontrol edildi.
