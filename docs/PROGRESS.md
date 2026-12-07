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
