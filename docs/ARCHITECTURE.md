# DigestTwin Mimarisi

## Katmanlar

| Katman | Klasör | Görev | Kural |
|---|---|---|---|
| Hesaplama | `digesttwin/` | Bütün bilimsel hesaplar: dizi okuma, kesim, GA, jel modeli, görüntü analizi, karşılaştırma | `streamlit` import etmez; saf Python, test edilebilir |
| Arayüz | `ui/` (Aşama 1'de) + `app.py` | Girdi alma, sonuç gösterme, oturum durumu | Hesap yapmaz; `digesttwin/` fonksiyonlarını çağırır |
| Ayarlar | `config/*.yaml` | Enzim kataloğu, merdivenler, fitness, bulanık küme, kurallar | Biyolojik değerlerin `source` alanı vardır; kod içine gömülmez |
| Veri | `data/` | `sequences/`, `gels/`, `demo/` | Demo verileri "gerçek", "referans" veya "sentetik" diye etiketlenir |
| Çıktı | `results/` | Deney CSV'leri ve şekiller | CSV'ler depoda kalır; `results/tmp/` yok sayılır |

Hata sınıfları `digesttwin/exceptions.py` içindedir (`DigestTwinError` → `SequenceError`, `EnzymeError`, `ConfigError`). Arayüz bu hataları yakalayıp Türkçe mesajı gösterir.

## Modüller arası veri akışı

```
 FASTA/metin ──► [1] DNA ve Enzim Analizi ──► parçalar (bp), kesim konumları
 enzymes.yaml ─┘        │                          │
                        ▼                          ▼
              [2] AI Enzim Optimizasyonu   [3] Sanal Jel (d = a − b·log10(bp))
              (fitness.yaml, seed)          (ladders.yaml) ──► beklenen bantlar
              ──► önerilen enzim seti ──► [1]           │
                                                       ▼
 jel fotoğrafı ──► [4] Gerçek Jel Analizi ──► gözlenen bantlar (bp, kalibrasyon aralığı)
                                                       │
                                                       ▼
                   [5] Karşılaştırma: Macar eşleştirme ► bulanık uyum puanı (fuzzy.yaml)
                       ► uzman sistem "olası açıklama" (expert_rules.yaml) ► rapor
```

## Kesim konumu kuralı

Bütün modüllerde, tablolarda, CSV'lerde ve ileride dış araçlarla (ör. NEBcutter) yapılacak karşılaştırmalarda aynı tanım kullanılır:

- **i = kesimden önceki son baz (1 tabanlı, üst iplik).** Kesim, üst iplikte i. ve i+1. baz arasındadır.
- Kodda `CutSite.position = i` (`digesttwin/models.py`). Arayüzde sütun adı: "Kesimden önceki son baz (1 tabanlı)"; yanında "Kesim (bazlar arası)" = `i | i+1`.
- **Biopython ilişkisi:** `Bio.Restriction` `search()` aynı kesim için **i+1** döndürür (kesimden sonraki ilk baz). `digest.py` bu yüzden `i = search() − 1` kullanır. Doğrulama: `tests/test_restriction_convention.py`.
- Doğrusal DNA: 1 ≤ i ≤ uzunluk − 1 (molekülün ucuna düşen kesim, kesim değildir). Halkasal DNA: 1 ≤ i ≤ uzunluk; i = uzunluk ise kesim son baz ile 1. baz arasındadır (`search()` bu durumda 1 döndürür).
- Örnek: `AATCTAGAAAAA` + XbaI (T^CTAGA): TCTAGA 3–8. bazlarda; kesim 3. ve 4. baz arasında → i = 3, `search()` = 4; parçalar 3 + 9 = 12 bp.
- Dış araçla karşılaştırırken o aracın kendi tanımı (kesimden önceki mi sonraki baz mı, 0 mı 1 tabanlı mı) belgelenmeli ve bu tanıma çevrilmelidir.

## Sonuçların geçersiz kılınması

Her sonuç, kendisini üreten girdilere (DNA, topoloji, enzim seçimi, görüntü, parametreler) bağlıdır. Bu girdilerden biri değişince ona bağlı sonuçlar geçersiz sayılır ve ekranda "Henüz hesaplanmadı" görünür. Örneğin DNA değişirse [1], [3] ve [5] geçersiz olur. Mekanizma `ui/session.py` içinde: her sonuç girdilerinin parmak iziyle (SHA-256) saklanır; parmak izi değişince sonuç ve `DEPENDENT_KEYS` sözlüğündeki bağlı anahtarlar silinir. Sonraki aşamalar kendi sonuç anahtarlarını bu sözlüğe ekler.

| Sonuç | Bağlı olduğu girdiler |
|---|---|
| `digest_result` (01) | DNA, topoloji, enzim seçimi |
| `ga_result` (02) | DNA, topoloji, katalog, fitness ayarları (k dahil), seed, deney modu |
| `gel_result` (03) | sıralı şerit içerikleri (ad, parçalar, not), merdiven, jel model ayarları ve ölçek aralığı; görünüm ayarları (parlaklık, kontrast, etiket) **hariç** |
| `realgel_result` (04) | görüntü içeriği (SHA-256), ön işleme, şerit ve bant listeleri (elle düzeltmeler dahil), merdiven, elle eşleme, kalibrasyon yöntemi (yerel interpolasyon / doğrusal / 2. derece), etiket dosyası |
| `comparison_result` (05) | beklenen kaynak (01 kesim veya GA sonucu parmak izi), `realgel` parmak izi, gözlenen şerit, tolerans; 01/GA/04 sonucu silinince birlikte silinir |

`ga_result`, hesaplandığı DNA'nın parmak izini de saklar (`ga_dna_fp`). `invalidate_dna_dependents()` her çalıştırmada (app.py ve 01 ekranı) bu izi 01'deki güncel DNA/topoloji ile karşılaştırır; farklıysa GA sonucu, 02 açılmadan da silinir.

Jel şeritlerinin kimliği kaynak sonucun parmak izini taşır (`digest:<iz>`, `ga:<iz>:best`, `ga:<iz>:alt<i>`, `ui/gel_lanes.py`). Kaynak sonuç değişir veya silinirse şerit adaylardan düşer ve jelden kaldırılır; jel yeniden hesaplanır.

Modüller arası paylaşılan girdiler bileşen anahtarı değil, kalıcı anahtarlardır (`dna_record`, `dna_circular`, `tab1_enzymes`): Streamlit çizilmeyen bileşenlerin durumunu sildiği için bileşen değerleri `restore_widget` / `remember_widget` ile kalıcı kopyadan geri yüklenir.

## Destekleyici ekranlar

Aşama 7 kısaltıldı (Melek'in kararı, 2026-12-07): Genel Bakış, Deneyler ve Bilimsel Yöntemler ekranları ile halkasal
plazmid haritası **yapılmadı**; kenar çubuğunda yalnızca 01–05 modülleri var. Yöntem notları her modülün
"Yöntem notu" bölümünde, deney sonuçları `results/` altında.

Sergi demosu: `data/demo/` (sentetik 2 000 bp dizi, `scripts/make_demo.py`, seed 0) → `digesttwin/demo.py` →
Modül 01 "Demo verisini yükle" (girdi yöntemi "Demo verisi (sentetik)"; kaynak etiketi `sentetik`).

## Deney katmanı (experiments/, Aşama 6)

`experiments/` uygulamanın parçası değildir; `digesttwin/` fonksiyonlarını çağıran bağımsız betiklerdir
(Streamlit import etmez). Ortak kurallar `experiments/common.py` içinde:

- `--seed` (varsayılan 0), `--quick`, `--out`; çıktı `results/<deney>/`.
- `params.json`: deney adı, parametreler, veri etiketi, durum, notlar ve ortam (Python, platform, paket sürümleri,
  tarih, git commit).
- Her CSV'de `veri_etiketi` sütunu; her PNG 300 dpi ve köşesinde "veri: <etiket>" damgası.
- Veri yoksa `DURUM.md` + `params.json` durum = "veri bekleniyor"; betik 0 ile çıkar.

| Betik | Girdi | Çıktı |
|---|---|---|
| `exp4_ga_scaling.py` | `experiments/catalogs/` (10/25/40), sentetik DNA (5/10/48 kb × 3 seed), kayıtlı referans FASTA | runs, summary, wilcoxon, convergence (CSV), yakınsama ve optimum oranı şekilleri |
| `exp23_gel_detection.py` | sentetik jel ızgarası (gürültü × bulanıklık); `data/gels/` gerçek + etiket | grid, summary, ısı haritaları, gürbüzlük; gerçek tablo veya `real_DURUM.md` |
| `ablation.py` | sentetik bozulmalar; sentetik jel + koşu uzunluğu çarpanı | bulanık/eşik istatistikleri, kalibrasyon ablasyonu |
| `exp1_nebcutter.py` | `data/exp1_scenarios.csv` | comparison.csv veya `DURUM.md` |
| `exp5_end_to_end.py` | `data/exp5_cases.csv` | cases.csv, vaka raporları (yoksa tek sentetik demo) |
| `make_figures.py` | `results/*` CSV'leri | `results/paper/` tablo (MD+CSV) ve şekiller; eksik girdi listesi |

Deney 1'de NEBcutter konumları, satırda belirtilen tanıma göre DigestTwin tanımına (kesimden önceki son baz,
1 tabanlı) çevrilir: `onceki_baz_1` → +0, `sonraki_baz_1` → −1; halkasalda 0 → dizi uzunluğu (birleşme noktası).
NEB harita ve "Location of Sites" satırları koordinatları `data/references/neb_harita_kesimleri.yaml`'dan alır;
NEB harita koordinatı ("üst iplikte kesim konumu") elle kontrolle `onceki_baz_1` ile aynıdır. "Location of
Sites" koordinatı tanıma dizisinin 5' ilk bazıdır; YAML'da + fst5 − 1 ile `onceki_baz_1`'e çevrilir. Haritada olmayan
enzim (`harita_listelemiyor`) "referans yok" sayılır; kesim sayısı tahmin edilmez.
