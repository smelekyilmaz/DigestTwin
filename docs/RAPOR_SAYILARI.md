# Rapor sayıları (DigestTwin)

Derleme: 2026-12-08, commit `93e6516` üzerinde. **Yeni koşu yapılmadı.** Bütün değerler mevcut `config/` ve
`results/` dosyalarından okundu; her değerin yanında kaynak dosyası yazılı.

- **Türetilen değerler:** yalnızca iki yerde var, ikisi de "türetildi" diye işaretli. Deney 4'teki değerlendirme
  sayısı ve süre standart sapmaları `runs.csv` üzerinden hesaplandı. Bulanık ölçek sınırları `config/fuzzy.yaml`'dan
  kodla hesaplandı.
- **Eksik değerler:** kaydı olmayan değer için "kayıt yok" yazıldı.
- **Yuvarlama:** sayılar 3–4 ondalığa yuvarlandı; tam değerler kaynak CSV'lerde.
- **Model tercihleri:** fitness ağırlıkları, bulanık üyelik aralıkları, kural eşikleri ve kenar marjı ayarlanabilir
  model tercihleridir. Doğrulanmış bilimsel eşik değildir (CLAUDE.md).

---

## 1. Modül 02: fitness ve GA parametreleri

Kaynaklar:
- Değerler: `config/fitness.yaml`.
- Formüller: `digesttwin/optimize/fitness.py` (modül açıklaması).
- Operatörler: `digesttwin/optimize/ga.py`.

### 1.1 Fitness bileşenleri

| Bileşen | Ağırlık | Formül |
|---|---|---|
| count (görünür parça sayısı) | 0,4 | max(0, 1 − \|V − T\| / T); V = min_bp ≤ boy ≤ max_bp olan parça sayısı, T = hedef |
| separation (komşu bant ayrımı) | 0,3 | min(1, d_min / ref_log_diff); d_min = sıralı görünür parçalarda en küçük \|log10 a − log10 b\|; V ≤ 1 ise 0 |
| enzyme (az enzim) | 0,1 | 1 − (m − 1)/(k − 1), [0, 1]'e kırpılır; m = kullanılan enzim, k = max_enzymes (k = 1 ise 1) |
| range (aralık dışı ceza) | 0,2 | 1 − (N − V)/N; N = bütün parçalar |

- **Toplam:** (0,4·count + 0,3·separation + 0,1·enzyme + 0,2·range) / (0,4 + 0,3 + 0,1 + 0,2).
- **Kesim yoksa:** enzim kullanılmıyorsa veya DNA kesilmiyorsa toplam 0'dır (doğrusal DNA'da 0 kesim; halkasal DNA'da
  kesilmedi).
- **Sabitler:** görünür aralık 100–10 000 bp. Model tercihi: %0,8–2,0 agaroz jellerin etkin ayrım aralıklarının birleşimi ve NEB 1 kb
  Plus merdiveninin (100–10 000 bp) aralığıyla uyumlu (fitness.yaml `visible_range.source`: Thermo Fisher, Invitrogen
  School of Molecular Biology, "Nucleic acid electrophoresis workflow", Tablo 2 %0,8 agaroz 800–10 000 bp; Tablo 3
  %2,0 agaroz 100–2 000 bp; erişim 2026-12-08). Hedef parça
  sayısı T = 4, ref_log_diff = 0,1, max_enzymes = 3.
- **Gereksiz enzim:** hiç kesim eklemeyen enzimi içeren kombinasyon puanlanır ama önerilmez (fitness.py).
- **Sıralama:** önce yüksek fitness, sonra az enzim, sonra ad (`sort_key`).

### 1.2 Genetik algoritma (DEAP)

| Parametre | Değer | Kaynak |
|---|---|---|
| Birey kodlaması | katalog boyunda bit dizisi (1 = enzim seçili); 1 ≤ enzim ≤ k onarımı (`repair`) | ga.py |
| Başlangıç | rastgele 1..k enzim | ga.py `_random_individual` |
| Popülasyon | 30 | fitness.yaml `ga.population` |
| Nesil | 20 | `ga.generations` |
| Seçim | turnuva (`tools.selTournament`), boyut 3 | `ga.tournament_size` |
| Çaprazlama | tek noktalı (`tools.cxOnePoint`), olasılık 0,7 | `ga.cxpb` |
| Mutasyon | bit çevirme (`tools.mutFlipBit`); bireyin mutasyona girme olasılığı 0,2; bit başına 1/katalog boyutu (`indpb: null`) | `ga.mutpb`, `ga.indpb` |
| Elitizm | 2 birey | `ga.elite` |
| Seed politikası | Her koşu `seed` alır. Global `random` durumu kaydedilir, `random.seed(seed)` ile koşulur, sonra geri yüklenir (kilit altında). Aynı seed aynı sonucu verir. Rastgele arama kendi `random.Random(seed)` nesnesini kullanır. Deney modunda seed, seed+1, … şeklinde ilerler (`search.n_seeds: 10`). | ga.py, baselines.py, compare.py, fitness.yaml |
| Rastgele arama bütçesi | GA koşusunun benzersiz değerlendirme sayısı (aynı seed) | compare.py; results/exp4/params.json |
| Arayüzde tam arama sınırı | 200 000 kombinasyon | `search.exhaustive_limit_ui` |

Deney 4 duyarlılık ayarı: popülasyon 50, nesil 40 (`results/exp4/params.json` → `duyarlilik_ga`).

---

## 2. Deney 4: GA ölçeklenmesi (sentetik)

Kaynaklar: `results/exp4/summary.csv`, `wilcoxon.csv`, `runs.csv`, `params.json` (= `results/paper/tablo_deney4_*`).

**Tasarım:**
- **DNA'lar:** 9 sentetik doğrusal DNA (5 kb, 10 kb ve 48 kb; her boy için 3 seed).
- **GA seed'leri:** 0–9.
- **Kataloglar:** deney kataloğu (proje kataloğu değil). Kural: Bio.Restriction.CommOnly içinden 6 bazlık palindromik
  diziler, `random.Random(0).sample(40)`; 25'lik ve 10'luk kataloglar bu örneğin ilk 25 ve ilk 10 enzimi.
- **Koşu sayısı:** GA ve rastgele arama için senaryo başına 90 koşu (9 DNA × 10 seed). Tam arama için 9 koşu (DNA
  başına bir).
- **Toplam süre:** 946,5 s (params.json).
- **Kapsanan senaryolar:** yalnızca 10/≤3, 25/≤3 ve 40/≤5. Başka k sınırları için **kayıt yok**.

**Tam arama kombinasyon sayıları** (summary.csv `uzay`): 10/≤3 = 175; 25/≤3 = 2 625; 40/≤5 = 760 098.

### 2.1 Özet tablosu (ortalama ± SS)

| GA ayarı | Senaryo | Yöntem | n | En iyi fitness | Optimumdan fark | Optimum bulma oranı | Benzersiz değerlendirme | Uzayın %'si | Süre (s) |
|---|---|---|---|---|---|---|---|---|---|
| varsayılan | 10/≤3 | Tam arama | 9 | 0,8968 ± 0,1004 | 0 | 1,000 | 175 ± 0 | 100 | 0,0068 ± 0,0045 |
| varsayılan | 10/≤3 | GA | 90 | 0,8968 ± 0,0952 | 0 ± 0 | 1,000 | 61,06 ± 6,26 | 34,89 | 0,0174 ± 0,0046 |
| varsayılan | 10/≤3 | Rastgele arama | 90 | 0,8111 ± 0,2011 | 0,0858 ± 0,1449 | 0,544 | 61,06 ± 6,26 | 34,89 | 0,0031 ± 0,0015 |
| varsayılan | 25/≤3 | Tam arama | 9 | 0,9095 ± 0,1096 | 0 | 1,000 | 2 625 ± 0 | 100 | 0,1076 ± 0,0685 |
| varsayılan | 25/≤3 | GA | 90 | 0,8817 ± 0,1403 | 0,0277 ± 0,0794 | 0,778 | 94,07 ± 9,97 | 3,58 | 0,0227 ± 0,0059 |
| varsayılan | 25/≤3 | Rastgele arama | 90 | 0,7459 ± 0,2711 | 0,1636 ± 0,2054 | 0,289 | 94,07 ± 9,97 | 3,58 | 0,0048 ± 0,0024 |
| varsayılan | 40/≤5 | Tam arama | 9 | 0,9521 ± 0,0706 | 0 | 1,000 | 760 098 ± 0 | 100 | 51,05 ± 37,24 |
| varsayılan | 40/≤5 | GA | 90 | 0,8909 ± 0,1616 | 0,0612 ± 0,1133 | 0,589 | 113,78 ± 12,65 | 0,0150 | 0,0280 ± 0,0061 |
| varsayılan | 40/≤5 | Rastgele arama | 90 | 0,4840 ± 0,2235 | 0,4681 ± 0,1962 | 0,011 | 113,78 ± 12,65 | 0,0150 | 0,0091 ± 0,0058 |
| pop50/nesil40 | 40/≤5 | Tam arama | 9 | 0,9521 ± 0,0706 | 0 | 1,000 | 760 098 ± 0 | 100 | 51,93 ± 32,03 |
| pop50/nesil40 | 40/≤5 | GA | 90 | 0,9225 ± 0,1168 | 0,0295 ± 0,0664 | 0,700 | 246,66 ± 24,43 | 0,0325 | 0,0904 ± 0,0451 |
| pop50/nesil40 | 40/≤5 | Rastgele arama | 90 | 0,5600 ± 0,2495 | 0,3921 ± 0,2162 | 0,033 | 246,66 ± 24,43 | 0,0325 | 0,0173 ± 0,0070 |

Sütunların kaynağı:
- **summary.csv:** en iyi fitness, fark, optimum bulma oranı, uzayın %'si, ortalama değerlendirme ve ortalama süre.
- **Türetildi:** değerlendirme ve süre standart sapmaları `runs.csv`'den hesaplandı (aynı koşular).
- **Not:** süre makineye bağlıdır.

### 2.2 Wilcoxon işaretli sıra testi (GA ve rastgele arama; aynı DNA × aynı seed, aynı bütçe)

| GA ayarı | Senaryo | n çift | n test (eşitler çıkarıldı) | GA iyi | Rastgele iyi | Eşit | Fark medyan | Fark ort. | W | p | Etki r_rb | Yön |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| varsayılan | 10/≤3 | 90 | 41 | 41 | 0 | 49 | 0,0 | 0,0858 | 0,0 | 2,41 × 10⁻⁸ | 1,000 | GA > rastgele |
| varsayılan | 25/≤3 | 90 | 62 | 60 | 2 | 28 | 0,0587 | 0,1358 | 3,5 | 8,78 × 10⁻¹² | 0,996 | GA > rastgele |
| varsayılan | 40/≤5 | 90 | 89 | 89 | 0 | 1 | 0,3913 | 0,4069 | 0,0 | 2,55 × 10⁻¹⁶ | 1,000 | GA > rastgele |
| pop50/nesil40 | 40/≤5 | 90 | 87 | 87 | 0 | 3 | 0,3405 | 0,3625 | 0,0 | 5,46 × 10⁻¹⁶ | 1,000 | GA > rastgele |

Kaynak: `results/exp4/wilcoxon.csv` (r_rb = eşleştirilmiş sıra-iki serili korelasyon).

**GA ile tam arama Wilcoxon testi: kayıt yok.** Tam arama tanım gereği optimumu bulur; karşılaştırma `fark` ve
`optimum_bulma_orani` sütunlarıyla yapılır.

---

## 3. Ablasyon (sentetik; makale bulgusu değil, yöntem karşılaştırması)

Kaynaklar: `results/ablation/params.json`, `fuzzy_vs_threshold_stats.csv`, `calibration_ablation_summary.csv`
(= `results/paper/tablo_ablasyon_*`).

### 3.1 Bulanık puan ve basit eşik

**Tasarım:**
- 6 beklenen parça. Gözlenen = beklenen × (1 + N(0, %1)).
- Her bozulma türü ayrı uygulandı: eksik bant (düzey 0–4), fazla bant (düzey 0–4), sistematik % kayma (0, 2, 4, 6, 8,
  10, 12, 15, 20).
- Düzey başına 20 seed.

**Ölçütler:**
- Puanın bozulma düzeyiyle Spearman korelasyonu (ρ).
- Ayırt edilebilirlik: ortalama puanı en az 1 puan farklı olan ardışık düzey çiftlerinin oranı.
- Puan aralığı.

**Basit eşik** (`config/fuzzy.yaml` → `simple_threshold`):
- Eşleşme ≥ 0,9, hata ≤ %5 ve fazla bant ≤ 1 ise puan 100.
- Yoksa eşleşme ≥ 0,6 ve hata ≤ %10 ise puan 50.
- Diğer durumlarda puan 0.

| Bozulma | Yöntem | Spearman ρ | p | Ayırt edilebilir ardışık düzey oranı | Puan aralığı | Düzey ortalamaları |
|---|---|---|---|---|---|---|
| eksik bant | Bulanık mantık | −1,000 | 0,0 (kayıttaki değer) | 1,000 | 100,0 | 100,0; 70,9; 42,9; 17,8; 0,0 |
| eksik bant | Basit eşik | −0,949 | 8,46 × 10⁻⁵¹ | 0,500 | 100,0 | 100,0; 50,0; 50,0; 0,0; 0,0 |
| fazla bant | Bulanık mantık | −0,872 | 3,52 × 10⁻³² | 0,500 | 57,07 | 100,0; 74,0; 74,0; 42,9; 42,9 |
| fazla bant | Basit eşik | −0,866 | 2,92 × 10⁻³¹ | 0,250 | 50,0 | 100,0; 100,0; 50,0; 50,0; 50,0 |
| % kayma | Bulanık mantık | −0,961 | 1,45 × 10⁻¹⁰¹ | 0,625 | 100,0 | 100,0; 99,8; 83,3; 74,1; 68,9; 22,9; 0,0; 0,0; 0,9 |
| % kayma | Basit eşik | −0,937 | 5,22 × 10⁻⁸³ | 0,375 | 100,0 | 100,0; 100,0; 100,0; 50,0; 50,0; 15,0; 0,0; 0,0; 0,0 |

### 3.2 Kalibrasyonlu ve kalibrasyonsuz bp tahmini

**Tasarım:**
- Sentetik jeller (test merdiveni) dikeyde koşu faktörü f ile sıkıştırıldı; 10 seed.
- Kalibrasyonlu: merdiven uyumu (Modül 04).
- Kalibrasyonsuz: d = y / görüntü yüksekliği, fitness.yaml görünür aralığıyla eşlendi.
- Ölçüt: mutlak % bp hatası (ortalama ve medyan).

| Koşu faktörü f | n bant | Kalibrasyonlu ort. / medyan \|%\| | Kalibrasyonsuz ort. / medyan \|%\| |
|---|---|---|---|
| 0,8 | 119 | 0,023 / 0,020 | 72,87 / 69,02 |
| 0,9 | 119 | 0,025 / 0,017 | 29,54 / 27,42 |
| 1,0 | 119 | 0,032 / 0,025 | 7,13 / 6,30 |

- **f = 1,0 notu** (params.json): bu durum kalibrasyonsuz model için en uygun durumdur; gerçek jelde koşu süresi ve
  agaroz değişir.
- **Kenar kuralı:** k = 0 ve k = 30 satırları aynı (`tablo_ablasyon_kalibrasyon.md`).

---

## 4. Modül 05: bulanık sistem

Kaynaklar: `config/fuzzy.yaml`, `digesttwin/compare/fuzzy.py`.

### 4.1 Çıkarım ve eşleşme

- **Çıkarım:** Mamdani. VE = min, kurallar arası = max, netleştirme = ağırlık merkezi.
- **Eşleşme:** Macar algoritması. Tolerans %10 (`matching.tolerance_pct`). Gerekçe (model tercihi): yayımlanmış en büyük
  yerel kalibrasyon hatasının (~%5) yaklaşık iki katı; fotoğraf tabanlı ölçümün ek hataları için bilinçli olarak geniş
  tutuldu. Kaynak: Elder JK, Southern EM. Anal Biochem. 1983;128(1):227–231, doi:10.1016/0003-2697(83)90369-X,
  PMID 6303153 (yerel tahminlerde en büyük hata "almost 5%"; λ restriksiyon parçalarında "up to 3%"). Tolerans
  dışındaki çiftler zorla eşlenmez.
- **Yeniden ölçekleme:** puan = 100 · (ham − c_min)/(c_max − c_min), [0, 100]'e kırpılır.
  - Türetildi (`load_fuzzy_config().centroid_bounds`): c_min = 17,9505, c_max = 92,5980.
- **Kapsama:** karşılaştırılabilir beklenen bant / toplam beklenen bant.
  - 0,5'in altında puan "düşük kapsama" uyarısıyla verilir (`coverage.min_ratio`).
  - Karşılaştırılabilir bant yoksa puan üretilmez.
- **Kategoriler** (yeniden ölçeklenmiş puan): ≥ 85 çok iyi; ≥ 65 iyi; ≥ 40 orta; ≥ 0 zayıf uyum.

### 4.2 Değişkenler ve üyelik fonksiyonları

tri = [a, b, c] üçgen; trap = [a, b, c, d] yamuk.

| Değişken | Evren | Küme: tür [parametreler] |
|---|---|---|
| Giriş match_ratio (eşleşen / karşılaştırılabilir beklenen bant) | 0–1 | düşük: trap [0, 0, 0,4, 0,6]; orta: tri [0,4, 0,65, 0,9]; yüksek: trap [0,75, 0,9, 1, 1] |
| Giriş error_pct (eşleşen çiftlerin ort. mutlak % bp hatası) | 0–20 (20 üstü 20) | düşük: trap [0, 0, 2, 5]; orta: tri [3, 7, 12]; yüksek: trap [9, 15, 20, 20] |
| Giriş extra_bands (eşleşmemiş gözlenen bant) | 0–10 (10 üstü 10) | yok: trap [0, 0, 0, 1]; az: tri [0, 1,5, 3]; çok: trap [2, 4, 10, 10] |
| Çıkış score | 0–100 | zayıf: trap [0, 0, 25, 45]; orta: tri [30, 50, 70]; iyi: tri [55, 75, 90]; çok iyi: trap [80, 92, 100, 100] |

### 4.3 Kurallar (8 kural)

| Kod | EĞER | O HALDE |
|---|---|---|
| F1 | eşleşme yüksek VE hata düşük VE fazla bant yok | çok iyi |
| F2 | eşleşme yüksek VE hata düşük VE fazla bant az | iyi |
| F3 | eşleşme yüksek VE hata orta | iyi |
| F4 | eşleşme yüksek VE fazla bant çok | orta |
| F5 | eşleşme orta VE hata düşük | orta |
| F6 | eşleşme orta VE hata orta | orta |
| F7 | eşleşme düşük | zayıf |
| F8 | hata yüksek | zayıf |

---

## 5. Uzman sistem kural tablosu

Kaynaklar: `config/expert_rules.yaml`, birlikte göç eşiği `config/gel.yaml`.

- **Kuralların etkin olma koşulu:** kaynak dolu ve TODO değil, açıklama TODO değil.
- **Açıklamaların niteliği:** "olası açıklama" olarak sunulur, kesin neden değildir.
- **Metinler ve kaynaklar:** DigestTwin ekibi, 2026-12-08 (erişim 2026-12-08).
- **Kural sayısı:** 11 (K1–K9; K4b, K8a ve K8b dahil).

| Kod | Ad | Koşul (sade Türkçe) | Açıklama (verilen metin) | Kaynak |
|---|---|---|---|---|
| K1 | Kısmi kesim | Fazla bant var ve beklenen en küçük ile en büyük bant arasında | "Enzim DNA'yı tam kesmemiş olabilir (kısmi kesim)." | NEB FAQ: why-do-i-see-additional-dna-bands… |
| K2 | Yıldız aktivitesi | Fazla bant beklenen en küçük banttan küçük ve beklenen bantların en az %80'i eşleşti (0,8 model tercihi) | "Enzim tanıma dizisine benzeyen başka bölgelerden de kesmiş olabilir (yıldız aktivitesi)." | NEB FAQ (K1 ile aynı) |
| K3 | Enzimin DNA'ya bağlı kalması | Fazla bant beklenen en büyük banttan büyük | "Enzim DNA'ya bağlı kalmış olabilir; bantlar beklenenden büyük görünür." | NEB Restriction Enzyme Troubleshooting Guide |
| K4 | Dam/Dcm metilasyon engeli | Eksik bandın kesimini yapan enzim Dam/Dcm duyarlı ve tanıma bölgesi dizide GATC / CC(A/T)GG ile örtüşüyor; DNA kaynağı ökaryotik ise gizlenir | "Bakteriden izole edilen DNA'da metilasyon bu kesimi engellemiş olabilir." | NEB Dam-Dcm and CpG Methylation tablosu |
| K4b | CpG metilasyonu notu | Eksik bandın kesimini yapan enzim CpG duyarlı; ökaryotikte tam, bilinmiyorsa not, bakteride gizli | "DNA ökaryotik kaynaklıysa CpG metilasyonu kesimi engellemiş olabilir; bakteri kaynaklı DNA'da (plazmit, λ) beklenmez." | NEB Dam-Dcm and CpG Methylation tablosu |
| K5 | Kesim gerçekleşmemiş | Tek gözlenen bant, kesilmemiş DNA boyunda (tolerans içinde) ve birden çok parça bekleniyordu: doğrusal DNA'da en az 1, halkasal DNA'da en az 2 kesim. Halkasal DNA'nın tek kesimi tüm boyda tek doğrusal parça verir; bu beklenen sonuçtur, kural tetiklenmez | "DNA'daki bir kirletici (inhibitör) enzimi engellemiş olabilir; metilasyon da olası." | NEB Restriction Enzyme Troubleshooting Guide |
| K6 | Plazmit formları | DNA halkasal ve en az 1 fazla bant var | "Süper sarmal form doğrusaldan hızlı, açık halka (çentikli) form doğrusaldan yavaş göç eder; tek zincirli ve multimer formlar da ek bant oluşturabilir." | NEB FAQ: what-are-the-additional-bands-i-see-on-the-gel |
| K7 | Sistematik bp sapması | En az 3 eşleşen çift; çiftlerin en az %80'i aynı yönde ve medyan \|% hata\| > %5 (model tercihi) | "Sapma biyolojik değil ölçüm kaynaklı olabilir: yanlış merdiven seçimi ya da jelin agaroz yüzdesi bu boy aralığına uygun değil. Önce merdiven ve jel koşullarını kontrol edin." | Thermo Fisher 1 Kb Plus DNA Ladder, MAN0000898 Rev. A.0 |
| K8a (bilgi notu) | Birleşmiş beklenen bant | Beklenen bant, \|Δlog10 bp\| < 0,02 nedeniyle iki ya da daha fazla parçanın birleşmesi | "Beklenen bant, birlikte göç eşiği (config/gel.yaml, 0,02) nedeniyle birden fazla parçanın birleşmesidir; jelde tek bant görünebilir (model varsayımı)." | Model kuralı (DigestTwin sanal jel eşiği) |
| K8b | Eksik bant – yakın parça | Eksik bant ile başka bir beklenen parça arasında 0,02 ≤ \|Δlog10 bp\| < log10(1 + %10) ≈ 0,0414; aynı bant için K4 ve K4b'den önce gösterilir | "Bu iki parçanın boyu yakın; jelde ayrılamamış ve tek bant görünmüş olabilir." | Model kuralı (birlikte göç eşiği ve eşleşme toleransı) |
| K9 | Kalibrasyon hatası yüksek | LOO > %5 veya R² < 0,98 (yerel interpolasyonda yalnızca LOO) | "Kalibrasyon bu jelin merdivenini iyi açıklamıyor olabilir; tahmini bp değerleri ve bunlara dayanan eşleşmeler güvenilmez olabilir." | Model kuralı (DigestTwin yöntemi) |

**K8 eşikleri:**
- Alt eşik: 0,02 (`config/gel.yaml` → `comigration_log10_threshold`; yaklaşık %4,7 boy farkı; görselleştirme
  varsayımı).
- Üst eşik: log10(1 + tolerance_pct/100) = log10(1,10) ≈ 0,0414 (`config/fuzzy.yaml` tolerans %10). Bu değer
  formülden hesaplandı.

Tam URL'ler ve sınırlılık metinleri `config/expert_rules.yaml` içinde.

---

## 6. Deney 2: GelGenie, merdivensiz tespit (gerçek veri, CC BY 4.0)

Kaynaklar: `results/exp2_gelgenie/once_sonra.csv` (= `results/paper/tablo_deney2_gelgenie`) ve
`results/exp2_gelgenie/kenar_marji/`.

- **Kümeler:** geliştirme kümesi nathan_gels (37 görüntü), test kümesi quantitation_ladder_gels (35 görüntü).
- **Test kümesi kullanımı:** test kümesi ayar için kullanılmadı. Koşular `test_kumesi_kosulari.log` dosyasında
  kayıtlı (11 satır).
- **Şerit tabanlı F1:** bant doğru şeritte ve konumda.
- **Şeritten bağımsız bant F1:** yalnızca bant konumu.

| Küme | Durum | Kod | k (px) | Şerit P / R / F1 | Bant P / R / F1 | Bant TP / FP / FN |
|---|---|---|---|---|---|---|
| geliştirme | iyileştirme öncesi | c92824b | 0 | 0,365 / 0,295 / **0,326** | 0,554 / 0,448 / **0,496** | 281 / 226 / 346 |
| geliştirme | iyileştirme sonrası | ec592f6 | 0 | 0,502 / 0,630 / **0,559** | 0,541 / 0,679 / **0,603** | 426 / 361 / 201 |
| geliştirme | nihai (kenar kuralı) | 8cd9b90 (tekrar; ilk koşu dc5bf33 + kaydedilmemiş değişiklik) | 30 | 0,504 / 0,630 / **0,560** | 0,544 / 0,679 / **0,604** | 426 / 357 / 201 |
| test | iyileştirme öncesi | c92824b | 0 | 0,778 / 0,243 / **0,370** | 0,880 / 0,274 / **0,418** | 1 487 / 203 / 3 934 |
| test | iyileştirme sonrası | ec592f6 | 0 | 0,836 / 0,691 / **0,757** | 0,846 / 0,699 / **0,765** | 3 788 / 689 / 1 633 |
| test | nihai (kenar kuralı) | 8cd9b90 (tekrar; ilk koşu dc5bf33 + kaydedilmemiş değişiklik) | 30 | 0,852 / 0,690 / **0,762** | 0,862 / 0,697 / **0,771** | 3 781 / 606 / 1 640 |

### Kenar kuralı k seçimi (yalnızca geliştirme kümesi)

Kaynak: `kenar_marji/dev_k_tarama.csv`.
- **Tarama ızgarası:** 0, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30.
- **Seçim kuralı:** en yüksek bant F1; eşitlikte en küçük k.

| k (px) | Bant F1 | Bant FP | Şerit F1 |
|---|---|---|---|
| 0, 2, 4 | 0,6025 | 361 | 0,5587 |
| 6–20 | 0,6034 | 359 | 0,5595 |
| 25 | 0,6038 | 358 | 0,5599 |
| **30 (seçildi)** | **0,6043** | 357 | 0,5603 |

Testte tek seferlik önce/sonra (`kenar_marji/test_once_sonra.csv`):
- k = 0: bant F1 0,7670 (TP 3 788, FP 668, FN 1 633); şerit F1 0,7581.
- k = 30: bant F1 0,7710 (TP 3 781, FP 606, FN 1 640); şerit F1 0,7622.

**Tekrarlanabilirlik kontrolü (2026-12-08):** nihai (k = 30) satırları commit'lenmiş kodla (8cd9b90, temiz çalışma
ağacı, parametre değişmedi) geliştirme ve test kümesinde yeniden koşuldu. `summary.csv` ve `per_image.csv` birebir aynı
çıktı (dev bant F1 0,6043 / FP 357; test bant F1 0,7710 / FP 606). Test koşusu `test_kumesi_kosulari.log`'da kayıtlı.

**Test k = 0 için iki kayıt:**

| Dosya | Kod | Bant FP | Bant F1 |
|---|---|---|---|
| `once_sonra.csv`, "sonra" satırı | ec592f6 | 689 | 0,7654 |
| `kenar_marji/test_once_sonra.csv` | ebc2779 (params.json `git_commit`) | 668 | 0,7670 |

- k = 30 değerleri iki dosyada aynı.
- Farkın nedeni kayıtlarda yazmıyor; iki koşu farklı kod sürümlerinde yapıldı.
- **Karar (2026-12-08):** Deney 2 tablosunda 689 kullanılır (iyileştirme sonrası koşusu). Kenar kuralı
  karşılaştırmasında 668 → 606 kullanılır (aynı kod sürümüyle tek seferlik karşılaştırma). Not
  `tablo_deney2_gelgenie.md` ve `once_sonra.md` altında. Deney 3 makale notu 668 → 606 olarak düzeltildi.

---

## 7. Deney 3: gerçek jelde merdivene karşı merdiven kalibrasyonu

Kaynak: `results/exp3_real/summary.csv` (= `results/paper/tablo_deney3_gercek`).
- **Veri:** GelGenie, CC BY 4.0.
- **Görüntü sayıları (değerlendirme aşaması):** 33 görüntü değerlendirmeye girdi. Maske seviyesinde 13 görüntü,
  uçtan uca 6 görüntü ölçüldü.
- **Ölçüt:** mutlak % bp hatası.
- **Ön deneme:** 2 görüntü (1 ölçüldü); ayrı satırda.

### Nihai ayar (k = 30)

| Seviye | Yöntem | Ölçülen görüntü | n bant | Kalibrasyon dışı | Uyum başarısız | Ort. \|%\| | Medyan \|%\| | Maks. \|%\| |
|---|---|---|---|---|---|---|---|---|
| a) maske konumları | yerel interpolasyon (varsayılan) | 13 | 231 | 11 | 0 | 2,40 | 1,58 | 23,30 |
| a) maske konumları | doğrusal | 13 | 231 | 11 | 0 | 12,75 | 12,21 | 68,59 |
| a) maske konumları | 2. derece | 13 | 231 | 11 | 0 | 12,43 | 11,26 | 56,84 |
| a) maske konumları | yerel ters ilişki (Southern) | 13 | 215 | 11 | 16 | 2,40 | 1,62 | 23,11 |
| b) uçtan uca | yerel interpolasyon | 6 | 104 | 6 | 0 | 11,78 | 1,86 | 129,43 |
| b) uçtan uca | doğrusal | 6 | 104 | 6 | 0 | 21,99 | 14,30 | 167,37 |
| b) uçtan uca | 2. derece | 6 | 104 | 6 | 0 | 21,37 | 14,36 | 156,90 |
| b) uçtan uca | Southern | 6 | 76 | 6 | 28 | 8,04 | 1,73 | 70,93 |

### Kenar kuralı öncesi (k = 0), uçtan uca

Maske seviyesi k = 0'da aynıdır.

| Yöntem | n bant | Kalibrasyon dışı | Uyum başarısız | Ort. \|%\| | Medyan \|%\| | Maks. \|%\| |
|---|---|---|---|---|---|---|
| yerel interpolasyon | 107 | 3 | 0 | 6,22 | 1,41 | 97,06 |
| doğrusal | 107 | 3 | 0 | 21,23 | 15,92 | 140,38 |
| 2. derece | 107 | 3 | 0 | 20,43 | 14,69 | 129,09 |
| Southern | 78 | 3 | 29 | 5,46 | 1,71 | 94,24 |

- **Görüntü başına döküm:** `results/paper/tablo_deney3_gercek_goruntu.md`. Kötüleşme yalnızca 4_Thermo
  (%0,17 → %21,92) ve 10_Thermo'da (%24,81 → %35,12).
- **Southern:** Elder ve Southern (1983) bulgusu bu küçük veri kümesinde tekrarlanmadı (`results/exp3_real` notu).
- **Literatür jeli** (DiBartolomeis 2011, test verisi): resmi otomatik sonuç "M2 kuyuları tespit edilemedi;
  otomatik uçtan uca karşılaştırma yapılamadı" (`results/exp3_literature/`). Sayısal hata tablosu için **kayıt yok**.

---

## 8. `results/paper/` tablo ve şekilleri

Kaynak: `results/paper/params.json`, üretici `experiments/make_figures.py`.
- Her tablo `.md` ve `.csv` olarak var.
- `k0_kenar_oncesi/` klasörü bant tespitine bağlı tabloların kenar kuralı öncesi kopyalarını tutar (ek malzeme).
- **Önerilen yer:** rapor iskeleti henüz yok. Bölüm numaraları yalnızca öneridir, ekibin taslağına göre
  değiştirilmeli.

| Dosya | İçerik | Önerilen yer |
|---|---|---|
| `tablo_deney1.md/.csv` | 01 doğrulaması: NEBcutter V3 + NEB harita PDF + NEB Location of Sites; 73 senaryo (67 uyuşuyor, 0 uyuşmuyor, 6 referans yok) | Bulgular, Modül 01 doğrulaması: Tablo 1 |
| `tablo_deney4_ozet.md/.csv` | GA, rastgele arama ve tam arama: en iyi fitness, fark, optimum oranı, değerlendirme, süre | Bulgular, Modül 02: Tablo 2 |
| `tablo_deney4_wilcoxon.md/.csv` | GA ve rastgele arama Wilcoxon testi | Bulgular, Modül 02: Tablo 3 |
| `sekil_deney4_yakinsama.png` | GA yakınsama eğrisi | Bulgular, Modül 02: Şekil 1 |
| `tablo_deney23.md/.csv` | Sentetik jel ızgarası (gürültü × bulanıklık): bant tespiti P/R/F1, kalibrasyon; (k=0) sütunları | Bulgular, Modül 03–04 (sentetik): Tablo 4 |
| `sekil_deney23_gurbuzluk.png` | Gürültüye karşı F1 ve bp hatası (düz: k=30, kesikli: k=0) | Bulgular, Modül 03–04: Şekil 2 |
| `tablo_deney2_gelgenie.md/.csv` | GelGenie merdivensiz tespit, geliştirme ve test, önce/sonra/kenar kuralı | Bulgular, Modül 04 (gerçek): Tablo 5 |
| `tablo_deney3_gercek.md/.csv` | Gerçek jel, 4 kalibrasyon yöntemi × 2 seviye; makale notu | Bulgular, Modül 04 (gerçek): Tablo 6 |
| `tablo_deney3_gercek_goruntu.md/.csv` | Görüntü başına k=0 / k=30 dökümü | Ek veya Tartışma (kenar kuralı ödünleşimi): Tablo 7 |
| `tablo_ablasyon_bulanik.md/.csv` | Bulanık puan ve basit eşik (Spearman, ayırt edilebilirlik) | Bulgular, Modül 05 ablasyonu: Tablo 8 |
| `sekil_ablasyon_ayirt_edicilik.png` | Bozulma düzeyine göre iki puan | Bulgular, Modül 05: Şekil 3 |
| `tablo_ablasyon_kalibrasyon.md/.csv` | Kalibrasyonlu ve kalibrasyonsuz bp hatası (koşu faktörü 0,8 / 0,9 / 1,0) | Bulgular, Modül 04 ablasyonu: Tablo 9 |
| `tablo_deney5.md/.csv` | Uçtan uca: yalnızca sentetik demo ("makale bulgusu değil"); puan 100, ham 92,598, basit eşik 100 | Yöntem örneği veya Ek; gerçek vaka için **kayıt yok** |
| `params.json` | Üretim parametreleri, eksik girdi listesi (eksik: yok) | — |

Literatür jeli testi (`results/exp3_literature/`) bu klasörde yok; resmi sonucu k = 0 ile kör ve tek seferlik.

---

## 9. Yazılım

| Ölçü | Değer | Kaynak / yöntem |
|---|---|---|
| Test sayısı | 373 (son koşu: 373 passed, 0 skipped; commit 93e6516) | `pytest --collect-only -q` |
| `digesttwin/` | 34 .py dosyası, 4 537 satır (3 749 boş olmayan) | `wc -l` |
| `ui/` | 10 .py dosyası, 2 032 satır (1 747 boş olmayan) | `wc -l` |
| `tests/` / `experiments/` / `scripts/` / `app.py` | 3 786 / 2 444 / 789 / 15 satır | `wc -l` |
| Python | 3.12.10 | `results/exp4/params.json` → `ortam` |

Bağımlılıklar (`requirements.txt`, sürümler sabit):
- biopython 1.88, deap 1.4.4, numpy 2.5.5
- pandas 2.2.3 (3.x Windows Akıllı Uygulama Denetimi tarafından engellendi), pytz 2026.6 (pandas bağımlılığı)
- scipy 1.18.1, matplotlib 3.11.2, streamlit 1.68.0
- opencv-python-headless 5.1.0.95, scikit-image 0.26.0, pyyaml 6.0.4, pytest 9.2.0
