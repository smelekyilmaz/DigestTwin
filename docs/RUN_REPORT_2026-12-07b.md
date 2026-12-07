# Çalışma raporu — 2026-12-07 (b)

Kapsam: (1) Aşama 5 düzeltmeleri, (2) Aşama 6 akademik deneyler ve ablasyon. Onay beklemeden çalışıldı;
Windows Güvenliği engeli veya güvenlik ayarı gereksinimi çıkmadı. Push yapılmadı.

## Ne bitti

| Bölüm | Durum | Commit |
|---|---|---|
| Aşama 5 düzeltmesi a: uyum puanı 0–100'e yeniden ölçeklendi | bitti | f3360a7 |
| Aşama 5 düzeltmesi b: kapsama oranı + düşük kapsama uyarısı | bitti | f3360a7 |
| Aşama 6: Deney 4, 2–3, ablasyon, 1, 5, make_figures, testler | bitti (Deney 1 ve 5 gerçek veri bekliyor) | 09b10fb |

Kabul kriterleri: pytest yeşil (284 geçti, 1 atlandı), check_env geçti, Deney 4 ve ablasyon tam çalıştırıldı ve
sonuçları `results/exp4`, `results/ablation` altında. Makale tabloları/şekilleri `results/paper/`.

## Verilen kararlar (Melek/Merve gözden geçirmeli)

1. **Deney kataloğu kuralı:** CommOnly → 6 bazlık ACGT palindromik site → DigestTwin'in desteklediği enzim →
   site başına alfabetik ilk enzim (56 uygun) → `random.Random(0).sample(40)`; 25 ve 10 iç içe. Proje kataloğu
   (`config/enzymes.yaml`) değişmedi.
2. **Deney 4 DNA'ları:** rastgele ACGT, seed = 1000·taban_seed + uzunluk + s (s = 0, 1, 2). Kayıtlı referans
   FASTA yok; eklenince otomatik dahil olur ("referans" etiketiyle).
3. **Rastgele arama bütçesi** = aynı seed'deki GA koşusunun benzersiz değerlendirme sayısı.
4. **Wilcoxon:** iki yönlü, `zero_method="wilcox"` (eşit çiftler çıkarılır); bütün çiftler eşitse test
   uygulanmaz ve bu yazılır; yön ayrıca (kazanma/kaybetme/eşit sayıları) raporlanır.
5. **Deney 2–3/ablasyonda merdiven şeridi** etiket dosyasındaki merdiven şeridiyle eşleşen tespit edilmiş şerittir
   (uygulamada kullanıcı seçer).
6. **Ayırt edicilik:** ardışık bozulma düzeylerinin ortalama puanları arasında ≥ 1 puan fark olan çiftlerin oranı.
7. **Kalibrasyonsuz model:** Aşama 3 göç ölçeği (fitness görünür aralığı), d = y / H. Koşu uzunluğu farkı
   görüntünün dikey sıkıştırılmasıyla (f = 0,8 / 0,9 / 1,0) taklit edildi.
8. **Kategoriler** (85/65/40) yeniden ölçeklenmiş puana uygulanır; ölçek: 100·(ham − 17,7)/(92,6 − 17,7), kırpılır.
9. **Kapsama eşiği** 0,5 (`fuzzy.yaml`, model tercihi); kapsama 0 ise puan yok.
10. Sabit puanlı bozulma grubunda Spearman "tanımsız" olarak not edilir (NaN, uyarı yerine).

## Gerçek çıktılar (seed 0)

### pytest

```
284 passed, 1 skipped in 51.26s
```

Atlanan: referans kesim testi (beklenen değerler TODO — Merve). "Doğrulandı" sayılmaz.

### check_env

```
  Taranan dosya: 287
  Engellenen dosya yok.

Sonuç: TÜM KONTROLLER GEÇTİ
```

### Deney 4 — GA ölçeklenmesi (sentetik)

| senaryo (uzay) | GA ayarı | yöntem | en iyi ort ± SS | optimuma fark | optimum oranı | benzersiz değerlendirme | süre (s) |
|---|---|---|---|---|---|---|---|
| 10/≤3 (175) | varsayılan | Tam arama | 0,897 ± 0,100 | 0 | 1,00 | 175 | 0,007 |
| 10/≤3 | varsayılan | GA | 0,897 ± 0,095 | 0,000 | 1,00 | 61 (%34,9) | 0,017 |
| 10/≤3 | varsayılan | Rastgele | 0,811 ± 0,201 | 0,086 | 0,54 | 61 | 0,003 |
| 25/≤3 (2 625) | varsayılan | Tam arama | 0,910 ± 0,110 | 0 | 1,00 | 2 625 | 0,11 |
| 25/≤3 | varsayılan | GA | 0,882 ± 0,140 | 0,028 | 0,78 | 94 (%3,6) | 0,023 |
| 25/≤3 | varsayılan | Rastgele | 0,746 ± 0,271 | 0,164 | 0,29 | 94 | 0,005 |
| 40/≤5 (760 098) | varsayılan | Tam arama | 0,952 ± 0,071 | 0 | 1,00 | 760 098 | 51,1 |
| 40/≤5 | varsayılan | GA | 0,891 ± 0,162 | 0,061 | 0,59 | 114 (%0,015) | 0,028 |
| 40/≤5 | varsayılan | Rastgele | 0,484 ± 0,224 | 0,468 | 0,01 | 114 | 0,009 |
| 40/≤5 | pop 50 / 40 nesil | GA | 0,923 ± 0,117 | 0,030 | 0,70 | 247 (%0,032) | 0,090 |
| 40/≤5 | pop 50 / 40 nesil | Rastgele | 0,560 ± 0,250 | 0,392 | 0,03 | 247 | 0,017 |

9 sentetik DNA (5/10/48 kb × 3); GA ve rastgele 9 × 10 = 90 koşu. Referans FASTA kayıtlı değil (dahil edilmedi).

Wilcoxon işaretli sıra testi (iki yönlü). **Eşleştirme:** her çift aynı DNA ve aynı seed'deki GA koşusu ile o
koşunun benzersiz değerlendirme sayısı kadar bütçeli rastgele arama; fark = GA en iyi fitness − rastgele en iyi
fitness. Senaryo başına 9 DNA × 10 seed = **90 çift**; farkı sıfır olan (eşit) çiftler testten çıkarılır
(`zero_method="wilcox"`), testteki çift sayısı **n_test**. **Etki büyüklüğü:** eşleştirilmiş sıra-iki serili
korelasyon r_rb = (R⁺ − R⁻)/(R⁺ + R⁻), eşit olmayan çiftler üzerinden; +1 = her eşit olmayan çiftte GA daha iyi.

| senaryo | n çift | n_test | GA iyi / rastgele iyi / eşit | medyan fark | W | p | r_rb | yön |
|---|---|---|---|---|---|---|---|---|
| 10/≤3 | 90 | 41 | 41 / 0 / 49 | 0,000 | 0 | 2,4e−8 | 1,00 | GA > rastgele |
| 25/≤3 | 90 | 62 | 60 / 2 / 28 | 0,059 | 3,5 | 8,8e−12 | 0,996 | GA > rastgele |
| 40/≤5 | 90 | 89 | 89 / 0 / 1 | 0,391 | 0 | 2,6e−16 | 1,00 | GA > rastgele |
| 40/≤5 (pop 50/40) | 90 | 87 | 87 / 0 / 3 | 0,341 | 0 | 5,5e−16 | 1,00 | GA > rastgele |

Not: 10/≤3'te çiftlerin yarısından fazlası eşit (49/90); r_rb = 1 yalnızca eşit olmayan 41 çifti anlatır, pratik
fark küçüktür (ortalama 0,086, medyan 0). Aynı DNA'nın 10 seed'i bağımsız değildir (DNA etkisi); p değerleri
bu yüzden iyimser okunmalıdır. Etki büyüklüğü sonradan `--stats-only` ile aynı `runs.csv`'den hesaplandı
(koşular tekrarlanmadı; p değerleri ilk koşuyla aynı).

Yorum (iddia değil, gözlem): 10/≤3'te tam arama 7 ms'de kesin optimumu verdiği için GA gereksizdir. Büyük uzayda
GA aynı bütçeli rastgele aramadan anlamlı biçimde iyidir, fakat optimumu koşuların yalnızca %59'unda (büyük
bütçeyle %70) bulur; tam arama 40/≤5'te hâlâ ~51 s'de mümkündür. Yakınsama: `results/paper/sekil_deney4_yakinsama.png`.
Toplam koşu süresi ≈ 16 dk (18:34–18:50).

### Deney 2–3 — bant tespiti ve kalibrasyon (125 sentetik jel)

| gürültü SS | bulanıklık σ | P | R | F1 | şerit doğru | kalibrasyon başarı | medyan % bp hatası |
|---|---|---|---|---|---|---|---|
| 0,01 | 0,8–2,5 | 1,000 | 1,000 | 1,000 | 1,0 | 1,0 | 0,007–0,016 |
| 0,03 | 0,8–2,5 | 1,000 | 1,000 | 1,000 | 1,0 | 1,0 | 0,025–0,039 |
| 0,05 | 0,8–2,0 | 1,000 | 1,000 | 1,000 | 1,0 | 1,0 | 0,034–0,055 |
| 0,05 | 2,5 | 1,000 | 0,959 | 0,979 | 0,6 | 1,0 | 0,065 |
| 0,08 | 0,8 | 0,754 | 0,979 | 0,852 | 0,6 | 1,0 | 0,045 |
| 0,08 | 1,6 | 0,979 | 0,959 | 0,969 | 0,6 | 1,0 | 0,065 |
| 0,12 | 0,8 | 0,750 | 0,959 | 0,842 | 0,6 | 0,4 | 0,055 |
| 0,12 | 2,0 | 0,386 | 0,959 | 0,550 | 0,6 | 0,2 | 0,102 |

(Tam tablo: `results/exp23/summary.csv`.) Gerçek veri: "gerçek veri bekleniyor" (`results/exp23/real_DURUM.md`).
Yüksek gürültüde düşen ölçüt precision'dır (gürültü tepeleri yanlış bant); recall ≥ 0,93 kalır.

> **Yorum sınırı — makale bulgusu değil, yöntem doğrulaması.** Sentetik görüntüdeki bant konumları ve
> kalibrasyon aynı log-doğrusal göç modelinden (d = a − b·log10 bp) gelir; bantlar da dedektörün varsaydığı Gauss
> profilindedir. Bu yüzden düşük bp hatası (≤ %0,14) **beklenen** bir sonuçtur ve gerçek jel başarısını göstermez.
> Bu tablo yalnızca uygulamanın doğru çalıştığını ve gürültü/bulanıklıkla nasıl bozulduğunu gösterir.

### Ablasyon A — bulanık mantık / basit eşik (20 seed)

| bozulma | yöntem | Spearman ρ | ayırt edicilik | düzey ortalamaları |
|---|---|---|---|---|
| eksik bant 0–4 | bulanık | −1,000 | 1,000 | 100; 70,9; 42,9; 17,8; 0 |
| eksik bant 0–4 | eşik | −0,949 | 0,500 | 100; 50; 50; 0; 0 |
| fazla bant 0–4 | bulanık | −0,872 | 0,500 | 100; 74; 74; 42,9; 42,9 |
| fazla bant 0–4 | eşik | −0,866 | 0,250 | 100; 100; 50; 50; 50 |
| kayma %0–20 | bulanık | −0,961 | 0,625 | 100; 99,8; 83,3; 74,1; 68,9; 22,9; 0; 0; 0,9 |
| kayma %0–20 | eşik | −0,937 | 0,375 | 100; 100; 100; 50; 50; 15; 0; 0; 0 |

Sınırlılık: basit eşik puanı basamaklıdır (birkaç sabit değer alır), bu yüzden düzeyler arasında çok sayıda eşit
değer (bağ) oluşur; bu Spearman korelasyonunu düşürebilir ve ayırt edicilik ölçüsünü de eşik aleyhine etkiler.
Karşılaştırma kısmen ölçüt seçimine bağlıdır; bulanık puanın da fazla bantta basamak gösterdiği (74; 74) görülür.
Sentetik bozulmalardır; biyolojik doğrulama değildir.

### Ablasyon B — kalibrasyonlu / kalibrasyonsuz (10 seed)

| koşu çarpanı f | kalibrasyonlu medyan % hata | kalibrasyonsuz medyan % hata |
|---|---|---|
| 0,8 | 0,022 | 69,6 |
| 0,9 | 0,018 | 27,5 |
| 1,0 | 0,026 | 6,3 |

> **Yorum sınırı — makale bulgusu değil, yöntem doğrulaması.** Kalibrasyonlu tahminin neredeyse sıfır hatası,
> sentetik görüntünün de kalibrasyonla aynı log-doğrusal modelden üretilmesindendir (model kendi verisini
> geri buluyor). Gerçek jelde merdiven–örnek şerit farkı, gülümseme etkisi ve doğrusal olmayan göç hatayı artırır.
> Ablasyon yalnızca kalibrasyonsuz tahminin koşu uzunluğuna ne kadar duyarlı olduğunu gösterir.

### Deney 1 ve 5

- Deney 1: `data/exp1_scenarios.csv` boş → `results/exp1/DURUM.md` "veri bekleniyor".
- Deney 5: gerçek vaka yok → tek sentetik demo ("sentetik — makale bulgusu değil"): 3/3 eşleşme, puan 100
  (ham 92,6), kapsama 1,0, R² ≈ 1, uzman mesajı "Kural tabanı bekleniyor (Merve)".

## Merve'den beklenenler

1. **Deney 1:** `data/exp1_scenarios.csv` satırları (NEBcutter parça listeleri, konum tanımı, erişim tarihi);
   kullanılacak referans FASTA'lar `data/sequences/` + `sequences.yaml` (erişim numarası sürümüyle).
2. **Deney 2–3 / 5:** gerçek jel fotoğrafları + etiket YAML'ları (`etiket: gerçek`, bant y'leri, bp), kullanılan
   merdivenin kaynaklı bp değerleri (`config/ladders.yaml`), `data/exp5_cases.csv` ve uzman değerlendirmesi sütunu.
3. **Uzman sistem kuralları** K1–K6 (`config/expert_rules.yaml`): açıklama, sınırlılık, kaynak.
4. **Kaynaklar:** görünür bp aralığı (`fitness.yaml`), referans kesim test değerleri (atlanan test).
5. Fitness ağırlıkları, bulanık üyelik aralıkları, %10 tolerans, kapsama eşiği 0,5: literatür veya uzman görüşü
   ile gerekçelendirme (şu an model tercihi).

---

## Rapor A — Aşama 5 düzeltmeleri

1. **Tamamlanan özellikler:** Uyum puanı 0–100'e yeniden ölçeklendi (mükemmel 100, en kötü 0; ham ağırlık merkezi
   de gösterilir). Kapsama oranı hesaplanır, gösterilir, raporlanır; 0,5 altında "Düşük kapsama" uyarısı.
   "Sonuç özeti (JSON)" indirmesi.
2. **Dosyalar:** `digesttwin/compare/fuzzy.py`, `comparison.py`, `report.py`, `ui/tab5.py`, `config/fuzzy.yaml`,
   `tests/test_fuzzy.py`, `test_compare_e2e.py`, `test_ui_tab5.py`, `docs/PROGRESS.md`.
3. **Test sonuçları:** `276 passed, 1 skipped` (o commit'te).
4. **Eksik veriler:** kategori ve kapsama eşikleri için kaynak / uzman görüşü.
5. **Sınırlılıklar:** ölçekleme doğrusal; kategori eşikleri ve 0,5 kapsama eşiği model tercihidir.
6. **Sade açıklama:** Bulanık mantığın ağırlık merkezi yöntemi en iyi durumda bile 100 değil ≈ 92,6 veriyordu.
   Artık en kötü ve en iyi olası çıktıyı 0 ve 100'e eşleyen doğrusal bir dönüşüm uygulanıyor; sıralama
   değişmiyor, sadece ölçek okunaklı oluyor. Ayrıca beklenen bantların kaçının karşılaştırılabildiği
   (kalibrasyon aralığında olduğu) "kapsama" olarak gösteriliyor. Kapsama düşükse puan uyarıyla veriliyor,
   çünkü az sayıda banta dayanıyor.
7. **Jüri soruları:**
   - *Neden yeniden ölçeklediniz, puanı şişirmiyor musunuz?* Dönüşüm monotondur; sıralama ve karşılaştırma
     değişmez. Ham değer her yerde yanında gösterilir.
   - *Kapsama neden gerekli?* 5 bandın 1'i karşılaştırılabildiğinde 100 puan yanıltıcı olurdu; kapsama bunu görünür kılar.
   - *0,5 eşiği nereden?* Model tercihi; `fuzzy.yaml`'da ayarlanabilir; doğrulanmış eşik değildir.
8. **Materials and Methods:**
   - Mamdani çıkarımının ağırlık merkezi çıktısı, uç çıktı kümelerinin ağırlık merkezleri (c_min ≈ 17,7,
     c_max ≈ 92,6) kullanılarak [0, 100] aralığına doğrusal olarak yeniden ölçeklendi ve kırpıldı.
   - Kapsama, kalibrasyon aralığındaki beklenen bant sayısının toplam beklenen bant sayısına oranı olarak tanımlandı.
   - Kapsama < 0,5 iken puan uyarıyla raporlandı; kapsama = 0 iken puan hesaplanmadı.

## Rapor B — Aşama 6: akademik deneyler ve ablasyon

1. **Tamamlanan özellikler:** Deney 4 (GA – tam arama – rastgele arama, 3 ölçek, Wilcoxon, yakınsama, duyarlılık),
   Deney 2–3 (125 sentetik jel; gerçek veri bölümü hazır), ablasyon (bulanık/eşik; kalibrasyonlu/kalibrasyonsuz),
   Deney 1 ve 5 şablon tabanlı betikleri, makale tablo/şekil üretici, deney testleri. Her betik tek komut, `--seed`,
   `params.json` + CSV + 300 dpi PNG, veri etiketi, veri yoksa "veri bekleniyor".
2. **Dosyalar:** `experiments/` (`__init__`, `common`, `catalogs`, `catalogs/*.yaml`, `exp4_ga_scaling`,
   `gel_common`, `exp23_gel_detection`, `ablation`, `exp1_nebcutter`, `exp5_end_to_end`, `make_figures`),
   `data/exp1_scenarios.csv`, `data/exp5_cases.csv`, `data/EXPERIMENT_TEMPLATES.md`, `tests/test_experiments.py`,
   `results/{exp4,exp23,ablation,exp1,exp5,paper}/`, `README.md`, `docs/ARCHITECTURE.md`, `docs/PROGRESS.md`.
3. **Test sonuçları:** `284 passed, 1 skipped in 51.26s`; `tests/test_experiments.py`: `8 passed`.
4. **Eksik veriler:** yukarıdaki "Merve'den beklenenler" listesi.
5. **Sınırlılıklar:** Deney 2–3 ve kalibrasyon ablasyonu yöntem doğrulamasıdır, makale bulgusu değil (sentetik görüntü
   ve kalibrasyon aynı log-doğrusal modelden; düşük hata beklenir); basit eşiğin basamaklı yapısı Spearman'ı düşürebilir;
   Wilcoxon çiftleri aynı DNA'yı paylaşır (bağımsız değil);
   kalibrasyonsuz model Aşama 3 ölçeğidir; büyük kaymada puan tam monoton değil (tolerans dışı bant = eksik + fazla);
   Deney 4 rastgele DNA ve deney kataloğuyla, fitness ağırlıkları model tercihi; Deney 1 ve 5 gerçek veri bekliyor.
6. **Sade açıklama:** Deney betikleri uygulamanın hesap paketini doğrudan çağırır ve sonuçları tekrarlanabilir
   biçimde (`seed`, sürümler, tarih) `results/` altına yazar. Deney 4, enzim kombinasyonu aramasında GA'yı kesin
   en iyiyi bulan tam arama ve aynı bütçeli rastgele aramayla üç farklı katalog büyüklüğünde karşılaştırır.
   Deney 2–3, yapay gürültü ve bulanıklık arttıkça bant bulma ve bp tahmininin nasıl bozulduğunu ölçer. Ablasyon,
   bulanık mantığın basit eşiğe göre bozulma düzeylerini daha iyi ayırt edip etmediğini ve merdivenle kalibrasyonun
   ne kadar fark yarattığını gösterir. Gerçek veri gerektiren deneyler veri gelene kadar "veri bekleniyor" yazar.
7. **Jüri soruları:**
   - *GA gerçekten gerekli mi?* 10/≤3 ölçeğinde tam arama yeterli ve ucuzdur; GA'nın değeri büyük uzayda
     (40/≤5 = 760 098) görülür; sonuçlar Deney 4 tablosunda, üstünlük iddiası yapılmadan raporlanır.
   - *Sentetik jel sonuçları gerçeği yansıtır mı?* Hayır, üst sınır niteliğindedir; gerçek jel tablosu ayrı tutulur
     ve şu an veri bekliyor.
   - *Bulanık mantığın basit eşikten iyi olduğunu nasıl gösterdiniz?* Aynı sentetik bozulmalarda ardışık düzeyleri
     ayırt etme oranı ve Spearman korelasyonu ile; bu bir model karşılaştırmasıdır, biyolojik doğrulama değildir.
8. **Materials and Methods:**
   - Deney katalogları REBASE (Biopython 1.88, CommOnly) içinden belgelenmiş, tekrarlanabilir bir kuralla seçildi
     (10/25/40, iç içe).
   - GA (DEAP; popülasyon 30, 20 nesil; duyarlılık: 50/40), tam arama ve GA'nın benzersiz değerlendirme sayısı
     kadar bütçeli rastgele arama 10 seed ile karşılaştırıldı; GA – rastgele farkı Wilcoxon işaretli sıra testiyle
     (iki yönlü) sınandı.
   - Bant tespiti 5 × 5 gürültü–bulanıklık ızgarasında 5 seed'li sentetik jellerde Macar eşleştirmesine dayalı
     P/R/F1 ile; kalibrasyon R², LOO ve % bp hatasıyla değerlendirildi.
   - Bulanık puan ve basit eşik puanı eksik bant, fazla bant ve boy kayması bozulmalarında Spearman korelasyonu ve
     ayırt edicilik oranıyla karşılaştırıldı (20 seed).
   - Bütün çıktılar parametre, ortam ve veri etiketiyle (sentetik/gerçek/referans) birlikte kaydedildi.
