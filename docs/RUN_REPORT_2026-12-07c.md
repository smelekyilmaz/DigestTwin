# Çalışma raporu — 2026-12-07 (c): GelGenie ile Modül 04 iyileştirmesi

## Protokol

- Veri: GelGenie (Aquilina vd., 2025), Zenodo DOI 10.5281/zenodo.14641949, CC BY 4.0. Merdivensiz: yalnız şerit/bant tespiti.
- **Etiket notu:** Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir.
- Geliştirme (ayar) kümesi: `nathan_gels` (37). Test kümesi: `quantitation_ladder_gels` (35).
- Sıra: (1) iyileştirmeden önce iki kümede de kayıt (c92824b); (2) a→b→c→d yalnız geliştirme kümesinde ayar;
  (3) test kümesinde bir kez son koşu (ec592f6). Test koşuları: `results/exp2_gelgenie/test_kumesi_kosulari.log`
  (ilk "önce" denemesi klasör hatasıyla sonuç üretmeden bitti; günlükte yazılı).
- İki ölçüt: **şerit tabanlı** (mevcut, değişmedi) ve **şeritten bağımsız bant ölçütü** (etiket bandının merkezi
  bulunan bandın şerit aralığında ve |Δy| ≤ 4 px; birebir Macar eşleştirmesi).
- Sentetik testler kısıt olarak kullanıldı (bozan ayarlar elendi; ör. 90. yüzdelik az bantlı sentetik şeridi kaybediyordu).

## Önce / sonra (gerçek veri, tolerans 4 px)

| küme | ölçüt | P önce | P sonra | R önce | R sonra | F1 önce | F1 sonra |
|---|---|---|---|---|---|---|---|
| geliştirme (nathan_gels) | şerit tabanlı | 0,365 | 0,502 | 0,295 | 0,630 | 0,326 | **0,559** |
| geliştirme (nathan_gels) | şeritten bağımsız | 0,554 | 0,541 | 0,448 | 0,679 | 0,496 | **0,603** |
| test (quantitation_ladder_gels) | şerit tabanlı | 0,778 | 0,836 | 0,243 | 0,691 | 0,370 | **0,757** |
| test (quantitation_ladder_gels) | şeritten bağımsız | 0,880 | 0,846 | 0,274 | 0,699 | 0,418 | **0,765** |

Ayrıntı: `results/exp2_gelgenie/once_sonra.md`, görüntü bazında `*/per_image.csv`.
Sentetik (Deney 2–3, 125 görüntü): ortalama F1 0,921 → 0,951; şerit sayısı her koşulda doğru (önce 0,4–1,0).

## Yapılanlar (a–d)

- a) Jel bölgesi: blok keskin kenarından bulunur (yumuşak rampa kenar sayılmaz), dışı + %1,5 pay zemin değeriyle
  doldurulur. Geliştirme kümesinde katkısı (son ayarlarla, yalnız a kapatılınca): şerit F1 0,425 → 0,559, bant F1 0,570 → 0,603.
- b) Şerit profili sütunun 97. yüzdeliği (az bantlı şerit kaybolmaz); bitişik şeritler, aradaki vadi düşük tepenin
  en az %50 altındaysa bölünür. Eşiği düşürmek geliştirme kümesinde kötüleştirdi; eşik (en güçlü şeridin %10'u) değişmedi.
- c) Ters çevirme kararı jel bölgesi içinden, büyük ölçekli zemin çıkarılarak (UVP01947/48 artık çevrilmiyor;
  UVP01971/72'deki yanlış çevirme önlendi).
- d) Bant merkez penceresinin ≥ %20'si kırpılmışsa bant "Doygun" işaretlenir ve uyarı verilir (metriği değiştirmez).
  Geliştirme kümesinde 37 görüntünün 28'inde en az bir doygun bant.
- Şeritten bağımsız bant ölçütü Modül 04 ekranında ve ayar JSON'unda da gösterilir.

## Sınırlılıklar ve dürüstlük notları

- **Test kümesine önceden bakıldı:** iyileştirmelerden önceki tanı adımında (bu protokol belirlenmeden) test
  kümesinden 2 görüntü (1_Thermo, 25_NEB) görsel olarak incelendi; a ve b önerileri kısmen bu gözlemden doğdu.
  Parametreler yalnız geliştirme kümesinde seçildi, ama test sonucu tamamen "görülmemiş veri" sayılmamalı.
- Test kümesi (her kuyuda merdiven, düzenli şeritler) geliştirme kümesinden kolaydır; iki kümedeki iyileşme farkı
  buna bağlı olabilir.
- Etiketler maskeden otomatik türetildi (şerit sınırları yaklaşık; değen bantlar tek leke). Uzman kontrolü yok.
- Geliştirme kümesinde precision hâlâ ~0,5 (gürültü/leke kaynaklı yanlış bantlar); bant tespiti ayarlarına dokunulmadı.
- Bölme aralığı görüntü genişliğine oranlıdır; çok dar kırpılmış görüntüde davranış denenmedi.
- bp yok: kalibrasyon ve Modül 05 bu veriyle değerlendirilemez.

## Test sonuçları

`pytest`: 303 passed, 1 skipped. `check_env`: TÜM KONTROLLER GEÇTİ.
