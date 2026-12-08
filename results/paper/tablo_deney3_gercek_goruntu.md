### Deney 3 (gerçek): görüntü başına, uçtan uca, yerel interpolasyon — kenar kuralı öncesi (k=0) / nihai

| veri_etiketi | goruntu | k0_medyan_mutlak_yuzde | k0_ort_mutlak_yuzde | k30_medyan_mutlak_yuzde | k30_ort_mutlak_yuzde | kaybolan_bant | k0_olculen_bant | k30_olculen_bant | k0_seritler (kal./bilinmeyen) | k30_seritler (kal./bilinmeyen) | medyan_fark_puan |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gerçek veri (GelGenie, CC BY 4.0) | 1_Thermo.tif | 1.33 | 1.38 | 1.33 | 1.38 | 0 | 17 | 17 | 1/2 | 1/2 | 0 |
| gerçek veri (GelGenie, CC BY 4.0) | 2_Thermo.tif | 1.33 | 1.36 | 1.33 | 1.36 | 0 | 17 | 17 | 1/2 | 1/2 | 0 |
| gerçek veri (GelGenie, CC BY 4.0) | 4_Thermo.tif | 0.17 | 0.55 | 21.92 | 22.53 | 13 | 18 | 17 | 2/3 | 4/6 | 21.75 |
| gerçek veri (GelGenie, CC BY 4.0) | 10_Thermo.tif | 24.81 | 27.45 | 35.12 | 42.51 | 1 | 18 | 16 | 7/8 | 8/11 | 10.31 |
| gerçek veri (GelGenie, CC BY 4.0) | 19_NEB.tif | 1.09 | 2.44 | 1.09 | 2.44 | 0 | 19 | 19 | 1/2 | 1/2 | 0 |
| gerçek veri (GelGenie, CC BY 4.0) | 22_NEB.tif | 2.19 | 3.83 | 2.19 | 3.83 | 0 | 18 | 18 | 2/4 | 2/4 | 0 |

Kaybolan bant: görüntünün tüm şeritlerinde k = 0'da bulunan bant sayısı eksi nihai ayarda bulunan. Yalnız bir ayarda bile ölçülen görüntüler listelenir.

**Not (makale için):** Kenar kuralı (k = 30 px) yanlış pozitif bantları azalttı (Deney 2 test kümesi: 668 → 606 FP; doğru tespit 3 788 → 3 781; aynı kod sürümüyle tek seferlik karşılaştırma). Deney 3'te (gerçek, uçtan uca, yerel interpolasyon) ölçülen 6 görüntünün 4'ünde sonuç değişmedi; kötüleşme iki görüntüden geldi. 4_Thermo'da kural jel kenarına 30 px'ten yakın 13 merdiven bandını eledi; şeritlerdeki bant sayısı değişince otomatik olarak seçilen kalibrasyon/bilinmeyen şerit çifti değişti ve medyan |% hata| %0,17'den %21,92'ye çıktı. k = 0'da zaten hatalı eşlenmiş olan 10_Thermo'da (%24,81) hata %35,12'ye yükseldi. Yani kural, merdiven bantları jel kenarına yakın olan görüntülerde kalibrasyonu bozabildi (ödünleşim); bu etki, bant sayısına dayanan otomatik şerit seçimiyle büyüdü. Maske konumlarıyla yapılan ölçüm (seviye a) kuraldan etkilenmedi.
