### Deney 2 — GelGenie, merdivensiz tespit: önce / sonra

Veri: gerçek (GelGenie). Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir.
Geliştirme kümesi: nathan_gels; test kümesi: quantitation_ladder_gels (ayar için kullanılmadı).

| kume | veri_seti | etiket | kod | kenar_marji_px | kenar_kurali | n_goruntu | serit_P | serit_R | serit_F1 | bant_P | bant_R | bant_F1 | serit_TP | serit_FP | serit_FN | bant_TP | bant_FP | bant_FN |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | nathan_gels | once | c92824b | 0 | kenar kuralı öncesi (k=0) | 37 | 0.365 | 0.295 | 0.326 | 0.554 | 0.448 | 0.496 | 185 | 322 | 442 | 281 | 226 | 346 |
| dev | nathan_gels | sonra | ec592f6 | 0 | kenar kuralı öncesi (k=0) | 37 | 0.502 | 0.630 | 0.559 | 0.541 | 0.679 | 0.603 | 395 | 392 | 232 | 426 | 361 | 201 |
| dev | nathan_gels | kenar30 | 8cd9b90 (tekrarlanabilirlik kontrolü 2026-12-08; ilk koşu: dc5bf33 + kaydedilmemiş değişiklik) | 30 | nihai (k=30) | 37 | 0.504 | 0.630 | 0.560 | 0.544 | 0.679 | 0.604 | 395 | 388 | 232 | 426 | 357 | 201 |
| test | quantitation_ladder_gels | once | c92824b | 0 | kenar kuralı öncesi (k=0) | 35 | 0.778 | 0.243 | 0.370 | 0.880 | 0.274 | 0.418 | 1315 | 375 | 4106 | 1487 | 203 | 3934 |
| test | quantitation_ladder_gels | sonra | ec592f6 | 0 | kenar kuralı öncesi (k=0) | 35 | 0.836 | 0.691 | 0.757 | 0.846 | 0.699 | 0.765 | 3744 | 733 | 1677 | 3788 | 689 | 1633 |
| test | quantitation_ladder_gels | kenar30 | 8cd9b90 (tekrarlanabilirlik kontrolü 2026-12-08; ilk koşu: dc5bf33 + kaydedilmemiş değişiklik) | 30 | nihai (k=30) | 35 | 0.852 | 0.690 | 0.762 | 0.862 | 0.697 | 0.771 | 3738 | 649 | 1683 | 3781 | 606 | 1640 |

**Not:** Test kümesi k = 0 için iki kayıt vardır. Bu tabloda iyileştirme sonrası koşusu kullanılır (ec592f6: bant FP 689, F1 0,7654). Kenar kuralı karşılaştırmasında ise aynı kod sürümüyle yapılan tek seferlik önce/sonra koşusu kullanılır (ebc2779; results/exp2_gelgenie/kenar_marji/test_once_sonra.csv: k = 0 FP 668, F1 0,7670 → k = 30 FP 606, F1 0,7710). Nihai (k = 30) satırları commit'lenmiş kodla (8cd9b90) yeniden koşuldu; sonuçlar birebir aynı (tekrarlanabilirlik kontrolü, 2026-12-08).
