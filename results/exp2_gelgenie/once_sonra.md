### Deney 2 — GelGenie, merdivensiz tespit: önce / sonra

Veri: gerçek (GelGenie). Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir.
Geliştirme kümesi: nathan_gels; test kümesi: quantitation_ladder_gels (ayar için kullanılmadı).

| kume | veri_seti | etiket | kod | n_goruntu | serit_P | serit_R | serit_F1 | bant_P | bant_R | bant_F1 | serit_TP | serit_FP | serit_FN | bant_TP | bant_FP | bant_FN |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | nathan_gels | once | c92824b | 37 | 0.365 | 0.295 | 0.326 | 0.554 | 0.448 | 0.496 | 185 | 322 | 442 | 281 | 226 | 346 |
| dev | nathan_gels | sonra | ec592f6 | 37 | 0.502 | 0.630 | 0.559 | 0.541 | 0.679 | 0.603 | 395 | 392 | 232 | 426 | 361 | 201 |
| test | quantitation_ladder_gels | once | c92824b | 35 | 0.778 | 0.243 | 0.370 | 0.880 | 0.274 | 0.418 | 1315 | 375 | 4106 | 1487 | 203 | 3934 |
| test | quantitation_ladder_gels | sonra | ec592f6 | 35 | 0.836 | 0.691 | 0.757 | 0.846 | 0.699 | 0.765 | 3744 | 733 | 1677 | 3788 | 689 | 1633 |
