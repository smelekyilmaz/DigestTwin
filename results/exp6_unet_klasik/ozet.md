### Deney 6 — Klasik yöntem ile DigestTwin U-Net (v2) karşılaştırması

Veri: gerçek (GelGenie; U-Net'in görmediği görüntüler). Kod: `0238968`. Ayarlar: `config/image.yaml` (değiştirilmedi); tolerans 4 px; TTA açık; CPU.

| Alt küme | Yöntem | n | Bant P | Bant R | Bant F1 | Şerit P | Şerit R | Şerit F1 | Dice (toplam / ort.) | Süre medyan (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| GelGenie test | a) Klasik şerit + klasik bant | 50 | 0,715 | 0,513 | 0,597 | 0,670 | 0,481 | 0,560 | — | 0,2 |
| GelGenie test | b) U-Net şerit + U-Net bant | 50 | 0,843 | 0,498 | 0,626 | 0,784 | 0,463 | 0,582 | 0,796 / 0,797 | 22,7 |
| GelGenie test | c) Klasik şerit + U-Net bant (ablasyon) | 50 | 0,875 | 0,626 | 0,730 | 0,816 | 0,583 | 0,680 | 0,796 / 0,797 | 22,7 |
| external | a) Klasik şerit + klasik bant | 25 | 0,504 | 0,229 | 0,315 | 0,446 | 0,203 | 0,279 | — | 0,4 |
| external | b) U-Net şerit + U-Net bant | 25 | 0,727 | 0,496 | 0,590 | 0,591 | 0,403 | 0,479 | 0,715 / 0,739 | 58,0 |
| external | c) Klasik şerit + U-Net bant (ablasyon) | 25 | 0,685 | 0,300 | 0,417 | 0,586 | 0,256 | 0,357 | 0,715 / 0,739 | 57,9 |
| toplam | a) Klasik şerit + klasik bant | 75 | 0,662 | 0,415 | 0,511 | 0,614 | 0,385 | 0,473 | — | 0,2 |
| toplam | b) U-Net şerit + U-Net bant | 75 | 0,800 | 0,497 | 0,613 | 0,711 | 0,442 | 0,545 | 0,759 / 0,777 | 22,8 |
| toplam | c) Klasik şerit + U-Net bant (ablasyon) | 75 | 0,829 | 0,514 | 0,634 | 0,760 | 0,471 | 0,581 | 0,759 / 0,777 | 22,8 |
| toplam (8 görüntü hariç) | a) Klasik şerit + klasik bant | 67 | 0,672 | 0,433 | 0,527 | 0,624 | 0,402 | 0,489 | — | 0,2 |
| toplam (8 görüntü hariç) | b) U-Net şerit + U-Net bant | 67 | 0,800 | 0,499 | 0,614 | 0,713 | 0,445 | 0,548 | 0,758 / 0,773 | 22,8 |
| toplam (8 görüntü hariç) | c) Klasik şerit + U-Net bant (ablasyon) | 67 | 0,830 | 0,531 | 0,647 | 0,761 | 0,486 | 0,593 | 0,758 / 0,773 | 22,8 |

- Görüntüler U-Net'in eğitimde ve model seçiminde görmediği görüntülerdir: 5 klasörün test_images kısmı (50) ve external_gels (25).
- Etiketler GelGenie el çizimi maskelerinden Deney 2 ile aynı kurallarla otomatik türetildi (scripts/import_gelgenie.py); şeritler maskeden türetildiği için yaklaşıktır, birbirine değen bantlar tek bant sayılır.
- Bant ölçütü şeritten bağımsızdır; şerit ölçütü önce şerit eşleşmesi ister (Deney 2 ile aynı). Değerler tüm görüntülerin TP/FP/FN toplamından hesaplanır. Beklenen şerit sayısı etiketten verilmedi.
- Dice: U-Net maskesi ile el çizimi maske arasında piksel düzeyinde; 'toplam' bütün piksellerden, 'ort.' görüntü başına ortalama. Klasik yöntemin maskesi olmadığı için onda yok; c) satırı aynı maskeyi kullanır.
- Süre: görüntü başına, okuma + ön işleme dahil; c) klasik şerit ve U-Net çıkarımının toplamıdır.
- A) Klasik yöntemin ayarları Deney 2'de nathan_gels'in tamamında (37 görüntü) seçildi; nathan_gels'in 4 test görüntüsü bu 37 görüntünün içindedir. Klasik yöntem bu 4 görüntüyü ayar sırasında görmüştür.
- B) U-Net'in girdi biçimi (ters çevirmesiz, medyansız) bu kümedeki 4 görüntünün Dice değerine bakılarak seçildi (matthew_gels 105 ve 13, external Picture3 ve Picture5); maskeden şerit prototipine 105 ve Picture3 ile bakıldı (ayar değiştirilmedi).
- Dosya boyutu sınırı (config/image.yaml limits.max_file_mb, uygulamanın 5 MB yükleme sınırı) bu deneyde uygulanmadı: 14 görüntü 7–31 MB. Bu bir yükleme korumasıdır, analiz ayarı değildir; piksel sınırı (max_pixels) uygulandı. Uygulamadaki sınır değişmedi.
- (i) Şerit kaynağının etkisi alt kümeye göre değişiyor: GelGenie test kümesinde klasik şerit + U-Net bant (c), external kümesinde U-Net şerit + U-Net bant (b) daha yüksek bant F1 verdi. Klasik şerit ayarları nathan_gels üzerinde seçildi; GelGenie readme'sine göre matthew_gels, matthew_gels_2 ve nathan_gels Dunn Lab görüntüleridir (GelGenie test kümesinin 50 görüntüsünden 43'ü). Klasik şerit bulma bu yüzden GelGenie test kümesinde avantajlı olabilir; bu incelenmedi.
- (ii) Recall'un tüm yöntemlerde düşük olmasının bir kısmı, birbirine değen bantların etikette tek bant sayılmasından (maske → etiket dönüşümü) kaynaklanabilir; bu incelenmedi.
- (iii) Uygulamanın varsayılanı b) U-Net şerit + U-Net bant olarak kaldı. Gerekçe (ekip değerlendirmesi, ölçülmedi): kullanıcıların jel fotoğrafları GelGenie test kümesinden çok external kümesine benziyor.
- 'toplam (8 görüntü hariç)' satırı bu 8 görüntü (nathan_gels test 4 + matthew_gels 105, 13 + external Picture3, Picture5) çıkarılarak hesaplandı.
- Hata veren görüntü-yöntem satırı: 0 (per_image.csv 'hata' sütunu).
- Kaynak: GelGenie (Aquilina vd., 2025), CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949.
- İstatistik ve notlar 2026-12-14 tarihinde kayıtlı per_image.csv'den yeniden yazıldı (kod 55f9633; koşu tekrarlanmadı).

#### Görüntü başına bant F1: eşleştirilmiş Wilcoxon işaretli sıra testi

Fark = ikinci yöntem − birinci yöntem (ör. a–b: b − a); r_rb > 0 ikinci yöntemin lehine.

| Alt küme | Karşılaştırma | n çift | ikinci iyi / birinci iyi / eşit | Medyan F1 (birinci → ikinci) | Medyan fark | W | p | p (Holm, 9 test) | r_rb |
|---|---|---|---|---|---|---|---|---|---|
| GelGenie test | a–b | 50 | 38 / 12 / 0 | 0,578 → 0,696 | 0,163 | 375,0 | 0,011 | 0,032 | 0,412 |
| GelGenie test | a–c | 50 | 44 / 3 / 3 | 0,578 → 0,779 | 0,139 | 19,0 | 8,06e-09 | 6,45e-08 | 0,966 |
| GelGenie test | b–c | 50 | 17 / 24 / 9 | 0,696 → 0,779 | 0,000 | 413,0 | 0,821 | 0,821 | -0,041 |
| external | a–b | 25 | 24 / 1 / 0 | 0,296 → 0,594 | 0,286 | 14,0 | 6,56e-06 | 4,59e-05 | 0,914 |
| external | a–c | 25 | 17 / 3 / 5 | 0,296 → 0,356 | 0,055 | 16,0 | 8,92e-04 | 0,004 | 0,848 |
| external | b–c | 25 | 6 / 19 / 0 | 0,594 → 0,356 | -0,205 | 37,0 | 3,29e-04 | 0,002 | -0,772 |
| toplam | a–b | 75 | 62 / 13 / 0 | 0,407 → 0,667 | 0,175 | 580,0 | 8,12e-06 | 4,87e-05 | 0,593 |
| toplam | a–c | 75 | 61 / 6 / 8 | 0,407 → 0,618 | 0,111 | 63,0 | 1,80e-11 | 1,62e-10 | 0,945 |
| toplam | b–c | 75 | 23 / 43 / 9 | 0,667 → 0,618 | -0,029 | 743,0 | 0,021 | 0,041 | -0,328 |

- Görüntü başına bant F1 = 2TP / (2TP + FP + FN); etiket bandı ve tespiti olmayan görüntü çıkarılır. İki taraflı test; eşit çiftler testten çıkarılır (zero_method = wilcox), Deney 4 ile aynı. Etki büyüklüğü eşleştirilmiş sıra-biserial korelasyon (r_rb). Holm düzeltmesi 9 testin tamamı üzerinden.
- Toplam satırı iki alt kümenin görüntülerini birlikte test eder; alt kümeler bağımsız değildir (toplam, alt kümeleri içerir).
