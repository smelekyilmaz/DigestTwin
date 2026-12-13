### Deney 6 — Klasik yöntem ile DigestTwin U-Net (v2) karşılaştırması

Veri: gerçek (GelGenie; U-Net'in görmediği görüntüler). Kod: `48a6c61`. Ayarlar: `config/image.yaml` (değiştirilmedi); tolerans 4 px; TTA açık; CPU.

| Alt küme | Yöntem | n | Bant P | Bant R | Bant F1 | Şerit P | Şerit R | Şerit F1 | Dice (toplam / ort.) | Süre medyan (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| GelGenie test | a) Klasik şerit + klasik bant | 50 | 0,727 | 0,508 | 0,598 | 0,682 | 0,476 | 0,561 | — | 0,2 |
| GelGenie test | b) U-Net şerit + U-Net bant | 50 | 0,846 | 0,490 | 0,620 | 0,787 | 0,455 | 0,577 | 0,838 / 0,817 | 16,2 |
| GelGenie test | c) Klasik şerit + U-Net bant (ablasyon) | 50 | 0,878 | 0,619 | 0,726 | 0,819 | 0,577 | 0,677 | 0,838 / 0,817 | 16,2 |
| external | a) Klasik şerit + klasik bant | 25 | 0,511 | 0,125 | 0,201 | 0,429 | 0,105 | 0,169 | — | 0,2 |
| external | b) U-Net şerit + U-Net bant | 25 | 0,761 | 0,307 | 0,438 | 0,634 | 0,256 | 0,364 | 0,691 / 0,723 | 16,8 |
| external | c) Klasik şerit + U-Net bant (ablasyon) | 25 | 0,714 | 0,176 | 0,283 | 0,589 | 0,145 | 0,233 | 0,691 / 0,723 | 16,8 |
| toplam | a) Klasik şerit + klasik bant | 75 | 0,693 | 0,376 | 0,488 | 0,643 | 0,348 | 0,452 | — | 0,2 |
| toplam | b) U-Net şerit + U-Net bant | 75 | 0,824 | 0,427 | 0,562 | 0,746 | 0,387 | 0,509 | 0,795 / 0,795 | 16,2 |
| toplam | c) Klasik şerit + U-Net bant (ablasyon) | 75 | 0,852 | 0,467 | 0,603 | 0,783 | 0,429 | 0,554 | 0,795 / 0,795 | 16,2 |
| toplam (8 görüntü hariç) | a) Klasik şerit + klasik bant | 67 | 0,707 | 0,391 | 0,503 | 0,656 | 0,362 | 0,467 | — | 0,2 |
| toplam (8 görüntü hariç) | b) U-Net şerit + U-Net bant | 67 | 0,826 | 0,423 | 0,559 | 0,752 | 0,385 | 0,509 | 0,797 / 0,793 | 16,3 |
| toplam (8 görüntü hariç) | c) Klasik şerit + U-Net bant (ablasyon) | 67 | 0,855 | 0,480 | 0,615 | 0,785 | 0,441 | 0,565 | 0,797 / 0,793 | 16,3 |

- Görüntüler U-Net'in eğitimde ve model seçiminde görmediği görüntülerdir: 5 klasörün test_images kısmı (50) ve external_gels (25).
- Etiketler GelGenie el çizimi maskelerinden Deney 2 ile aynı kurallarla otomatik türetildi (scripts/import_gelgenie.py); şeritler maskeden türetildiği için yaklaşıktır, birbirine değen bantlar tek bant sayılır.
- Bant ölçütü şeritten bağımsızdır; şerit ölçütü önce şerit eşleşmesi ister (Deney 2 ile aynı). Değerler tüm görüntülerin TP/FP/FN toplamından hesaplanır. Beklenen şerit sayısı etiketten verilmedi.
- Dice: U-Net maskesi ile el çizimi maske arasında piksel düzeyinde; 'toplam' bütün piksellerden, 'ort.' görüntü başına ortalama. Klasik yöntemin maskesi olmadığı için onda yok; c) satırı aynı maskeyi kullanır.
- Süre: görüntü başına, okuma + ön işleme dahil; c) klasik şerit ve U-Net çıkarımının toplamıdır.
- A) Klasik yöntemin ayarları Deney 2'de nathan_gels'in tamamında (37 görüntü) seçildi; nathan_gels'in 4 test görüntüsü bu 37 görüntünün içindedir. Klasik yöntem bu 4 görüntüyü ayar sırasında görmüştür.
- B) U-Net'in girdi biçimi (ters çevirmesiz, medyansız) bu kümedeki 4 görüntünün Dice değerine bakılarak seçildi (matthew_gels 105 ve 13, external Picture3 ve Picture5); maskeden şerit prototipine 105 ve Picture3 ile bakıldı (ayar değiştirilmedi).
- 'toplam (8 görüntü hariç)' satırı bu 8 görüntü (nathan_gels test 4 + matthew_gels 105, 13 + external Picture3, Picture5) çıkarılarak hesaplandı.
- Hata veren görüntü-yöntem satırı: 42 (per_image.csv 'hata' sütunu).
- Kaynak: GelGenie (Aquilina vd., 2025), CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949.
