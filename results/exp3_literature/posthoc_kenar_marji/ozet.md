# Deney 3 (literatür jeli) — özet — DÜZELTME SONRASI, POST-HOC, RESMI DEĞIL

**Düzeltme sonrası, post-hoc, resmi değil.** Bant kenar kuralı k = 30 px (geliştirme kümesinde seçildi; experiments/exp2_edge_margin.py). Resmi sonuç ../ozet.md'dedir ve DEĞİŞMEDİ; bu koşu yalnız bilgi içindir, bir kez çalıştırıldı.

Veri: literatür jeli (DiBartolomeis 2011 Fig. 3, CC BY-NC-SA 3.0; TEST verisi); düzeltme sonrası, post-hoc, resmi değil. DiBartolomeis SM, CBE—Life Sci Educ 2011;10(1):95–110, Figure 3 (DOI 10.1187/cbe.10-07-0098, PMC3046893), CC BY-NC-SA 3.0. TEST verisi: bu görsele göre hiçbir algoritma parametresi değiştirilmedi; dev set (nathan_gels) ile karıştırılmaz.

## Resmi sonuç (otomatik)

**M2 kuyuları tespit edilemedi (2/2), M3 bulundu (2/2); otomatik uçtan uca karşılaştırma yapılamadı.**

- M2 sol: şerit sınırı hatası (otomatik şerit 1 iki kuyuyu kapsıyor: M2 ve komşu plazmit kuyusu R).
- M2 sağ: kuyu (şerit 5 ile 6 arası) otomatik bulunamadı.
- Kuyu tespiti için yalnız jel alanına kırpıldı (x 30–436, y 25–516); kırpmasız 0 şerit, kırpmalı 9/26 şerit.

## YARI-MANUEL (M2 kuyusu elle koordinat, M3 otomatik şerit) — 4 karşılaştırma × 2 kalibrasyon

Kuyu ataması Merve (2026-12-08, bant desenine göre). M2 aralıkları elle (profil tepesine hizalı: sol 56–68, sağ 253–266 px), M3 otomatik şerit 5 / 9. Merdiven bp = 01 parçaları, 05 birlikte göç kuralıyla (gel.yaml 0,02) birleştirilmiş; bant sayısı eşit değilse eşleme yapılmaz (elle eşleme yok). DNA kaynağı: bakteri / plazmit / faj (λ). Kalibrasyon: yerel interpolasyon (04 varsayılanı) ve doğrusal.

| test | yari | kalibrasyon | merdiven_seridi_bant | merdiven_bant_beklenen | kalibrasyon_durumu | eslesen | eksik | fazla | kalibrasyon_disi_beklenen | ort_mutlak_hata_yuzde | kapsama | uyum_puani | kategori |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | sol | yerel interpolasyon (noktadan noktaya) | 6 | 7 | kurulamadı: Merdiven şeridinde 6 bant bulundu, merdivende 7 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| A | sol | doğrusal | 6 | 7 | kurulamadı: Merdiven şeridinde 6 bant bulundu, merdivende 7 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| A | sağ | yerel interpolasyon (noktadan noktaya) | 6 | 7 | kurulamadı: Merdiven şeridinde 6 bant bulundu, merdivende 7 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| A | sağ | doğrusal | 6 | 7 | kurulamadı: Merdiven şeridinde 6 bant bulundu, merdivende 7 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| B | sol | yerel interpolasyon (noktadan noktaya) | 10 | 11 | kurulamadı: Merdiven şeridinde 10 bant bulundu, merdivende 11 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| B | sol | doğrusal | 10 | 11 | kurulamadı: Merdiven şeridinde 10 bant bulundu, merdivende 11 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| B | sağ | yerel interpolasyon (noktadan noktaya) | 9 | 11 | kurulamadı: Merdiven şeridinde 9 bant bulundu, merdivende 11 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |
| B | sağ | doğrusal | 9 | 11 | kurulamadı: Merdiven şeridinde 9 bant bulundu, merdivende 11 bant var. Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun. | — | — | — | — | — | — | — | — |

### Merdiven şeridi bant konumları (işlenmiş görüntü, y px; yükseklik 491 px)

- Test A, sol (merdiven M2): 6 bant, y = 48.3, 79.0, 105.8, 147.0, 225.8, 242.6; merdiven bp = 23130, 9416, 6682, 4361, 2322, 2027, 564
- Test A, sağ (merdiven M2): 6 bant, y = 44.9, 75.9, 102.6, 143.7, 220.9, 237.8; merdiven bp = 23130, 9416, 6682, 4361, 2322, 2027, 564
- Test B, sol (merdiven M3): 10 bant, y = 48.4, 129.4, 146.4, 167.9, 237.1, 244.4, 266.6, 284.2, 325.6, 371.9; merdiven bp = 21226, 5060, 4268, 3530, 2027, 1904, 1709, 1375, 947, 831, 564
- Test B, sağ (merdiven M3): 9 bant, y = 52.5, 133.5, 150.3, 172.2, 243.0, 250.1, 273.2, 291.1, 333.5; merdiven bp = 21226, 5060, 4268, 3530, 2027, 1904, 1709, 1375, 947, 831, 564

### Not (düzeltme sonrası, post-hoc, resmi değil)

- Bu koşu için ayrıca elle inceleme notu yazılmadı; merdiven bant konumları yukarıda. Bant sayısı eşitliği yine doğru eşlemeyi garanti etmez.

### Uzman sistem (olası açıklamalar; kesin neden değil)

- Test A, sol, yerel interpolasyon (noktadan noktaya): uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test A, sol, doğrusal: uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test A, sağ, yerel interpolasyon (noktadan noktaya): uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test A, sağ, doğrusal: uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test B, sol, yerel interpolasyon (noktadan noktaya): uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test B, sol, doğrusal: uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test B, sağ, yerel interpolasyon (noktadan noktaya): uzman sistem çalıştırılmadı (kalibrasyon yok).
- Test B, sağ, doğrusal: uzman sistem çalıştırılmadı (kalibrasyon yok).

## Notlar

- Sol M2'de fazla bant çıkarsa tabloda "komşu kuyudan sızma olabilir (hipotez)" diye işaretlidir; aralık değiştirilmedi.
- Görünmeyen / eksik / birleşmiş bantlar için biyolojik açıklama yazılmadı (hipotez, kaynak gerekli).
- Uyum puanı kesin doğruluk veya olasılık değildir; bulanık üyelikler model tercihidir.
- λ/HindIII bu dizide 7 parça (6682 bp; ticari belgelerde 6557 + 125 bp) — açıklama ve kaynak Merve'den bekleniyor.
- Bant tabloları: test{A,B}_{sol,sag}_{local,linear}_bantlar.csv; özet JSON'lar aynı adla; bindirmeler test*_overlay.png.
