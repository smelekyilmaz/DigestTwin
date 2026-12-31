# Gerçek jel deneyleri: şerit puanları

**Kaynak:** ekibin uygulamadaki elle test kayıtları, 28–31 Aralık 2026. Puanlar 5. adımın (Karşılaştırma) uyum
puanıdır (0–100). Uyum puanı bir doğruluk olasılığı değildir. Ortalamalar aşağıdaki şerit puanlarından hesaplandı.
Jel görüntülerinin kaynakları ve lisansları README'nin "Deney jelleri" bölümündedir.

## Şerit puanları

| Deney | Şerit: puan | Şerit sayısı | Ortalama |
|---|---|---|---|
| pBAD24 (sol yarı) | 1: 84,5 · 2: 100 · 3: 100 · 4: 73,7 · 5: 86,3 | 5 | 88,9 |
| pBAD24 (sağ yarı) | 2: 100 · 3: 74 · 4: 100 · 5: 100 · 6: 74 | 5 | 89,6 |
| pHAPE HindIII | 2: 99,2 | 1 | 99,2 |
| pHAPE BamHI | 2: 52,6 · 3: 60,9 · 4: 63,3 | 3 | 58,9 |
| VDR BsmI | 3: 74,1 · 5: 89,7 · 6: 94,9 · 7: 99,8 · 8: 100 · 9: 100 · 10: 99,5 · 11: 73,9 · 12: 100 | 9 | 92,4 |
| BCO2 SduI | 2: 42,9 · 3: 81,3 · 5: 74,1 · 6: 74,2 · 7: 74,1 · 8: 74,1 | 6 | 70,1 |
| AKR1C3 AleI | 3: 74,1 · 6: 59,9 · 14: 74,2 · 16: 74,2 · 17: 68 · 12: 17,8 · 5, 7, 9, 10, 11, 13: 0 | 12 | 30,7 |
| Lambda | şerit ayrıntısı kayıtlı değil | 8 | 31,2 |

## Deney özetleri

| Deney | Şerit | Eşleşen / beklenen bant | Ortalama uyum puanı | Sergide |
|---|---|---|---|---|
| pBAD24 | 10 | 14 / 14 | 89,2 (89,25) | evet |
| pHAPE | 4 | 44 / 52 | 69,0 | evet |
| VDR | 9 | 9 / 9 | 92,4 | evet |
| BCO2 | 6 | 6 / 6 | 70,1 | evet |
| AKR1C3 | 12 | 6 / 15 | 30,7 | hayır (başarısız) |
| Lambda | 8 | 38 / 66 | 31,2 | hayır (başarısız) |
| **Toplam (6 deney)** | **49** | **117 / 162 (%72)** | **62,0** | |
| **Sergideki 4 deney** | **29** | **73 / 81 (%90)** | **83,5** | |

Hesap notları:
- Ortalamalar şerit ortalamasıdır (her şerit eşit ağırlıklı). Genel ortalama 49 şeridin ortalamasıdır; lambda'nın
  şerit puanları kayıtlı olmadığından lambda 8 şerit × 31,2 olarak katıldı (sonuç 62,02).
- Sergideki 4 deneyin ortalaması 29 şeridin ortalamasıdır: 83,49.
- Eşleşen / beklenen bant sayıları ekibin kayıtlarından alınmıştır; bu dosyada yeniden hesaplanmadı.

## Yanlış DNA / enzim kontrolleri

Aynı şerit, yanlış beklentiyle karşılaştırılınca puan düşmelidir:

| Şerit | Doğru beklenti | Yanlış beklenti | Yanlış beklentiyle puan |
|---|---|---|---|
| pBAD24 sağ, Şerit 2 | HindIII + VspI (100) | yalnız HindIII | 0 |
| VDR, Şerit 7 | B tipi DNA (99,8) | b tipi DNA | 0 |
| BCO2, Şerit 8 | G tipi DNA (74,1) | A tipi DNA | 0 |

## Kapsam dışı bırakılanlar

- Karışık tipli şeritler puanlanmadı: VDR Şerit 1, 2, 4; BCO2 Şerit 4. Uygulama bir şeridi tek bir
  beklenen desenle karşılaştırır.
- TSP jeli denendi ve elendi.
- AKR1C3 ve lambda deneylerinde yöntem başarısız oldu (ortalama 30,7 ve 31,2). Bu deneyler sergide kullanılmıyor
  ama sonuçları burada gizlenmeden verilir.
