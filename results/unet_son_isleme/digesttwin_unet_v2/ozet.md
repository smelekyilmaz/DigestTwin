### U-Net son işleme ayar seçimi (models/digesttwin_unet_v2.pt)

Veri: gerçek (GelGenie val; U-Net'in model seçiminde kullanıldı), n = 47. Kod: `6ac2454`. Model SHA-256: `796ec437cccf80ef…`.

**Seçilen:** son işleme yok. Gerekçe: en iyi F1 0.6981; bu F1'e 4 ayar eşit olarak sahip, kurala göre en basiti: bölme (belirginlik 0.1, aralık 5 px); son işlemesiz F1 0.6935, fark +0.0046 < 0.005; son işleme yok seçildi.

Sıra kuralın sırasıdır: önce bant F1 (büyükten küçüğe), eşitlikte daha basit ayar. = işaretli satırlar en yüksek F1'e eşit olarak sahiptir.

| # | Ayar | Bant P | Bant R | Bant F1 | Şerit F1 |
|---|---|---|---|---|---|
| 5 | bölme (belirginlik 0.1, aralık 5 px) | 0.787 | 0.627 | 0.698 = | 0.641 |
| 4 | bölme (belirginlik 0.1, aralık 3 px) | 0.787 | 0.627 | 0.698 = | 0.641 |
| 15 | leke < 10 px silinir; bölme (belirginlik 0.1, aralık 5 px) | 0.787 | 0.627 | 0.698 = | 0.641 |
| 14 | leke < 10 px silinir; bölme (belirginlik 0.1, aralık 3 px) | 0.787 | 0.627 | 0.698 = | 0.641 |
| 25 | leke < 20 px silinir; bölme (belirginlik 0.1, aralık 5 px) | 0.787 | 0.626 | 0.698 | 0.640 |
| 24 | leke < 20 px silinir; bölme (belirginlik 0.1, aralık 3 px) | 0.787 | 0.626 | 0.698 | 0.640 |
| 35 | leke < 40 px silinir; bölme (belirginlik 0.1, aralık 5 px) | 0.788 | 0.626 | 0.698 | 0.640 |
| 34 | leke < 40 px silinir; bölme (belirginlik 0.1, aralık 3 px) | 0.788 | 0.626 | 0.698 | 0.640 |
| 6 | bölme (belirginlik 0.1, aralık 8 px) | 0.787 | 0.626 | 0.697 | 0.640 |
| 16 | leke < 10 px silinir; bölme (belirginlik 0.1, aralık 8 px) | 0.787 | 0.626 | 0.697 | 0.640 |
| — | son işleme yok (karşılaştırma) | 0.794 | 0.616 | 0.693 | 0.640 |

- Val görüntüleri (5 klasörün val_images kısmı, 47) U-Net'in eğitiminde kullanılmadı ama MODEL SEÇİMİNDE kullanıldı; ağ için tamamen görülmemiş değildir. Deney 6'da yoktur; son işleme ayarı yalnızca bunlarda seçildi.
- Izgara ve seçim kuralı koşudan önce sabitlendi (betiğin başındaki açıklama).
- Yöntem: U-Net şerit + U-Net bant (b), şeritler ve bantlar son işlenmiş maskeden. Etiketler Deney 2/6 kurallarıyla; tolerans config evaluate.tolerance_px. Hata veren görüntü: 0.
- Kaynak: GelGenie (Aquilina vd., 2025), CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949.
- Gerekçe metni ve bu özet 2026-12-15 tarihinde kayıtlı izgara.csv'den yeniden yazıldı (koşu 6ac2454; koşu tekrarlanmadı, seçim değişmedi).
