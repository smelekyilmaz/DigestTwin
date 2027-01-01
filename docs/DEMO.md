# Sergi demosu: pBAD24 ile 5 adım, ardından VDR kanıtı

Veri **gerçektir**: pBAD24 dizisi NCBI X81837.1 (`data/sequences/pBAD24_X81837.1.fasta`). Jel görüntüleri
yayınlardaki şekillerden kırpıldı (kaynaklar: README "Deney jelleri"). Demoda kullanılan `pbad24_sol_kirpilmis.png`
ve `vdr_tam.png` depoda yoktur; sergi bilgisayarındaki `Sergi_Jelleri` klasöründen yüklenir (depoda yalnız pBAD24
jelinin sağ yarısı var: `data/gels/literature/ilosvai2023_fig7_kirpilmis.png`).
Süre: ~5 dk. Puanlar doğruluk olasılığı değildir; açıklamalar "olası açıklama"dır.

Başlatma: `calistir.bat` → tarayıcıda `http://localhost:8501`. Temiz başlangıç için üst menünün sağındaki **Sıfırla**.
Başlangıç sayfasında **Yeni deney başlat →**.

## 1 · DNA ve enzimler

1. Girdi yöntemi **FASTA dosyası** → `pBAD24_X81837.1.fasta` yükleyin (4 542 bp).
2. DNA yapısı **Halkasal**; enzimler **HindIII + VspI**.
3. **Kesim analizi yap** → 2 kesim, 2 parça: **3 406 + 1 136 bp** (toplam 4 542 bp). Restriksiyon haritası ekranda değil, 5. adımdaki raporda yer alır.
   Parça sayısı 6'dan fazlaysa ekranda büyük yazıyla yalnız parça sayısı ("22 parça") ve altında aynı boylar
   gruplanmış liste çıkar (ör. "500 × 5").
4. Alttaki ana düğme **Enzim kombinasyonuna geç →**; **Sanal jele geç →** ikincildir.
   - Anlatım: "Halkasal DNA'da n kesim n parça verir; parçaların toplamı her zaman DNA uzunluğuna eşittir."

## 2 · Enzim kombinasyonu

5. **Kombinasyonu ara** → genetik algoritma önerisi **EcoRI, uygunluk puanı 0,40**; ekranda kaç kombinasyon
   denendiği ("175 kombinasyonun … denenerek bulundu; tam aramayla doğrulandı.") ve parça satırı ("1 parça, hepsi
   görünür" ya da "N parça, M tanesi görünür") yazar.
   - Anlatım: "10 enzim / en fazla 3 seçim = 175 kombinasyon; bu ölçekte tam arama da kesin cevabı verir. GA'nın
     her durumda üstün olduğunu iddia etmiyoruz; değeri büyük kataloglarda (40 enzim / ≤5 = 760 098 kombinasyon)."
   - **"Önerilen kombinasyonu uygula" düğmesine basmayın**: 1. adımın enzim seçimini değiştirir ve 1. adımın sonucu
     geçersiz olur (geçersiz kılmayı göstermek isterseniz basın, sonra 1. adıma dönüp kesimi yeniden yapın).

## 3 · Sanal jel

6. Jel kendiliğinden çizilir. Şeritler: merdiven, **Seçimin: HindIII + VspI** (1. adım) ve **Öneri: EcoRI**
   (2. adım); aynı adlar **Şeritler** seçim kutusunda da görünür. Bantlar beyaz-mor; aynı boydaki parçalar
   "500 bp × 5" diye yazılır, yakın etiketler aralanıp ince çizgiyle bandına bağlanır. Sarı kısa notu gösterin:
   "Bu teorik bir çizimdir; voltaj, süre, agaroz ve DNA miktarı hesaba katılmaz." (Uzun sınırlılık metni raporda.)
   - Anlatım: "Bant konumu d = a − b·log10(bp) göç modelinden gelir." (Formül ekranda yazmaz; raporda yer alır.
     Ekrandaki indirme: **Jel görüntüsünü indir**.)

## 4 · Gerçek jel analizi

7. **Gerçek jel analizine geç →** ile gelin ve `pbad24_sol_kirpilmis.png` yükleyin. Bant tespiti
   **DigestTwin V16.1 (U-Net++)** ile yapılır (model dosyası yoksa ekranda kullanılan yedek yöntem yazar). Bu jel
   için kayıtlı merdiven eşlemesi kendiliğinden gelir: merdiven **SM0311**, merdiven şeridi **Şerit 6**,
   kalibrasyon aralığı **750–10 000 bp**. Kayıtlı eşleme ve bulunan merdiven bantları tek kutuda yazar.
   **Bulunan bantlar** tablosunda her şerit tek satırdır (Şerit | Bant sayısı | Boylar); merdiven satırları,
   olasılık eşiği ve piksel ayrıntıları raporda. Sonra **Karşılaştırmaya gönder →**.
   - Anlatım: "Bu jelde merdiven bantlarının bp eşlemesi elle yapılıp kaydedildi; aralık dışındaki tahminleri
     güvenilir ölçüm saymıyoruz."

## 5 · Karşılaştırma

8. **Beklenen**: **HindIII + VspI**; **Jeldeki şerit**: **Şerit 2** → **2 eşleşen, 0 eksik, 0 fazla,
   uyum puanı 100**. Beklenen ve gerçek şeridi yan yana, eşleştirme tablosunu ve **Olası nedenler** bölümünü
   (uzman sistem) gösterin. Fark yoksa kutu yeşildir; fark olup bilinen bir neden yoksa kutu nötrdür (bir bant
   eşleştiyse "Kalan fark için bilinen bir neden bulunamadı…", hiç eşleşme yoksa "Bilinen bir neden bulunamadı.
   DNA'yı ve enzimi kontrol edin."). Puanın nasıl hesaplandığı (bulanık mantık) raporda.
9. İsteğe bağlı **Notlar** kutusuna bir not yazın; **Raporu indir (PDF)** (Microsoft Edge gerekir) veya
   **Raporu indir (HTML)**. Not raporun "Notlar" bölümünde görünür; restriksiyon haritası da raporda.

## Kanıt: aynı şerit, iki farklı DNA (VDR Şerit 7)

Amaç: puanın jele değil, beklenen DNA'ya göre değiştiğini göstermek. Jel aynı (`vdr_tam.png`, kayıtlı merdiven
eşlemesiyle), şerit aynı (**Şerit 7**), enzim aynı (**BsmI**, doğrusal DNA).

| 1. adımda yüklenen DNA (822 bp) | Beklenen parçalar | Şerit 7 sonucu |
|---|---|---|
| `VDR_b_tipi_kesilir.fasta` (b tipi; NG_008731.1:63335-64156) | 646 + 176 bp | 0 eşleşen, 1 eksik, 1 fazla → **uyum puanı 0** |
| `VDR_B_tipi_kesilmez.fasta` (B tipi; g.63980G>A) | 822 bp (kesilmez) | 1 eşleşen, 0 eksik, 0 fazla → **uyum puanı 99,8** |

Şerit 7'de yaklaşık 804 bp'lik tek bant görülür. Bu bant kesilmemiş B tipi beklentisine uyar, b tipi
beklentisine uymaz.

- Anlatım: "Bu, genotip için olası bir yorumdur; laboratuvar doğrulamasının yerini almaz."

## Sık sorunlar

- Bir düğme sonuç vermiyorsa: üst menünün sağındaki **Sıfırla**, sonra 1. adımdan başlayın.
- 5. adım "Henüz hesaplanmadı" diyorsa: 1. adımda kesim ve 4. adımda analiz yapılmış olmalı. 1. adımda DNA,
  topoloji veya enzim değiştiyse eski sonuçlar bilerek silinir (geçersiz kılma).
- 8501 portu meşgulse Streamlit sonraki boş portu (ör. 8502) kullanır; siyah pencerede yazan "Local URL"
  adresini açın.
