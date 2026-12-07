# Sergi demosu: 01 → 05 tıklama sırası

Demo verisi **sentetiktir** (`data/demo/`, `scripts/make_demo.py`, seed 0): 2 000 bp rastgele dizi; XbaI (T^CTAGA)
250 ve 1400'de, SmaI (CCC^GGG) 700'de başlar. Gerçek bir organizma/plazmid değildir. 04'teki görüntü sentetik
üreticiden, merdiven "TEST MERDİVENİ — gerçek değil"dir; 05'teki puan **yazılım testidir, deney sonucu değildir**.
Bu akış `tests/test_demo.py::test_full_demo_flow_01_to_05` ile otomatik denenir. Süre: ~5 dk.

Başlatma: `calistir.bat` → tarayıcıda `http://localhost:8501`. Temiz başlangıç için kenar çubuğunda **Oturumu sıfırla**.

## 01 DNA ve Enzim Analizi

1. **Demo verisini yükle** düğmesine tıklayın. Girdi yöntemi "Demo verisi (sentetik)" olur; enzimler XbaI + SmaI,
   topoloji Doğrusal seçilir. Dizinin altında kaynak etiketi `sentetik` görünür.
2. **Kesim analizi yap** → kesimler 250, 702, 1400 (kesimden önceki son baz); parçalar **250 / 452 / 698 / 600 bp**
   (toplam 2 000 bp kontrolü "GEÇTİ"). Restriksiyon haritasını gösterin.
   - Anlatım: "Aynı dizinin parçalarını elle de hesaplayabiliriz: 250, 702−250 = 452, 1400−702 = 698, 2000−1400 = 600."

## 02 AI Enzim Optimizasyonu (isteğe bağlı, ~1 sn)

3. Kenar çubuğundan **02**'yi seçin → **Optimizasyonu çalıştır**. GA önerisi, fitness, tam arama optimumu ve
   rastgele aramayla karşılaştırma görünür (seed 0'da öneri: XbaI, fitness 0,90).
   - Anlatım: "Şu an katalogda 2 enzim var (3 kombinasyon); 10 enzimde 175 olur. GA'nın değeri büyük kataloglarda
     (Deney 4: 40 enzim, 760 098 kombinasyon)."
   - **"Önerilen kombinasyonu uygula" düğmesine BASMAYIN**: 01'in enzim seçimini değiştirir ve 01 sonucu geçersiz olur
     (geçersiz kılma özelliğini göstermek isterseniz basın, sonra 01'e dönüp kesimi yeniden yapın).

## 03 Sanal Jel

4. 01'e dönüp **Sanal jel oluştur**'a tıklayın (03 açılır) veya kenar çubuğundan **03**'ü seçin. Şeritler listesinde
   "01: XbaI + SmaI" (02 çalıştıysa "GA: XbaI" de) seçili gelir; jel otomatik çizilir.
5. Göç modelini (d = a − b·log10 bp) ve sarı kutudaki model sınırlılığı notunu gösterin. Merdiven verisi henüz yok
   (Merve) → jel merdivensiz, ölçek görünür aralık varsayımından.

## 04 Gerçek Jel Analizi

6. Kenar çubuğundan **04** → "Sentetik örnek" bölümünde **Modül 03 şeritlerini kullan** işaretli olsun →
   **Sentetik örnek üret**.
7. Sırasıyla gösterin: orijinal / işlenmiş görüntü, bulunan şeritler ve bantlar, "TEST MERDİVENİ — gerçek değil"
   uyarısı, kalibrasyon (R² ≈ 1, LOO hatası), sonuç tablosu ve precision/recall/F1 (sentetik etiketle karşılaştırma).
8. **Karşılaştırmaya gönder** (05 açılır).

## 05 Karşılaştırma ve Uzman Sistem

9. Beklenen kaynak "Modül 01 sonucu: XbaI + SmaI", gözlenen şerit "Şerit 2" → **4 eşleşen, 0 eksik, 0 fazla, uyum
   puanı 100**. Beklenen–gözlenen grafiğini, bulanık mantık bileşenlerini ve "puan doğruluk olasılığı değildir"
   notunu gösterin.
10. (02 çalıştıysa) Beklenen kaynağı **"GA önerisi: XbaI"** yapın, şerit "Şerit 2" kalsın → 2 eşleşen, 1 eksik,
    2 fazla, puan **42,9** (basit eşik 50). Anlatım: "Yanlış enzim varsayımı → eksik ve fazla bant → düşük uyum."
    Şeridi "Şerit 3" yaparsanız (GA şeridi) yine 100 olur.
11. Uzman sistem bölümü: kural tabanı henüz boş → "Kural tabanı bekleniyor (Merve)". Rapor (HTML) indirmesini gösterin.

## Sık sorunlar

- Bir düğme sonuç vermiyorsa: kenar çubuğunda **Oturumu sıfırla**, sonra 1. adımdan başlayın.
- 05 "Henüz hesaplanmadı" diyorsa: 01'de kesim ve 04'te analiz yapılmış olmalı; 01'de girdi değiştiyse eski sonuçlar
  bilerek silinir (geçersiz kılma).
- 8501 portu meşgulse Streamlit kendiliğinden sonraki boş portu (ör. 8502) kullanır; siyah pencerede yazan
  "Local URL" adresini açın.
