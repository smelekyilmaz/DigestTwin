# Sergi demosu: 01 → 05 tıklama sırası

Demo verisi **sentetiktir** (`data/demo/`, `scripts/make_demo.py`, seed 0): 2 000 bp rastgele dizi; XbaI (T^CTAGA)
250 ve 1400'de, SmaI (CCC^GGG) 700'de başlar. Gerçek bir organizma/plazmid değildir. 04'teki görüntü sentetik
üreticiden, merdiven "TEST MERDİVENİ — gerçek değil"dir; 05'teki puan **yazılım testidir, deney sonucu değildir**.
Bu akış `tests/test_demo.py::test_full_demo_flow_01_to_05` ve `::test_demo_ga_steps_with_ten_enzyme_catalog` ile
otomatik denenir. Sayılar 10 enzimlik prototip kataloğuyla (2026-12-08) hesaplandı; katalog değişirse 02 ve 10. adım
sayıları değişir. Süre: ~5 dk.

Başlatma: `calistir.bat` → tarayıcıda `http://localhost:8501`. Temiz başlangıç için kenar çubuğunda **Oturumu sıfırla**.

## 01 DNA ve Enzim Analizi

1. **Demo verisini yükle** düğmesine tıklayın. Girdi yöntemi "Demo verisi (sentetik)" olur; enzimler XbaI + SmaI,
   topoloji Doğrusal, **DNA kaynağı "bilinmiyor (sentetik)"** seçilir. Dizinin altında kaynak etiketi `sentetik` görünür.
2. **Kesim analizi yap** → kesimler 250, 702, 1400 (kesimden önceki son baz); parçalar **250 / 452 / 698 / 600 bp**
   (toplam 2 000 bp kontrolü "GEÇTİ"). Restriksiyon haritasını gösterin.
   - Anlatım: "Aynı dizinin parçalarını elle de hesaplayabiliriz: 250, 702−250 = 452, 1400−702 = 698, 2000−1400 = 600."

## 02 AI Enzim Optimizasyonu (isteğe bağlı, ~1 sn)

3. Kenar çubuğundan **02**'yi seçin → **Optimizasyonu çalıştır**. GA önerisi, fitness, tam arama optimumu ve
   rastgele aramayla karşılaştırma görünür (seed 0'da öneri: **XbaI + EcoRI, fitness 0,95**; tam arama da aynı
   optimumu bulur). Sarı uyarı: 10 enzimin 7'si (BamHI, HindIII, PstI, SalI, XhoI, NotI, KpnI) demo dizisini kesmez.
   - Anlatım: "10 enzim / ≤3 seçim = 175 kombinasyon; bu ölçekte tam arama da kesin cevabı verir. GA'nın değeri
     büyük kataloglarda (Deney 4: 40 enzim, 760 098 kombinasyon)."
   - **"Önerilen kombinasyonu uygula" düğmesine BASMAYIN**: 01'in enzim seçimini değiştirir ve 01 sonucu geçersiz olur
     (geçersiz kılma özelliğini göstermek isterseniz basın, sonra 01'e dönüp kesimi yeniden yapın).

## 03 Sanal Jel

4. Kenar çubuğundan **03**'ü seçin: şeritler listesinde "01: XbaI + SmaI" ve (02 çalıştıysa) "GA: XbaI + EcoRI"
   seçili gelir; jel otomatik çizilir. (01'deki **Sanal jel oluştur** düğmesi yalnız 01 şeridini ekler; bu yoldan
   gidilirse GA şeridi 03'te elle seçilmelidir, yoksa 10. adımda "Şerit 3" olmaz.)
5. Göç modelini (d = a − b·log10 bp) ve sarı kutudaki model sınırlılığı notunu gösterin. İsterseniz **Merdiven**
   kutusundan NEB N0550 veya Thermo 10787018'i seçin (bp değerleri üretici belgelerinden): merdiven ilk şerit olarak
   çizilir. 04/05 adımlarını değiştirmez (04'teki sentetik görüntü yine TEST MERDİVENİ kullanır).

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
10. (02 çalıştıysa) Beklenen kaynağı **"GA önerisi: XbaI + EcoRI"** yapın, şerit "Şerit 2" kalsın → 2 eşleşen,
    2 eksik, 2 fazla, puan **17,8** (basit eşik 0). Elle: GA beklentisi 250/157/993/600, gözlenen 250/452/698/600 →
    250 ve 600 eşleşir. Anlatım: "Yanlış enzim varsayımı → eksik ve fazla bant → düşük uyum."
    Şeridi "Şerit 3" yaparsanız (GA şeridi) yine 100 olur.
11. Uzman sistem bölümü (kural tabanı: Merve, 2026-12-08; 10 kuralın hepsi etkin). 01 + Şerit 2'de "Hiçbir kural
    tetiklenmedi". GA önerisi + Şerit 2'de **K1 Kısmi kesim** (fazla 698 ve 452 bp, beklenen 157–993 bp arasında)
    olası açıklama olarak, kaynak bağlantısıyla görünür; altında tek satır **"Not (K4b, düşük öncelik): DNA ökaryotik
    kaynaklıysa CpG metilasyonu da olası."** (DNA kaynağı bilinmiyor; EcoRI CpG değeri "(scol)" = kısmi/belirsiz).
    Anlatım: "Bunlar olası açıklamalar; kural koşulları sabit fonksiyonlar, metinler ve kaynaklar YAML'da."
    İsteğe bağlı: 01'de DNA kaynağını "ökaryotik" yapıp 05'e dönün → K4b tam açıklama olur (sonuç yeniden hesaplanır);
    "bakteri / plazmit / faj" yapınca K4b hiç görünmez. Rapor (HTML) indirmesini gösterin; DNA kaynağı, açıklamalar ve
    bağlantılar raporda da var.

## Sık sorunlar

- Bir düğme sonuç vermiyorsa: kenar çubuğunda **Oturumu sıfırla**, sonra 1. adımdan başlayın.
- 05 "Henüz hesaplanmadı" diyorsa: 01'de kesim ve 04'te analiz yapılmış olmalı; 01'de girdi değiştiyse eski sonuçlar
  bilerek silinir (geçersiz kılma).
- 8501 portu meşgulse Streamlit kendiliğinden sonraki boş portu (ör. 8502) kullanır; siyah pencerede yazan
  "Local URL" adresini açın.
