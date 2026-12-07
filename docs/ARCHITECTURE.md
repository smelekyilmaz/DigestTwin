# DigestTwin Mimarisi

## Katmanlar

| Katman | Klasör | Görev | Kural |
|---|---|---|---|
| Hesaplama | `digesttwin/` | Bütün bilimsel hesaplar: dizi okuma, kesim, GA, jel modeli, görüntü analizi, karşılaştırma | `streamlit` import etmez; saf Python, test edilebilir |
| Arayüz | `ui/` (Aşama 1'de) + `app.py` | Girdi alma, sonuç gösterme, oturum durumu | Hesap yapmaz; `digesttwin/` fonksiyonlarını çağırır |
| Ayarlar | `config/*.yaml` | Enzim kataloğu, merdivenler, fitness, bulanık küme, kurallar | Biyolojik değerlerin `source` alanı vardır; kod içine gömülmez |
| Veri | `data/` | `sequences/`, `gels/`, `demo/` | Demo verileri "gerçek", "referans" veya "sentetik" diye etiketlenir |
| Çıktı | `results/` | Deney CSV'leri ve şekiller | CSV'ler depoda kalır; `results/tmp/` yok sayılır |

Hata sınıfları `digesttwin/exceptions.py` içindedir (`DigestTwinError` → `SequenceError`, `EnzymeError`, `ConfigError`). Arayüz bu hataları yakalayıp Türkçe mesajı gösterir.

## Modüller arası veri akışı

```
 FASTA/metin ──► [1] DNA ve Enzim Analizi ──► parçalar (bp), kesim konumları
 enzymes.yaml ─┘        │                          │
                        ▼                          ▼
              [2] AI Enzim Optimizasyonu   [3] Sanal Jel (d = a − b·log10(bp))
              (fitness.yaml, seed)          (ladders.yaml) ──► beklenen bantlar
              ──► önerilen enzim seti ──► [1]           │
                                                       ▼
 jel fotoğrafı ──► [4] Gerçek Jel Analizi ──► gözlenen bantlar (bp, kalibrasyon aralığı)
                                                       │
                                                       ▼
                   [5] Karşılaştırma: Macar eşleştirme ► bulanık uyum puanı (fuzzy.yaml)
                       ► uzman sistem "olası açıklama" (expert_rules.yaml) ► rapor
```

## Sonuçların geçersiz kılınması

Her sonuç, kendisini üreten girdilere (DNA, topoloji, enzim seçimi, görüntü, parametreler) bağlıdır. Bu girdilerden biri değişince ona bağlı sonuçlar geçersiz sayılır ve ekranda "Henüz hesaplanmadı" görünür. Örneğin DNA değişirse [1], [3] ve [5] geçersiz olur. Mekanizma `ui/session.py` içinde: her sonuç girdilerinin parmak iziyle (SHA-256) saklanır; parmak izi değişince sonuç ve `DIGEST_DEPENDENT_KEYS` listesindeki bağlı anahtarlar silinir. Sonraki aşamalar kendi sonuç anahtarlarını bu listeye ekler.

## Destekleyici ekranlar

Genel Bakış, Deneyler ve Bilimsel Yöntemler ekranları yalnızca mevcut sonuçları okur, kendileri hesap yapmaz (Aşama 7).
