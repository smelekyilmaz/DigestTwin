# CLAUDE.md — DigestTwin

Bu dosya, bu depoda çalışan Claude Code için kalıcı kurallardır. Her oturumda otomatik okunur; kurallar her görevde geçerlidir.

## Proje

DigestTwin; restriksiyon enzimleriyle DNA kesimini simüle eden, genetik algoritmayla enzim kombinasyonu araştıran, sanal jel elektroforezi çizen, gerçek jel fotoğrafını analiz eden ve beklenen–gözlenen bantları bulanık mantık + kural tabanlı uzman sistemle karşılaştıran, çevrimdışı çalışan bir Streamlit uygulamasıdır.

- Ders: Yapay Zekâ ve Uzman Sistemler. Sergi: 7 Ocak 2027. Ardından bildiri ve makale.
- Ekip: Merve Sude Kaya ve Sümeyye Melek Yılmaz, eşit ortak. Tasarım, kod, literatür, deneyler ve rapor ortak yürütülür.
- Ekip kodu sergide canlı gösterecek ve savunacak. Bu yüzden her değişikliği anlaşılır biçimde açıkla.

## Beş bilimsel modül (sıra değişmez)

1. DNA ve Enzim Analizi: FASTA/metin girişi, doğrulama, 10 enzimlik katalog, kesim, parça uzunlukları, restriksiyon haritası.
2. AI Enzim Optimizasyonu: fitness, DEAP genetik algoritma, rastgele arama, tam arama, karşılaştırma.
3. Sanal Jel: d = a − b·log10(bp) göç modeli, DNA merdiveni, PNG/CSV çıktı.
4. Gerçek Jel Analizi: ön işleme, şerit ve bant tespiti, merdivenle kalibrasyon.
5. Karşılaştırma: Macar algoritmasıyla bant eşleştirme, bulanık mantık uyum puanı, uzman sistem açıklamaları, rapor.

Destekleyici ekranlar (Genel Bakış, Deneyler, Bilimsel Yöntemler) sadece mevcut sonuçları okur; kendileri bilimsel hesap yapmaz.

## Öncelik

- **Zorunlu (sergi):** 5 modülün çalışan çekirdeği, testler, çevrimdışı demo, sınırlılık notları, sonuçların geçersiz kılınması (DNA, topoloji, enzim seçimi, görüntü veya parametre değişince ona bağlı eski sonuçlar geçersiz sayılır ve ekranda geçerliymiş gibi kalmaz).
- **İyi olur:** Genel Bakış ekranı, halkasal plazmid haritası, Bilimsel Yöntemler sayfası, Deneyler ekranı.
- **Vakit kalırsa:** özel CSS, açık tema, şerit sürükle-bırak sıralama, U-Net.
Bir "İyi olur" veya "Vakit kalırsa" işi, "Zorunlu" işler bitmeden başlatılmaz.

## Mimari

```
app.py                  Streamlit giriş noktası
.streamlit/config.toml  koyu tema (önce bununla; özel CSS en son)
config/                 enzymes.yaml, ladders.yaml, fitness.yaml, fuzzy.yaml, expert_rules.yaml
digesttwin/             saf Python hesaplama paketi (Streamlit import ETMEZ)
  models.py exceptions.py sequence_io.py enzymes.py digest.py
  optimize/ gel/ image/ compare/
ui/                     sadece arayüz; digesttwin/ fonksiyonlarını çağırır
data/sequences data/gels data/demo
tests/ (fixtures/)  experiments/  scripts/  docs/  results/
```

- `digesttwin/` içindeki hiçbir dosya `streamlit` import etmez.
- Dosyaları ancak ilgili aşamada oluştur; boş modülü bitmiş gibi gösterme.
- Ayarlar ve bilimsel sabitler `config/` içinde; kod içine gömülmez.

## Teknoloji

Python 3.11 veya 3.12 (bilgisayarda hangisi kuruluysa; 3.13'te bütün paketler sorunsuz kurulmazsa 3.11/3.12 ile sanal ortam kur). Kütüphaneler: biopython, deap, numpy, pandas, scipy, matplotlib, streamlit, opencv-python-headless, scikit-image, pyyaml, pytest. Sürümler `requirements.txt` içinde sabit. Başka bağımlılık eklemeden önce sor. Harici API, CDN, çevrimiçi font veya model yok.

## Bilimsel kurallar

- Doğrusal DNA: n benzersiz kesim → n+1 parça. Halkasal: n kesim → n parça. Halkasal + 0 kesim → "kesilmedi" uyarısı.
- Parça toplamı her zaman DNA uzunluğuna eşit; kodda ve testte kontrol edilir.
- Aynı noktayı kesen enzimler tek kesim sayılır; kesen enzim adları korunur.
- Bio.Restriction `search()` konum kuralı varsayılmaz; küçük, elle hesaplanabilir diziyle testte doğrulanır.
- 10 enzim / en fazla 3 seçim = 175 boş olmayan kombinasyon. Bu ölçekte tam arama GA'dan ucuz olabilir; GA'nın her durumda üstün olduğu iddia edilmez. Ölçeklenme: 25/≤3 = 2 625, 40/≤5 = 760 098.
- Fitness ağırlıkları, bulanık üyelik aralıkları ve kurallar ayarlanabilir model tercihleridir; doğrulanmış bilimsel eşik gibi sunulmaz.
- Sanal jel bir modeldir: agaroz %, voltaj, süre, DNA miktarı, süper sarmal form ve bant yoğunluğu modellenmez. Bu not arayüzde hep görünür.
- Kalibrasyon aralığı dışındaki bp tahminleri güvenilir ölçüm gibi gösterilmez.
- Uyum puanı kesin doğruluk veya olasılık olarak sunulmaz; uzman sistem açıklamaları "olası açıklama"dır.

## Veri dürüstlüğü (kesin kurallar)

- Enzim adı, merdiven bp değeri, beklenen parça boyu, kural içeriği veya akademik kaynak **uydurma**. Eksikse `TODO: ekip kaynaktan dolduracak` yaz ve eksikliği raporla.
- Beklenen biyolojik değerler `source` alanı olan YAML dosyalarından okunur.
- Veri eksik olan referans testi `pytest.skip` ile gerekçesiyle atlanır; atlanan test "doğrulandı" diye raporlanmaz.
- Henüz hesaplanmamış sonuç yerine "Henüz hesaplanmadı" / "Deney sonucu mevcut değil" gösterilir; temsili veya sahte sayı gösterilmez.
- Demo verileri "gerçek", "referans" veya "sentetik" diye etiketlenir.
- Testleri çalıştırmadan geçtiğini söyleme; gerçek çıktıyı göster.

## DigestTwin U-Net (v2): eğitim verisi ve değerlendirme kuralı

Modül 04'ün varsayılan bant tespiti ekibin eğittiği U-Net modelidir (`gel_model.py`, `models/digesttwin_unet_v2.pt`; hocanın şartı nedeniyle zorunlu). Eğitimde kullanılan GelGenie verisi şöyledir:

- Eğitim (`images/` + `masks/`): matthew_gels, matthew_gels_2, nathan_gels, quantitation_ladder_gels, stella_gels_for_finetuning.
- Model seçimi (`val_images/` + `val_masks/`): aynı 5 klasör.
- Test (`test_images/` + `test_masks/`): aynı 5 klasör, eğitimde hiç kullanılmadı; Dice 0,80.
- external_gels: eğitimde ve seçimde kullanılmadı; dış test, Dice 0,739.
- lsdb_gels: kullanılmadı.

Kurallar:

- Deney 2–3'ün geliştirme ve test kümeleri (nathan_gels ve quantitation_ladder_gels) U-Net'in eğitim verisidir. U-Net bu kümelerde değerlendirilmez.
- Deney 2–3'ün kayıtlı klasik yöntem sonuçları değiştirilmez.
- U-Net ile klasik yöntemin karşılaştırması yalnızca U-Net'in görmediği görüntülerde yapılır: external_gels ve 5 klasörün `test_images/` kısmı. Bu ayrı bir iştir.

## Kod kuralları

- Değişken/fonksiyon adları ve docstring'ler İngilizce; arayüz metinleri ve kullanıcı hata mesajları Türkçe.
- Type hints ve dataclass kullan; özel hata sınıfları `exceptions.py` içinde.
- Rastgelelik içeren her fonksiyon `seed` alır; aynı seed aynı sonucu verir.
- `eval` / `exec` yok. HTML raporda kullanıcı girdileri escape edilir.
- Çalışmayan butonu çalışıyormuş gibi gösterme; gelecek aşama özelliğini "yakında" diye işaretle.
- İzin almadan büyük yeniden yazım yapma; mevcut çalışan özellikleri bozma.

## Çalışma protokolü

Her aşamaya başlamadan önce: mevcut dosyaları incele → yapılacaklar listesi → oluşturulacak/değişecek dosyalar → eksik veri ve bağımlılıklar → kabul kriterleri → **onay bekle**. (Ekip bunu plan modunda isteyebilir; plan onaylanmadan dosya değiştirme.)

Her aşama sırasında: sadece o aşamanın dosyalarını değiştir, komutları ve testleri gerçekten çalıştır, hata varsa nedenini açıkla ve düzelt, `docs/PROGRESS.md` dosyasını güncelle. Aşama bitince tek bir anlamlı git commit'i oluştur (Türkçe veya İngilizce kısa mesaj). `git push`, depo ayarı veya collaborator ekleme işlemlerini Melek yapar; sen sadece komutları yaz.

Bu CLAUDE.md dosyasını ekibin onayı olmadan değiştirme.

## Git ve ekip

İki kişilik ekip, tek bilgisayardan commit. Git ayarları sadece bu depo için (`--local`):

- Varsayılan yazar: Sümeyye Melek Yılmaz <0508melek@gmail.com> (GitHub: smelekyilmaz)
- Diğer üye: Merve Sude Kaya <mervesudekayaa@gmail.com> (GitHub: mervesudekaya)
- Uzak depo: https://github.com/smelekyilmaz/DigestTwin.git (dal: `main`; push'u Melek yapar)

Commit kuralları:

1. Ana yazar sırayla değişir. Son commit'in yazarı Melek ise sıradaki commit'in yazarı Merve olur, Merve ise Melek olur. Sıradaki yazar commit'ten önce `git log -1 --format="%an <%ae>"` ile bulunur.
   - Yazar Melek ise: varsayılan yazarla commit'lenir, mesajın sonuna boş bir satır ve
     `Co-authored-by: Merve Sude Kaya <mervesudekayaa@gmail.com>` eklenir.
   - Yazar Merve ise: `git commit --author="Merve Sude Kaya <mervesudekayaa@gmail.com>"` ile commit'lenir, mesajın sonuna boş bir satır ve
     `Co-authored-by: Sümeyye Melek Yılmaz <0508melek@gmail.com>` eklenir.
2. Commit'ten önce yazar ve ortak yazar kullanıcıya gösterilir.
3. Farklı bir kural sadece Melek açıkça isterse uygulanır.
4. Commit mesajlarına Claude için `Co-Authored-By` (veya benzeri) satırı eklenmez.

Her aşamanın sonunda şu başlıklarla Türkçe rapor ver:
1. Tamamlanan özellikler
2. Oluşturulan / değiştirilen dosyalar
3. Test sonuçları (gerçek çıktı)
4. Eksik veya bekleyen bilimsel veriler (ekipten beklenenler)
5. Bilimsel sınırlılıklar
6. Kodun ne yaptığının sade Türkçe açıklaması (5–10 satır)
7. Jürinin sorabileceği 3 soru ve kısa cevapları
8. Materials and Methods için 3–5 maddelik teknik not

## Aşama sırası

0. Altyapı: ortam, klasörler, requirements, config iskeletleri, check_env, minimal app.py, README, docs, git.
1. DNA modülü (çekirdek + testler) + minimal uygulama kabuğu (sidebar navigasyon, koyu tema config.toml ile).
2. GA modülü.
3. Sanal jel. → Burada Modül 1–3 uçtan uca çalışır (hedef: 13 Aralık).
4. Gerçek jel analizi.
5. Karşılaştırma, bulanık mantık, uzman sistem, rapor; uçtan uca entegrasyon.
6. Akademik deneyler ve ablasyon betikleri.
7. Arayüz cilası: Genel Bakış, Bilimsel Yöntemler, Deneyler ekranı, isteğe bağlı CSS.
8. Final: uçtan uca testler, çevrimdışı sergi modu, kurulum belgesi, jüri hazırlığı.

Bir sonraki aşamaya ekip onay vermeden geçme.
