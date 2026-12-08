# Deney veri şablonları

Değerler uydurulmaz; her satırı veriyi giren kişi doldurur. Boş satır betikte "veri bekleniyor" sayılır.

## data/exp1_scenarios.csv — Deney 1: NEB referanslarıyla karşılaştırma (NEBcutter + NEB haritaları)

İki satır türü vardır (`kaynak` sütunu; boşsa NEBcutter satırı). NEBcutter satırında `nebcutter_*` sütunları,
NEB harita satırında `harita_*` sütunları doldurulur.

| Sütun | Açıklama |
|---|---|
| senaryo | kısa ad (ör. S1) |
| dna_dosyasi | `data/sequences/` içindeki FASTA dosyası (sequences.yaml'da kayıtlı olmalı) |
| enzimler | `;` ile ayrılmış adlar (ör. `XbaI;SmaI`) |
| topoloji | `dogrusal` veya `halkasal` |
| nebcutter_parcalar | NEBcutter'ın verdiği parça boyları, `;` ile (bp) |
| nebcutter_kesim_konumlari | isteğe bağlı; NEBcutter'ın kesim konumları, `;` ile |
| nebcutter_konum_tanimi | konumlar girildiyse ZORUNLU: `sonraki_baz_1` (kesimden sonraki ilk baz, 1 tabanlı) veya `onceki_baz_1` (kesimden önceki son baz, 1 tabanlı). DigestTwin tanımı: kesimden önceki son baz (docs/ARCHITECTURE.md) |
| nebcutter_erisim_tarihi | YYYY-AA-GG |
| giren_kisi | ad soyad |
| digesttwin_parcalar | BİLGİ: DigestTwin'in parçaları (büyükten küçüğe, `;`); betik karşılaştırmada yeniden hesaplar |
| digesttwin_kesim_konumlari | BİLGİ: DigestTwin kesim konumları (kesimden önceki son baz, 1 tabanlı); betik yeniden hesaplar |
| kaynak | `NEBcutter V3`, `NEB harita PDF` veya `NEB Location of Sites PDF` |
| harita_durumu | harita satırı: `koordinat` (haritada konum var), `kesim_yok` (haritanın "no sites" listesinde), `harita_listelemiyor` (haritada yok: 0 veya 3+ kesim olabilir → "referans yok", tahmin edilmez) |
| harita_kesim_konumlari | `koordinat` ise haritadaki konumlar, `;` ile |
| harita_konum_tanimi | konum varsa ZORUNLU; NEB haritaları için `onceki_baz_1` (elle kontrol: `data/references/neb_harita_kesimleri.yaml`) |
| harita_dosyasi | belgenin dosya yolu (`data/references/neb/…`; NEB dosyaları depoda yok, URL + sha256 YAML'da) |
| ham_konumlar | isteğe bağlı: belgedeki dönüştürülmemiş sayılar (ör. "Location of Sites": tanıma dizisinin 5' ilk bazı) |
| ham_konum_tanimi | `ham_konumlar` doluysa: tanımı ve uygulanan dönüşüm |
| bilinen_fark | doluysa sonuç "…; bilinen tür farkı" (ör. λ cI857ind1 Sam7 ↔ NC_001416.1) |

## data/exp5_cases.csv — Deney 5: uçtan uca

| Sütun | Açıklama |
|---|---|
| vaka | kısa ad |
| goruntu | `data/gels/` içindeki görüntü |
| etiket_dosyasi | `data/gels/` içindeki etiket YAML'ı (`etiket: gerçek`) |
| dna_dosyasi | `data/sequences/` içindeki FASTA |
| enzimler | `;` ile ayrılmış |
| topoloji | `dogrusal` / `halkasal` |
| serit_adi | etiket dosyasında karşılaştırılacak örnek şeridin adı |
| uzman_degerlendirmesi | ELLE: uzmanın sonuç hakkındaki değerlendirmesi |
| degerlendiren | ELLE: değerlendiren kişi |

Merdiven, etiket dosyasındaki `merdiven` adıyla `config/ladders.yaml`'dan alınır.
