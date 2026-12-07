# data/gels — jel görüntüleri ve etiket dosyaları

Her görüntünün yanında aynı adlı bir etiket dosyası (`<ad>.yaml`) bulunabilir. Etiket dosyası Modül 04'te
görüntüyle birlikte yüklenirse tespit edilen bantlar etiketlerle karşılaştırılır (precision / recall / F1).

**Etiketler uydurulmaz.** Gerçek görüntü etiketlerini görüntüyü inceleyen kişi yazar; `uzman_kontrolu: evet`
yalnızca bir uzman kontrol ettiyse yazılır. Sentetik görüntüler (`etiket: sentetik`) gerçek jel verisi yerine geçmez;
başarı ölçüleri gerçek ve sentetik için ayrı raporlanır.

## Biçim (YAML; koordinatlar ORİJİNAL görüntünün pikselleri, y aşağı doğru artar)

```yaml
goruntu: jel_01.png                 # görüntü dosyasının adı
kaynak: "<kim, nerede, ne zaman çekti>"   # TODO olamaz
etiket: gerçek                      # gerçek | sentetik
dna: "<dizi adı / erişim numarası>"
enzimler: [XbaI, SmaI]
merdiven: "<config/ladders.yaml'daki merdiven adı>"
merdiven_seridi: "Şerit 1"          # seritler listesindeki ad
etiketleyen: "<ad soyad>"
uzman_kontrolu: hayır               # evet | hayır
notlar: []                          # isteğe bağlı
seritler:
  - ad: "Şerit 1"
    x_baslangic: 30                 # şeridin sol kenarı (px)
    x_bitis: 74                     # şeridin sağ kenarı (px)
    bantlar:
      - y: 120.5                    # bandın merkezi (px)
        bp: [1000]                  # isteğe bağlı; birlikte göç eden parçalar birlikte yazılır
```

Modül 04'teki "Sentetik örnek üret" düğmesi bu biçimde otomatik etiket üretir (`etiketleyen: otomatik (synthetic.py)`,
`uzman_kontrolu: hayır`).

## GelGenie etiketleri (dış veri, CC BY 4.0)

Kaynak: **Aquilina vd. (2025), GelGenie veri seti, Zenodo DOI 10.5281/zenodo.14641949, lisans CC BY 4.0.**
Görüntüler ve elle çizilmiş bant maskeleri GelGenie ekibine aittir; `data/gels/gelgenie/` altında durur ve
depoya eklenmez (`.gitignore`). `scripts/import_gelgenie.py` maskelerden bu biçimde etiket üretir:

- `etiket: gerçek`, `kaynak: "GelGenie (Aquilina vd., 2025), CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949"`,
  `etiketleyen: "GelGenie ekibi (elle segmentasyon)"`, `uzman_kontrolu: hayır`, `merdiven` boş, **`bp` boş**
  (merdiven ürünü veri setinde belirtilmemiş).
- Bant = maskedeki bağlı bileşen, `y` = bileşenin ağırlık merkezi. GelGenie'de şerit etiketi yoktur; şeritler
  bantların x aralıklarından **otomatik türetilir** (her dosyanın `notlar` alanında yazılı).
- Örnek: [gelgenie_ornek_etiket.yaml](gelgenie_ornek_etiket.yaml) (nathan_gels/test, UVP01949May172019).
- **Etiket notu:** Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir. Bu yüzden iki ölçüt raporlanır: şerit tabanlı ve şeritten bağımsız bant ölçütü.
