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
