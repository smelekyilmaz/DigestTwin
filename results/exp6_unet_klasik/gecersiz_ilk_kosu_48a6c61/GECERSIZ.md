# GEÇERSİZ: Deney 6 ilk koşusu (48a6c61, 2026-12-13T23:45:14)

Bu klasördeki sonuçlar KULLANILMAZ.

- Neden: uygulamanın dosya boyutu sınırı (`config/image.yaml` `limits.max_file_mb: 5`) deneyde de uygulandı.
- Sonuç: 75 görüntünün 14'ü (GelGenie test 3, external 11; 7–31 MB) okunmadı. Bu görüntülerin bantları üç yöntemde
  de "bulunamadı" (FN) sayıldı; Dice ve süre değerlerine girmediler.
- Düzeltme: sınır yalnızca deney betiğinde kaldırıldı (`experiment_config`). Piksel sınırı korundu; uygulamadaki
  sınır değişmedi. Koşu düzeltilmiş betikle yeniden yapıldı; kayıtlar üst klasördeki `kosular.log` içinde.
