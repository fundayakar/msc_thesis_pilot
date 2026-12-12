[README.md](https://github.com/user-attachments/files/36268144/README.md)
# Sentinel-2 ile ortak tarla sınırları — Adams County pilotu

Funda Yakar · ODTÜ GGIT yüksek lisans tez pilotu · 2025 büyüme sezonu

[İki sayfalık pilot notu](docs/GGIT_Tez_Pilot_Notu_Funda_Yakar.docx) ·
[Türkçe karşılaştırma şekli](figures/Adams_sinir_ornekleri.png) ·
[Rapordaki sayıları kontrol etme betiği](verify_report.py)

Araştırma sorusu: Tekil Sentinel-2 tarihlerinde yakalanan ortak tarla sınırı
tepkileri, çok tarihli haritalarda hangi aşamada eleniyor? Daha fazlasını
korumanın tarla içi yanlış kenarlar açısından bedeli ne?

Alan: 12 × 12 km; EPSG:32611; [338000, 5180000, 350000, 5192000].
53 komşu tarla çifti, 122 ortak sınır parçası. Ana eşleşme kuralı:
10 referans noktasından en az 5’i çıkarılan kenara en fazla 20 m uzakta.
Kenar haritaları aynı geçerli görüntü alanında, blok başına yaklaşık %5
kenar pikseli bütçesinde değerlendirilir. Bu tek saha ve tek sezonla sınırlı
bir pilot; kenar eşleşmesi fiziksel sınırın kimliğini kanıtlamaz.

## Rapordaki sayı nereden geliyor?

| Rapordaki bulgu | Dosya | Satır / hesap |
| --- | --- | --- |
| 122 parça, 53 tarla çifti | [boundary_audit/sections.csv](boundary_audit/sections.csv) | Satır sayısı ve benzersiz `pair` sayısı |
| Tekil tarih medyanı 36 (21–47); 15 tarih birleşimi geçiyor; tipik örtüşme 28/39 | [boundary_audit/by_date.csv](boundary_audit/by_date.csv), [boundary_audit/sections.csv](boundary_audit/sections.csv) | Tekil tarih: `matched_at_20m >= 5`; birleşim: `fusion_33 >= 0.5`. Tarihe göre say; örtüşmeyi parça kimliğiyle ölç |
| 17 Temmuz: 37 ortak, 10 yalnızca tekil, 2 yalnızca birleşim | Aynı iki dosya | `date=2025-07-17`; küme kesişimi ve farkları. Sonuçtan sonra seçilmiş örnek |
| 39’a karşı 37 parça | [season_results/primary_sections_summary.csv](season_results/primary_sections_summary.csv) | `tensor_mean` ve `ridge_max`, `found` |
| 542’ye karşı 489 ortak sınır pikseli; 371’e karşı 1.464 tarla içi kenar | [season_results/pooled.csv](season_results/pooled.csv) | Aynı iki yöntem, `budget=0.05`, `tol=2` (piksel); `shared_hit`, `inside_edge` |
| Birleşimde kaçan 83 parçanın 55’i en az bir tarihte eşleşti | [boundary_audit/sections.csv](boundary_audit/sections.csv) | `fusion_33 < 0.5`; bu grupta `dates_ge_half >= 1` |
| 55 parçanın 53’ünde eşik öncesi aday var; yerel tepki %37, sıra 63. yüzdelik | [season_results/score_diagnostic.csv](season_results/score_diagnostic.csv) | Yukarıdaki 55 parça ve `tensor_mean`; `probes_any_score >= 5`, oran ve yüzdelik sütunlarının medyanı |
| Paralel kontrol: 80 parça, %48,8 / %18,1; +30,6 puan (%95 GA: +17,1 / +44,2) | [parallel_results/comparison.csv](parallel_results/comparison.csv) | `near, missed20, 20, 2, all`; paylar: `reference_hits` ve `control_weighted_hits`, payda: `sections` |
| İki yanlı kontrol: 56 parçada +20,5 puan; güneydoğuda ters fark (9 parça) | Aynı dosya | `near_both, missed20, 20, 2`; `all` ve `SE` |
| İlk görüntüyü hesaba katan seçim ana eşikte %36,3; daha basit kural %38,1 | [edges_out/pooled.csv](edges_out/pooled.csv) | `edge_aware` ve `edge_blind`; `budget=0.05`, `tol=2`, `shared_recall`; %3 ve %7 bütçe satırları duyarlılık kontrolü |

## Sonuçları inceleme (ham görüntü gerekmez)

CSV’ler hazır. Python 3 ile paket kökünde `python verify_report.py` çalıştırın.
Betik yalnızca Python standart kütüphanesini kullanır. QGIS’te
[`Adams_edge_maps.tif`](edges_out/Adams_edge_maps.tif) dosyasını açabilirsiniz;
bu küçük bir türetilmiş **kenar haritası**, ham görüntü değildir. Bantlar
tek tarih, spektral tamamlayıcı çift, ilk tarihi kullanan kenar seçici,
33 tarihli ortalama ve alternatif iki tarihli çifttir. Ayrıntılar alt
klasörlerdeki README dosyalarındadır. `tol` piksel, `tolerance_m` metredir.

## Ham veriden yeniden çalıştırma

1. [Google Earth Engine Code Editor](https://code.earthengine.google.com/) içinde
   [GGIT_Adams_2025.js](GGIT_Adams_2025.js) betiğini çalıştırın. İki GeoTIFF’i
   `upload/Adams_S2_2025_P1.tif` ve `upload/Adams_S2_2025_P2.tif` adlarıyla
   yerleştirin. Dahil edilen CSV orijinal tarih ve bant manifestosudur.
   Yeniden dışa aktarılan CSV farklıysa üzerine yazmadan önce band/tarih
   listesini karşılaştırın; katalog değişikliği birebir tekrarı etkileyebilir.
2. [WSDA Agricultural Land Use](https://agr.wa.gov/departments/land-and-water/natural-resources/agricultural-land-use)
   sayfasından **2025 Crop Distribution file geodatabase** arşivini alın.
   Açıldığında `stage/2025WSDACropDistribution.gdb/` bulunmalı. Canlı
   harita katmanı yerine arşivlenmiş file geodatabase gerekir; betik
   orijinal obje kimliklerini ve öznitelik tablosunu kullanır.
   Orijinal dosya kontrolleri: [input_sha256.txt](input_sha256.txt).
3. Python 3, NumPy, SciPy, pandas, scikit-learn, Matplotlib ve GDAL Python
   bağlamaları (OpenFileGDB sürücüsü) gerekir. GDAL kurulumunuzun kendi Python
   ortamını kullanın veya tüm modülleri tek ortamda kurun.

```bash
# Paket kökünde. Özgün CSV çıktılarını saklamak için kopyada çalıştırın.
python reference_edges.py       # GDAL: 10 m diziler, parsel rasterı, referans çizgileri
# İsteğe bağlı: spektral tarih seçimini de ham girdiden yeniden hesaplayın.
# python prior/pilot.py          # Adams_Pilot/ altında yeni tablolar
# Esas koşu, prior/ içindeki arşivlenmiş tarih seçimi tablolarını kullanır.
python edge_pilot.py            # ilk kenar deneyi ve tarih seçimi karşılaştırması
python export_edges.py          # GDAL: ilk kenar deneyinin GeoTIFF çıktısı
python -c "from osgeo import gdal; import numpy as np; d=gdal.Open('edges_out/Adams_edge_maps.tif'); b=d.GetRasterBand(4); assert b.GetDescription()=='all_dates'; np.save('audit_fusion.npy', b.ReadAsArray())"
python audit_boundaries.py      # tekil tarih ve birleşim eşleşmeleri
python control_geometry.py      # GDAL: kesin referans noktaları
python parallel_control.py      # 40–60 m kaydırılmış kontroller
python season_compare.py        # sabit bütçeli 33 tarih deneyi
python season_summary.py        # havuzlanmış ölçümler ve eşleştirilmiş farklar
python verify_report.py         # rapor sayılarını kontrol et
```

ZIP, büyük Sentinel-2 görüntülerini, WSDA ham arşivini ve ara dizileri
içermez. Bunlar olmadan sonuçların sayısal kontrolü yapılabilir; ham
görüntüden yeniden hesaplama yapılamaz. Herhangi bir GitHub deposu
oluşturulmadı; bu klasör doğrudan bir depo kökü olarak kullanılabilir.
