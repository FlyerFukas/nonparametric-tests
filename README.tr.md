# Parametrik Olmayan Testler

<p align="center">
  <img src=".github/kapak.gif" alt="116 günün ozon ölçümü, çok çarpık: ortalama 42,1, ortanca 31,5" width="100%">
</p>

<p align="center"><b>Verin çan eğrisine benzemiyor olabilir. Bu testler zaten öyle bir şey istemiyor.</b></p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-PolyForm%20Noncommercial-0b2545" alt="license: PolyForm Noncommercial"></a>
  <a href="DESCRIPTION"><img src="https://img.shields.io/badge/R-4.3%2B-276DC3" alt="R: 4.3+"></a>
  <a href="tests/testthat"><img src="https://img.shields.io/badge/tests-577%20passing-2e7d32" alt="tests: 577 passing"></a>
</p>

<p align="center">
  <a href="#dene">Dene</a> · <a href="#hangi-soru-hangi-fonksiyon">Hangi soru, hangi fonksiyon</a> · <a href="#neden-güvenesin">Neden güvenesin</a> · <a href="README.md">English</a>
</p>

R ile gelen ozon ölçümlerini alalım: 1973, New York, 116 gün. Ortalama 42,1 ama günlerin yarısı 31,5'in altında kalmış. Birkaç uç gün ortalamayı yukarı çekiyor.

Teslim süresi, gelir, sepet tutarı ve beş üzerinden verilen puanlar da böyle davranır. Bu R paketi onları sırayla karşılaştırıyor: kim daha yüksek ve ne sıklıkla. Tek bir uç değer sonucu ele geçiremiyor.

## Yüksek sesle söyleyebileceğin bir cevap

Temmuz gerçekten eylülden daha mı kötüydü?

```r
h <- airquality[!is.na(airquality$Ozone), ]
mann_whitney(h$Ozone[h$Month == 7], h$Ozone[h$Month == 9])
```

**Rastgele bir temmuz günüyle rastgele bir eylül günü seç: %77 olasılıkla temmuzda ozon daha yüksek.** Aradaki tipik fark 30 birim kadar, %95 aralığı 13 ile 44 arası.

Bu cümleyi rapora olduğu gibi yazabilirsin, kimse p değerinin ne olduğunu sormaz. İsteyene p değeri de var (0,0005).

## Dene

```r
# install.packages("remotes")
remotes::install_github("FlyerFukas/nonparametric-tests")

library(parametrikolmayan)
h <- airquality[!is.na(airquality$Ozone), ]
kruskal_wallis(h$Ozone, h$Month)      # aylar arasında fark var mı?
dunn_karsilastirma(h$Ozone, h$Month)  # varsa hangileri farklı?
```

## Hangi soru, hangi fonksiyon

| Sorun | Fonksiyonlar |
|---|---|
| İki grup farklı mı? | `mann_whitney`, `ortanca_testi`, `ks_iki_orneklem` |
| Aynı kişiler öncesi ve sonrasında değişti mi? | `esli_wilcoxon`, `esli_isaret_testi`, `mcnemar_testi` |
| Üç ya da daha çok grup farklı mı, hangileri? | `kruskal_wallis`, `dunn_karsilastirma`, `jonckheere_terpstra` |
| Herkes her seçeneği puanladı, hangisi önde? | `friedman_testi`, `page_testi`, `cochran_q`, `kendall_w` |
| Bir grup daha mı dağınık? | `ansari_bradley`, `mood_testi`, `siegel_tukey` |
| İki şey birlikte mi artıyor? | `spearman`, `kendall_tau`, `kismi_kendall` |
| Zaman içinde eğilim var mı? | `mann_kendall`, `cox_stuart_testi`, `daniel_egilim` |

Küçük örneklemde p değeri tam dağılımdan, kesin olarak hesaplanır. Her sonuç etki büyüklüğünü ve denetlediği varsayımları da yazar.

## Neden güvenesin

577 otomatik kontrol var. Sonuçlar R'nin `stats` fonksiyonlarıyla ve ayrıca hesaplanan kesin dağılımlarla karşılaştırılıyor, çözümlü örnekler ham veriden yeniden hesaplanıyor. [Seçim rehberi](dokuman/SECIM-REHBERI.md) sorudan başlayıp yönteme götürüyor.

İlgili: evet/hayır cevapları ve yüzdeler için [categorical-data-analysis](https://github.com/FlyerFukas/categorical-data-analysis), grup ortalamaları için [linear-models](https://github.com/FlyerFukas/linear-models).

## Lisans

Kaynağı açık. Kişisel kullanım, öğrenme ve araştırma için ücretsiz: [PolyForm Noncommercial 1.0.0](LICENSE). Ticari kullanım için izin gerekir: [COMMERCIAL.md](COMMERCIAL.md).

Yapan: [Furkan Akduman](https://flyerfukas.github.io/tr/). Kendi işini denetleyen yapay zekâ sistemleri kuruyorum. [Diğer projeler](https://github.com/FlyerFukas) · [LinkedIn](https://www.linkedin.com/in/furkanakduman/)
