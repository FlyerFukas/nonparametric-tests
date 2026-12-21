# parametrik-olmayan

<p align="center">
  <img src=".github/kapak.gif" alt="Ozone readings on 116 days, heavily skewed: the mean is 42.1 while the median is 31.5" width="100%">
</p>

<p align="center"><b>Your data is not a bell curve. These tests never asked it to be.</b></p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-PolyForm%20Noncommercial-0b2545" alt="license: PolyForm Noncommercial"></a>
  <a href="DESCRIPTION"><img src="https://img.shields.io/badge/R-4.3%2B-276DC3" alt="R: 4.3+"></a>
  <a href="tests/testthat"><img src="https://img.shields.io/badge/tests-577%20passing-2e7d32" alt="tests: 577 passing"></a>
</p>

<p align="center">
  <a href="#try-it">Try it</a> · <a href="#which-question-which-function">Which question, which function</a> · <a href="#why-trust-it">Why trust it</a> · <a href="README.tr.md">Türkçe</a>
</p>

Take the ozone readings that come with R: 116 days in New York, 1973. The average is 42.1, but half of the days were below 31.5. A few extreme days pull the average up.

Delivery times, incomes, basket sizes and one-to-five ratings behave the same way. This R package compares them by rank: who is higher, and how often. One wild value cannot take over the result.

## An answer you can say out loud

Was July really worse than September?

```r
h <- airquality[!is.na(airquality$Ozone), ]
mann_whitney(h$Ozone[h$Month == 7], h$Ozone[h$Month == 9])
```

**Pick a random July day and a random September day: July has more ozone 77% of the time.** The typical gap is about 30 units, with a 95% interval of 13 to 44.

You can put that sentence in a report and nobody needs to ask what a p value is. The p value is there too (0.0005).

## Try it

```r
# install.packages("remotes")
remotes::install_github("FlyerFukas/parametrik-olmayan")

library(parametrikolmayan)
h <- airquality[!is.na(airquality$Ozone), ]
kruskal_wallis(h$Ozone, h$Month)      # do the months differ at all?
dunn_karsilastirma(h$Ozone, h$Month)  # if so, which ones?
```

Function names and the written explanations are in Turkish.

## Which question, which function

| Your question | Functions |
|---|---|
| Do two groups differ? | `mann_whitney`, `ortanca_testi`, `ks_iki_orneklem` |
| Did the same people change, before and after? | `esli_wilcoxon`, `esli_isaret_testi`, `mcnemar_testi` |
| Do three or more groups differ, and which? | `kruskal_wallis`, `dunn_karsilastirma`, `jonckheere_terpstra` |
| Everyone rated every option. Which one wins? | `friedman_testi`, `page_testi`, `cochran_q`, `kendall_w` |
| Is one group more spread out? | `ansari_bradley`, `mood_testi`, `siegel_tukey` |
| Do two things rise together? | `spearman`, `kendall_tau`, `kismi_kendall` |
| Is there a trend over time? | `mann_kendall`, `cox_stuart_testi`, `daniel_egilim` |

Small samples get exact p values, computed from the full distribution. Every result reports an effect size and lists the assumptions it checked.

## Why trust it

577 automated checks. Results are compared with R's `stats` functions and with independently computed exact distributions, and the worked examples are recalculated from their raw data. A [guide to choosing a method](dokuman/SECIM-REHBERI.md) (in Turkish) starts from the question you have.

Related: [kategorik-veri-analizi](https://github.com/FlyerFukas/kategorik-veri-analizi) for yes/no answers and percentages, [dogrusal-modeller](https://github.com/FlyerFukas/dogrusal-modeller) for comparing group means.

## Licence

Source-available. Free for personal use, study and research under [PolyForm Noncommercial 1.0.0](LICENSE). Commercial use needs a licence: see [COMMERCIAL.md](COMMERCIAL.md).

Built by [Furkan Akduman](https://flyerfukas.github.io): I build AI systems that check their own work. [More projects](https://github.com/FlyerFukas) · [LinkedIn](https://www.linkedin.com/in/furkanakduman/)
