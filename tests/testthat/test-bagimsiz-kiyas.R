# bağımsız kıyas: aynı veride R'nin stats ve kendi kesin dağılımlarıyla aynı sonuç.
# Veriler uydurmadır (sabit tohumla üretilir), gerçek veri değildir.

set.seed(20261030)
x <- round(rnorm(12, 1, 2), 2); y <- round(rnorm(10, 0, 2), 2)
x_bag <- c(3, 5, 5, 7, 8, 8, 8, 11, 12, 14); y_bag <- c(1, 2, 5, 5, 6, 8, 9, 9, 10)

test_that("isaret ve binom testi binom.test ile aynı", {
  expect_equal(binom_testi(9, 12)$p, stats::binom.test(9, 12)$p.value)
  expect_equal(binom_testi(3, 15, 0.4, "kucuk")$p, stats::binom.test(3, 15, 0.4, "less")$p.value)
  expect_equal(isaret_testi(x)$p, stats::binom.test(sum(x > 0), sum(x != 0))$p.value)
  expect_equal(oran_guven_araligi(9, 12, yontem = "clopper_pearson")$guven_araligi,
               as.numeric(stats::binom.test(9, 12)$conf.int))
})

test_that("Wilcoxon işaretli sıra testi wilcox.test ile aynı (kesin ve normal)", {
  expect_equal(wilcoxon_testi(x)$p, stats::wilcox.test(x)$p.value)
  expect_equal(wilcoxon_testi(x, 1, "buyuk")$p, stats::wilcox.test(x, mu = 1, alternative = "greater")$p.value)
  r <- suppressWarnings(stats::wilcox.test(x_bag, mu = 6, exact = FALSE, correct = FALSE))
  expect_equal(wilcoxon_testi(x_bag, 6, kesin = FALSE, sureklilik = FALSE)$p, r$p.value, tolerance = 1e-10)
  expect_equal(esli_wilcoxon(x[1:10], y)$p, stats::wilcox.test(x[1:10], y, paired = TRUE)$p.value)
})

test_that("Mann-Whitney wilcox.test ile aynı; Hodges-Lehmann kestirimi de", {
  r <- stats::wilcox.test(x, y, conf.int = TRUE)
  s <- mann_whitney(x, y)
  expect_equal(s$p, r$p.value); expect_equal(s$ek$hodges_lehmann, unname(r$estimate))
  r2 <- suppressWarnings(stats::wilcox.test(x_bag, y_bag, exact = FALSE, correct = TRUE))
  expect_equal(mann_whitney(x_bag, y_bag, kesin = FALSE)$p, r2$p.value, tolerance = 1e-10)
})

test_that("Ansari-Bradley ve Mood ansari.test / mood.test ile aynı istatistik", {
  expect_equal(ansari_bradley(x, y)$deger, unname(stats::ansari.test(x, y)$statistic))
  expect_equal(ansari_bradley(x, y)$p, stats::ansari.test(x, y)$p.value, tolerance = 1e-8)
  expect_equal(mood_testi(x, y, kesin = FALSE)$p, stats::mood.test(x, y)$p.value, tolerance = 1e-10)
})

test_that("Fisher kesin testi fisher.test ile aynı", {
  m <- matrix(c(8, 2, 1, 5), 2)
  expect_equal(fisher_kesin(m)$p, stats::fisher.test(m)$p.value)
  expect_equal(fisher_kesin(m, "buyuk")$p, stats::fisher.test(m, alternative = "greater")$p.value)
})

test_that("Kolmogorov-Smirnov ks.test ile aynı (uyum ve iki örneklem)", {
  r <- stats::ks.test(x, "pnorm", 1, 2, exact = TRUE)
  s <- ks_uyum(x, "pnorm", 1, 2)
  expect_equal(s$deger, unname(r$statistic)); expect_equal(s$p, r$p.value, tolerance = 1e-8)
  r2 <- stats::ks.test(x, y)
  expect_equal(ks_iki_orneklem(x, y)$deger, unname(r2$statistic)); expect_equal(ks_iki_orneklem(x, y)$p, r2$p.value, tolerance = 1e-8)
})

test_that("McNemar mcnemar.test ile aynı", {
  m <- matrix(c(20, 5, 12, 30), 2)
  expect_equal(mcnemar_testi(m, sureklilik = TRUE, kesin = FALSE)$p, stats::mcnemar.test(m)$p.value)
  expect_equal(mcnemar_testi(m, sureklilik = FALSE, kesin = FALSE)$p, stats::mcnemar.test(m, correct = FALSE)$p.value)
})

test_that("Kruskal-Wallis ve Friedman kruskal.test / friedman.test ile aynı (asimptotik)", {
  g <- list(A = x[1:6], B = y[1:5], C = x[7:12] + 1)
  expect_equal(kruskal_wallis(g, kesin = FALSE)$deger, unname(stats::kruskal.test(g)$statistic))
  expect_equal(kruskal_wallis(g, kesin = FALSE)$p, stats::kruskal.test(g)$p.value)
  m <- matrix(c(x[1:9], y[1:9], x[4:12] - 1), 9)
  expect_equal(friedman_testi(m, kesin = FALSE)$p, stats::friedman.test(m)$p.value)
})

test_that("Spearman ve Kendall cor.test ile aynı (bağsız veride kesin p)", {
  a <- x[1:10]; b <- y
  expect_equal(spearman(a, b)$deger, unname(stats::cor(a, b, method = "spearman")))
  expect_equal(kendall_tau(a, b)$deger, unname(stats::cor(a, b, method = "kendall")))
  expect_equal(kendall_tau(a, b)$p, stats::cor.test(a, b, method = "kendall")$p.value, tolerance = 1e-10)
  expect_equal(kendall_tau(x_bag[1:9], y_bag)$deger, unname(stats::cor(x_bag[1:9], y_bag, method = "kendall")))
})

test_that("ki-kare uyum chisq.test ile aynı", {
  o <- c(18, 25, 32, 25)
  expect_equal(ki_kare_uyum(o)$p, stats::chisq.test(o)$p.value)
  expect_equal(ki_kare_uyum(o, olasilik = c(.2, .3, .3, .2))$deger,
               unname(stats::chisq.test(o, p = c(.2, .3, .3, .2))$statistic))
})

test_that("kesin dağılımlar toplamı 1 ve bilinen dağılımlarla aynı", {
  expect_equal(sum(kendall_dagilimi(7)$olasilik), 1)
  d <- kendall_dagilimi(6); expect_equal(sum(d$olasilik[d$deger >= 11]), stats::cor.test(1:6, c(2, 1, 3, 4, 6, 5), method = "kendall",
                                                                                        alternative = "greater")$p.value)
  d <- dizi_dagilimi(6, 5); expect_equal(sum(d$olasilik), 1)
})
