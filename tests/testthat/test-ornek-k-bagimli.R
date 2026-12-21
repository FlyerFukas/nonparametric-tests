# Bölüm 6 (6a, 6b) çözümlü örnekleri: bloklu tasarımlar.

test_that("gübre R = 22 / 22 / 23 / 33, ΣR² = 2586 (formülde 2589), FR = 5.16", {
  s <- friedman_testi(dv$b6_gubre_sira)
  expect_equal(unname(s$ek$sira_toplamlari), c(22, 22, 23, 33)); expect_equal(sum(s$ek$sira_toplamlari^2), 2586)
  yakin(s$deger, 5.16, 1e-9); expect_gt(s$p, 0.05)
})

test_that("serum R = 19.5 / 9 / 25.5, FR = 15.5 (bağ düzeltmesiz; düzeltmeli 15.94)", {
  s <- friedman_testi(dv$b6_serum)
  expect_equal(unname(s$ek$sira_toplamlari), c(19.5, 9, 25.5))
  yakin(s$ek$FR_duzeltmesiz, 15.5, 1e-9); yakin(s$deger, 15.943, 0.0005); expect_lt(s$p, 0.05)
  yakin(s$deger, unname(stats::friedman.test(dv$b6_serum)$statistic), 1e-9)
})

test_that("kobalt ayarlanmış sıralar ΣR.j² = 77215.5, ΣRi.² = 35177, ΣRij² = 11439; kritik 7.815", {
  s <- ayarlanmis_siralar(dv$b6_kobalt)
  expect_equal(unname(s$ek$islem_toplamlari), c(88.5, 101, 200, 138.5))
  expect_equal(c(sum(s$ek$islem_toplamlari^2), sum(s$ek$blok_toplamlari^2), sum(s$ek$siralar^2)), c(77215.5, 35177, 11439))
  yakin(stats::qchisq(0.95, 3), 7.815, 0.0005)
  expect_gt(friedman_testi(dv$b6_kobalt)$p, 0.05)       # kaynağın ön denemesi: Friedman fark bulmuyor
})

test_that("besleme süreleri ayarlanmış sıralar R.j = 36 / 113 / 151, T = 12.063", {
  s <- ayarlanmis_siralar(dv$b6_besleme)
  expect_equal(unname(s$ek$islem_toplamlari), c(36, 113, 151)); yakin(s$deger, 12.063, 0.0005)
})

test_that("Friedman çoklu karşılaştırma serum z = 2.05 sınır 8.697; besleme z = 2.33 sınır 9.32", {
  yakin(friedman_coklu(dv$b6_serum, alfa = 0.10, z = 2.05)$ek$sinir, 8.697, 0.0005)
  yakin(friedman_coklu(dv$b6_besleme, alfa = 0.10, z = 2.33)$ek$sinir, 9.32, 0.0005)
  yakin(stats::qnorm(1 - 0.10 / 6), 2.13, 0.005)        # kesin z; not 0.0167'yi 0.02'ye yuvarlıyor
})

test_that("şarap FR = 10.02, sınır 9.51, yalnız KA - DI farklı", {
  s <- friedman_testi(dv$b6_sarap)
  expect_equal(unname(s$ek$sira_toplamlari), c(16, 8.5, 7.5, 18)); yakin(s$ek$FR_duzeltmesiz, 10.02, 1e-9)
  k <- friedman_coklu(dv$b6_sarap, alfa = 0.10, z = 2.33)
  yakin(k$ek$sinir, 9.51, 0.005)
  expect_equal(paste(k$ek$karsilastirmalar$islem1, k$ek$karsilastirmalar$islem2)[k$ek$karsilastirmalar$anlamli], "KA DI")
})

test_that("boya Rhyne-Steel negatif sayıları 0 / 1 / 1, kritik 0 (blok sayısı 5)", {
  s <- rhyne_steel(dv$b6_boya, 1, "buyuk", alfa = 0.10, tekrar = 5000)
  expect_equal(unname(s$deger), c(0, 1, 1)); expect_equal(s$ek$kritik, 0); expect_equal(nrow(dv$b6_boya), 5)
})

test_that("köpek kreatin negatif sayıları 1 / 0 / 0", {
  expect_equal(unname(rhyne_steel(dv$b6_kreatin, 1, "buyuk", alfa = 0.10, tekrar = 2000)$deger), c(1, 0, 0))
})

test_that("serum blok kontrastı Z12 = 395, Z13 = -560, Z23 = -955; m = -55 / -450 / 505", {
  s <- blok_kontrast(dv$b6_serum)
  expect_equal(unname(c(s$ek$Z[1, 2], s$ek$Z[1, 3], s$ek$Z[2, 3])), c(395, -560, -955))
  expect_equal(unname(s$deger), c(-55, -450, 505)); expect_equal(unname(s$deger[1] - s$deger[2]), 395)
})

test_that("Page çocuklar L = 148.5 < 153; glikoz L = 1106, kesin %5 kritik 950", {
  a <- page_testi(dv$b6_cocuk)
  expect_equal(unname(a$ek$sira_toplamlari), c(22.5, 22.5, 27)); expect_equal(a$deger, 148.5); expect_gt(a$p, 0.05)
  b <- page_testi(dv$b6_glikoz_sira)
  expect_equal(b$deger, 1106); expect_lt(b$p, 0.05)
  d <- page_dagilimi(blok_siralari(dv$b6_glikoz_sira))
  expect_equal(min(d$deger[rev(cumsum(rev(d$olasilik))) <= 0.05]), 950)
})

test_that("çiçek Bell-Doksum ikinci sütun toplamı -3.47; BD2 = 10.11, karar değişmez", {
  s <- bell_doksum_bagimli(dv$b6_cicek_sira, dv$b6_cicek_normal)
  yakin(colSums(s$ek$skorlar), c(7.84, -3.47, -0.84, 9.44), 1e-9)
  yakin(s$deger, 10.106, 0.0005); expect_lt(s$p, 0.05)
})

test_that("sinek Durbin 5. gün sıraları veriyle çelişiyor (C = 0.142 en küçük); veriyle T = 6.0, karar değişmez", {
  s <- durbin_testi(dv$b6_sinek)
  expect_equal(unname(s$ek$sira_toplamlari), c(5, 6, 7, 5, 5, 9, 5)); yakin(s$deger, 6, 1e-9)
  R_not <- c(5, 5, 9, 5, 5, 8, 5)                       # kaynağın sıra toplamları
  yakin(12 * 6 / (3 * 7 * 2 * 4) * sum(R_not^2) - 3 * 3 * 6 * 4 / 2, 7.71, 0.005)
  expect_gt(s$p, 0.05)
})

test_that("biftek k = 2, r = 5; T = 9.0 < 11.07 → H0 reddedilemez (not tersini diyor)", {
  s <- durbin_testi(dv$b6_biftek)
  expect_equal(unname(unlist(s$ek[c("t", "b", "k", "r")])), c(6, 15, 2, 5))
  expect_equal(unname(s$ek$sira_toplamlari), c(5, 7, 8, 7, 10, 8))
  yakin(s$deger, 9, 1e-9); expect_gt(s$p, 0.05)
})

test_that("teşhis Cochran Q = 7.7 (4 bilgisiz satır)", {
  s <- cochran_q(dv$b6_teshis)
  yakin(s$deger, 7.7, 0.005); expect_equal(s$ek$bilgili_blok, 7)
})

test_that("makine ΣR = 24; Q = 6.75 < 7.815 → H0 reddedilemez", {
  s <- cochran_q(dv$b6_makine)
  expect_equal(sum(s$ek$blok_toplamlari), 24); yakin(s$deger, 6.75, 1e-9); expect_gt(s$p, 0.05)
})
