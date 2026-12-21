# Tek örneklem yöntemlerinin çözümlü örnekleri.

test_that("rasgeleleştirilmiş binom testi, red bölgeleri", {
  a <- rasgele_test(10, 0.5, 0.05, "kucuk")
  expect_equal(a$ek$red, c(0, 1)); expect_equal(a$ek$sinir, 2)
  b <- rasgele_test(10, 0.5, 0.05, "buyuk")
  expect_equal(b$ek$red, c(10, 9)); expect_equal(b$ek$sinir, 8)
  c <- rasgele_test(10, 0.5, 0.05)
  expect_equal(c$ek$red, c(0, 1, 9, 10)); expect_equal(c$ek$sinir, c(2, 8))
})

test_that("γ tablo yuvarlamasıyla 39/46 ve 28/92; kesin değerler 0.893 ve 0.324", {
  yakin(rasgele_test(10, 0.5, 0.05, "kucuk")$deger, (0.05 - 11 / 1024) / (45 / 1024), 1e-9)
  expect_gt(abs(rasgele_test(10, 0.5, 0.05, "kucuk")$deger - 39 / 46), 0.04)
  yakin(rasgele_test(10, 0.5, 0.05)$deger, (0.05 - 22 / 1024) / (90 / 1024), 1e-9)
})

test_that("kalp hastaları işaret testi K = 1, n = 10, P(K <= 1) = 0.0108, z = -2.53 / -2.21", {
  s <- isaret_testi(dv$b2_kalp, 3.5, "kucuk")
  expect_equal(s$deger, 1); expect_equal(s$ek$n, 10)
  yakin(s$p, 0.0108, 0.0002)
  yakin((1 - 5) / sqrt(2.5), -2.53, 0.005)
  yakin(s$ek$z, -2.21, 0.005)
})

test_that("güvercinler K = 9, n = 10", {
  g <- dv$b2_guvercin
  s <- binom_testi(sum(g <= 90 | g >= 270), 10, 0.5)
  expect_equal(s$deger, 9)
  yakin((9 - 5) / sqrt(2.5), 2.53, 0.005)
})

test_that("uyku ortanca GA, klasik kuralı K = 4 → [1.99, 4.01] %92.3; muhafazakâr kural daha geniş", {
  s <- isaret_testi(dv$b2_uyku, 3, kural = "yakin")
  expect_equal(s$guven_araligi, c(1.99, 4.01))
  yakin(s$guven_duzeyi, 0.9234, 0.0005)
  m <- isaret_testi(dv$b2_uyku, 3)
  expect_equal(m$guven_araligi, c(1.9, 8.11))
  expect_gte(m$guven_duzeyi, 0.95)
})

test_that("eğitim süresi ortanca GA [7, 13]", {
  s <- isaret_testi(dv$b2_egitim, 10)
  expect_equal(s$guven_araligi, c(7, 13)); expect_equal(s$ek$ga_k, 3)
})

test_that("P(K <= 3 | 15) = 0.0176", {
  yakin(stats::pbinom(3, 15, 0.5), 0.0176, 0.00005)
  expect_gt(abs(stats::pbinom(3, 15, 0.5) - 0.0221), 0.004)
})

test_that("IQ Wilcoxon T+ = 64.5, T- = 40.5, n = 14, kritik T(14, .05 iki yanlı) = 21", {
  s <- wilcoxon_testi(dv$b2_iq, 107)
  expect_equal(s$ek$T_arti, 64.5); expect_equal(s$ek$T_eksi, 40.5); expect_equal(s$ek$n, 14)
  expect_equal(max(which(stats::psignrank(0:105, 14) <= 0.025)) - 1, 21)
  expect_gt(s$p, 0.05)
})

test_that("IQ p aralığı 0.278-0.303 n = 15 sütunundan; n = 14 ile iki yanlı 0.463-0.502", {
  yakin(2 * stats::psignrank(c(40, 41), 15), c(0.278, 0.303), 0.0015)
  yakin(2 * stats::psignrank(c(40, 41), 14), c(0.463, 0.502), 0.0005)
})

test_that("eğitim2 15 - 11.6 = 3.4, T- = 19; n = 15 kritik 30", {
  s <- wilcoxon_testi(dv$b2_egitim2, 11.6, "buyuk")
  expect_equal(s$ek$T_eksi, 19)
  expect_equal(max(which(stats::psignrank(0:120, 15) <= 0.05)) - 1, 30)
  expect_lt(s$p, 0.05)                                  # karar değişmez: H0 reddedilir
})

test_that("16 işaretlemenin her birinin olasılığı 1/16 = 0.0625", {
  d <- isaretli_skor_dagilimi(1:4)
  expect_equal(length(d$deger), 11)
  yakin(min(d$olasilik), 0.0625, 1e-12)
})

test_that("psikoloji skorları Walsh GA: HL = 31.45, K = 9, [27.75, 35.05] %95.12", {
  s <- wilcoxon_testi(dv$b2_psikoloji)
  expect_equal(s$ek$walsh_sayisi, 55); expect_equal(s$ek$hodges_lehmann, 31.45); expect_equal(s$ek$walsh_K, 9)
  expect_equal(s$guven_araligi, c(27.75, 35.05))
  yakin(s$guven_duzeyi, 0.9512, 0.0001)
})

test_that("kitap sayfaları %95 [200.5, 433], %99 [185, 455.5]", {
  expect_equal(wilcoxon_testi(dv$b2_kitap, guven = 0.95)$guven_araligi, c(200.5, 433))
  expect_equal(wilcoxon_testi(dv$b2_kitap, guven = 0.99)$guven_araligi, c(185, 455.5))
})

test_that("20 hayvandan 15'i ağır: P(X = 15) = 0.015, P(X >= 15) = 0.021", {
  yakin(stats::dbinom(15, 20, 0.5), 0.015, 0.0005)
  yakin(binom_testi(15, 20, 0.5, "buyuk")$p, 0.021, 0.0005)
})

test_that("böbrek S = 11, n = 25, p0 = 0.27: P(S >= 11) = 0.05", {
  yakin(binom_testi(11, 25, 0.27, "buyuk")$p, 0.05, 0.0005)
})

test_that("Georgia süreklilik düzeltmeli z = -1.28", {
  z <- (23 + 0.5 - 50 * 0.56) / sqrt(50 * 0.56 * 0.44)
  yakin(z, -1.28, 0.005)
  expect_gt(binom_testi(23, 50, 0.56, "kucuk")$p, 0.05)   # karar değişmez
})

test_that("apandisit S = 3, n = 19: P(r <= 3) = 0.0022", {
  yakin(binom_testi(3, 19, 0.5, "kucuk")$p, 0.0022, 0.00005)
  yakin(stats::pbinom(5, 19, 0.5), 0.0318, 0.00005)
})

test_that("bitki 682 / 925, p0 = 3/4: z = -0.854, iki yanlı p = 0.392", {
  z <- (682 + 0.5 - 925 * 0.75) / sqrt(925 * 0.75 * 0.25)   # süreklilik düzeltmeli
  yakin(z, -0.8542, 0.0005)
  yakin(2 * stats::pnorm(z), 0.392, 0.0015)
  yakin(binom_testi(682, 925, 0.75)$p, 0.392, 0.025)
})

test_that("Spencer 5/17 %95 Clopper-Pearson (0.103, 0.560))", {
  s <- oran_guven_araligi(5, 17, 0.95, "clopper_pearson")
  yakin(s$guven_araligi, c(0.103, 0.560), 0.0006)
  yakin(oran_guven_araligi(5, 17, 0.90, "clopper_pearson")$guven_araligi[1], 0.124, 0.0005)  # kaynağın alt sınırı %90 sütunu
})

test_that("974 işçi %38.7 → (0.356, 0.418); 20 okulda 7 → (0.141, 0.559) (Wald)", {
  yakin(oran_guven_araligi(377, 974, yontem = "wald")$guven_araligi, c(0.356, 0.418), 0.0006)
  yakin(oran_guven_araligi(7, 20, yontem = "wald")$guven_araligi, c(0.141, 0.559), 0.0006)
})

test_that("ek örnek x* = 193, p* = 0.75: T1 = 7, T2 = 6, P(Y <= 7) = 0.0173, p = 0.0346", {
  s <- yuzdelik_testi(dv$b2_sinav, 193, 0.75)
  expect_equal(c(s$ek$T1, s$ek$T2), c(7, 6))
  yakin(s$ek$P_alt, 0.0173, 0.00005); yakin(s$p, 0.0346, 0.00005)
})

test_that("n = 16 üst çeyrek %90 GA, r = 9, s = 15, düzey 0.9094 (klasik kuralı)", {
  s <- yuzdelik_guven_araligi(1:16, 0.75, 0.90, kural = "yakin")
  expect_equal(c(s$ek$r, s$ek$s), c(9, 15))
  yakin(s$guven_duzeyi, 0.9094, 0.00005)
})

test_that("Atlanta ısı sapmaları n1 = 16, n2 = 14, r = 8 < 10 → rasgele değil", {
  s <- dizi_testi(dv$b2_isi, esik = 0)
  expect_equal(s$deger, 8); expect_equal(sort(c(s$ek$n1, s$ek$n2)), c(14, 16))
  expect_lt(s$p, 0.05)
})

test_that("güneş yüzdeleri n1 = 19, n2 = 11, r = 14, kritik 9 / 21 → rasgele", {
  s <- dizi_testi(dv$b2_gunes, esik = 50)
  expect_equal(s$deger, 14); expect_equal(sort(c(s$ek$n1, s$ek$n2)), c(11, 19))
  expect_gt(s$p, 0.05)
})

test_that("n1 = n2 = 2 için 6 diziliş", {
  d <- dizi_dagilimi(2, 2)
  expect_equal(d$deger, 2:4); yakin(d$olasilik * 6, c(2, 2, 2), 1e-12)
})

test_that("Poisson uyumu λ = 1.645 kestirildi, sd 4; χ² ≈ 4.9", {
  f <- dv$b2_anket; lam <- sum(f * 0:8) / sum(f)
  yakin(lam, 1.645, 1e-9)
  pr <- c(stats::dpois(0:4, lam), 1 - stats::ppois(4, lam))
  s <- ki_kare_uyum(c(f[1:5], sum(f[6:9])), pr, tahmin_sayisi = 1)
  expect_equal(s$ek$sd, 4)
  yakin(s$deger, 4.974, 0.1)                              # not beklenenleri yuvarlıyor
  expect_gt(s$p, 0.05)                                    # karar değişmez
})

test_that("köpek böbrekleri D = 0.147, F(104) = 0.897", {
  s <- ks_uyum(dv$b2_kopek, "pnorm", 85, 15)
  yakin(s$deger, 0.1485, 0.002)
  yakin(stats::pnorm(104, 85, 15), 0.8980, 0.0007)
  expect_gt(s$p, 0.05)
})

test_that("KS güven bandı yarı genişliği n = 21: 0.287, n = 20: 0.294; iplik D = 0.18", {
  yakin(ks_guven_bandi(dv$b2_kaya)$deger, 0.287, 0.0006)
  yakin(ks_guven_bandi(dv$b2_iplik)$deger, 0.294, 0.0006)
  s <- ks_uyum(dv$b2_iplik, "punif", 0, 6)
  yakin(s$deger, 0.18, 0.004); expect_gt(s$p, 0.05)       # kesin 11/60 = 0.1833
})

test_that("Cramér-von Mises T3 = 0.248 < 0.461", {
  s <- cvm_uyum(dv$b2_uniform, "punif")
  yakin(s$deger, 0.248, 0.0005); expect_gt(s$p, 0.05)
  yakin(pcvm_asimptotik(0.461), 0.95, 0.0005)
})

test_that("ekim mevsimi Cox-Stuart 20 çift, 6 / 14, iki yanlı p = 0.1154", {
  s <- cox_stuart_testi(dv$b2_ekim)
  expect_equal(sort(c(s$ek$artis, s$ek$azalis)), c(6, 14))
  yakin(s$p, 0.1154, 0.0001)
})

test_that("ilaç tepkileri (ilaç 1'e göre sıralı ilaç 2): 5 çiftin hepsi aynı yönde, P = 0.0313", {
  d <- dv$b2_ilac
  s <- cox_stuart_testi(d$ilac2[order(d$ilac1)], "artan")
  expect_equal(s$ek$cift, 5); yakin(s$p, 0.0313, 0.0001)
})

test_that("Noether devalüasyon 6 / 8 monoton, P(X >= 6) = 0.0197", {
  s <- noether_testi(dv$b2_devaluasyon)
  expect_equal(s$deger, 6); yakin(s$p, 129 / 6561, 1e-9)
})

test_that("performans 5 / 12 monoton, P(X >= 5) = 0.3685", {
  s <- noether_testi(dv$b2_performans)
  expect_equal(s$deger, 5); yakin(s$p, 0.3685, 0.00005)
})
