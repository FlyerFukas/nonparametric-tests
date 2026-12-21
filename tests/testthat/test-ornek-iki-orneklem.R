# Bölüm 3 (3a, 3b, 3c) çözümlü örnekleri.

test_that("vuruş indeksi ortanca testi tablo 12/20 - 12/4, T = -2.45", {
  T <- (12 / 32 - 12 / 16) / sqrt(0.5 * 0.5 * (1 / 32 + 1 / 16))
  yakin(T, -2.45, 0.005)
  expect_lt(fisher_kesin(matrix(c(12, 12, 20, 4), 2))$p, 0.05)   # kesin hipergeometrik de reddeder
})

test_that("PRS Mann-Whitney S = 296.5, T = 143.5, kritik 46 / 124", {
  s <- mann_whitney(dv$b3_prs_gelisen, dv$b3_prs_gelismeyen)
  expect_equal(s$ek$S, 296.5); expect_equal(s$deger, 143.5)
  expect_equal(stats::qwilcox(0.025, 17, 10), 46)
  expect_lt(s$p, 0.05)
})

test_that("Mc Beta / Mc Gamma T = 216.5, bağ düzeltmeli z = -35.5 / 43.92 = -0.81", {
  s <- mann_whitney(dv$b3_klan_beta, dv$b3_klan_gamma, kesin = FALSE, sureklilik = FALSE)
  expect_equal(s$deger, 216.5)
  yakin(sqrt(s$ek$varyans), 43.92, 0.005)
  yakin(s$ek$z, -0.81, 0.005)
})

test_that("gruplu sayfa sayıları T = 75.5, Σ(t³ - t) = 2478, z = -3.28", {
  ist <- rep(1:6, dv$b3_sayfa_grup_ist); gen <- rep(1:6, dv$b3_sayfa_grup_genel)
  s <- mann_whitney(gen, ist, kesin = FALSE, sureklilik = FALSE)
  expect_equal(s$deger, 75.5)
  t <- bag_boylari(c(ist, gen)); expect_equal(sum(t^3 - t), 2478)
  yakin(s$ek$varyans, 1312 - 50.83, 0.01)
  yakin(s$ek$z, -3.28, 0.005)
})

test_that("hasta - kontrol farkı %95 GA, W = 27 → [1, 17]", {
  s <- mann_whitney(dv$b3_hasta, dv$b3_kontrol)
  expect_equal(s$ek$ga_K, 27); expect_equal(s$guven_araligi, c(1, 17))
})

test_that("istatistik - genel kitap farkı %95 W = 54 → [4, 240], nokta 133.5; %99 W = 42", {
  s <- mann_whitney(dv$b3_ist_kitap, dv$b3_genel_kitap)
  expect_equal(s$ek$ga_K, 54); expect_equal(s$guven_araligi, c(4, 240)); expect_equal(s$ek$hodges_lehmann, 133.5)
  expect_equal(mann_whitney(dv$b3_ist_kitap, dv$b3_genel_kitap, guven = 0.99)$ek$ga_K, 42)
})

test_that("istatistik / matematik notları Tukey tH = 4 → fark yok", {
  s <- tukey_cabuk_testi(dv$b3_not_ist, dv$b3_not_mat)
  expect_equal(s$deger, 4); expect_gt(s$p, 0.05)
})

test_that("tüfek tH = 8, kritik 7'den büyük; H0 reddedilir", {
  s <- tukey_cabuk_testi(dv$b3_tufek_teleskop, dv$b3_tufek_acik)
  expect_equal(s$deger, 8); expect_gt(s$deger, 7); expect_lt(s$p, 0.05)
})

test_that("kardiak indeks Ansari-Bradley T = 10", {
  expect_equal(ansari_bradley(dv$b3_kardiak1, dv$b3_kardiak2)$deger, 10)
})

test_that("kamuflaj Ansari-Bradley T ≈ 50.5 (bağ kuralına göre 50.5-51), kritik 43 / 68 arası → fark yok", {
  s <- ansari_bradley(dv$b3_kamuflaj_sade, dv$b3_kamuflaj_desenli)
  yakin(s$deger, 50.5, 0.5)
  expect_true(s$deger > 43 && s$deger < 68); expect_gt(s$p, 0.05)
})

test_that("Moses (kitaptaki alt örneklemler) X1 KT = 78.75, S = 34, T = 13, kritik 4 / 26", {
  s <- moses_testi(dv$b3_dolasim_hasta, dv$b3_dolasim_saglikli, alt_boy = 4)
  expect_equal(s$ek$kt_x, c(78.75, 172.75, 166.75, 38.75, 978, 341))
  expect_equal(s$ek$kt_y, c(106.75, 336.75, 113, 317, 465))
  expect_equal(s$ek$S, 34); expect_equal(s$deger, 13)
  expect_gt(s$p, 0.05)
})

test_that("cinsiyet sıralaması Mood M = 413, E = 416, V = 12199, z = -0.027", {
  r <- seq_along(dv$b3_cinsiyet_sira)
  s <- mood_testi(r[dv$b3_cinsiyet_sira == "K"], r[dv$b3_cinsiyet_sira == "E"], kesin = FALSE)
  expect_equal(s$deger, 413); expect_equal(s$ek$beklenen, 416)
  yakin(s$ek$varyans_bagsiz, 12199.2, 0.05); yakin(s$ek$z, -0.027, 0.0005)
})

test_that("fareler Mood (normal grup) M = 407, E = 440, V = 5768.4, z = -0.43", {
  s <- mood_testi(dv$b3_fare_normal, dv$b3_fare_diabetik, kesin = FALSE)
  expect_equal(s$deger, 407); expect_equal(s$ek$beklenen, 440)
  yakin(s$ek$varyans_bagsiz, 5768.4, 0.05); yakin(s$ek$z, -0.43, 0.005)
})

test_that("kitaplar Siegel-Tukey (genel + 133.5) ST = 140, T = 62 > W = 54", {
  s <- siegel_tukey(dv$b3_ist_kitap, dv$b3_genel_kitap + 133.5)
  expect_equal(s$deger, 140); expect_equal(s$ek$T, 62); expect_gt(s$p, 0.05)
})

test_that("yarışma Siegel-Tukey ST = 121, T = 66, z = (121 - 130)/sqrt(325) = -0.499", {
  r <- seq_along(dv$b3_yarisma_sira)
  s <- siegel_tukey(r[dv$b3_yarisma_sira == "K"], r[dv$b3_yarisma_sira == "E"], kesin = FALSE)
  expect_equal(s$deger, 121); expect_equal(s$ek$T, 66)
  yakin((121 - 130) / sqrt(325), -0.499, 0.0005); yakin(s$ek$z, -0.499, 0.0005)
})

test_that("kitaplar kare sıra testi T = 3956, Z = 1.009", {
  s <- kare_sira_testi(dv$b3_ist_kitap, dv$b3_genel_kitap, kesin = FALSE)
  expect_equal(s$deger, 3956); yakin(s$ek$Z, 1.009, 0.001)
})

test_that("/ B3c kuduz aşısı bağ yüzünden dizi sayısı 10-12, kritik 5 → fark yok", {
  s <- wald_wolfowitz(dv$b3_kuduz_x, dv$b3_kuduz_y)
  expect_equal(c(s$ek$r_enk, s$ek$r_enb), c(10, 12)); expect_gt(s$p, 0.05)
})

test_that("/ B3c cebir dizi sayısı 6-8, kritik 3 → fark yok", {
  s <- wald_wolfowitz(dv$b3_cebir_eski, dv$b3_cebir_yeni)
  expect_equal(c(s$ek$r_enk, s$ek$r_enb), c(6, 8)); expect_gt(s$p, 0.05)
})

test_that("Hollander yüzme G = 128.9 ve okuma G = 159.6; Tablo 14 kritik 153.6 (%1) / 196.4 (%5)", {
  a <- hollander_testi(dv$b3_yuzme_kontrol, dv$b3_yuzme_deney)
  yakin(a$deger, 128.9, 0.05); expect_lt(a$p, 0.01)
  b <- hollander_testi(dv$b3_okuma_kontrol, dv$b3_okuma_deney)
  yakin(b$deger, 159.6, 0.05); expect_lt(b$p, 0.05); expect_gt(b$p, 0.01)
  k <- utils::combn(20, 10); G <- colSums(k^2) - colSums(k)^2 / 10
  yakin(stats::quantile(G, c(0.01, 0.05), type = 1), c(153.6, 196.4), 0.05)
})

test_that("şehirler Fisher A = 10, a = 9, B = 4, b = 1: p = 41/1001", {
  s <- fisher_kesin(dv$b3_sehir[, 2:1], "buyuk")
  yakin(s$p, 41 / 1001, 1e-9); expect_lt(s$p, 0.05)
})

test_that("şampiyonlar K-S D = 14/30 < 2/3", {
  s <- ks_iki_orneklem(dv$b3_sampiyon, dv$b3_sporcu_degil)
  yakin(s$deger, 14 / 30, 1e-9); expect_gt(s$p, 0.05)
})

test_that("cümle uzunlukları D = 5/10 < 6/10", {
  s <- ks_iki_orneklem(dv$b3_cumle_a, dv$b3_cumle_b)
  yakin(s$deger, 0.5, 1e-9); expect_gt(s$p, 0.05)
})

test_that("afazi D+ = 17/20 - 14/21 = veriden 0.136; karar değişmez", {
  s <- ks_iki_orneklem(dv$b3_afazi, dv$b3_gecikme)
  yakin(s$deger, 0.1357, 0.0005)
  yakin(1.36 * sqrt(41 / 420), 0.42, 0.005)             # kaynağın büyük örneklem kritik değeri
  expect_gt(s$p, 0.20)
})

test_that("CvM iki örneklem T2 = 0.262; kitaplar T2 = 0.490 > 0.461", {
  yakin(cvm_iki_orneklem(dv$b3_cvm_x, dv$b3_cvm_y)$deger, 0.262, 0.0005)
  s <- cvm_iki_orneklem(dv$b3_ist_kitap, dv$b3_genel_kitap)
  yakin(s$deger, 0.490, 0.0005); expect_lt(s$p, 0.05)
})

test_that("T = 143.5 > 124 → H0 reddedilir", {
  s <- mann_whitney(dv$b3_prs_gelisen, dv$b3_prs_gelismeyen)
  expect_gt(s$deger, 124); expect_false(isTRUE(43.5 > 124))
})

test_that("sıralı listede üç tane 86 var, veride iki 86 ve bir 87; aralık veriyle [1, 17]", {
  expect_equal(sum(dv$b3_hasta == 86), 2); expect_equal(sum(dv$b3_hasta == 87), 1)
  expect_equal(mann_whitney(dv$b3_hasta, dv$b3_kontrol)$guven_araligi, c(1, 17))
})

test_that("fark tablosunun son satırı 736 ile başlıyor, veride 756; GA veriyle [4, 240]", {
  expect_true(756 %in% dv$b3_genel_kitap); expect_false(736 %in% dv$b3_genel_kitap)
  expect_equal(mann_whitney(dv$b3_ist_kitap, dv$b3_genel_kitap)$guven_araligi, c(4, 240))
})

test_that("Mann-Whitney büyük örneklem: güven aralığı yaklaşımı kesin sıraya yakın, farklar bellekte kurulmadan bulunur", {
  set.seed(3); x <- rnorm(101); y <- rnorm(100, 0.3)
  s <- mann_whitney(x, y)
  d <- sort(as.vector(outer(x, y, "-")))
  k <- stats::qwilcox(0.025, 101, 100)                     # kesin sıra
  expect_lte(abs(s$guven_araligi[1] - d[k]), abs(d[k + 2] - d[k]))
  expect_equal(s$ek$hodges_lehmann, stats::median(d))
  for (k in c(1, 7, 5000, length(d))) expect_equal(parametrikolmayan:::fark_sirasi(x, y, k), d[k], tolerance = 1e-8)
  sure <- system.time(b <- mann_whitney(rnorm(1500), rnorm(1500, 0.2)))[["elapsed"]]
  expect_lt(sure, 5)
  expect_lt(b$guven_araligi[1], b$guven_araligi[2])
})
