# Bölüm 7 (7a, 7b) çözümlü örnekleri: ilişki testleri.

test_that("fare zekâ Spearman rs = 0.714", {
  s <- spearman(dv$b7_fare_x, dv$b7_fare_y)
  yakin(s$deger, 0.714, 0.0005); expect_gt(s$p, 0.05)
})

test_that("çizgi tahmini rs = 0.821, Z = rs sqrt(n - 1) = 3.58", {
  s <- spearman(dv$b7_cizgi_a, dv$b7_cizgi_b, yaklasim = "z")
  yakin(s$deger, 0.821, 0.0005); yakin(s$ek$z, 3.58, 0.005); expect_lt(s$p, 0.05)
})

test_that("şimşek 120 çiftin 15'i bağlı, P = 95, Q = 11, τb = 0.748", {
  s <- kendall_tau(dv$b7_simsek_uzaklik, dv$b7_simsek_elek)
  expect_equal(c(s$ek$P, s$ek$Q), c(95, 11)); expect_equal(sum(choose(table(dv$b7_simsek_uzaklik), 2)), 14)
  yakin(s$deger, 0.748, 0.0005); expect_lt(s$p, 0.05)       # karar değişmez
})

test_that("Fransızca / Almanca sıraları τ = 0.733", {
  s <- kendall_tau(1:10, dv$b7_dil)
  yakin(s$deger, 0.733, 0.0005); expect_lt(s$p, 0.05)
})

test_that("GMAT 'gamma' = 0.4355 bağları yarım sayıyor (P = 44.5, Q = 17.5); veriyle P = 43, Q = 14, γ = 0.509", {
  s <- kendall_tau(dv$b7_gmat, dv$b7_gpa)
  expect_equal(c(s$ek$P, s$ek$Q), c(43, 14)); yakin(s$ek$gamma, 29 / 57, 1e-9)
  yakin((44.5 - 17.5) / 62, 0.4355, 0.0005)                # kaynağın oranı Goodman-Kruskal γ değil
})

test_that("IQ - okuma P = 249; τb = 0.254", {
  s <- kendall_tau(dv$b7_okuma, dv$b7_iq)
  expect_equal(c(s$ek$P, s$ek$Q), c(249, 144)); yakin(s$deger, 0.254, 0.0005)
})

test_that("anne - kız aile sıraları P = 133, Q = 45, τb = 0.434, z = 2.60; karar aynı", {
  s <- kendall_tau(1:22, dv$b7_aile_sira)
  expect_equal(c(s$ek$P, s$ek$Q), c(133, 45)); yakin(s$deger, 0.434, 0.0005); expect_lt(s$p, 0.05)
})

test_that("/ 7b 11 anne Noether GA τ = 0.67, ΣC = 92, ΣC² = 778, σ² = 4.0727, %95 GA (0.60, 0.74)", {
  s <- kendall_guven_araligi(dv$b7_anne_x, dv$b7_anne_y)
  expect_equal(c(s$ek$toplam_C, s$ek$toplam_C2), c(92, 778)); yakin(s$ek$sigma2, 4.0727, 0.0005)
  yakin(s$deger, 0.67, 0.005); yakin(s$guven_araligi, c(0.60, 0.74), 0.005)
})

test_that("fare gözleri τ = 0.956, ΣC = 88, ΣC² = 776, σ² = 2.49, %90 GA (0.898, 1)", {
  s <- kendall_guven_araligi(dv$b7_goz_sol, dv$b7_goz_sag, guven = 0.90)
  expect_equal(c(s$ek$toplam_C, s$ek$toplam_C2), c(88, 776)); yakin(s$ek$sigma2, 2.49, 0.005)
  yakin(s$deger, 0.956, 0.0005); yakin(s$guven_araligi, c(0.898, 1), 0.0005)
})

test_that("ikizler Hotelling-Pabst D = 75 < 144, rs = 0.74; gagalama D = 148 < 312", {
  a <- hotelling_pabst(dv$b7_ikiz_x, dv$b7_ikiz_y)
  expect_equal(a$deger, 75); yakin(a$ek$rs, 0.74, 0.005); expect_lt(a$p, 0.05)
  b <- hotelling_pabst(dv$b7_gaga_x, dv$b7_gaga_y)
  expect_equal(b$deger, 148); expect_lt(b$p, 0.05)
})

test_that("Daniel eğilim elektrik D = 46 (kritik 50); yağış D = 1421.5 sınırlar 696 / 2280 içinde", {
  a <- daniel_egilim(dv$b7_elektrik); expect_equal(a$deger, 46)
  b <- daniel_egilim(dv$b7_yagis); expect_equal(b$deger, 1421.5); expect_gt(b$p, 0.05)
})

test_that("alkol 15 x 10 tablosunda satırlar bozuk (çift değer, dokuz değerli satır); toplamlarla W = 0.4036, χ² = 54.486", {
  R <- dv$b7_alkol_toplam; b <- 15; k <- 10
  expect_equal(sum(R), b * k * (k + 1) / 2)                # toplamlar tutarlı
  W <- 12 * sum((R - b * (k + 1) / 2)^2) / (b^2 * (k^3 - k))
  yakin(W, 0.4036, 0.0005); yakin(b * (k - 1) * W, 54.486, 0.005)
  expect_lt(stats::pchisq(b * (k - 1) * W, k - 1, lower.tail = FALSE), 0.05)
})

test_that("el yazısı R = 15 / 13 / 13 / 14 / 5, W = 0.40; χ² = b(k - 1)W = 6.4, H0 reddedilemez", {
  s <- kendall_w(dv$b7_el_yazisi)
  expect_equal(unname(s$ek$sira_toplamlari), c(15, 13, 13, 14, 5)); yakin(s$deger, 0.40, 1e-9)
  yakin(s$ek$ki_kare, 6.4, 1e-9); expect_gt(s$p, 0.05)
})

test_that("pazar τxy.z = 0.6572 ve τb kısmi 0.629", {
  s <- kismi_kendall(dv$b7_pazar_x, dv$b7_pazar_y_tablo, dv$b7_pazar_z)
  yakin(c(s$ek$tau_xy, s$ek$tau_xz, s$ek$tau_yz), c(0.9619, 0.9428, 0.9428), 0.0005); yakin(s$deger, 0.6572, 0.0005)
  yakin((0.9810 - 0.9428^2) / (1 - 0.9428^2), 0.829, 0.0005)   # yazılan sayıyla sonuç 0.657 olmaz
  yakin(kismi_kendall(dv$b7_pazar_x, dv$b7_pazar_y, dv$b7_pazar_z)$deger, 0.629, 0.0005)
  expect_gt(s$deger, 0.377)
})

test_that("ikamet yeri τWY = 0.067, τWZ = 0.73, τYZ = 0.067, τWY.Z = 0.0265 < 0.60", {
  s <- kismi_kendall(dv$b7_ev_w, dv$b7_ev_y, dv$b7_ev_z)
  yakin(c(s$ek$tau_xy, s$ek$tau_xz, s$ek$tau_yz), c(0.067, 0.733, 0.067), 0.0005)
  yakin(s$deger, 0.0262, 0.0005); expect_lt(s$deger, 0.60)       # not 0.73'e yuvarlayıp 0.0265 buluyor
})

test_that("gelir - mezuniyet nokta çift serili rpb = 0.4840", {
  yakin(nokta_ciftserili(dv$b7_gelir, dv$b7_mezun)$deger, 0.4840, 0.0005)
})

test_that("para serisi Mann-Kendall P = 64, Q = 2, τ = 62/66 = 0.939", {
  s <- mann_kendall(dv$b7_para)
  expect_equal(c(s$ek$P, s$ek$Q), c(64, 2)); yakin(s$deger, 0.939, 0.0005); expect_lt(s$p, 0.05)
})

test_that("at hızı Mann-Kendall P = 19, Q = 26, τ = -0.156, |τ| < 0.467", {
  s <- mann_kendall(dv$b7_at)
  expect_equal(c(s$ek$P, s$ek$Q), c(19, 26)); yakin(s$deger, -0.156, 0.0005); expect_gt(s$p, 0.05)
})
