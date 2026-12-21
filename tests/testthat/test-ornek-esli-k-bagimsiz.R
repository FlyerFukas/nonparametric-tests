# Bölüm 4 (eşli örneklem) ve Bölüm 5 (k bağımsız örneklem) çözümlü örnekleri.

test_that("fare kalp atışı eşli işaret K = 2, P = 0.0547", {
  s <- esli_isaret_testi(dv$b4_fare_yalniz, dv$b4_fare_birlikte, "kucuk")
  expect_equal(s$deger, 2); yakin(s$p, 0.0547, 0.00005)
})

test_that("aile yarışması K = 1, P = 0.0196", {
  s <- esli_isaret_testi(dv$b4_aile_a, dv$b4_aile_b, "kucuk")
  expect_equal(s$deger, 1); yakin(s$p, 0.0196, 0.0002)
})

test_that("iyot fark ortancası GA K = 2 → [0.8, 2.3] %96.1; laboratuvar K = 1 → [-0.3, 1.1]", {
  s <- esli_isaret_testi(dv$b4_iyot_once, dv$b4_iyot_sonra)
  expect_equal(s$guven_araligi, c(0.8, 2.3)); yakin(s$guven_duzeyi, 0.9616, 0.0003)
  expect_equal(esli_isaret_testi(dv$b4_lab1, dv$b4_lab2)$guven_araligi, c(-0.3, 1.1))
})

test_that("arter basıncı eşli Wilcoxon (1 sıfır fark atıldı) T+ = 0, n = 8, P = 0.0039", {
  s <- esli_wilcoxon(dv$b4_arter_sonra, dv$b4_arter_once, "kucuk")
  expect_equal(s$ek$T_arti, 0); expect_equal(s$ek$n, 8); yakin(s$p, 0.0039, 0.00005)
})

test_that("golf T+ = 1, T- = 54, tek yanlı P = 0.0020", {
  s <- esli_wilcoxon(dv$b4_golf2, dv$b4_golf3, "kucuk")
  expect_equal(c(s$ek$T_arti, s$ek$T_eksi), c(1, 54)); yakin(s$p, 0.0020, 0.00005)
})

test_that("aritmetik MD0 = 10, T+ = 19; H0 reddedilemedi diye 'en az 10 puan artırdı' denemez", {
  s <- esli_wilcoxon(dv$b4_aritmetik2 - 10, dv$b4_aritmetik1, "kucuk", sifir = "pratt")
  expect_equal(s$ek$T_arti, 19)
  yakin(stats::psignrank(19, 11), 0.1201, 0.00005)    # kaynağın tablo değeri (n = 11)
  yakin((19 - 33) / sqrt(11 * 12 * 23 / 24), -1.245, 0.0005)
  expect_gt(s$p, 0.05)                                # H0 reddedilemez: artışın 10'dan az olduğu gösterilemedi, o kadar
})

test_that("kortikosteroid 36 Walsh ortalaması, ortanca 10.9, klasik kuralıyla T = 4 → [2.4, 19.4] %94.5", {
  s <- esli_wilcoxon(dv$b4_kortizon_once, dv$b4_kortizon_sonra, kural = "yakin")
  expect_equal(s$ek$walsh_sayisi, 36); expect_equal(s$ek$hodges_lehmann, 10.9)
  expect_equal(s$guven_araligi, c(2.4, 19.4)); yakin(s$guven_duzeyi, 0.9454, 0.0002)
})

test_that("algılama farklarında 16 iki kez, 22 bir kez; GA [9.5, 23.5]", {
  d <- dv$b4_algi_sol - dv$b4_algi_sag
  expect_equal(sum(d == 16), 2); expect_equal(sum(d == 22), 1)
  s <- esli_wilcoxon(dv$b4_algi_sol, dv$b4_algi_sag)
  expect_equal(s$ek$walsh_K, 14); expect_equal(s$guven_araligi, c(9.5, 23.5))
})

test_that("McNemar virüs Z = 1.71, χ² = 2.9; film Z = 2.55", {
  a <- mcnemar_testi(b = 15, c = 7); yakin(a$deger, 1.71, 0.005); yakin(a$ek$ki_kare, 2.9, 0.05)
  b <- mcnemar_testi(b = 22, c = 8, alternatif = "buyuk"); yakin(b$deger, 2.55, 0.007); expect_lt(b$p, 0.05)
})

test_that("fare ağırlıkları k örneklem ortanca testi, ortanca 0.1935, tablo 3/1/8, χ² = 13", {
  s <- k_ortanca_testi(dv$b5_fare)
  expect_equal(s$ek$ortanca, 0.1935); expect_equal(unname(s$ek$tablo[1, ]), c(3, 1, 8))
  yakin(s$deger, 13, 1e-9)
})

test_that("rehberler gruplar birleştirilmeden χ² = 8.91, sd = 3, p = 0.03 → fark var", {
  s <- k_ortanca_testi(dv$b5_rehber)
  yakin(s$deger, 8.914, 0.0005); expect_equal(s$ek$sd, 3); expect_lt(s$p, 0.05)
  expect_lt(kruskal_wallis(dv$b5_rehber)$p, 0.05)    # Kruskal-Wallis de farkı gösterir
})

test_that("kortizol Kruskal-Wallis R = 69 / 90 / 94, KW = 9.232", {
  s <- kruskal_wallis(dv$b5_kortizol)
  expect_equal(unname(s$ek$sira_toplamlari), c(69, 90, 94)); yakin(s$deger, 9.232, 0.0005); expect_lt(s$p, 0.05)
})

test_that("kitaplar R = 169 / 227 / 270, KW = 4.91", {
  s <- kruskal_wallis(dv$b5_kitap, kesin = FALSE)
  expect_equal(unname(s$ek$sira_toplamlari), c(169, 227, 270)); yakin(s$deger, 4.91, 0.005); expect_gt(s$p, 0.05)
})

test_that("mısır KW = 25.46, bağ düzeltmeli 25.62; sd = 3, kritik 7.815", {
  s <- kruskal_wallis(dv$b5_misir, kesin = FALSE)
  yakin(s$ek$H_duzeltmesiz, 25.46, 0.005); yakin(s$deger, 25.62, 0.01); expect_equal(s$ek$sd, 3)
  yakin(stats::qchisq(0.95, 3), 7.815, 0.0005)
})

test_that("(2, 2, 1) kesin dağılımında KW = 0 iki kümede (2/30)", {
  r <- 1:5; KW <- numeric(0)
  for (a in utils::combn(5, 2, simplify = FALSE)) {
    kalan <- setdiff(r, a)
    for (b in utils::combn(kalan, 2, simplify = FALSE))
      KW <- c(KW, 12 / 30 * (sum(a)^2 / 2 + sum(b)^2 / 2 + setdiff(kalan, b)^2) - 18)
  }
  expect_equal(length(KW), 30)
  expect_equal(sum(abs(KW) < 1e-9), 2)
  expect_equal(sort(unique(round(KW, 1))), c(0, 0.4, 0.6, 1.4, 2.0, 2.4, 3.0, 3.6))
})

test_that("hastaneler kayma testi T = 6 > 5; program sıraları T = 4 < 5", {
  a <- kayma_testi(dv$b5_hastane, tekrar = 5000)
  expect_equal(a$deger, 6); expect_equal(a$ek$ust_grup, "B"); expect_equal(a$ek$alt_grup, "E"); expect_lt(a$p, 0.05)
  b <- kayma_testi(dv$b5_program_sira, tekrar = 5000)
  expect_equal(b$deger, 4); expect_gt(b$p, 0.05)
})

test_that("kimya J = 161 (tüm S < U < N, azami değer)", {
  s <- jonckheere_terpstra(dv$b5_kimya)
  expect_equal(unname(c(s$ek$U["S", "U"], s$ek$U["S", "N"], s$ek$U["U", "N"])), c(56, 49, 56))
  expect_equal(s$deger, 161); expect_equal(s$deger, 7 * 8 + 7 * 7 + 8 * 7)
  yakin((159 - 80.5) / sqrt(s$ek$varyans), 4.73, 0.005)   # kaynağın Z'si 159 ile tutarlı
})

test_that("kuş karaciğeri J = 164, Z = 3.60", {
  s <- jonckheere_terpstra(dv$b5_kus)
  expect_equal(s$deger, 164); yakin(s$ek$Z, 3.598, 0.005); expect_lt(s$p, 0.05)
})

test_that("kortizol Dunn α = 0.15, z = 1.96, sınırlar 6.57 / 6.57 / 7.35", {
  s <- dunn_karsilastirma(dv$b5_kortizol, alfa = 0.15)
  yakin(s$ek$z_kritik, 1.96, 0.0005); yakin(s$ek$karsilastirmalar$sinir, c(6.57, 6.57, 7.35), 0.005)
  expect_equal(s$ek$karsilastirmalar$anlamli, c(TRUE, TRUE, FALSE))
})

test_that("mısır Dunn (bağ düzeltmeli) farklı çiftler 1-4, 2-3, 3-4", {
  s <- dunn_karsilastirma(dv$b5_misir, alfa = 0.05)
  k <- s$ek$karsilastirmalar
  expect_equal(paste(k$grup1, k$grup2)[k$anlamli], c("I IV", "II III", "III IV"))
  yakin(abs(k$fark), c(6.533, 7.738, 17.021, 14.271, 10.4875, 24.759), 0.001)
})

test_that("gübreler kontrola karşı α = 0.20, Σ(t³ - t) = 126, farklar 8.33 / 18.83 / 26.39 / 34.50", {
  s <- dunn_karsilastirma(as.list(dv$b5_gubre), alfa = 0.20, kontrol = 1)
  t <- bag_boylari(unlist(dv$b5_gubre)); expect_equal(sum(t^3 - t), 126)
  yakin(abs(s$ek$karsilastirmalar$fark), c(8.33, 18.83, 26.39, 34.50), 0.005)
})

test_that("montaj kontrast Z12 = -1.05, Z13 = -14.3, Z23 = -12.5; m1 = -4.71, m2 = -3.435", {
  s <- kontrast_kestirimi(dv$b5_montaj)
  expect_equal(unname(c(s$ek$Z[1, 2], s$ek$Z[1, 3], s$ek$Z[2, 3])), c(-1.05, -14.3, -12.5))
  yakin(unname(s$ek$m[1:2]), c(-4.71, -3.435), 1e-9); yakin(unname(s$ek$m[1] - s$ek$m[2]), -1.275, 1e-9)
})

test_that("Bell-Doksum verilen z ortalamalarıyla BD = 26.13 (z̄4 = -1.075; toplam -8.60)", {
  n <- c(9, 10, 7, 8); zb <- c(0.578, -0.031, 1.471, -1.075)
  zg <- sum(n * zb) / sum(n); yakin(zg, 0.194, 0.001)
  yakin(sum(n * (zb - 0.194)^2), 26.13, 0.01)
  yakin(8 * -1.075, -8.60, 0.001)
})

test_that("kitaplar k örneklem kare sıra toplamları 5377 / 5420 / 5409, T = 3.67", {
  s <- k_kare_sira_testi(dv$b5_kitap)
  expect_equal(unname(s$ek$kare_sira_toplamlari), c(5377, 5420, 5409)); yakin(s$deger, 3.67, 0.005)
})

test_that("yağış KD - GD D = 1 (red); DAn - GD D = 4/6 < 5/6; sonraki adım Marmara", {
  s <- k_ks_testi(as.list(dv$b5_yagis), tekrar = 3000)
  expect_equal(s$deger, 1); expect_equal(c(s$ek$ust_grup, s$ek$alt_grup), c("KD", "GD"))
  yakin(ks_iki_orneklem(dv$b5_yagis$DAn, dv$b5_yagis$GD)$deger, 4 / 6, 1e-9)
  kalan <- dv$b5_yagis[, setdiff(names(dv$b5_yagis), c("KD", "DAn"))]
  expect_equal(names(which.max(vapply(kalan, max, 0))), "Mar")
})
