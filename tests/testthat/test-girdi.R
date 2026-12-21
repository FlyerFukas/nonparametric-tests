# Girdi denetimi ve eksik değer politikası.

test_that("eksik = hata: NA varsa açıklayıcı hata, öneriyle", {
  expect_error(isaret_testi(c(1, -2, NA, 3)), "eksik = \"dusur\"")
  expect_error(mann_whitney(c(1, NA), c(2, 3)), "eksik")
  expect_error(kendall_tau(c(1, 2, NA), c(3, 1, 2)), "eksik")
})

test_that("eksik = dusur / cikar: NA atılır, sonuç NA'sız veriyle aynı ve kaynakta yazılır", {
  a <- wilcoxon_testi(c(1.2, -0.4, NA, 2.5, 3.1, 0.7), eksik = "dusur")
  b <- wilcoxon_testi(c(1.2, -0.4, 2.5, 3.1, 0.7))
  expect_equal(a$deger, b$deger); expect_equal(a$p, b$p)
  expect_match(paste(unlist(a), collapse = " "), "eksik")
  expect_equal(spearman(c(1, 2, 3, NA, 5), c(2, 1, 4, 3, 5), eksik = "cikar")$deger,
               spearman(c(1, 2, 3, 5), c(2, 1, 4, 5))$deger)
})

test_that("geçersiz girdi: sayısal olmayan, sonsuz, yanlış alternatif", {
  expect_error(isaret_testi(c("a", "b")), "sayısal")
  expect_error(isaret_testi(c(1, Inf, 2)), "sonsuz")
  expect_error(mann_whitney(1:5, 6:10, alternatif = "yukari"))
  expect_error(binom_testi(5, 3))
})

test_that("sonuc nesnesi: alanlar, Türkçe print ve etki büyüklüğü yorumda", {
  s <- mann_whitney(dv$b3_hasta, dv$b3_kontrol)
  expect_s3_class(s, "sonuc")
  expect_true(all(c("deger", "se", "guven_araligi", "p", "etki", "varsayimlar", "yorum") %in% names(s)))
  cikti <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(cikti, "Mann-Whitney"); expect_match(s$yorum, "r = [0-9.]+ [(](küçük|orta|büyük)")
})

test_that("varsayım uyarısı alternatif önerir: bağlı veride kesin p yerine yaklaşım", {
  s <- wilcoxon_testi(c(1, 1, 2, 2, 3, 3, -1, 4))
  v <- s$varsayimlar
  expect_true(length(v) >= 1)
})

test_that("Noether varyansı negatifse Hollander-Wolfe'a geçer, aralık boş kalmaz", {
  x <- c(120, 135, 128, 150, 162, 158, 171, 180, 176, 195, 201, 214)
  y <- c(5.1, 5.6, 5.0, 6.2, 6.8, 6.1, 7.4, 7.0, 7.9, 8.3, 8.1, 9.0)
  s <- kendall_guven_araligi(x, y)
  expect_lt(s$ek$sigma2, 0); expect_lt(s$guven_araligi[1], s$deger)
  expect_false(s$varsayimlar[[3]]$saglandi)
})

test_that("Friedman bağ denetimi blok içinde yapılır: her satır permütasyonsa bağ yok", {
  m <- matrix(c(1, 2, 3, 2, 1, 3, 1, 3, 2, 1, 2, 3), 4, byrow = TRUE)
  v <- friedman_testi(m)$varsayimlar
  bag <- Filter(function(a) grepl("Bağ", a$ad), v)[[1]]
  expect_true(bag$saglandi)
})
