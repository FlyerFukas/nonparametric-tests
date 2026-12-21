# inst/cli.R JSON köprüsü: başka bir dil Rscript'i alt süreç olarak çağırır.

cli_cagir <- function(girdi) {
  betik <- system.file("cli.R", package = "parametrikolmayan")
  if (!nzchar(betik)) betik <- test_path("..", "..", "inst", "cli.R")
  dosya <- tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(girdi, auto_unbox = TRUE, na = "null"), dosya, useBytes = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  cikti <- suppressWarnings(system2(rscript, c(shQuote(betik), shQuote(dosya)), stdout = TRUE, stderr = FALSE))
  list(durum = attr(cikti, "status"), json = jsonlite::fromJSON(paste(cikti, collapse = "\n"), simplifyVector = FALSE))
}

test_that("cli: Mann-Whitney JSON döndürür, alanlar tam", {
  skip_on_cran()
  r <- cli_cagir(list(islem = "mann_whitney", argumanlar = list(x = dv$b3_hasta, y = dv$b3_kontrol)))
  expect_null(r$durum)
  expect_equal(unlist(r$json$guven_araligi), c(1, 17))
  expect_true(all(c("yontem", "deger", "p", "etki", "varsayimlar", "yorum") %in% names(r$json)))
})

test_that("cli: gruplar sözlüğü ve blok matrisi satır satır", {
  skip_on_cran()
  r <- cli_cagir(list(islem = "kruskal_wallis", argumanlar = list(gruplar = list(A = c(1, 3, 5), B = c(2, 8, 9, 10), C = c(4, 6)))))
  yakin(r$json$deger, kruskal_wallis(list(A = c(1, 3, 5), B = c(2, 8, 9, 10), C = c(4, 6)))$deger, 1e-6)
  r <- cli_cagir(list(islem = "friedman_testi", argumanlar = list(veri = unname(split(dv$b6_serum, row(dv$b6_serum))))))
  yakin(r$json$deger, friedman_testi(dv$b6_serum)$deger, 1e-6)
})

test_that("cli: izinsiz işlem ve eksik değer {hata} ile 1 çıkış kodu verir", {
  skip_on_cran()
  r <- cli_cagir(list(islem = "system", argumanlar = list("dir")))
  expect_equal(r$durum, 1L); expect_match(r$json$hata, "islem")
  r <- cli_cagir(list(islem = "wilcoxon_testi", argumanlar = list(x = c(1, 2, NA, 4))))
  expect_equal(r$durum, 1L); expect_match(r$json$hata, "eksik")
})
