# Girdi denetimi ve ortak küçük yardımcılar.

# Tam sayı mı (kayan nokta gürültüsüne toleranslı)?
tam_sayi_mi <- function(x) all(abs(x - round(x)) < 1e-8)

# Frekans tablosunu sayısal matrise çevirir. Kabul edilen: matrix, table, xtabs, sayısal sütunlu data.frame.
# boyut = 2 ise yalnız iki yönlü tablo kabul edilir; ikili = TRUE ise 2x2 zorunlu.
# Eksik değer yok sayılmaz: frekans tablosunda NA her zaman hata (KATALOG eksik değer kuralı).
tablo_al <- function(x, ikili = FALSE, ad = "tablo") {
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, logical(1))))
      stop(sprintf("%s: data.frame yalnız sayısal sütunlar içermeli .", ad), call. = FALSE)
    x <- as.matrix(x)
  }
  if (is.table(x)) x <- unclass(x)
  if (!is.numeric(x) || is.null(dim(x)))
    stop(sprintf("%s sayısal bir matris ya da table olmalı.", ad), call. = FALSE)
  if (length(dim(x)) != 2)
    stop(sprintf("%s iki yönlü olmalı; üç yönlü tablodan önce margin.table() ile iki yönlü tablo alın.", ad), call. = FALSE)
  if (anyNA(x)) stop(sprintf("%s eksik değer içeriyor; frekans tablosunda NA kabul edilmez.", ad), call. = FALSE)
  if (any(x < 0) || any(!is.finite(x))) stop(sprintf("%s negatif ya da sonsuz frekans içeriyor.", ad), call. = FALSE)
  if (!tam_sayi_mi(x)) stop(sprintf("%s tam sayı frekanslardan oluşmalı (sayım verisi).", ad), call. = FALSE)
  if (any(dim(x) < 2)) stop(sprintf("%s en az 2 satır ve 2 sütun içermeli.", ad), call. = FALSE)
  if (ikili && !identical(as.integer(dim(x)), c(2L, 2L)))
    stop(sprintf("%s 2x2 olmalı (bu yöntem yalnız iki kategorili iki değişken içindir).", ad), call. = FALSE)
  if (sum(x) == 0) stop(sprintf("%s boş (toplam frekans 0).", ad), call. = FALSE)
  if (any(rowSums(x) == 0) || any(colSums(x) == 0))
    stop(sprintf("%s tamamen boş bir satır ya da sütun içeriyor; o kategoriyi çıkarın.", ad), call. = FALSE)
  m <- matrix(as.numeric(x), nrow(x), ncol(x))
  adlar <- dimnames(x)
  satir <- if (!is.null(adlar[[1]])) adlar[[1]] else paste0("R", seq_len(nrow(m)))
  sutun <- if (length(adlar) > 1 && !is.null(adlar[[2]])) adlar[[2]] else paste0("C", seq_len(ncol(m)))
  degisken <- names(adlar)
  dn <- list(satir, sutun)
  if (!is.null(degisken)) names(dn) <- degisken
  dimnames(m) <- dn
  m
}

# Bağımsızlık altında beklenen frekanslar: e_ij = f_i. f_.j / n.
beklenen_frekans <- function(m) outer(rowSums(m), colSums(m)) / sum(m)

# Güven düzeyi -> iki yönlü z.
z_guven <- function(guven) {
  if (!is.numeric(guven) || length(guven) != 1 || guven <= 0 || guven >= 1)
    stop("guven (0, 1) aralığında tek bir sayı olmalı.", call. = FALSE)
  stats::qnorm(1 - (1 - guven) / 2)
}

alfa_denetle <- function(alfa) {
  if (!is.numeric(alfa) || length(alfa) != 1 || alfa <= 0 || alfa >= 0.5)
    stop("alfa (0, 0.5) aralığında tek bir sayı olmalı.", call. = FALSE)
  alfa
}

# Eksik değer politikası (KATALOG ortak kuralı): "hata" (varsayılan) ya da "dusur" / "cikar".
eksik_politikasi <- function(eksik) {
  eksik <- match.arg(eksik, c("hata", "dusur", "cikar"))
  if (eksik == "cikar") "dusur" else eksik
}

# Cochran koşulu: beklenenlerin hepsi >= 1 ve en çok %20'si < 5.
cochran_varsayimi <- function(e, oneri) {
  kucuk <- mean(e < 5)
  varsayim("Beklenen frekans koşulu (Cochran)",
           min(e) >= 1 && kucuk <= 0.2,
           sprintf("en küçük beklenen %s, 5'ten küçük beklenenlerin payı %s (sınır: hepsi >= 1, pay en çok %%20).",
                   sayi(min(e)), yuzde(kucuk)),
           oneri)
}

p_metni <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(p, format = "f", digits = 3))
# Güven düzeyi + Türkçe iyelik eki: 0.95 -> "%95'i", 0.99 -> "%99'u", 0.90 -> "%90'ı".
guven_ek <- function(g) {
  k <- round(100 * g)
  birler <- c("'i", "'si", "'ü", "'ü", "'i", "'sı", "'si", "'i", "'u")
  onlar <- c("'u", "'si", "'u", "'ı", "'si", "'ı", "'i", "'i", "'ı")
  ek <- if (k %% 10 != 0) birler[k %% 10] else onlar[k %/% 10]
  paste0("%", k, ek)
}
yuzde <- function(x, basamak = 1) paste0("%", formatC(100 * x, format = "f", digits = basamak))
# Güven düzeyi ön eki: 0.95 -> "%95", 0.975 -> "%97.5".
duzey <- function(g) paste0("%", sayi(100 * g))
sayi <- function(x, basamak = 4) format(signif(x, basamak), big.mark = "", scientific = FALSE, trim = TRUE)
