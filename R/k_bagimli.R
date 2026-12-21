# Bölüm 4 ve 6: bağımlı (eşli / bloklu) örneklemler.

#' Eşli işaret testi ve fark ortancası güven aralığı
#'
#' @param x,y Eşli ölçümler (fark = x - y).
#' @param alternatif "iki_yonlu", "kucuk" (x < y eğilimi), "buyuk".
#' @param alfa,guven Anlamlılık ve güven düzeyi.
#' @param kural Güven aralığı kuralı (isaret_testi ile aynı).
#' @param eksik "hata" ya da "dusur" (eksikli çift çıkar).
#' @return sonuc (isaret_testi ile aynı alanlar)
#' @export
esli_isaret_testi <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, guven = 0.95,
                              kural = c("muhafazakar", "yakin"), eksik = "hata") {
  c0 <- cift_al(x, y, eksik)
  s <- isaret_testi(c0$x - c0$y, 0, alternatif, alfa, guven, kural)
  s$yontem <- "Eşli işaret testi"
  s$yorum <- paste("Farklar x - y üzerinden:", s$yorum)
  if (c0$dusen > 0) s$varsayimlar <- c(s$varsayimlar, list(eksik_notu(c0$dusen, "çift")))
  s
}

#' Eşli Wilcoxon işaretli sıra testi ve Walsh güven aralığı
#'
#' @param x,y Eşli ölçümler (fark = x - y).
#' @param alternatif "iki_yonlu", "kucuk", "buyuk".
#' @param alfa,guven Anlamlılık ve güven düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @param sifir "at" ya da "pratt".
#' @param kesin NULL: n <= 50 ise kesin.
#' @param sureklilik Normal yaklaşımda süreklilik düzeltmesi.
#' @param kural Walsh güven aralığı kuralı (wilcoxon_testi ile aynı).
#' @return sonuc
#' @export
esli_wilcoxon <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, guven = 0.95,
                          sifir = c("at", "pratt"), kesin = NULL, sureklilik = TRUE,
                          kural = c("muhafazakar", "yakin"), eksik = "hata") {
  alternatif <- alternatif_al(alternatif); sifir <- match.arg(sifir); kural <- match.arg(kural)
  alfa_denetle(alfa); z_guven(guven)
  c0 <- cift_al(x, y, eksik, 2)
  wilcoxon_cekirdek(c0$x - c0$y, alternatif, alfa, guven, sifir, kesin, sureklilik,
                    "Eşli Wilcoxon işaretli sıra testi", 0, c0$dusen, kural)
}

#' McNemar testi (eşli ikili yanıt)
#'
#' @param tablo 2x2 eşli tablo (önce × sonra) ya da NULL.
#' @param b,c Uyumsuz hücreler (tablo yerine).
#' @param kesin NULL: b + c <= 10 ise kesin binom (klasik kuralı), değilse z.
#' @param sureklilik z / χ²'de süreklilik düzeltmesi (varsayılan FALSE: kitap düzeltmesiz).
#' @param alternatif "iki_yonlu", "kucuk" (b < c), "buyuk".
#' @param alfa Anlamlılık düzeyi.
#' @return sonuc: deger = z (ya da kesin yolda b).
#' @export
mcnemar_testi <- function(tablo = NULL, b = NULL, c = NULL, kesin = NULL, sureklilik = FALSE,
                          alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05) {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  if (!is.null(tablo)) { m <- tablo_al(tablo, ikili = TRUE); b <- m[1, 2]; c <- m[2, 1] }
  if (is.null(b) || is.null(c) || !tam_sayi_mi(c(b, c)) || b < 0 || c < 0) stop("tablo ya da b, c sayıları verilmeli.", call. = FALSE)
  n <- b + c
  if (n == 0) stop("Uyumsuz çift yok (b + c = 0).", call. = FALSE)
  if (is.null(kesin)) kesin <- n <= 10
  d <- if (sureklilik) 1 else 0
  z <- sign(b - c) * max(abs(b - c) - d, 0) / sqrt(n)
  p <- if (kesin) kesin_p(list(deger = 0:n, olasilik = stats::dbinom(0:n, n, 0.5)), b, alternatif) else normal_p(z, alternatif)
  sonuc("McNemar testi", if (kesin) b else z,
        sprintf("Uyumsuz çiftler b = %d, c = %d; %s (%s). χ² = z² = %s.", b, c, karar_metni(p, alfa),
                if (kesin) "kesin binom, b + c <= 10" else "normal yaklaşım", sayi(z^2)),
        p = p, istatistik_adi = if (kesin) "b" else "Z",
        etki = list(ad = "uyumsuz çiftlerde b oranı", deger = b / n, yorum = "0.5 = değişim yönsüz"),
        varsayimlar = list(varsayim("Normal yaklaşım için b + c > 10", n > 10, sprintf("b + c = %d.", n),
                                    "Küçük sayıda kesin binom kullanılır.")),
        ek = list(b = b, c = c, z = z, ki_kare = z^2, kesin = kesin, alternatif = alternatif))
}

blok_varsayim <- function(veri, ek_list = list()) {
  c(list(varsayim("Bloklar birbirinden bağımsız", NA, "Tasarımla güvence altına alınmalı."),
         varsayim("Blok ile işlem arasında etkileşim yok", NA, "Sıra testleri etkileşimi sınayamaz.")),
    ek_list, Filter(Negate(is.null), list(eksik_notu(attr(veri, "dusen"), "blok"))))
}

blok_siralari <- function(veri) t(apply(veri, 1, siralar))

#' Friedman testi ve Kendall W
#'
#' @param veri Blok × işlem matrisi (satır = blok).
#' @param alfa Anlamlılık düzeyi.
#' @param kesin NULL: durum sayısı sınırı aşılmıyorsa kesin dağılım (bağlı bloklar dahil), değilse χ²(k - 1).
#' @param eksik "hata" ya da "dusur" (eksikli blok çıkar).
#' @return sonuc: deger = FR (bağ düzeltmeli).
#' @export
friedman_testi <- function(veri, alfa = 0.05, kesin = NULL, eksik = "hata") {
  alfa_denetle(alfa)
  veri <- blok_al(veri, eksik)
  m <- nrow(veri); k <- ncol(veri)
  R <- blok_siralari(veri); Rj <- colSums(R)
  bag <- sum(apply(veri, 1, function(r) { t <- bag_boylari(r); sum(t^3 - t) }))
  C <- 1 - bag / (m * k * (k^2 - 1))
  FR0 <- 12 / (m * k * (k + 1)) * sum(Rj^2) - 3 * m * (k + 1)
  FR <- FR0 / C
  W <- FR / (m * (k - 1))
  pk <- if (isFALSE(kesin)) NULL else friedman_kesin_p(R, FR, C)
  p <- if (!is.null(pk)) pk else stats::pchisq(FR, k - 1, lower.tail = FALSE)
  sonuc("Friedman testi", FR,
        sprintf("İşlem sıra toplamları %s; FR = %s%s, sd = %d; %s (%s). Kendall W = %s (%s uyum). %s",
                paste(sprintf("%s %s", colnames(veri), sayi(Rj)), collapse = ", "), sayi(FR),
                if (C < 1) sprintf(" (bağ düzeltmeli; düzeltmesiz %s)", sayi(FR0)) else "", k - 1, karar_metni(p, alfa),
                if (!is.null(pk)) "kesin dağılım" else "ki-kare yaklaşımı", sayi(W), r_sinifi(sqrt(W)),
                if (p < alfa) "Farklı işlemler için friedman_coklu() kullanın." else ""),
        p = p, istatistik_adi = "FR",
        etki = list(ad = "Kendall W = FR / (m(k-1))", deger = W, yorum = "0 = bloklar işlemleri farklı sıralıyor, 1 = tam uyum"),
        varsayimlar = blok_varsayim(veri, list(bag_varsayimi(split(veri, row(veri)), "bloklar"))),
        ek = list(sira_toplamlari = Rj, siralar = R, m = m, k = k, C = C, FR_duzeltmesiz = FR0, W = W, kesin = !is.null(pk)))
}

# Friedman kesin p: bloklar üzerinden sıra toplamı vektörünün dağılımı (durum sözlüğü).
friedman_kesin_p <- function(R, FR, C, sinir = 2e5) {
  m <- nrow(R); k <- ncol(R)
  if (factorial(k) > 720) return(NULL)
  izin <- function(v) { if (length(v) <= 1) return(matrix(v, 1)); do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], izin(v[-i])))) }
  durum <- list("0" = list(v = rep(0, k), p = 1))
  for (i in seq_len(m)) {
    P <- unique(izin(sort(R[i, ]))); w <- 1 / nrow(P)
    yeni <- new.env(hash = TRUE)
    for (d in durum) for (j in seq_len(nrow(P))) {
      v <- d$v + P[j, ]; key <- paste(v * 2, collapse = ",")
      eski <- yeni[[key]]
      yeni[[key]] <- if (is.null(eski)) list(v = v, p = d$p * w) else list(v = v, p = eski$p + d$p * w)
    }
    durum <- as.list(yeni)
    if (length(durum) > sinir) return(NULL)
  }
  FRler <- vapply(durum, function(d) (12 / (m * k * (k + 1)) * sum(d$v^2) - 3 * m * (k + 1)) / C, 0)
  olas <- vapply(durum, function(d) d$p, 0)
  min(1, sum(olas[FRler >= FR - 1e-9]))
}

#' Ayarlanmış (aligned) sıralar testi (Hodges-Lehmann)
#'
#' Her bloktan blok ortalaması (ya da ortancası) çıkarılır, tüm mk fark birlikte sıralanır.
#' @param veri Blok × işlem matrisi.
#' @param merkez "ortalama" ya da "ortanca".
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = T ~ χ²(k - 1).
#' @export
ayarlanmis_siralar <- function(veri, merkez = c("ortalama", "ortanca"), alfa = 0.05, eksik = "hata") {
  merkez <- match.arg(merkez); alfa_denetle(alfa)
  veri <- blok_al(veri, eksik)
  m <- nrow(veri); k <- ncol(veri)
  a <- veri - apply(veri, 1, if (merkez == "ortalama") mean else stats::median)
  R <- matrix(siralar(as.vector(a)), m, k, dimnames = dimnames(veri))
  Rj <- colSums(R); Ri <- rowSums(R)
  T <- (k - 1) * sum((Rj - m * (m * k + 1) / 2)^2) / (sum(R^2) - sum(Ri^2) / k)
  p <- stats::pchisq(T, k - 1, lower.tail = FALSE)
  sonuc("Ayarlanmış sıralar testi (Hodges-Lehmann)", T,
        sprintf("Ayarlanmış sıra toplamları %s; T = %s, sd = %d; %s.",
                paste(sprintf("%s %s", colnames(veri), sayi(Rj)), collapse = ", "), sayi(T), k - 1, karar_metni(p, alfa)),
        p = p, istatistik_adi = "T",
        varsayimlar = blok_varsayim(veri, list(varsayim("Blok etkisi toplamsal (konum kayması)", NA,
                                                         "Ayarlama bloklar arası karşılaştırmayı bu varsayımla mümkün kılar."))),
        ek = list(ayarlanmis = a, siralar = R, islem_toplamlari = Rj, blok_toplamlari = Ri, sd = k - 1))
}

#' Friedman sonrası çoklu karşılaştırma
#'
#' |Rᵢ - Rⱼ| > z(1 - α/(k(k-1))) sqrt(mk(k+1)/6).
#' @param veri Blok × işlem matrisi.
#' @param alfa Deney bazında hata oranı.
#' @param z Kritik z'yi elle vermek için (ör. yuvarlanmış 2.33); NULL ise kesin.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: `ek$karsilastirmalar`.
#' @export
friedman_coklu <- function(veri, alfa = 0.05, z = NULL, eksik = "hata") {
  if (!is.numeric(alfa) || alfa <= 0 || alfa >= 1) stop("alfa (0, 1) aralığında olmalı.", call. = FALSE)
  veri <- blok_al(veri, eksik)
  m <- nrow(veri); k <- ncol(veri)
  Rj <- colSums(blok_siralari(veri))
  zk <- if (is.null(z)) stats::qnorm(1 - alfa / (k * (k - 1))) else z
  sinir <- zk * sqrt(m * k * (k + 1) / 6)
  cf <- utils::combn(k, 2)
  tab <- data.frame(islem1 = colnames(veri)[cf[1, ]], islem2 = colnames(veri)[cf[2, ]],
                    fark = abs(Rj[cf[1, ]] - Rj[cf[2, ]]), sinir = sinir)
  tab$anlamli <- tab$fark > sinir
  anl <- tab[tab$anlamli, ]
  sonuc("Friedman çoklu karşılaştırma", sum(tab$anlamli),
        sprintf("Sınır %s (z = %s). %s", sayi(sinir), sayi(zk),
                if (nrow(anl)) paste("Anlamlı:", paste(sprintf("%s-%s (%s)", anl$islem1, anl$islem2, sayi(anl$fark)), collapse = "; ")) else "Anlamlı fark yok."),
        istatistik_adi = "anlamlı çift sayısı", varsayimlar = blok_varsayim(veri),
        ek = list(karsilastirmalar = tab, sira_toplamlari = Rj, z = zk, sinir = sinir))
}

#' Kontrola karşı karşılaştırma (Rhyne-Steel işaret yöntemi)
#'
#' d_ij = x_ij - x_i0; her işlem için azınlık işaret sayısı r_j. Deney bazında kritik değer ve
#' düzeltilmiş p, H0 altında blok içi sıraların ortak dağılımından (Monte Carlo) hesaplanır.
#' @param veri Blok × işlem matrisi (kontrol sütunu dahil).
#' @param kontrol Kontrol sütununun adı ya da numarası.
#' @param alternatif "buyuk" (işlemler kontroldan büyük; negatif işaret sayılır), "kucuk", "iki_yonlu".
#' @param alfa Deney bazında hata oranı.
#' @param tekrar,tohum Monte Carlo ayarları.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
rhyne_steel <- function(veri, kontrol = 1, alternatif = c("buyuk", "kucuk", "iki_yonlu"), alfa = 0.10,
                        tekrar = 20000, tohum = 1, eksik = "hata") {
  alternatif <- match.arg(alternatif)
  veri <- blok_al(veri, eksik)
  c0 <- if (is.character(kontrol)) match(kontrol, colnames(veri)) else kontrol
  if (is.na(c0)) stop("kontrol sütunu bulunamadı.", call. = FALSE)
  d <- veri[, -c0, drop = FALSE] - veri[, c0]
  m <- nrow(d); k <- ncol(d)
  say <- function(dd) switch(alternatif, buyuk = colSums(dd < 0), kucuk = colSums(dd > 0),
                             iki_yonlu = pmin(colSums(dd < 0), colSums(dd > 0)))
  r <- say(d)
  eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(eski)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", eski, envir = globalenv()))
  set.seed(tohum)
  enk <- vapply(seq_len(tekrar), function(i) {
    s <- t(replicate(m, sample.int(k + 1)))
    min(say(s[, -1, drop = FALSE] - s[, 1]))
  }, 0)
  p_duz <- vapply(r, function(v) mean(enk <= v), 0)
  kritik <- suppressWarnings(max(c(-1, (0:m)[vapply(0:m, function(v) mean(enk <= v) <= alfa, TRUE)])))
  sifir <- colSums(d == 0)
  sonuc("Kontrola karşı karşılaştırma (Rhyne-Steel)", r,
        sprintf("Azınlık işaret sayıları %s; deney bazında α = %s için kritik değer %s. %s", paste(sprintf("%s %d", colnames(d), r), collapse = ", "),
                alfa, if (kritik < 0) "yok (bu m'de hiçbir değer anlamlı olamaz)" else kritik,
                if (any(r <= kritik)) paste("Kontroldan farklı:", paste(colnames(d)[r <= kritik], collapse = ", ")) else "Kontroldan farklı işlem yok."),
        p = min(p_duz), istatistik_adi = "azınlık işaret sayıları",
        varsayimlar = blok_varsayim(veri, list(varsayim("Kontrolle eşit fark yok", all(sifir == 0),
                                                         sprintf("%d sıfır fark; işaret sayımına girmedi.", sum(sifir))))),
        ek = list(farklar = d, kritik = kritik, p_duzeltilmis = p_duz, tekrar = tekrar, alternatif = alternatif))
}

#' Blok tasarımında kontrast kestirimi
#'
#' Z_hj = ortanca_i (x_ih - x_ij); m_h = Σ_j Z_hj / k; M_h - M_j kestirimi m_h - m_j.
#' @param veri Blok × işlem matrisi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = m vektörü.
#' @export
blok_kontrast <- function(veri, eksik = "hata") {
  veri <- blok_al(veri, eksik); k <- ncol(veri)
  Z <- matrix(0, k, k, dimnames = list(colnames(veri), colnames(veri)))
  for (h in 1:k) for (j in 1:k) if (h != j) Z[h, j] <- stats::median(veri[, h] - veri[, j])
  m <- rowMeans(Z)
  sonuc("Blok tasarımında kontrast kestirimi", m,
        sprintf("Düzeltilmiş işlem konumları %s; örnek M1 - M2 kestirimi %s.",
                paste(sprintf("%s %s", colnames(veri), sayi(m)), collapse = ", "), sayi(m[1] - m[2])),
        istatistik_adi = "m", varsayimlar = blok_varsayim(veri), ek = list(Z = Z, ikili_farklar = outer(m, m, "-")))
}

# Page L'nin kesin dağılımı: her blokta Σ j·π(j) dağılımının bloklar üzerinden evrişimi.
page_dagilimi <- function(R) {
  k <- ncol(R)
  izin <- function(v) { if (length(v) <= 1) return(matrix(v, 1)); do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], izin(v[-i])))) }
  dag <- c("0" = 1)
  for (i in seq_len(nrow(R))) {
    P <- izin(R[i, ]); L <- as.vector(P %*% seq_len(k)) * 2
    tb <- table(L) / nrow(P)
    yeni <- outer(as.numeric(names(dag)), as.numeric(names(tb)), "+")
    pr <- outer(as.numeric(dag), as.numeric(tb))
    dag <- tapply(as.vector(pr), as.vector(yeni), sum)
  }
  list(deger = as.numeric(names(dag)) / 2, olasilik = as.numeric(dag))
}

#' Page sıralı alternatif testi (bloklu)
#'
#' L = Σ j R_j; işlemler beklenen artan sırada verilmeli.
#' @param veri Blok × işlem matrisi (sütunlar beklenen artan sırada).
#' @param alfa Anlamlılık düzeyi.
#' @param kesin NULL: k <= 6 ise kesin dağılım, değilse normal.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
page_testi <- function(veri, alfa = 0.05, kesin = NULL, eksik = "hata") {
  alfa_denetle(alfa)
  veri <- blok_al(veri, eksik); m <- nrow(veri); k <- ncol(veri)
  R <- blok_siralari(veri); Rj <- colSums(R)
  L <- sum(seq_len(k) * Rj)
  E <- m * k * (k + 1)^2 / 4; V <- m * k^2 * (k + 1) * (k^2 - 1) / 144
  z <- (L - E) / sqrt(V)
  if (is.null(kesin)) kesin <- k <= 6
  p <- if (kesin) kesin_p(page_dagilimi(R), L, "buyuk") else normal_p(z, "buyuk")
  sonuc("Page sıralı alternatif testi", L,
        sprintf("L = %s (beklenen %s, Z = %s); %s (%s). %s", sayi(L), sayi(E), sayi(z), karar_metni(p, alfa),
                if (kesin) "kesin dağılım" else "normal yaklaşım",
                if (p < alfa) sprintf("İşlemler %s sırasıyla artıyor.", paste(colnames(veri), collapse = " < ")) else "Sıralı artış kanıtı yok."),
        p = p, istatistik_adi = "L",
        etki = list(ad = "Spearman ρ (sıra toplamları ile beklenen sıra)", deger = stats::cor(Rj, seq_len(k), method = "spearman"),
                    yorum = "1 = sıra toplamları tam beklenen sırada"),
        varsayimlar = blok_varsayim(veri), ek = list(sira_toplamlari = Rj, beklenen = E, varyans = V, z = z, kesin = kesin))
}

#' Bell-Doksum testi (bloklu)
#'
#' Her blokta k rasgele normal sayı sıralanıp blok içi sıralara atanır; BD2 = m Σ (z̄.j - z̄..)² ~ χ²(k-1).
#' @param veri Blok × işlem matrisi.
#' @param normal_sayilar m × k rasgele normal sayı matrisi (satır blok); NULL ise `tohum` ile üretilir.
#' @param tohum Üretim tohumu.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
bell_doksum_bagimli <- function(veri, normal_sayilar = NULL, tohum = 1, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  veri <- blok_al(veri, eksik); m <- nrow(veri); k <- ncol(veri)
  if (is.null(normal_sayilar)) {
    eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    set.seed(tohum); normal_sayilar <- matrix(stats::rnorm(m * k), m, k)
    if (is.null(eski)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", eski, envir = globalenv())
  }
  normal_sayilar <- as.matrix(normal_sayilar)
  if (!identical(dim(normal_sayilar), dim(veri))) stop("normal_sayilar veri ile aynı boyutta olmalı.", call. = FALSE)
  Z <- t(vapply(seq_len(m), function(i) {
    s <- numeric(k); s[order(veri[i, ])] <- sort(normal_sayilar[i, ]); stats::ave(s, veri[i, ])
  }, numeric(k)))
  zj <- colMeans(Z); zg <- mean(Z)
  BD <- m * sum((zj - zg)^2)
  p <- stats::pchisq(BD, k - 1, lower.tail = FALSE)
  sonuc("Bell-Doksum testi (bloklu)", BD,
        sprintf("İşlem normal skor ortalamaları %s; BD2 = %s, sd = %d; %s. Sonuç rasgele normal sayılara bağlıdır; tekrarlanabilir karar için friedman_testi().",
                paste(sprintf("%s %s", colnames(veri), sayi(zj)), collapse = ", "), sayi(BD), k - 1, karar_metni(p, alfa)),
        p = p, istatistik_adi = "BD2", varsayimlar = blok_varsayim(veri),
        ek = list(skorlar = Z, skor_ortalamalari = zj, genel_ortalama = zg, sd = k - 1))
}

#' Durbin testi (dengeli eksik blok düzeni)
#'
#' @param veri Blok × işlem matrisi; uygulanmayan hücreler NA.
#' @param alfa Anlamlılık düzeyi.
#' @return sonuc: deger = T ~ χ²(t - 1); `ek$F` F yaklaşımı.
#' @export
durbin_testi <- function(veri, alfa = 0.05) {
  alfa_denetle(alfa)
  veri <- blok_al(veri, eksik_serbest = TRUE)
  b <- nrow(veri); t <- ncol(veri)
  dolu <- !is.na(veri); k <- unique(rowSums(dolu)); r <- unique(colSums(dolu))
  if (length(k) != 1 || length(r) != 1) stop("Düzen dengeli değil: her blokta aynı sayıda (k), her işlemde aynı sayıda (r) gözlem olmalı.", call. = FALSE)
  R <- matrix(NA_real_, b, t, dimnames = dimnames(veri))
  for (i in seq_len(b)) R[i, dolu[i, ]] <- siralar(veri[i, dolu[i, ]])
  Rj <- colSums(R, na.rm = TRUE)
  A <- sum(R^2, na.rm = TRUE); C <- b * k * (k + 1)^2 / 4
  T <- (t - 1) * sum((Rj - r * (k + 1) / 2)^2) / (A - C)
  p <- stats::pchisq(T, t - 1, lower.tail = FALSE)
  F <- (T / (t - 1)) / ((b * (k - 1) - T) / (b * k - b - t + 1))
  pF <- stats::pf(F, t - 1, b * k - b - t + 1, lower.tail = FALSE)
  lam <- r * (k - 1) / (t - 1)
  sonuc("Durbin testi (dengeli eksik blok)", T,
        sprintf("t = %d işlem, b = %d blok, blok başına k = %d, işlem başına r = %d. Sıra toplamları %s; T = %s, sd = %d; %s. F yaklaşımı p = %s.",
                t, b, k, r, paste(sprintf("%s %s", colnames(veri), sayi(Rj)), collapse = ", "), sayi(T), t - 1,
                karar_metni(p, alfa), sayi(pF)),
        p = p, istatistik_adi = "T",
        varsayimlar = list(varsayim("Bloklar bağımsız", NA, "Tasarımla sağlanmalı."),
                           varsayim("Her işlem çifti aynı sayıda blokta (λ tam sayı)", abs(lam - round(lam)) < 1e-9,
                                    sprintf("λ = r(k-1)/(t-1) = %s.", sayi(lam)))),
        ek = list(t = t, b = b, k = k, r = r, sira_toplamlari = Rj, A = A, C = C, F = F, F_p = pF, sd = t - 1))
}

#' Cochran Q testi (bloklu ikili yanıt)
#'
#' Q = k(k-1) Σ (C_j - C̄)² / (k Σ R_i - Σ R_i²) ~ χ²(k - 1). Tümü 0 ya da tümü 1 bloklar istatistiği etkilemez.
#' @param veri 0/1 blok × işlem matrisi.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
cochran_q <- function(veri, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  veri <- blok_al(veri, eksik)
  if (!all(veri %in% c(0, 1))) stop("Cochran Q yalnız 0/1 veri kabul eder.", call. = FALSE)
  k <- ncol(veri); Cj <- colSums(veri); Ri <- rowSums(veri)
  pay <- k * (k - 1) * sum((Cj - mean(Cj))^2); payda <- k * sum(Ri) - sum(Ri^2)
  if (payda == 0) stop("Tüm bloklar ya hep 0 ya hep 1; Q tanımsız.", call. = FALSE)
  Q <- pay / payda
  p <- stats::pchisq(Q, k - 1, lower.tail = FALSE)
  bilgili <- sum(Ri > 0 & Ri < k)
  sonuc("Cochran Q testi", Q,
        sprintf("İşlem başarı sayıları %s; Q = %s, sd = %d; %s.", paste(sprintf("%s %d", colnames(veri), Cj), collapse = ", "),
                sayi(Q), k - 1, karar_metni(p, alfa)),
        p = p, istatistik_adi = "Q",
        varsayimlar = blok_varsayim(veri, list(varsayim("Bilgi taşıyan blok sayısı yeterli (bk >= 24 önerisi)", bilgili * k >= 24,
                                                         sprintf("%d blok karışık yanıt veriyor (bilgili blok × k = %d).", bilgili, bilgili * k),
                                                         "Az blokta χ² yaklaşımı zayıflar; kesin permütasyon gerekir."))),
        ek = list(basari = Cj, blok_toplamlari = Ri, sd = k - 1, bilgili_blok = bilgili))
}
