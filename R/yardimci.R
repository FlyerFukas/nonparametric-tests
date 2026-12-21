# Sıra testlerinin ortak parçaları: girdi alma, sıra, kesin dağılım, p, yorum kalıpları.

# Tek sayısal vektör; eksik değer politikası açık (KATALOG: sessiz düşürme yok).
vektor_al <- function(x, ad = "x", eksik = "hata", en_az = 1) {
  if (is.data.frame(x) && ncol(x) == 1) x <- x[[1]]
  if (is.logical(x) && !all(is.na(x))) x <- as.numeric(x)
  if (!is.numeric(x) || !is.null(dim(x)))
    stop(sprintf("%s sayısal bir vektör olmalı.", ad), call. = FALSE)
  eksik <- eksik_politikasi(eksik)
  na <- is.na(x)
  if (any(na)) {
    if (eksik == "hata")
      stop(sprintf("%s içinde %d eksik değer var; eksik = \"dusur\" ile çıkarılabilir.", ad, sum(na)), call. = FALSE)
    x <- x[!na]
  }
  if (any(!is.finite(x))) stop(sprintf("%s sonsuz değer içeriyor.", ad), call. = FALSE)
  if (length(x) < en_az) stop(sprintf("%s en az %d gözlem içermeli.", ad, en_az), call. = FALSE)
  structure(as.numeric(x), dusen = sum(na))
}

# Eşli iki vektör: bir çiftte eksik varsa çift birlikte düşer.
cift_al <- function(x, y, eksik = "hata", en_az = 1) {
  if (length(x) != length(y)) stop("x ve y aynı uzunlukta olmalı (eşli gözlemler).", call. = FALSE)
  eksik <- eksik_politikasi(eksik)
  na <- is.na(x) | is.na(y)
  if (any(na) && eksik == "hata")
    stop(sprintf("%d çiftte eksik değer var; eksik = \"dusur\" ile çiftler çıkarılabilir.", sum(na)), call. = FALSE)
  x <- vektor_al(x[!na], "x", "hata", en_az)
  y <- vektor_al(y[!na], "y", "hata", en_az)
  list(x = as.numeric(x), y = as.numeric(y), dusen = sum(na))
}

# k grup: list(...) ya da (deger, grup) çifti. Dönen: adlı sayısal vektör listesi.
gruplar_al <- function(gruplar, grup = NULL, eksik = "hata", en_az_grup = 2) {
  if (!is.null(grup)) {
    if (length(grup) != length(gruplar)) stop("deger ve grup aynı uzunlukta olmalı.", call. = FALSE)
    if (anyNA(grup)) stop("grup etiketlerinde eksik değer var.", call. = FALSE)
    gruplar <- split(gruplar, factor(grup, levels = unique(grup)))
  }
  if (is.data.frame(gruplar)) gruplar <- as.list(gruplar)
  if (!is.list(gruplar)) stop("gruplar bir liste (her öğe bir grup) ya da deger + grup olmalı.", call. = FALSE)
  if (length(gruplar) < en_az_grup) stop(sprintf("en az %d grup gerekli.", en_az_grup), call. = FALSE)
  adlar <- names(gruplar)
  if (is.null(adlar) || any(!nzchar(adlar))) adlar <- paste0("G", seq_along(gruplar))
  dusen <- 0
  sonuc_l <- lapply(seq_along(gruplar), function(i) {
    v <- vektor_al(gruplar[[i]], sprintf("%s grubu", adlar[i]), eksik, 1)
    dusen <<- dusen + attr(v, "dusen")
    as.numeric(v)
  })
  names(sonuc_l) <- adlar
  structure(sonuc_l, dusen = dusen)
}

# Blok × işlem matrisi (satır = blok, sütun = işlem). eksik: "hata" ya da "dusur" (eksikli blok çıkar).
blok_al <- function(veri, eksik = "hata", eksik_serbest = FALSE) {
  if (is.data.frame(veri)) {
    if (!all(vapply(veri, is.numeric, logical(1)))) stop("veri yalnız sayısal sütunlar içermeli.", call. = FALSE)
    veri <- as.matrix(veri)
  }
  if (!is.matrix(veri) || !is.numeric(veri)) stop("veri sayısal bir matris olmalı (satır = blok, sütun = işlem).", call. = FALSE)
  if (is.null(colnames(veri))) colnames(veri) <- paste0("I", seq_len(ncol(veri)))
  if (is.null(rownames(veri))) rownames(veri) <- paste0("B", seq_len(nrow(veri)))
  dusen <- 0
  if (!eksik_serbest && anyNA(veri)) {
    satir <- apply(veri, 1, anyNA)
    if (eksik_politikasi(eksik) == "hata")
      stop(sprintf("%d blokta eksik değer var; eksik = \"dusur\" ile bu bloklar çıkarılabilir.", sum(satir)), call. = FALSE)
    veri <- veri[!satir, , drop = FALSE]
    dusen <- sum(satir)
  }
  if (nrow(veri) < 2 || ncol(veri) < 2) stop("en az 2 blok ve 2 işlem gerekli.", call. = FALSE)
  structure(veri, dusen = dusen)
}

eksik_notu <- function(dusen, birim = "gözlem") {
  if (dusen > 0) varsayim("Eksik değer", TRUE,
                          sprintf("%d %s eksik değer nedeniyle çıkarıldı (eksik = \"dusur\").", dusen, birim),
                          "Eksiklik rasgele değilse sonuç yanlı olabilir.")
}

alternatif_al <- function(alternatif) match.arg(alternatif, c("iki_yonlu", "kucuk", "buyuk"))

# Ortalama sıra (bağlarda ortalama).
siralar <- function(x) rank(x, ties.method = "average")

# Bağ grup büyüklükleri (yalnız > 1 olanlar).
bag_boylari <- function(x) {
  t <- table(x)
  as.numeric(t[t > 1])
}

# Skorları tam sayıya çeviren çarpan (ortalama sıralar için 2, karesi için 4 ...).
tamsayi_carpani <- function(s) {
  for (f in c(1, 2, 3, 4, 6, 8, 12, 16, 24, 36, 48, 72, 144))
    if (all(abs(s * f - round(s * f)) < 1e-7)) return(f)
  NA
}

# Kesin dağılım: N skordan yerine koymadan seçilen n1 tanesinin toplamı (bağlı skorlar dahil).
# Dönen: list(deger, olasilik) ya da hesap çok büyükse NULL.
skor_toplam_dagilimi <- function(skorlar, n1, sinir = 3e8) {
  f <- tamsayi_carpani(skorlar)
  if (is.na(f)) return(NULL)
  a <- round(skorlar * f)
  taban <- min(a)
  a <- a - taban
  N <- length(a)
  S <- sum(sort(a, decreasing = TRUE)[seq_len(n1)])
  if (as.numeric(N) * n1 * (S + 1) > sinir) return(NULL)
  C <- matrix(0, n1 + 1, S + 1)
  C[1, 1] <- 1
  for (i in seq_len(N)) {
    v <- a[i]
    for (j in min(i, n1):1) {
      kaynak <- C[j, seq_len(S + 1 - v)]
      C[j + 1, (v + 1):(S + 1)] <- C[j + 1, (v + 1):(S + 1)] + kaynak
    }
  }
  sayim <- C[n1 + 1, ]
  dolu <- sayim > 0
  list(deger = ((0:S)[dolu] + n1 * taban) / f, olasilik = sayim[dolu] / sum(sayim))
}

# Kesin dağılım: Σ a_i B_i, B_i ~ Bernoulli(1/2) bağımsız (işaretli sıra, bağlı sıralar dahil).
isaretli_skor_dagilimi <- function(skorlar, sinir = 1e8) {
  f <- tamsayi_carpani(skorlar)
  if (is.na(f)) return(NULL)
  a <- round(skorlar * f)
  S <- sum(a)
  if (length(a) * (S + 1) > sinir) return(NULL)
  p <- c(1, rep(0, S))
  for (v in a) {
    yeni <- p
    if (v > 0) yeni[(v + 1):(S + 1)] <- yeni[(v + 1):(S + 1)] + p[1:(S + 1 - v)] else yeni <- 2 * p
    p <- yeni / 2
  }
  dolu <- p > 0
  list(deger = (0:S)[dolu] / f, olasilik = p[dolu])
}

# Kesikli dağılımdan p: kucuk P(T <= t), buyuk P(T >= t), iki_yonlu 2 * min (en çok 1).
kesin_p <- function(dagilim, t, alternatif) {
  tol <- 1e-9 * max(1, abs(t))
  alt <- sum(dagilim$olasilik[dagilim$deger <= t + tol])
  ust <- sum(dagilim$olasilik[dagilim$deger >= t - tol])
  switch(alternatif, kucuk = min(1, alt), buyuk = min(1, ust), iki_yonlu = min(1, 2 * min(alt, ust)))
}

normal_p <- function(z, alternatif) {
  switch(alternatif, kucuk = stats::pnorm(z), buyuk = stats::pnorm(z, lower.tail = FALSE),
         iki_yonlu = 2 * stats::pnorm(-abs(z)))
}

# Süreklilik düzeltmeli z: (t - E ± 0.5) / sd; düzeltme yöne göre.
z_duzeltmeli <- function(t, E, sd, alternatif, sureklilik = TRUE, adim = 1) {
  d <- if (!sureklilik) 0 else adim / 2
  fark <- t - E
  if (alternatif == "kucuk") fark <- fark + d
  else if (alternatif == "buyuk") fark <- fark - d
  else fark <- sign(fark) * max(abs(fark) - d, 0)
  fark / sd
}

# Monte Carlo p (kesin sayım olanaksızken). Küresel RNG durumu korunur.
mc_p <- function(uret, gozlenen, alternatif = "buyuk", tekrar = 10000, tohum = 1) {
  eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(eski)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", eski, envir = globalenv()))
  set.seed(tohum)
  d <- vapply(seq_len(tekrar), function(i) uret(), numeric(1))
  tol <- 1e-9 * max(1, abs(gozlenen))
  alt <- (sum(d <= gozlenen + tol) + 1) / (tekrar + 1)
  ust <- (sum(d >= gozlenen - tol) + 1) / (tekrar + 1)
  p <- switch(alternatif, kucuk = alt, buyuk = ust, iki_yonlu = min(1, 2 * min(alt, ust)))
  list(p = p, se = sqrt(p * (1 - p) / tekrar), tekrar = tekrar)
}

karar_metni <- function(p, alfa) {
  if (p < alfa) sprintf("%s < α = %s: H0 reddedilir", p_metni(p), alfa)
  else sprintf("%s >= α = %s: H0 reddedilemez", p_metni(p), alfa)
}

# |r| türü etki ölçüleri için kaba Türkçe sınıf (Cohen'in r sınırları).
r_sinifi <- function(r) {
  a <- abs(r)
  if (is.na(a)) "hesaplanamadı" else if (a < 0.1) "önemsiz" else if (a < 0.3) "küçük" else if (a < 0.5) "orta" else "büyük"
}

etki_r <- function(ad, r, aciklama) list(ad = ad, deger = r, yorum = sprintf("%s; %s", r_sinifi(r), aciklama))

yon_metni <- function(alternatif, kucuk, buyuk, iki) switch(alternatif, kucuk = kucuk, buyuk = buyuk, iki_yonlu = iki)

bag_varsayimi <- function(x, ne = "gözlemler") {
  # Liste verilirse bağlar her öğenin (bloğun) içinde ayrı sayılır.
  b <- if (is.list(x)) unlist(lapply(x, bag_boylari)) else bag_boylari(x)
  varsayim("Bağ (eşit değer) yok", length(b) == 0,
           if (length(b)) sprintf("%s içinde %d bağ grubu var (en büyüğü %d); ortalama sıra ve bağ düzeltmesi kullanıldı.",
                                  ne, length(b), max(b)) else sprintf("%s içinde bağ yok.", ne),
           "Bağlı veride kesin p bağlı sıraların koşullu dağılımından hesaplanır; yoğun bağda sıralı kategorik yöntemler düşünülebilir.")
}
