# Bölüm 3: iki bağımsız örneklem (konum, yayılım, genel dağılım farkı).
# Yön kuralı: konum testlerinde "buyuk" = x'in değerleri y'ninkilerden büyük eğilimli;
# yayılım testlerinde "buyuk" = x daha yaygın.

iki_al <- function(x, y, eksik, en_az = 1) {
  x <- vektor_al(x, "x", eksik, en_az); y <- vektor_al(y, "y", eksik, en_az)
  list(x = as.numeric(x), y = as.numeric(y), dusen = attr(x, "dusen") + attr(y, "dusen"))
}

iki_varsayim <- function(ix, ek_list = list()) {
  c(list(varsayim("Örneklemler içinde ve arasında bağımsız", NA, "Tasarımla güvence altına alınmalı.")),
    ek_list, Filter(Negate(is.null), list(eksik_notu(ix$dusen))))
}

# Skor toplamına dayalı iki örneklem permütasyon testi (kesin ya da normal).
skor_testi <- function(skor_x, skor_hepsi, alternatif, kesin) {
  n1 <- length(skor_x); N <- length(skor_hepsi); n2 <- N - n1
  T <- sum(skor_x)
  E <- n1 * mean(skor_hepsi)
  V <- n1 * n2 / (N * (N - 1)) * sum((skor_hepsi - mean(skor_hepsi))^2)
  dag <- if (kesin) skor_toplam_dagilimi(skor_hepsi, n1) else NULL
  z <- (T - E) / sqrt(V)
  p <- if (!is.null(dag)) kesin_p(dag, T, alternatif) else normal_p(z, alternatif)
  list(T = T, E = E, V = V, z = z, p = p, kesin = !is.null(dag))
}

#' İki örneklem ortanca testi (Mood ortanca testi)
#'
#' Birleşik ortancanın üstündeki gözlem sayıları 2x2 tabloda; kesin p hipergeometrik.
#' @param x,y Sayısal vektörler.
#' @param alternatif "iki_yonlu", "kucuk", "buyuk" (x'in ortancası büyük).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = x'te ortancanın üstündeki gözlem sayısı (A).
#' @export
ortanca_testi <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik)
  n1 <- length(ix$x); n2 <- length(ix$y); N <- n1 + n2
  M <- stats::median(c(ix$x, ix$y))
  A <- sum(ix$x > M); B <- sum(ix$y > M); t <- A + B
  k <- max(0, t - n2):min(n1, t)
  dag <- list(deger = k, olasilik = stats::dhyper(k, n1, n2, t))
  p <- kesin_p(dag, A, alternatif)
  pp <- t / N
  z <- (A / n1 - B / n2) / sqrt(pp * (1 - pp) * (1 / n1 + 1 / n2))
  esit <- sum(c(ix$x, ix$y) == M)
  sonuc("İki örneklem ortanca testi", A,
        sprintf("Birleşik ortanca %s; ortancanın üstünde x'te %d/%d, y'de %d/%d gözlem. %s (kesin hipergeometrik; z = %s).",
                sayi(M), A, n1, B, n2, karar_metni(p, alfa), sayi(z)),
        p = p, istatistik_adi = "A (x'te ortanca üstü)",
        etki = list(ad = "oran farkı A/n1 - B/n2", deger = A / n1 - B / n2, yorum = "ortancanın üstünde kalma oranlarının farkı"),
        varsayimlar = iki_varsayim(ix, list(varsayim("Ortancaya eşit gözlem yok", esit == 0,
                                                    sprintf("%d gözlem birleşik ortancaya eşit; 'üstünde değil' sayıldı.", esit)))),
        ek = list(ortanca = M, A = A, B = B, n1 = n1, n2 = n2, z = z, tablo = matrix(c(A, B, n1 - A, n2 - B), 2,
                  dimnames = list(c("x", "y"), c("ortanca üstü", "ortanca altı ya da eşit"))), alternatif = alternatif))
}

# x_i - y_j farklarının k. küçüğü, m farkı kurmadan: t için {fark <= t} sayımı sıralı y üzerinde, t ikiye bölmeyle.
fark_sirasi <- function(x, y, k) {
  ys <- sort(y); n2 <- length(ys)
  say <- function(t) sum(n2 - findInterval(x - t, ys, left.open = TRUE))
  lo <- min(x) - max(y); hi <- max(x) - min(y)
  for (i in 1:200) {
    if (hi - lo <= 1e-10 * max(1, abs(hi))) break
    orta <- (lo + hi) / 2
    if (say(orta) >= k) hi <- orta else lo <- orta
  }
  hi
}

#' Mann-Whitney U (Wilcoxon sıra toplamı) testi ve kayma güven aralığı
#'
#' @param x,y Sayısal vektörler.
#' @param alternatif "iki_yonlu", "kucuk", "buyuk" (x büyük eğilimli).
#' @param alfa,guven Anlamlılık ve güven düzeyi.
#' @param kesin NULL: kesin dağılım (bağlı sıralar dahil) hesaplanabiliyorsa kesin, değilse normal.
#' @param sureklilik Normal yaklaşımda süreklilik düzeltmesi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = U = S - n1(n1+1)/2 (kitapta T).
#' @export
mann_whitney <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, guven = 0.95,
                         kesin = NULL, sureklilik = TRUE, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa); z_guven(guven)
  ix <- iki_al(x, y, eksik)
  n1 <- length(ix$x); n2 <- length(ix$y); N <- n1 + n2
  r <- siralar(c(ix$x, ix$y))
  S <- sum(r[1:n1]); U <- S - n1 * (n1 + 1) / 2
  if (is.null(kesin)) kesin <- N <= 200
  dag <- if (kesin) skor_toplam_dagilimi(r, n1) else NULL
  E <- n1 * n2 / 2
  V <- n1 * n2 / (N * (N - 1)) * sum(r^2) - n1 * n2 * (N + 1)^2 / (4 * (N - 1))
  z <- z_duzeltmeli(U, E, sqrt(V), alternatif, sureklilik)
  p <- if (!is.null(dag)) kesin_p(dag, S, alternatif) else normal_p(z, alternatif)
  m <- n1 * n2
  if (m <= 1e6) {
    d <- sort(as.vector(outer(ix$x, ix$y, "-"))); dk <- function(k) d[k]; hl <- stats::median(d)
  } else {                            # büyük örneklemde m farkı bellekte tutulmaz, sıra istatistiği ikiye bölmeyle bulunur
    dk <- function(k) fark_sirasi(ix$x, ix$y, k); hl <- (dk(floor((m + 1) / 2)) + dk(ceiling((m + 1) / 2))) / 2
  }
  a2 <- (1 - guven) / 2
  if (N <= 200) {
    ww <- 0:m
    w <- max(c(-1, ww[stats::pwilcox(ww, n1, n2) <= a2]))
    duzey <- if (w >= 0) 1 - 2 * stats::pwilcox(w, n1, n2) else 1
  } else {                            # kesin dağılım tablosu N büyüdükçe çok yavaş: normal yaklaşım
    sU <- sqrt(m * (N + 1) / 12)
    w <- floor(m / 2 - stats::qnorm(1 - a2) * sU - 0.5)
    duzey <- if (w >= 0) 1 - 2 * stats::pnorm((w + 0.5 - m / 2) / sU) else 1
  }
  if (w >= 0) { K <- w + 1; ga <- c(dk(K), dk(m - K + 1)) }
  else { K <- NA; ga <- c(-Inf, Inf) }
  A <- U / (n1 * n2); rrb <- 2 * A - 1
  sonuc("Mann-Whitney U testi", U,
        sprintf("x sıra toplamı S = %s, U = %s (beklenen %s); %s (%s). Üstünlük olasılığı P(X > Y) = %s, sıra-iki serili r = %s (%s). Konum farkı (Hodges-Lehmann) %s, %s güven aralığı [%s, %s].",
                sayi(S), sayi(U), sayi(E), karar_metni(p, alfa), if (!is.null(dag)) "kesin dağılım" else "normal yaklaşım",
                sayi(A), sayi(rrb), r_sinifi(rrb), sayi(hl), yuzde(duzey, 2), sayi(ga[1]), sayi(ga[2])),
        guven_araligi = ga, guven_duzeyi = duzey, p = p, istatistik_adi = "U",
        etki = list(ad = "sıra-iki serili r = 2U/(n1 n2) - 1", deger = rrb,
                    yorum = sprintf("%s; rasgele bir x'in rasgele bir y'den büyük olma olasılığı %s", r_sinifi(rrb), sayi(A))),
        varsayimlar = iki_varsayim(ix, list(
          varsayim("İki dağılım aynı biçimde (yalnız konum kayması)", NA,
                   "Biçimler farklıysa test konum değil P(X > Y) farkını sınar.", "Yayılım farkı için ansari_bradley() ya da mood_testi()."),
          bag_varsayimi(c(ix$x, ix$y)))),
        ek = list(S = S, n1 = n1, n2 = n2, beklenen = E, varyans = V, z = z, z_p = normal_p(z, alternatif),
                  kesin = !is.null(dag), hodges_lehmann = hl, ga_K = K, ustunluk = A, alternatif = alternatif))
}

# Tukey çabuk testi: tH'nin kesin dağılımı (tüm C(N, n1) diziliş eşit olası).
tukey_dagilimi <- function(n1, n2) {
  N <- n1 + n2
  say <- numeric(N + 1)
  yon <- function(nb, nt) {           # alt uçta nb örneği (b tane), üst uçta nt örneği (a tane)
    for (b in 1:nb) for (a in 1:nt) {
      L <- N - a - b
      c0 <- if (L == 0) as.numeric(b == nb && a == nt)
            else if (L >= 2 && nb - b >= 1 && nt - a >= 1) choose(L - 2, nb - b - 1) else 0
      if (c0 > 0) say[a + b + 1] <<- say[a + b + 1] + c0
    }
  }
  yon(n1, n2); yon(n2, n1)
  say[1] <- choose(N, n1) - sum(say)
  list(deger = 0:N, olasilik = say / choose(N, n1))
}

#' Tukey çabuk testi (iki örneklem konum)
#'
#' Bir örneklem en büyük, diğeri en küçük gözlemi içeriyorsa tH = (üstte öbürünün en büyüğünü aşan sayısı)
#' + (altta öbürünün en küçüğünün altındaki sayısı); aksi halde 0. Kesin p sayımla.
#' @param x,y Sayısal vektörler.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = tH.
#' @export
tukey_cabuk_testi <- function(x, y, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik)
  n1 <- length(ix$x); n2 <- length(ix$y)
  ust_x <- max(ix$x) > max(ix$y); alt_x <- min(ix$x) < min(ix$y)
  tH <- if (ust_x && !alt_x) sum(ix$x > max(ix$y)) + sum(ix$y < min(ix$x))
        else if (!ust_x && alt_x) sum(ix$y > max(ix$x)) + sum(ix$x < min(ix$y)) else 0
  dag <- tukey_dagilimi(n1, n2)
  p <- kesin_p(dag, tH, "buyuk")
  bag <- any(c(ix$x, ix$y) %in% intersect(ix$x, ix$y))
  sonuc("Tukey çabuk testi", tH,
        sprintf("tH = %d (uçlarda yalnız bir örnekleme ait gözlem sayısı); P(tH >= %d) = %s; %s. Tukey'in pratik sınırları: 7 (%%5), 10 (%%1), 13 (%%0.1), örneklemler dengeliyken.",
                tH, tH, sayi(p), karar_metni(p, alfa)),
        p = p, istatistik_adi = "tH",
        varsayimlar = iki_varsayim(ix, list(varsayim("Uç değerlerde x ile y arasında bağ yok", !bag,
                                                    if (bag) "x ve y ortak değerler içeriyor; uçtaki bağlar sayımı belirsizleştirir." else "Ortak değer yok."))),
        ek = list(n1 = n1, n2 = n2))
}

#' Ansari-Bradley yayılım testi
#'
#' Birleşik sıralamada uçlardan içe doğru skor min(i, N + 1 - i); T = x skorlarının toplamı.
#' Büyük T = x merkezde yoğun (az yaygın).
#' @param x,y Sayısal vektörler (ortancaları eşit varsayılır).
#' @param alternatif "iki_yonlu", "kucuk" (x az yaygın), "buyuk" (x daha yaygın).
#' @param alfa Anlamlılık düzeyi.
#' @param kesin NULL: kesin dağılım hesaplanabiliyorsa kesin.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
ansari_bradley <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, kesin = NULL, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik); n1 <- length(ix$x); N <- n1 + length(ix$y)
  z <- c(ix$x, ix$y); o <- order(z); a <- numeric(N)
  a[o] <- pmin(seq_len(N), N + 1 - seq_len(N))
  a <- stats::ave(a, z)                                  # bağlarda skor ortalaması
  yon <- c(iki_yonlu = "iki_yonlu", kucuk = "buyuk", buyuk = "kucuk")[[alternatif]]
  s <- skor_testi(a[1:n1], a, yon, if (is.null(kesin)) TRUE else kesin)
  sonuc("Ansari-Bradley yayılım testi", s$T,
        sprintf("T = %s (beklenen %s); %s (%s). %s", sayi(s$T), sayi(s$E), karar_metni(s$p, alfa),
                if (s$kesin) "kesin dağılım" else "normal yaklaşım",
                if (s$p < alfa) sprintf("x örneklemi %s.", if (s$T < s$E) "daha yaygın" else "daha az yaygın") else "Yayılımlar farklı görünmüyor."),
        p = s$p, istatistik_adi = "T (Ansari-Bradley)",
        varsayimlar = iki_varsayim(ix, list(varsayim("Ortancalar eşit", NA,
                                                    "Konumlar farklıysa yayılım testi konum farkını yansıtır.",
                                                    "Önce ortancaları çıkarın ya da kare_sira_testi() kullanın."),
                                           bag_varsayimi(z))),
        ek = list(beklenen = s$E, varyans = s$V, z = s$z, kesin = s$kesin, alternatif = alternatif))
}

#' Mood yayılım testi
#'
#' M = Σ (R_i - (N+1)/2)² (x sıraları). Büyük M = x daha yaygın.
#' @inheritParams ansari_bradley
#' @return sonuc
#' @export
mood_testi <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, kesin = NULL, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik); n1 <- length(ix$x); N <- n1 + length(ix$y)
  z <- c(ix$x, ix$y); r <- siralar(z); a <- (r - (N + 1) / 2)^2
  s <- skor_testi(a[1:n1], a, alternatif, if (is.null(kesin)) TRUE else kesin)
  E0 <- n1 * (N^2 - 1) / 12; V0 <- n1 * (N - n1) * (N + 1) * (N^2 - 4) / 180
  sonuc("Mood yayılım testi", s$T,
        sprintf("M = %s (beklenen %s); %s (%s).", sayi(s$T), sayi(E0), karar_metni(s$p, alfa),
                if (s$kesin) "kesin dağılım" else "normal yaklaşım"),
        p = s$p, istatistik_adi = "M",
        varsayimlar = iki_varsayim(ix, list(varsayim("Ortancalar eşit", NA, "Konum farkı yayılım farkı gibi görünür."),
                                           bag_varsayimi(z))),
        ek = list(beklenen = E0, varyans_bagsiz = V0, varyans = s$V, z = (s$T - E0) / sqrt(V0), kesin = s$kesin,
                  alternatif = alternatif))
}

# Siegel-Tukey sıraları: 1 en küçük, 2-3 en büyük iki, 4-5 sonraki en küçük iki ...
siegel_tukey_siralari <- function(N) {
  sira <- integer(N); alt <- 1; ust <- N; k <- 1; adim <- 0
  while (alt <= ust) {
    adet <- if (adim == 0) 1 else 2
    taraf <- adim %% 2                                   # 0: alt uç, 1: üst uç
    for (i in seq_len(adet)) {
      if (alt > ust) break
      if (taraf == 0) { sira[alt] <- k; alt <- alt + 1 } else { sira[ust] <- k; ust <- ust - 1 }
      k <- k + 1
    }
    adim <- adim + 1
  }
  sira
}

#' Siegel-Tukey yayılım testi
#'
#' Uçlara küçük sıra veren düzenle sıralayıp Mann-Whitney uygulanır. Küçük sıra toplamı = x daha yaygın.
#' @inheritParams ansari_bradley
#' @return sonuc: deger = ST (x sıra toplamı), ek$T = ST - n1(n1+1)/2.
#' @export
siegel_tukey <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, kesin = NULL, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik); n1 <- length(ix$x); n2 <- length(ix$y); N <- n1 + n2
  z <- c(ix$x, ix$y); o <- order(z); a <- numeric(N)
  a[o] <- siegel_tukey_siralari(N)
  a <- stats::ave(a, z)
  yon <- c(iki_yonlu = "iki_yonlu", kucuk = "buyuk", buyuk = "kucuk")[[alternatif]]
  s <- skor_testi(a[1:n1], a, yon, if (is.null(kesin)) TRUE else kesin)
  T <- s$T - n1 * (n1 + 1) / 2
  sonuc("Siegel-Tukey yayılım testi", s$T,
        sprintf("ST = %s, T = ST - n1(n1+1)/2 = %s (beklenen %s); %s (%s).", sayi(s$T), sayi(T), sayi(n1 * n2 / 2),
                karar_metni(s$p, alfa), if (s$kesin) "kesin dağılım" else "normal yaklaşım"),
        p = s$p, istatistik_adi = "ST",
        varsayimlar = iki_varsayim(ix, list(varsayim("Ortancalar eşit", NA, "Konum farkı yayılım farkı gibi görünür."),
                                           bag_varsayimi(z))),
        ek = list(T = T, z = s$z, kesin = s$kesin, siegel_sira = a, alternatif = alternatif))
}

#' Conover kare sıra (squared ranks) yayılım testi
#'
#' Ortalamadan mutlak sapmalar birlikte sıralanır; T = Σ R(U_i)² (x). Büyük T = x daha yaygın.
#' @inheritParams ansari_bradley
#' @return sonuc
#' @export
kare_sira_testi <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, kesin = NULL, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik, 2); n1 <- length(ix$x); n2 <- length(ix$y); N <- n1 + n2
  u <- c(abs(ix$x - mean(ix$x)), abs(ix$y - mean(ix$y)))
  r2 <- siralar(u)^2
  s <- skor_testi(r2[1:n1], r2, alternatif, if (is.null(kesin)) N <= 40 else kesin)
  Rb <- mean(r2)
  Z <- (s$T - n1 * Rb) / sqrt(n1 * n2 / (N * (N - 1)) * sum(r2^2) - n1 * n2 / (N - 1) * Rb^2)
  sonuc("Conover kare sıra yayılım testi", s$T,
        sprintf("T = %s, Z = %s; %s (%s).", sayi(s$T), sayi(Z), karar_metni(s$p, alfa),
                if (s$kesin) "kesin dağılım" else "normal yaklaşım"),
        p = s$p, istatistik_adi = "T (kare sıralar)",
        varsayimlar = iki_varsayim(ix, list(bag_varsayimi(u, "mutlak sapmalar"))),
        ek = list(Z = Z, ortalama_kare_sira = Rb, kesin = s$kesin, alternatif = alternatif))
}

#' Moses yayılım testi (alt örneklem kareler toplamı)
#'
#' Her örneklem `alt_boy` büyüklüğünde alt örneklemlere bölünür (artan atılır), her alt örneklemin
#' kareler toplamı hesaplanır ve bu toplamlara Mann-Whitney uygulanır. Ortanca eşitliği gerektirmez.
#' @param x,y Sayısal vektörler.
#' @param alt_boy Alt örneklem büyüklüğü (>= 2).
#' @param karistir TRUE ise gözlemler alt örneklemlere rasgele atanır (`tohum` ile tekrar edilebilir); FALSE: verilen sırayla.
#' @param tohum Rasgele atama tohumu.
#' @param alternatif "iki_yonlu", "kucuk", "buyuk" (x daha yaygın).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
moses_testi <- function(x, y, alt_boy = 2, karistir = FALSE, tohum = 1, alternatif = c("iki_yonlu", "kucuk", "buyuk"),
                        alfa = 0.05, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik, 2 * alt_boy)
  if (alt_boy < 2) stop("alt_boy en az 2 olmalı.", call. = FALSE)
  kt <- function(v) {
    if (karistir) {
      eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
      set.seed(tohum); v <- sample(v)
      if (is.null(eski)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", eski, envir = globalenv())
    }
    m <- length(v) %/% alt_boy
    vapply(seq_len(m), function(i) { u <- v[((i - 1) * alt_boy + 1):(i * alt_boy)]; sum((u - mean(u))^2) }, numeric(1))
  }
  a <- kt(ix$x); b <- kt(ix$y)
  mw <- mann_whitney(a, b, alternatif, alfa, kesin = TRUE)
  atilan <- length(ix$x) %% alt_boy + length(ix$y) %% alt_boy
  sonuc("Moses yayılım testi", mw$deger,
        sprintf("%d ve %d alt örneklemin kareler toplamları karşılaştırıldı: U = %s; %s.", length(a), length(b),
                sayi(mw$deger), karar_metni(mw$p, alfa)),
        p = mw$p, istatistik_adi = "U (kareler toplamları)",
        varsayimlar = iki_varsayim(ix, list(varsayim("Tüm gözlemler alt örneklemlere girdi", atilan == 0,
                                                    sprintf("%d gözlem artan olarak atıldı.", atilan)),
                                           varsayim("Alt örneklem ataması rasgele", if (karistir) TRUE else NA,
                                                    if (karistir) sprintf("tohum = %d ile rasgele atandı.", tohum) else "Verilen sıra kullanıldı; sıra ölçümle ilişkiliyse sonuç yanlı olur."))),
        ek = list(kt_x = a, kt_y = b, S = mw$ek$S, alternatif = alternatif))
}

# Bağlı değerleri farklı dizilerek elde edilebilecek en küçük / en büyük dizi sayısı.
dizi_sinirlari <- function(x, y) {
  z <- sort(unique(c(x, y)))
  bloklar <- lapply(z, function(v) c(sum(x == v), sum(y == v)))
  secenek <- function(b, enb) {           # list(bas, son, ic_dizi)
    cx <- b[1]; cy <- b[2]
    if (cy == 0) return(list(list("X", "X", 1)))
    if (cx == 0) return(list(list("Y", "Y", 1)))
    if (!enb) return(list(list("X", "Y", 2), list("Y", "X", 2)))
    s <- list(list("X", "Y", 2 * min(cx, cy)), list("Y", "X", 2 * min(cx, cy)))
    if (cx > cy) s <- c(s, list(list("X", "X", 2 * cy + 1)))
    if (cy > cx) s <- c(s, list(list("Y", "Y", 2 * cx + 1)))
    s
  }
  hesap <- function(enb) {
    f <- if (enb) max else min
    durum <- c(X = if (enb) -Inf else Inf, Y = if (enb) -Inf else Inf)
    ilk <- TRUE
    for (b in bloklar) {
      yeni <- c(X = if (enb) -Inf else Inf, Y = if (enb) -Inf else Inf)
      for (s in secenek(b, enb)) {
        aday <- if (ilk) s[[3]] else f(durum[["X"]] + s[[3]] - (s[[1]] == "X"), durum[["Y"]] + s[[3]] - (s[[1]] == "Y"))
        yeni[[s[[2]]]] <- f(yeni[[s[[2]]]], aday)
      }
      durum <- yeni; ilk <- FALSE
    }
    f(durum)
  }
  c(enk = hesap(FALSE), enb = hesap(TRUE))
}

#' Wald-Wolfowitz dizi testi (iki örneklem, genel dağılım farkı)
#'
#' Birleşik sıralamada x/y dizi sayısı; az dizi = dağılımlar farklı. x ile y arasında bağ varsa
#' en küçük ve en büyük olası dizi sayısı hesaplanır, karar muhafazakâr (en büyük) olana göre verilir.
#' @param x,y Sayısal vektörler.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = dizi sayısı (bağda en büyük olası).
#' @export
wald_wolfowitz <- function(x, y, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik); n1 <- length(ix$x); n2 <- length(ix$y); N <- n1 + n2
  sinir <- dizi_sinirlari(ix$x, ix$y)
  dag <- dizi_dagilimi(n1, n2)
  p_enk <- kesin_p(dag, sinir[["enk"]], "kucuk"); p_enb <- kesin_p(dag, sinir[["enb"]], "kucuk")
  E <- 2 * n1 * n2 / N + 1; V <- 2 * n1 * n2 * (2 * n1 * n2 - N) / (N^2 * (N - 1))
  r <- sinir[["enb"]]
  bagli <- sinir[["enk"]] != sinir[["enb"]]
  sonuc("Wald-Wolfowitz dizi testi", r,
        sprintf("%s dizi (beklenen %s); P(R <= r) = %s; %s.%s", if (bagli) sprintf("Bağlar nedeniyle %s ile %s arası", sinir[["enk"]], sinir[["enb"]]) else r,
                sayi(E), sayi(p_enb), karar_metni(p_enb, alfa),
                if (bagli && p_enk < alfa && p_enb >= alfa) " Karar bağların dizilişine bağlı; kesin sonuç verilemez." else ""),
        p = p_enb, istatistik_adi = "R (dizi sayısı)",
        varsayimlar = iki_varsayim(ix, list(varsayim("x ile y arasında bağ yok", !bagli,
                                                    sprintf("Dizi sayısı bağların dizilişine göre %s-%s.", sinir[["enk"]], sinir[["enb"]])))),
        ek = list(r_enk = sinir[["enk"]], r_enb = sinir[["enb"]], p_enk = p_enk, n1 = n1, n2 = n2, beklenen = E,
                  z = (r - E + 0.5) / sqrt(V)))
}

#' Hollander ekstrem reaksiyon testi
#'
#' Kontrol (x) sıralarının yayılımı G = Σ (r_i - r̄)²; deney grubu iki yöne uç tepki verirse
#' kontrol sıraları ortada toplanır ve G küçülür. Kesin p tüm atamaların sayımıyla (gerekirse Monte Carlo).
#' @param x Kontrol grubu.
#' @param y Deney grubu.
#' @param alfa Anlamlılık düzeyi.
#' @param sinir Kesin sayım için en çok atama sayısı; aşılırsa Monte Carlo.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
hollander_testi <- function(x, y, alfa = 0.05, sinir = 2e6, eksik = "hata") {
  alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik, 2); n1 <- length(ix$x); N <- n1 + length(ix$y)
  r <- siralar(c(ix$x, ix$y))
  G <- sum((r[1:n1] - mean(r[1:n1]))^2)
  Gf <- function(rr) sum(rr^2) - sum(rr)^2 / length(rr)
  if (choose(N, n1) <= sinir) {
    k <- utils::combn(N, n1)
    rr <- matrix(r[k], nrow = n1)
    Gler <- colSums(rr^2) - colSums(rr)^2 / n1
    p <- mean(Gler <= G + 1e-9); yontem_p <- "kesin sayım"
  } else {
    m <- mc_p(function() Gf(sample(r, n1)), G, "kucuk"); p <- m$p; yontem_p <- sprintf("Monte Carlo (%d tekrar)", m$tekrar)
  }
  EG <- (n1 - 1) * N * (N + 1) / 12
  sonuc("Hollander ekstrem reaksiyon testi", G,
        sprintf("Kontrol sıralarının yayılımı G = %s (H0 altında beklenen %s); P(G <= %s) = %s (%s); %s. %s",
                sayi(G), sayi(EG), sayi(G), sayi(p), yontem_p, karar_metni(p, alfa),
                if (p < alfa) "Deney grubu iki uca doğru (ekstrem) tepki veriyor." else "Ekstrem tepki kanıtı yok."),
        p = p, istatistik_adi = "G",
        varsayimlar = iki_varsayim(ix, list(bag_varsayimi(c(ix$x, ix$y)))),
        ek = list(beklenen = EG, n1 = n1, N = N, yontem_p = yontem_p))
}

#' Fisher kesin testi (2x2)
#'
#' @param tablo 2x2 frekans tablosu (satır = örneklem, sütun 1 = özelliği taşıyan).
#' @param alternatif "iki_yonlu" (olasılığı gözlenenden büyük olmayanların toplamı), "kucuk" (p1 < p2), "buyuk".
#' @param alfa Anlamlılık düzeyi.
#' @return sonuc: deger = a (tablo[1, 1]).
#' @export
fisher_kesin <- function(tablo, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05) {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  m <- tablo_al(tablo, ikili = TRUE)
  a <- m[1, 1]; A <- sum(m[1, ]); B <- sum(m[2, ]); t <- sum(m[, 1])
  k <- max(0, t - B):min(A, t)
  f <- stats::dhyper(k, A, B, t)
  p <- switch(alternatif, kucuk = sum(f[k <= a]), buyuk = sum(f[k >= a]),
              iki_yonlu = min(1, sum(f[f <= stats::dhyper(a, A, B, t) * (1 + 1e-7)])))
  or <- (m[1, 1] * m[2, 2]) / (m[1, 2] * m[2, 1])
  sonuc("Fisher kesin testi", a,
        sprintf("1. örneklemde oran %s, 2. örneklemde %s; %s (hipergeometrik). Örneklem odds oranı %s.",
                sayi(a / A), sayi(m[2, 1] / B), karar_metni(p, alfa), sayi(or)),
        p = p, istatistik_adi = "a",
        etki = list(ad = "odds oranı", deger = or, yorum = "1 = fark yok"),
        varsayimlar = list(varsayim("Marjinal toplamlar sabit (koşullu çıkarım)", NA,
                                    "Marjinaller sabit değilse test muhafazakârdır.")),
        ek = list(olasiliklar = data.frame(a = k, olasilik = f), alternatif = alternatif))
}

#' Kolmogorov-Smirnov iki örneklem testi
#'
#' @param x,y Sayısal vektörler.
#' @param alternatif "iki_yonlu" (D), "buyuk" (D+ = max(Sx - Sy): x küçük eğilimli), "kucuk" (D- = max(Sy - Sx)).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
ks_iki_orneklem <- function(x, y, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik); n1 <- length(ix$x); n2 <- length(ix$y)
  z <- sort(unique(c(ix$x, ix$y)))
  Sx <- vapply(z, function(t) mean(ix$x <= t), numeric(1)); Sy <- vapply(z, function(t) mean(ix$y <= t), numeric(1))
  Dart <- max(Sx - Sy, 0); Deks <- max(Sy - Sx, 0); D <- max(Dart, Deks)
  deger <- switch(alternatif, iki_yonlu = D, buyuk = Dart, kucuk = Deks)
  bag <- length(z) < n1 + n2
  ralt <- c(iki_yonlu = "two.sided", buyuk = "greater", kucuk = "less")[[alternatif]]
  p <- stats::psmirnov(deger, c(n1, n2), z = if (bag) c(ix$x, ix$y) else NULL, alternative = ralt,
                       exact = TRUE, lower.tail = FALSE)
  sonuc("Kolmogorov-Smirnov iki örneklem testi", deger,
        sprintf("İki birikimli dağılım arasındaki en büyük fark %s (n1 = %d, n2 = %d); %s (kesin dağılım%s).",
                sayi(deger), n1, n2, karar_metni(p, alfa), if (bag) ", bağlar hesaba katıldı" else ""),
        p = p, istatistik_adi = c(iki_yonlu = "D", buyuk = "D+", kucuk = "D-")[[alternatif]],
        varsayimlar = iki_varsayim(ix, list(varsayim("Değişken sürekli", !bag, if (bag) "Bağ var; kesin p bağlı veriye göre hesaplandı." else "Bağ yok."))),
        ek = list(D = D, D_arti = Dart, D_eksi = Deks, tablo = data.frame(z = z, Sx = Sx, Sy = Sy), alternatif = alternatif))
}

#' Cramér-von Mises iki örneklem testi
#'
#' T2 = n1 n2 / N² Σ_z (Sx(z) - Sy(z))² (birleşik gözlemler üzerinden). Kesin p tüm atamalar
#' sayılabiliyorsa permütasyonla, değilse asimptotik W² dağılımından.
#' @param x,y Sayısal vektörler.
#' @param alfa Anlamlılık düzeyi.
#' @param sinir Kesin sayım için en çok atama sayısı.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
cvm_iki_orneklem <- function(x, y, alfa = 0.05, sinir = 3e5, eksik = "hata") {
  alfa_denetle(alfa)
  ix <- iki_al(x, y, eksik); n1 <- length(ix$x); n2 <- length(ix$y); N <- n1 + n2
  z <- c(ix$x, ix$y)
  Tf <- function(ix1) {
    a <- z[ix1]; b <- z[-ix1]
    sum((vapply(z, function(t) mean(a <= t), 0) - vapply(z, function(t) mean(b <= t), 0))^2) * n1 * n2 / N^2
  }
  T2 <- Tf(seq_len(n1))
  if (choose(N, n1) <= sinir) {
    o <- order(z); zs <- z[o]
    k <- utils::combn(N, n1)
    Ts <- apply(k, 2, function(ii) { e <- numeric(N); e[ii] <- 1
      Sx <- cumsum(e) / n1; Sy <- cumsum(1 - e) / n2
      son <- c(zs[-1] != zs[-N], TRUE)
      sum(((Sx - Sy)[son])^2 * as.numeric(table(zs)[as.character(zs[son])])) * n1 * n2 / N^2 })
    p <- mean(Ts >= T2 - 1e-9); yontem_p <- "kesin permütasyon"
  } else { p <- 1 - pcvm_asimptotik(T2); yontem_p <- "asimptotik W²" }
  sonuc("Cramér-von Mises iki örneklem testi", T2,
        sprintf("T2 = %s (n1 = %d, n2 = %d); %s (%s; asimptotik %%5 kritik değer 0.461).", sayi(T2), n1, n2,
                karar_metni(p, alfa), yontem_p),
        p = p, istatistik_adi = "T2",
        varsayimlar = iki_varsayim(ix, list(bag_varsayimi(z))),
        ek = list(yontem_p = yontem_p, n1 = n1, n2 = n2))
}
