# Bölüm 1-2: tek örneklem yöntemleri (konum, oran, yüzdelik, rasgelelik, uyum, eğilim).

#' Kesikli dağılımda tam α genişlikli rasgeleleştirilmiş binom testi
#'
#' Binom(n, p0) altında red bölgesi tam α'ya ulaşamadığında sınır noktasında H0'ı
#' `gama` olasılıkla reddeden test (Bölüm 1 örneği).
#' @param n Deneme sayısı.
#' @param p0 H0 altındaki başarı olasılığı.
#' @param alfa Test genişliği.
#' @param alternatif "iki_yonlu", "kucuk" ya da "buyuk".
#' @return sonuc: `ek$red` kesin red değerleri, `ek$sinir` rasgeleleştirilen değerler, `ek$gama` red olasılığı.
#' @export
rasgele_test <- function(n, p0 = 0.5, alfa = 0.05, alternatif = c("iki_yonlu", "kucuk", "buyuk")) {
  alternatif <- alternatif_al(alternatif)
  alfa_denetle(alfa)
  if (!tam_sayi_mi(n) || n < 1) stop("n pozitif tam sayı olmalı.", call. = FALSE)
  f <- stats::dbinom(0:n, n, p0)
  kuyruk <- function(alfa_k, yon) {
    sira <- if (yon == "sol") 0:n else n:0
    birikim <- cumsum(f[sira + 1])
    k <- sum(birikim <= alfa_k + 1e-12)
    red <- if (k > 0) sira[seq_len(k)] else integer(0)
    onceki <- if (k > 0) birikim[k] else 0
    sinir <- sira[k + 1]
    list(red = red, sinir = sinir, onceki = onceki, olasilik = f[sinir + 1])
  }
  if (alternatif == "iki_yonlu") {
    sol <- kuyruk(alfa / 2, "sol"); sag <- kuyruk(alfa / 2, "sag")
    red <- sort(c(sol$red, sag$red)); sinir <- sort(unique(c(sol$sinir, sag$sinir)))
    onceki <- sol$onceki + sag$onceki
    olasilik <- sum(f[sinir + 1])
  } else {
    k <- kuyruk(alfa, if (alternatif == "kucuk") "sol" else "sag")
    red <- k$red; sinir <- k$sinir; onceki <- k$onceki; olasilik <- k$olasilik
  }
  gama <- (alfa - onceki) / olasilik
  sonuc(sprintf("Rasgeleleştirilmiş binom testi (n = %d, p0 = %s)", n, p0), gama,
        sprintf("X ∈ {%s} için H0 reddedilir; X ∈ {%s} için H0 %s olasılıkla reddedilir, böylece testin genişliği tam α = %s olur. Uygulamada rasgele karar yerine kesin p değeri raporlanır.",
                paste(red, collapse = ", "), paste(sinir, collapse = ", "), sayi(gama), alfa),
        istatistik_adi = "gama (sınırda red olasılığı)",
        ek = list(red = red, sinir = sinir, gama = gama, kesin_red_olasiligi = onceki, alternatif = alternatif))
}

# Ortanca için sıra istatistiği güven aralığı (işaret testinin tersine çevrilmesi).
ortanca_ga <- function(x, guven, kural = "muhafazakar") {
  x <- sort(x); n <- length(x)
  a2 <- (1 - guven) / 2
  F <- stats::pbinom(0:(n %/% 2), n, 0.5)
  k <- if (kural == "muhafazakar") sum(F <= a2) - 1   # P(B <= k) <= α/2 olan en büyük k
       else which.min(abs(F - a2)) - 1                 # kitap: α/2'ye en yakın kuyruk
  if (k < 0) return(list(ga = c(-Inf, Inf), duzey = 1, k = NA))
  list(ga = c(x[k + 1], x[n - k]), duzey = 1 - 2 * stats::pbinom(k, n, 0.5), k = k)
}

#' İşaret testi (tek örneklem ortanca) ve ortanca güven aralığı
#'
#' m0'a eşit gözlemler atılır; K = m0'dan büyük gözlem sayısı ~ Binom(n', 1/2).
#' @param x Sayısal vektör.
#' @param m0 H0 altındaki ortanca.
#' @param alternatif "iki_yonlu", "kucuk" (ortanca < m0) ya da "buyuk".
#' @param alfa Anlamlılık düzeyi.
#' @param guven Ortanca güven aralığının hedef düzeyi (gerçekleşen düzey `ek$ga_gercek_duzey`).
#' @param kural Güven aralığı sıra numarası: "muhafazakar" (her kuyruk en çok α/2) ya da "yakin"
#'   (kitap: kuyruk olasılığı α/2'ye en yakın K; gerçekleşen düzey hedefin altında kalabilir).
#' @param eksik "hata" (varsayılan) ya da "dusur".
#' @return sonuc
#' @export
isaret_testi <- function(x, m0 = 0, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05,
                         guven = 0.95, kural = c("muhafazakar", "yakin"), eksik = "hata") {
  alternatif <- alternatif_al(alternatif); kural <- match.arg(kural)
  alfa_denetle(alfa); z_guven(guven)
  x <- vektor_al(x, "x", eksik, 1)
  d <- x - m0
  esit <- sum(d == 0)
  n <- sum(d != 0)
  if (n == 0) stop("Tüm gözlemler m0'a eşit; işaret testi uygulanamaz.", call. = FALSE)
  K <- sum(d > 0)
  dag <- list(deger = 0:n, olasilik = stats::dbinom(0:n, n, 0.5))
  p <- kesin_p(dag, K, alternatif)
  z <- z_duzeltmeli(K, n / 2, sqrt(n / 4), alternatif)
  ga <- ortanca_ga(as.numeric(x), guven, kural)
  g <- K / n - 0.5
  v <- list(varsayim("Gözlemler bağımsız", NA, "Veriden sınanamaz; örnekleme tasarımıyla güvence altına alınmalı."),
            varsayim("m0'a eşit gözlem yok", esit == 0,
                     sprintf("%d gözlem m0'a eşit; işaret testinde atıldı (n' = %d).", esit, n),
                     "Çok sayıda eşitlik varsa ölçüm duyarlılığı düşüktür; binom testini kategorik veriyle kurun."))
  v <- c(v, Filter(Negate(is.null), list(eksik_notu(attr(x, "dusen")))))
  yorum <- sprintf("%d gözlemden %d tanesi %s'ın üstünde (beklenen %s); %s. Etki g = %s (%s). Ortancanın %s güven aralığı [%s, %s] (gerçekleşen düzey %s).",
                   n, K, sayi(m0), sayi(n / 2), karar_metni(p, alfa), sayi(g), r_sinifi(2 * g),
                   yuzde(ga$duzey, 2), sayi(ga$ga[1]), sayi(ga$ga[2]), yuzde(ga$duzey, 2))
  sonuc("İşaret testi (tek örneklem)", K, yorum, guven_araligi = ga$ga, guven_duzeyi = ga$duzey, p = p,
        istatistik_adi = "K (m0'dan büyük gözlem sayısı)",
        etki = list(ad = "Cohen g (K/n - 0.5)", deger = g, yorum = "0 = etki yok, ±0.5 = tüm gözlemler bir yanda"),
        varsayimlar = v,
        ek = list(n = n, esit = esit, eksi = n - K, z = z, z_p = normal_p(z, alternatif), alternatif = alternatif,
                  ga_k = ga$k, ga_gercek_duzey = ga$duzey))
}

# Walsh ortalamaları ve Hodges-Lehmann güven aralığı (tek örneklem / eşli farklar).
walsh_ga <- function(d, guven, kural = "muhafazakar") {
  n <- length(d)
  u <- outer(d, d, "+") / 2
  w <- sort(u[upper.tri(u, diag = TRUE)])
  a2 <- (1 - guven) / 2
  tt <- 0:(n * (n + 1) / 4)
  T <- if (kural == "muhafazakar") max(c(-1, tt[stats::psignrank(tt, n) <= a2]))
       else tt[which.min(abs(stats::psignrank(tt, n) - a2))]   # kitap: α/2'ye en yakın
  if (T < 0) return(list(hl = stats::median(w), ga = c(-Inf, Inf), duzey = 1, K = NA, walsh = w))
  K <- T + 1
  list(hl = stats::median(w), ga = c(w[K], w[length(w) - K + 1]), duzey = 1 - 2 * stats::psignrank(T, n),
       K = K, walsh = w)
}

#' Wilcoxon işaretli sıra testi (tek örneklem) ve Walsh güven aralığı
#'
#' @param x Sayısal vektör.
#' @param m0 H0 altındaki ortanca (simetri merkezi).
#' @param alternatif "iki_yonlu", "kucuk" ya da "buyuk".
#' @param alfa,guven Anlamlılık ve güven düzeyi.
#' @param sifir "at" (Wilcoxon: sıfır farklar atılır) ya da "pratt" (sıralamaya katılır, toplama girmez).
#' @param kesin NULL: n <= 50 ise kesin dağılım (bağlı sıralar dahil), değilse normal yaklaşım.
#' @param sureklilik Normal yaklaşımda süreklilik düzeltmesi.
#' @param kural Walsh güven aralığı: "muhafazakar" (her kuyruk en çok α/2) ya da "yakin" (kitap:
#'   kuyruk olasılığı α/2'ye en yakın T).
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = T+.
#' @export
wilcoxon_testi <- function(x, m0 = 0, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05,
                           guven = 0.95, sifir = c("at", "pratt"), kesin = NULL, sureklilik = TRUE,
                           kural = c("muhafazakar", "yakin"), eksik = "hata") {
  alternatif <- alternatif_al(alternatif); sifir <- match.arg(sifir); kural <- match.arg(kural)
  alfa_denetle(alfa); z_guven(guven)
  x <- vektor_al(x, "x", eksik, 2)
  wilcoxon_cekirdek(as.numeric(x) - m0, alternatif, alfa, guven, sifir, kesin, sureklilik,
                    "Wilcoxon işaretli sıra testi (tek örneklem)", m0, attr(x, "dusen"), kural)
}

wilcoxon_cekirdek <- function(d, alternatif, alfa, guven, sifir, kesin, sureklilik, yontem, m0, dusen,
                              kural = "muhafazakar") {
  sifirlar <- sum(d == 0)
  if (sifir == "at") {
    dd <- d[d != 0]; r <- siralar(abs(dd)); isaret <- dd > 0
  } else {
    r_hepsi <- siralar(abs(d)); r <- r_hepsi[d != 0]; isaret <- d[d != 0] > 0
  }
  n <- length(r)
  if (n == 0) stop("Tüm farklar sıfır; test uygulanamaz.", call. = FALSE)
  Tarti <- sum(r[isaret]); Teksi <- sum(r[!isaret])
  E <- sum(r) / 2; V <- sum(r^2) / 4
  bag <- length(bag_boylari(abs(d[d != 0]))) > 0
  if (is.null(kesin)) kesin <- n <= 50
  dag <- if (kesin) isaretli_skor_dagilimi(r) else NULL
  z <- z_duzeltmeli(Tarti, E, sqrt(V), alternatif, sureklilik)
  p <- if (!is.null(dag)) kesin_p(dag, Tarti, alternatif) else normal_p(z, alternatif)
  w <- walsh_ga(d[d != 0] + 0, guven, kural)
  rrb <- (Tarti - Teksi) / (Tarti + Teksi)
  v <- list(varsayim("Farkların dağılımı simetrik", NA,
                     "Simetri veriden kesin sınanamaz; çarpıklık belirginse işaret testi daha güvenlidir.",
                     "Çarpık veride isaret_testi() kullanın."),
            varsayim("Sıfır fark yok", sifirlar == 0, sprintf("%d sıfır fark (%s yöntemi).", sifirlar,
                     if (sifir == "at") "Wilcoxon: atıldı" else "Pratt: sıralamaya katıldı")),
            bag_varsayimi(abs(d[d != 0]), "mutlak farklar"))
  v <- c(v, Filter(Negate(is.null), list(eksik_notu(dusen))))
  yorum <- sprintf("T+ = %s, T- = %s (n = %d, beklenen %s); %s (%s). Sıra-iki serili etki r = %s (%s). Hodges-Lehmann kestirimi %s, %s güven aralığı [%s, %s]%s.",
                   sayi(Tarti), sayi(Teksi), n, sayi(E), karar_metni(p, alfa),
                   if (!is.null(dag)) "kesin dağılım" else "normal yaklaşım", sayi(rrb), r_sinifi(rrb),
                   sayi(w$hl + m0), yuzde(w$duzey, 2), sayi(w$ga[1] + m0), sayi(w$ga[2] + m0),
                   if (bag) " (bağ var: aralık sürekli dağılım tablosuyla kuruldu)" else "")
  sonuc(yontem, Tarti, yorum, guven_araligi = w$ga + m0, guven_duzeyi = w$duzey, p = p, istatistik_adi = "T+",
        etki = list(ad = "sıra-iki serili korelasyon (T+ - T-)/(T+ + T-)", deger = rrb, yorum = r_sinifi(rrb)),
        varsayimlar = v,
        ek = list(n = n, T_arti = Tarti, T_eksi = Teksi, beklenen = E, varyans = V, z = z,
                  z_p = normal_p(z, alternatif), kesin = !is.null(dag), sifir_sayisi = sifirlar,
                  hodges_lehmann = w$hl + m0, walsh_K = w$K, walsh_sayisi = length(w$walsh), alternatif = alternatif))
}

#' Binom testi (tek oran)
#'
#' @param x Başarı sayısı.
#' @param n Deneme sayısı.
#' @param p0 H0 altındaki oran.
#' @param alternatif "iki_yonlu" (iki kat küçük kuyruk), "kucuk", "buyuk".
#' @param alfa Anlamlılık düzeyi.
#' @param guven Oran güven aralığı düzeyi (Clopper-Pearson, testle tutarlı).
#' @return sonuc
#' @export
binom_testi <- function(x, n, p0 = 0.5, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, guven = 0.95) {
  alternatif <- alternatif_al(alternatif)
  alfa_denetle(alfa)
  if (!tam_sayi_mi(c(x, n)) || n < 1 || x < 0 || x > n) stop("x ve n tam sayı, 0 <= x <= n olmalı.", call. = FALSE)
  if (p0 <= 0 || p0 >= 1) stop("p0 (0, 1) aralığında olmalı.", call. = FALSE)
  dag <- list(deger = 0:n, olasilik = stats::dbinom(0:n, n, p0))
  p <- kesin_p(dag, x, alternatif)
  z <- (x - n * p0) / sqrt(n * p0 * (1 - p0))
  ga <- oran_guven_araligi(x, n, guven, "clopper_pearson")$guven_araligi
  h <- 2 * asin(sqrt(x / n)) - 2 * asin(sqrt(p0))
  v <- list(varsayim("Denemeler bağımsız ve başarı olasılığı sabit", NA, "Tasarımla güvence altına alınmalı."),
            varsayim("Normal yaklaşım için n p0 (1 - p0) >= 5", n * p0 * (1 - p0) >= 5,
                     sprintf("n p0 (1 - p0) = %s; p kesin binomdan hesaplandı, z yalnız bilgi için.", sayi(n * p0 * (1 - p0)))))
  sonuc("Binom testi", x, sprintf("%d denemede %d başarı (oran %s, H0: %s); %s. Cohen h = %s (%s). Oranın %s güven aralığı [%s, %s].",
                                   n, x, sayi(x / n), p0, karar_metni(p, alfa), sayi(h), r_sinifi(h / 2),
                                   duzey(guven), sayi(ga[1]), sayi(ga[2])),
        guven_araligi = ga, guven_duzeyi = guven, p = p, istatistik_adi = "x (başarı sayısı)",
        etki = list(ad = "Cohen h", deger = h, yorum = "0.2 küçük, 0.5 orta, 0.8 büyük"), varsayimlar = v,
        ek = list(n = n, oran = x / n, z = z, z_p = normal_p(z, alternatif), alternatif = alternatif))
}

#' Tek oran için güven aralığı
#'
#' @param x,n Başarı ve deneme sayısı.
#' @param guven Güven düzeyi.
#' @param yontem "wilson" (varsayılan), "clopper_pearson" (kesin) ya da "wald".
#' @return sonuc
#' @export
oran_guven_araligi <- function(x, n, guven = 0.95, yontem = c("wilson", "clopper_pearson", "wald")) {
  yontem <- match.arg(yontem)
  z <- z_guven(guven)
  if (!tam_sayi_mi(c(x, n)) || n < 1 || x < 0 || x > n) stop("x ve n tam sayı, 0 <= x <= n olmalı.", call. = FALSE)
  ph <- x / n; a <- 1 - guven
  ga <- switch(yontem,
    wilson = {
      m <- (ph + z^2 / (2 * n)) / (1 + z^2 / n)
      y <- z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
      c(m - y, m + y)
    },
    clopper_pearson = c(if (x == 0) 0 else stats::qbeta(a / 2, x, n - x + 1),
                        if (x == n) 1 else stats::qbeta(1 - a / 2, x + 1, n - x)),
    wald = pmin(1, pmax(0, ph + c(-1, 1) * z * sqrt(ph * (1 - ph) / n))))
  v <- list(varsayim("Wald için n p (1 - p) >= 5", if (yontem == "wald") n * ph * (1 - ph) >= 5 else NA,
                     sprintf("n p̂ (1 - p̂) = %s.", sayi(n * ph * (1 - ph))),
                     "Küçük örneklemde Wilson ya da Clopper-Pearson kullanın."))
  sonuc(sprintf("Oran güven aralığı (%s)", yontem), ph,
        sprintf("Oran %s; %s güven aralığı [%s, %s] (%s yöntemi). Aynı yöntemle çok sayıda aralığın %s gerçek oranı kapsar.",
                sayi(ph), duzey(guven), sayi(ga[1]), sayi(ga[2]), yontem, guven_ek(guven)),
        se = sqrt(ph * (1 - ph) / n), guven_araligi = ga, guven_duzeyi = guven, istatistik_adi = "p̂",
        varsayimlar = v, ek = list(x = x, n = n, yontem = yontem))
}

#' Yüzdelik (kantil) testi
#'
#' H0: kitlenin p*. yüzdeliği x*'tır. T1 = #(X <= x*), T2 = #(X < x*), Y ~ Binom(n, p*).
#' @param x Sayısal vektör.
#' @param xstar Sınanan değer.
#' @param pstar Yüzdelik (0-1).
#' @param alternatif "iki_yonlu", "kucuk" (p*. yüzdelik < x*), "buyuk" (> x*).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
yuzdelik_testi <- function(x, xstar, pstar = 0.5, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05,
                           eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  x <- vektor_al(x, "x", eksik, 1); n <- length(x)
  T1 <- sum(x <= xstar); T2 <- sum(x < xstar)
  alt <- stats::pbinom(T1, n, pstar); ust <- stats::pbinom(T2 - 1, n, pstar, lower.tail = FALSE)
  p <- switch(alternatif, kucuk = ust, buyuk = alt, iki_yonlu = min(1, 2 * min(alt, ust)))
  sonuc(sprintf("Yüzdelik testi (p* = %s)", pstar), T1,
        sprintf("x* = %s altında ya da eşit %d gözlem (T1), altında %d gözlem (T2); n p* = %s beklenirdi. P(Y <= T1) = %s, P(Y >= T2) = %s; %s.",
                sayi(xstar), T1, T2, sayi(n * pstar), sayi(alt), sayi(ust), karar_metni(p, alfa)),
        p = p, istatistik_adi = "T1",
        varsayimlar = c(list(varsayim("Gözlemler bağımsız, değişken sürekli", NA, "Tasarımla sağlanmalı.")),
                        Filter(Negate(is.null), list(eksik_notu(attr(x, "dusen"))))),
        ek = list(T1 = T1, T2 = T2, n = n, P_alt = alt, P_ust = ust, alternatif = alternatif))
}

#' Yüzdelik için sıra istatistiği güven aralığı
#'
#' @param x Sayısal vektör.
#' @param p Yüzdelik (0-1).
#' @param guven Hedef güven düzeyi (gerçekleşen düzey `guven_duzeyi`).
#' @param kural "muhafazakar" (varsayılan: iki kuyruğun her biri en çok α/2, düzey >= hedef) ya da
#'   "yakin" (Conover / kitap: kuyruk olasılıkları α/2 ve 1 - α/2'ye en yakın sıra numaraları;
#'   gerçekleşen düzey hedefin biraz altında ya da üstünde kalabilir).
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: guven_araligi = [X(r), X(s)].
#' @export
yuzdelik_guven_araligi <- function(x, p = 0.5, guven = 0.95, kural = c("muhafazakar", "yakin"), eksik = "hata") {
  kural <- match.arg(kural)
  z_guven(guven)
  x <- sort(vektor_al(x, "x", eksik, 2)); n <- length(x)
  a2 <- (1 - guven) / 2
  F <- stats::pbinom(0:n, n, p)                       # F[k+1] = P(Y <= k)
  if (kural == "muhafazakar") {
    r <- sum(F <= a2)                                  # P(Y <= r-1) <= α/2 olan en büyük r
    s <- which(F >= 1 - a2)[1]                         # P(Y <= s-1) >= 1-α/2 olan en küçük s
  } else {
    r <- which.min(abs(F - a2))                        # F[r] = P(Y <= r-1)
    s <- which.min(abs(F - (1 - a2)))                  # F[s] = P(Y <= s-1)
  }
  if (r < 1 || is.na(s) || s > n)
    stop("Bu n ve güven düzeyi için iki yanlı sıra istatistiği aralığı kurulamıyor; güveni düşürün ya da n'yi artırın.", call. = FALSE)
  duzey <- F[s] - F[r]                                  # P(r <= Y <= s-1)
  sonuc(sprintf("%s. yüzdelik güven aralığı", round(100 * p, 2)), unname(stats::quantile(x, p, type = 7)),
        sprintf("[X(%d), X(%d)] = [%s, %s]; gerçekleşen güven düzeyi %s (%s kuralı).", r, s, sayi(x[r]), sayi(x[s]), yuzde(duzey, 2), kural),
        guven_araligi = c(x[r], x[s]), guven_duzeyi = duzey, istatistik_adi = "örneklem yüzdeliği",
        ek = list(r = r, s = s, n = n, kural = kural))
}

# Dizi sayısının kesin dağılımı (n1, n2 sabit).
dizi_dagilimi <- function(n1, n2) {
  r <- 2:(n1 + n2)
  say <- vapply(r, function(k) {
    if (k %% 2 == 0) { m <- k / 2; 2 * choose(n1 - 1, m - 1) * choose(n2 - 1, m - 1) }
    else { m <- (k - 1) / 2; choose(n1 - 1, m) * choose(n2 - 1, m - 1) + choose(n1 - 1, m - 1) * choose(n2 - 1, m) }
  }, numeric(1))
  list(deger = r[say > 0], olasilik = say[say > 0] / choose(n1 + n2, n1))
}

#' Tek örneklem dizi (run) testi: rasgelelik
#'
#' @param x İki kategorili dizi (karakter, mantıksal, 0/1) ya da sayısal dizi (esik ile ikiye ayrılır).
#' @param esik Sayısal dizide ayırma değeri (varsayılan ortanca; ona eşit gözlemler atılır).
#' @param alternatif "iki_yonlu", "kucuk" (az dizi: kümelenme), "buyuk" (çok dizi: aşırı salınım).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = dizi sayısı r.
#' @export
dizi_testi <- function(x, esik = NULL, alternatif = c("iki_yonlu", "kucuk", "buyuk"), alfa = 0.05, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  if (anyNA(x)) {
    if (eksik_politikasi(eksik) == "hata") stop(sprintf("x içinde %d eksik değer var.", sum(is.na(x))), call. = FALSE)
    dusen <- sum(is.na(x)); x <- x[!is.na(x)]
  } else dusen <- 0
  atilan <- 0
  if (is.numeric(x) && length(unique(x)) > 2) {
    if (is.null(esik)) esik <- stats::median(x)
    atilan <- sum(x == esik); x <- x[x != esik]
    k <- ifelse(x > esik, "+", "-")
  } else k <- as.character(x)
  dz <- unique(k)
  if (length(dz) != 2) stop("Dizi tam iki farklı kategori içermeli.", call. = FALSE)
  n1 <- sum(k == dz[1]); n2 <- sum(k == dz[2]); N <- n1 + n2
  r <- 1 + sum(k[-1] != k[-N])
  dag <- dizi_dagilimi(n1, n2)
  p <- kesin_p(dag, r, alternatif)
  E <- 2 * n1 * n2 / N + 1
  V <- 2 * n1 * n2 * (2 * n1 * n2 - N) / (N^2 * (N - 1))
  z <- z_duzeltmeli(r, E, sqrt(V), alternatif)
  v <- c(list(varsayim("Ayırma değerine eşit gözlem yok", atilan == 0, sprintf("%d gözlem eşik değerine eşit, atıldı.", atilan))),
         Filter(Negate(is.null), list(eksik_notu(dusen))))
  sonuc("Dizi (run) testi: rasgelelik", r,
        sprintf("%d '%s' ve %d '%s' ile %d dizi (beklenen %s); %s. %s",
                n1, dz[1], n2, dz[2], r, sayi(E), karar_metni(p, alfa),
                if (p >= alfa) "Dizilim rasgelelikten ayırt edilemiyor." else if (r < E) "Az dizi: benzer değerler kümeleniyor (pozitif ardışık bağımlılık)." else "Çok dizi: değerler aşırı salınıyor (negatif ardışık bağımlılık)."),
        p = p, istatistik_adi = "r (dizi sayısı)", varsayimlar = v,
        ek = list(n1 = n1, n2 = n2, beklenen = E, varyans = V, z = z, z_p = normal_p(z, alternatif),
                  kategoriler = dz, esik = esik, alternatif = alternatif))
}

#' Ki-kare uyum iyiliği testi
#'
#' @param gozlenen Sınıf frekansları.
#' @param olasilik H0 sınıf olasılıkları (toplamı 1); ya da `beklenen` verilir.
#' @param beklenen Beklenen frekanslar.
#' @param tahmin_sayisi Veriden kestirilen parametre sayısı (sd = k - 1 - tahmin_sayisi).
#' @param alfa Anlamlılık düzeyi.
#' @return sonuc
#' @export
ki_kare_uyum <- function(gozlenen, olasilik = NULL, beklenen = NULL, tahmin_sayisi = 0, alfa = 0.05) {
  alfa_denetle(alfa)
  o <- vektor_al(gozlenen, "gozlenen", "hata", 2)
  if (any(o < 0) || !tam_sayi_mi(o)) stop("gozlenen negatif olmayan tam sayılar olmalı.", call. = FALSE)
  n <- sum(o)
  if (is.null(beklenen)) {
    if (is.null(olasilik)) olasilik <- rep(1 / length(o), length(o))
    if (length(olasilik) != length(o) || abs(sum(olasilik) - 1) > 1e-6)
      stop("olasilik gozlenen ile aynı uzunlukta olmalı ve toplamı 1 olmalı.", call. = FALSE)
    e <- n * olasilik
  } else {
    e <- as.numeric(beklenen)
    if (length(e) != length(o)) stop("beklenen gozlenen ile aynı uzunlukta olmalı.", call. = FALSE)
  }
  k <- length(o); sd <- k - 1 - tahmin_sayisi
  if (sd < 1) stop("Serbestlik derecesi en az 1 olmalı.", call. = FALSE)
  x2 <- sum((o - e)^2 / e)
  p <- stats::pchisq(x2, sd, lower.tail = FALSE)
  w <- sqrt(x2 / n)
  v <- list(cochran_varsayimi(e, "Küçük beklenenli komşu sınıfları birleştirin ya da kesin çoklu terim testi kullanın."))
  sonuc("Ki-kare uyum iyiliği testi", x2,
        sprintf("χ² = %s, sd = %d (k = %d sınıf, %d kestirilen parametre); %s. Cohen w = %s (%s).",
                sayi(x2), sd, k, tahmin_sayisi, karar_metni(p, alfa), sayi(w), r_sinifi(w)),
        p = p, istatistik_adi = "χ²",
        etki = list(ad = "Cohen w", deger = w, yorum = "0.1 küçük, 0.3 orta, 0.5 büyük"),
        varsayimlar = v, ek = list(sd = sd, beklenen = e, katki = (o - e)^2 / e, n = n))
}

# Kolmogorov dağılımı: P(D_n < d), iki yanlı, Marsaglia-Tsang-Wang (2003) kesin algoritması.
pkolmogorov_kesin <- function(d, n) {
  if (d <= 0) return(0)
  if (d >= 1) return(1)
  k <- floor(n * d) + 1; m <- 2 * k - 1; h <- k - n * d
  H <- matrix(0, m, m)
  for (i in 1:m) for (j in 1:m) if (i - j + 1 >= 0) H[i, j] <- 1
  for (i in 1:m) { H[i, 1] <- H[i, 1] - h^i; H[m, i] <- H[m, i] - h^(m - i + 1) }
  H[m, 1] <- H[m, 1] + if (2 * h - 1 > 0) (2 * h - 1)^m else 0
  for (i in 1:m) for (j in 1:m) if (i - j + 1 > 0) H[i, j] <- H[i, j] / factorial(i - j + 1)
  # Ölçekli matris kuvveti (taşmayı önlemek için).
  ust <- 0; Q <- diag(m); A <- H; e <- n
  while (e > 0) {
    if (e %% 2 == 1) { Q <- Q %*% A; s <- max(abs(Q)); if (s > 1e140) { Q <- Q / 1e140; ust <- ust + 140 } }
    e <- e %/% 2
    if (e > 0) { A <- A %*% A; s <- max(abs(A)); if (s > 1e140) stop("pkolmogorov: sayısal taşma", call. = FALSE) }
  }
  s <- Q[k, k]
  for (i in 1:n) { s <- s * i / n; if (s < 1e-140) { s <- s * 1e140; ust <- ust - 140 } }
  s * 10^ust
}

# Tek yanlı: P(D+ >= d), Birnbaum-Tingey kesin formülü.
pdarti_ust <- function(d, n) {
  if (d <= 0) return(1)
  if (d >= 1) return(0)
  j <- 0:floor(n * (1 - d))
  min(1, d * sum(exp(lchoose(n, j) + (n - j) * log(1 - d - j / n) + (j - 1) * log(d + j / n))))
}

#' Kolmogorov-Smirnov tek örneklem uyum testi
#'
#' @param x Sayısal vektör.
#' @param dagilim H0 dağılım fonksiyonu (fonksiyon ya da "pnorm" gibi ad); parametreler `...` ile.
#' @param ... dagilim parametreleri (tam belirli olmalı).
#' @param alternatif "iki_yonlu" (D), "buyuk" (D+ = sup(S - F0)), "kucuk" (D- = sup(F0 - S)).
#' @param kesikli TRUE ise F0 kesikli kabul edilir (sol limitler de taranır; p muhafazakâr olur).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
ks_uyum <- function(x, dagilim = "pnorm", ..., alternatif = c("iki_yonlu", "kucuk", "buyuk"), kesikli = FALSE,
                    alfa = 0.05, eksik = "hata") {
  alternatif <- alternatif_al(alternatif); alfa_denetle(alfa)
  F0 <- match.fun(dagilim)
  x <- sort(vektor_al(x, "x", eksik, 1)); n <- length(x)
  u <- sort(unique(x))
  S <- vapply(u, function(t) mean(x <= t), numeric(1))
  Ssol <- c(0, S[-length(S)])
  Fu <- F0(u, ...)
  Fsol <- if (kesikli) F0(u - 1e-9 * pmax(1, abs(u)), ...) else Fu
  Dart <- max(c(S - Fu, Ssol - Fsol, 0))
  Deks <- max(c(Fu - S, Fsol - Ssol, 0))
  D <- max(Dart, Deks)
  deger <- switch(alternatif, iki_yonlu = D, buyuk = Dart, kucuk = Deks)
  p <- if (alternatif == "iki_yonlu") 1 - pkolmogorov_kesin(D, n) else pdarti_ust(deger, n)
  p <- max(0, min(1, p))
  bag <- length(bag_boylari(x)) > 0
  v <- list(varsayim("F0 tam belirli (parametreler veriden kestirilmedi)", NA,
                     "Parametreler aynı veriden kestirildiyse p fazla büyük çıkar.",
                     "Normallik için ortalama ve sapma kestirildiyse Lilliefors düzeltmesi gerekir."),
            varsayim("F0 sürekli", !kesikli && !bag,
                     if (kesikli) "F0 kesikli: kesin p sürekli dağılıma göre, bu nedenle muhafazakâr (gerçek p daha küçük)."
                     else if (bag) "Veride bağ var; sürekli F0 altında bağ olasılığı sıfırdır." else "Bağ yok.",
                     "Kesikli dağılımda ki-kare uyum testi de düşünülebilir."))
  sonuc("Kolmogorov-Smirnov tek örneklem uyum testi", deger,
        sprintf("En büyük sapma %s = %s (n = %d); %s. %s",
                c(iki_yonlu = "D", buyuk = "D+", kucuk = "D-")[alternatif], sayi(deger), n, karar_metni(p, alfa),
                if (p < alfa) "Veri öne sürülen dağılımdan anlamlı biçimde ayrılıyor." else "Veri öne sürülen dağılımla uyumsuz değil (uyumlu olduğu kanıtlanmış olmaz)."),
        p = p, istatistik_adi = c(iki_yonlu = "D", buyuk = "D+", kucuk = "D-")[[alternatif]], varsayimlar = v,
        ek = list(D = D, D_arti = Dart, D_eksi = Deks, n = n, alternatif = alternatif,
                  tablo = data.frame(x = u, S = S, F0 = Fu)))
}

#' Kolmogorov-Smirnov güven bandı (dağılım fonksiyonu için)
#'
#' @param x Sayısal vektör.
#' @param guven Güven düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: `ek$bant` (x, S, alt, ust), deger = bant yarı genişliği.
#' @export
ks_guven_bandi <- function(x, guven = 0.95, eksik = "hata") {
  z_guven(guven)
  x <- sort(vektor_al(x, "x", eksik, 1)); n <- length(x)
  w <- stats::uniroot(function(d) pkolmogorov_kesin(d, n) - guven, c(1e-6, 1 - 1e-9), tol = 1e-10)$root
  u <- unique(x); S <- vapply(u, function(t) mean(x <= t), numeric(1))
  sonuc("Kolmogorov-Smirnov güven bandı", w,
        sprintf("Bilinmeyen F(x), %s güvenle her x için S(x) ± %s bandı içindedir (n = %d, kesin Kolmogorov dağılımı).",
                duzey(guven), sayi(w), n),
        guven_duzeyi = guven, istatistik_adi = "bant yarı genişliği",
        varsayimlar = list(varsayim("Kitle dağılımı sürekli", length(bag_boylari(x)) == 0, "Bağ varsa bant muhafazakârdır.")),
        ek = list(bant = data.frame(x = u, S = S, alt = pmax(0, S - w), ust = pmin(1, S + w)), n = n))
}

# Cramér-von Mises W² asimptotik dağılımı, Anderson-Darling (1952) serisi: P(W² <= x).
pcvm_asimptotik <- function(x) {
  if (x <= 0) return(0)
  if (x > 3) return(1)
  j <- 0:20
  a <- (4 * j + 1)^2 / (16 * x)
  kats <- exp(lgamma(j + 0.5) - lgamma(0.5) - lgamma(j + 1))  # (-1)^j C(-1/2, j)
  min(1, max(0, sum(kats * sqrt(4 * j + 1) * exp(-a) * besselK(a, 0.25)) / (pi * sqrt(x))))
}

#' Cramér-von Mises tek örneklem uyum testi
#'
#' T3 = 1/(12n) + Σ (F0(x(i)) - (2i - 1)/(2n))²; p asimptotik W² dağılımından.
#' @param x Sayısal vektör.
#' @param dagilim,... H0 dağılım fonksiyonu ve parametreleri.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
cvm_uyum <- function(x, dagilim = "pnorm", ..., alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  F0 <- match.fun(dagilim)
  x <- sort(vektor_al(x, "x", eksik, 1)); n <- length(x)
  i <- seq_len(n)
  T3 <- 1 / (12 * n) + sum((F0(x, ...) - (2 * i - 1) / (2 * n))^2)
  p <- 1 - pcvm_asimptotik(T3)
  sonuc("Cramér-von Mises tek örneklem uyum testi", T3,
        sprintf("T3 = %s (n = %d); %s (asimptotik W² dağılımı; %%5 kritik değer 0.461).", sayi(T3), n, karar_metni(p, alfa)),
        p = p, istatistik_adi = "T3 (W²)",
        varsayimlar = list(varsayim("F0 tam belirli ve sürekli", NA, "Parametreler veriden kestirildiyse p fazla büyük çıkar."),
                           varsayim("Asimptotik yaklaşım için n yeterli", n >= 10,
                                    sprintf("n = %d; asimptotik dağılım n >= 10'da iyi çalışır.", n),
                                    "Küçük n'de ks_uyum() kesin p verir.")),
        ek = list(n = n))
}

#' Cox-Stuart eğilim testi
#'
#' Seri ikiye bölünür (tek n'de ortadaki atılır); (x_{i+c} - x_i) farklarına işaret testi.
#' @param x Zaman sırasındaki gözlemler.
#' @param alternatif "iki_yonlu", "artan" ya da "azalan".
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = artı fark sayısı.
#' @export
cox_stuart_testi <- function(x, alternatif = c("iki_yonlu", "artan", "azalan"), alfa = 0.05, eksik = "hata") {
  alternatif <- match.arg(alternatif); alfa_denetle(alfa)
  x <- vektor_al(x, "x", eksik, 4); n <- length(x)
  c0 <- n %/% 2
  d <- x[(n - c0 + 1):n] - x[1:c0]
  sifir <- sum(d == 0); d <- d[d != 0]; m <- length(d)
  if (m == 0) stop("Tüm farklar sıfır.", call. = FALSE)
  K <- sum(d > 0)
  alt <- c(iki_yonlu = "iki_yonlu", artan = "buyuk", azalan = "kucuk")[[alternatif]]
  p <- kesin_p(list(deger = 0:m, olasilik = stats::dbinom(0:m, m, 0.5)), K, alt)
  sonuc("Cox-Stuart eğilim testi", K,
        sprintf("%d çiftten %d artış, %d azalış (%d eşit atıldı); %s. %s", m, K, m - K, sifir, karar_metni(p, alfa),
                if (p < alfa) sprintf("Seride %s yönlü eğilim var.", if (K > m / 2) "artan" else "azalan") else "Anlamlı eğilim bulunamadı."),
        p = p, istatistik_adi = "artış sayısı",
        varsayimlar = c(list(varsayim("Gözlemler zaman sırasında ve bağımsız", NA, "Mevsimsellik varsa önce giderin.")),
                        Filter(Negate(is.null), list(eksik_notu(attr(x, "dusen"))))),
        ek = list(cift = m, artis = K, azalis = m - K, esit = sifir, alternatif = alternatif))
}

#' Noether eğilim testi (üçlü gruplar)
#'
#' Ardışık örtüşmeyen üçlülerde monoton üçlü sayısı ~ Binom(m, 1/3) (iki yönlü) ya da Binom(m, 1/6) (tek yön).
#' @param x Zaman sırasındaki gözlemler.
#' @param alternatif "iki_yonlu" (artan ya da azalan üçlüler), "artan", "azalan".
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
noether_testi <- function(x, alternatif = c("iki_yonlu", "artan", "azalan"), alfa = 0.05, eksik = "hata") {
  alternatif <- match.arg(alternatif); alfa_denetle(alfa)
  x <- vektor_al(x, "x", eksik, 3)
  m0 <- length(x) %/% 3
  u <- matrix(x[seq_len(3 * m0)], ncol = 3, byrow = TRUE)
  bagli <- apply(u, 1, function(r) length(unique(r)) < 3)
  u <- u[!bagli, , drop = FALSE]; m <- nrow(u)
  if (m == 0) stop("Bağsız üçlü kalmadı.", call. = FALSE)
  artan <- sum(u[, 1] < u[, 2] & u[, 2] < u[, 3]); azalan <- sum(u[, 1] > u[, 2] & u[, 2] > u[, 3])
  X <- switch(alternatif, iki_yonlu = artan + azalan, artan = artan, azalan = azalan)
  p0 <- if (alternatif == "iki_yonlu") 1 / 3 else 1 / 6
  p <- stats::pbinom(X - 1, m, p0, lower.tail = FALSE)
  sonuc("Noether eğilim testi", X,
        sprintf("%d üçlüden %d tanesi monoton (%d artan, %d azalan; beklenen %s); P(X >= %d) = %s; %s.",
                m, X, artan, azalan, sayi(m * p0), X, sayi(p), karar_metni(p, alfa)),
        p = p, istatistik_adi = "monoton üçlü sayısı",
        varsayimlar = list(varsayim("Üçlü içinde bağ yok", !any(bagli), sprintf("%d bağlı üçlü atıldı.", sum(bagli))),
                           varsayim("Seri uzunluğu 3'ün katı", length(x) %% 3 == 0,
                                    sprintf("Sondaki %d gözlem kullanılmadı.", length(x) %% 3))),
        ek = list(uclu = m, artan = artan, azalan = azalan, p0 = p0, alternatif = alternatif))
}
