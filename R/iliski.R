# Bölüm 7: sıra ilişkisi, uyum ve eğilim.

# Bağsız Kendall S'nin kesin dağılımı (Mahonian sayıları: ters çevrim sayısı).
kendall_dagilimi <- function(n) {
  p <- 1
  for (j in 2:n) {
    yeni <- numeric(length(p) + j - 1)
    for (s in 0:(j - 1)) yeni[(1:length(p)) + s] <- yeni[(1:length(p)) + s] + p
    p <- yeni
  }
  M <- n * (n - 1) / 2
  list(deger = M - 2 * (seq_along(p) - 1), olasilik = p / sum(p))   # S = M - 2 * ters çevrim
}

# Bağsız Σd²'nin kesin dağılımı (n <= 9, tüm permütasyonlar).
sd2_dagilimi <- function(n) {
  izin <- function(v) { if (length(v) <= 1) return(matrix(v, 1)); do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], izin(v[-i])))) }
  P <- izin(seq_len(n))
  d2 <- rowSums((P - matrix(seq_len(n), nrow(P), n, byrow = TRUE))^2)
  tb <- table(d2)
  list(deger = as.numeric(names(tb)), olasilik = as.numeric(tb) / nrow(P))
}

iliski_yonu <- function(alternatif) match.arg(alternatif, c("iki_yonlu", "pozitif", "negatif"))

iliski_varsayim <- function(c0, x, y) {
  c(list(varsayim("Çiftler birbirinden bağımsız", NA, "Zaman serisinde ardışık bağımlılık p'yi küçültür."),
         bag_varsayimi(c(x), "x"), bag_varsayimi(c(y), "y")),
    Filter(Negate(is.null), list(eksik_notu(c0$dusen, "çift"))))
}

#' Spearman sıra korelasyonu
#'
#' Bağlı veride ortalama sıraların Pearson korelasyonu (klasik formülü 7.5 ile özdeş).
#' @param x,y Eşli gözlemler.
#' @param alternatif "iki_yonlu", "pozitif", "negatif".
#' @param alfa Anlamlılık düzeyi.
#' @param yaklasim Büyük örneklemde "t" (varsayılan: t = rs sqrt((n-2)/(1-rs²))) ya da "z" (ornek: z = rs sqrt(n-1)).
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = rs; bağsız n <= 9'da kesin p.
#' @export
spearman <- function(x, y, alternatif = c("iki_yonlu", "pozitif", "negatif"), alfa = 0.05, yaklasim = c("t", "z"),
                     eksik = "hata") {
  alternatif <- iliski_yonu(alternatif); yaklasim <- match.arg(yaklasim); alfa_denetle(alfa)
  c0 <- cift_al(x, y, eksik, 3); n <- length(c0$x)
  rx <- siralar(c0$x); ry <- siralar(c0$y)
  d2 <- sum((rx - ry)^2)
  rs <- stats::cor(rx, ry)
  bag <- length(bag_boylari(c0$x)) + length(bag_boylari(c0$y)) > 0
  yon <- c(iki_yonlu = "iki_yonlu", pozitif = "buyuk", negatif = "kucuk")[[alternatif]]
  if (!bag && n <= 9) {
    dag <- sd2_dagilimi(n)
    p <- kesin_p(dag, d2, c(iki_yonlu = "iki_yonlu", buyuk = "kucuk", kucuk = "buyuk")[[yon]]); yontem_p <- "kesin dağılım"
  } else if (yaklasim == "t") {
    tt <- rs * sqrt((n - 2) / (1 - min(rs^2, 1 - 1e-15)))
    p <- switch(yon, buyuk = stats::pt(tt, n - 2, lower.tail = FALSE), kucuk = stats::pt(tt, n - 2), iki_yonlu = 2 * stats::pt(-abs(tt), n - 2))
    yontem_p <- "t yaklaşımı"
  } else { p <- normal_p(rs * sqrt(n - 1), yon); yontem_p <- "z = rs sqrt(n - 1)" }
  sonuc("Spearman sıra korelasyonu", rs,
        sprintf("rs = %s (n = %d, Σd² = %s); %s (%s). İlişki gücü %s; sıralamalar %s.", sayi(rs), n, sayi(d2), karar_metni(p, alfa), yontem_p,
                r_sinifi(rs), if (rs > 0) "aynı yönde" else "ters yönde"),
        p = p, istatistik_adi = "rs", etki = list(ad = "rs", deger = rs, yorum = r_sinifi(rs)),
        varsayimlar = iliski_varsayim(c0, c0$x, c0$y),
        ek = list(n = n, sd2 = d2, rs_bagsiz_formul = 1 - 6 * d2 / (n * (n^2 - 1)), z = rs * sqrt(n - 1), yontem_p = yontem_p,
                  alternatif = alternatif))
}

#' Hotelling-Pabst testi (Σd² ile bağımsızlık)
#'
#' HP = Σ (R(x) - R(y))²; küçük HP pozitif, büyük HP negatif ilişki. Bağsız n <= 9'da kesin, değilse normal.
#' @inheritParams spearman
#' @return sonuc: deger = HP.
#' @export
hotelling_pabst <- function(x, y, alternatif = c("iki_yonlu", "pozitif", "negatif"), alfa = 0.05, eksik = "hata") {
  alternatif <- iliski_yonu(alternatif); alfa_denetle(alfa)
  c0 <- cift_al(x, y, eksik, 3); n <- length(c0$x)
  HP <- sum((siralar(c0$x) - siralar(c0$y))^2)
  yon <- c(iki_yonlu = "iki_yonlu", pozitif = "kucuk", negatif = "buyuk")[[alternatif]]
  E <- (n^3 - n) / 6; V <- n^2 * (n + 1)^2 * (n - 1) / 36
  bag <- length(bag_boylari(c0$x)) + length(bag_boylari(c0$y)) > 0
  if (!bag && n <= 9) { p <- kesin_p(sd2_dagilimi(n), HP, yon); yp <- "kesin dağılım" }
  else { p <- normal_p((HP - E) / sqrt(V), yon); yp <- "normal yaklaşım" }
  sonuc("Hotelling-Pabst testi", HP,
        sprintf("HP = Σd² = %s (H0 altında beklenen %s); %s (%s). Karşılık gelen rs = %s.", sayi(HP), sayi(E),
                karar_metni(p, alfa), yp, sayi(1 - 6 * HP / (n^3 - n))),
        p = p, istatistik_adi = "HP", varsayimlar = iliski_varsayim(c0, c0$x, c0$y),
        ek = list(n = n, beklenen = E, varyans = V, rs = 1 - 6 * HP / (n^3 - n), alternatif = alternatif))
}

#' Daniel eğilim testi (Spearman / Hotelling-Pabst zamana karşı)
#'
#' @param x Zaman sırasındaki gözlemler.
#' @param alternatif "iki_yonlu", "artan", "azalan".
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = HP; ek$rs.
#' @export
daniel_egilim <- function(x, alternatif = c("iki_yonlu", "artan", "azalan"), alfa = 0.05, eksik = "hata") {
  alternatif <- match.arg(alternatif)
  x <- vektor_al(x, "x", eksik, 3)
  s <- hotelling_pabst(seq_along(x), as.numeric(x), c(iki_yonlu = "iki_yonlu", artan = "pozitif", azalan = "negatif")[[alternatif]], alfa)
  s$yontem <- "Daniel eğilim testi"
  s$yorum <- paste(s$yorum, if (s$p < alfa) sprintf("Seride %s eğilim var.", if (s$ek$rs > 0) "artan" else "azalan") else "Anlamlı eğilim yok.")
  s
}

# Kendall çift sayımları: P (uyumlu), Q (uyumsuz), bağlar.
kendall_say <- function(x, y) {
  sx <- sign(outer(x, x, "-")); sy <- sign(outer(y, y, "-"))
  u <- upper.tri(sx)
  a <- sx[u] * sy[u]
  list(P = sum(a > 0), Q = sum(a < 0), Tx = sum(sx[u] == 0 & sy[u] != 0), Ty = sum(sy[u] == 0 & sx[u] != 0),
       Txy = sum(sx[u] == 0 & sy[u] == 0))
}

kendall_varyans <- function(n, x, y) {
  t <- bag_boylari(x); u <- bag_boylari(y)
  (n * (n - 1) * (2 * n + 5) - sum(t * (t - 1) * (2 * t + 5)) - sum(u * (u - 1) * (2 * u + 5))) / 18 +
    sum(t * (t - 1) * (t - 2)) * sum(u * (u - 1) * (u - 2)) / (9 * n * (n - 1) * (n - 2)) +
    sum(t * (t - 1)) * sum(u * (u - 1)) / (2 * n * (n - 1))
}

#' Kendall τ (τa / τb) ve Goodman-Kruskal γ
#'
#' @param x,y Eşli gözlemler.
#' @param alternatif "iki_yonlu", "pozitif", "negatif".
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = τb (bağsızda τa ile aynı); bağsızda kesin p, bağda bağ düzeltmeli normal.
#' @export
kendall_tau <- function(x, y, alternatif = c("iki_yonlu", "pozitif", "negatif"), alfa = 0.05, eksik = "hata") {
  alternatif <- iliski_yonu(alternatif); alfa_denetle(alfa)
  c0 <- cift_al(x, y, eksik, 3); n <- length(c0$x)
  k <- kendall_say(c0$x, c0$y); S <- k$P - k$Q; M <- n * (n - 1) / 2
  n1 <- sum(choose(bag_boylari(c0$x), 2)); n2 <- sum(choose(bag_boylari(c0$y), 2))
  tau_a <- S / M; tau_b <- S / sqrt((M - n1) * (M - n2))
  gam <- if (k$P + k$Q > 0) S / (k$P + k$Q) else NA
  yon <- c(iki_yonlu = "iki_yonlu", pozitif = "buyuk", negatif = "kucuk")[[alternatif]]
  V <- kendall_varyans(n, c0$x, c0$y)
  bag <- n1 + n2 > 0
  if (!bag && n <= 60) { p <- kesin_p(kendall_dagilimi(n), S, yon); yp <- "kesin dağılım" }
  else { p <- normal_p(z_duzeltmeli(S, 0, sqrt(V), yon, TRUE, 2), yon); yp <- "bağ düzeltmeli normal (süreklilik düzeltmeli)" }
  sonuc("Kendall τ sıra korelasyonu", tau_b,
        sprintf("Uyumlu çift P = %d, uyumsuz Q = %d, S = %d; τ%s = %s; %s (%s). γ = %s.", k$P, k$Q, S,
                if (bag) "b" else "", sayi(tau_b), karar_metni(p, alfa), yp, sayi(gam)),
        p = p, istatistik_adi = if (bag) "τb" else "τ", etki = list(ad = "τb", deger = tau_b, yorum = r_sinifi(tau_b)),
        varsayimlar = iliski_varsayim(c0, c0$x, c0$y),
        ek = list(n = n, P = k$P, Q = k$Q, S = S, tau_a = tau_a, tau_b = tau_b, gamma = gam, varyans_S = V,
                  z = S / sqrt(V), yalniz_x_bagli = k$Tx, yalniz_y_bagli = k$Ty, alternatif = alternatif))
}

#' Kendall τ için güven aralığı (Noether)
#'
#' C_i = i. gözlemle uyumlu çift sayısı; σ̂² = 4ΣC² - 2ΣC - 2(2n-3)(ΣC)²/(n(n-1)); τ ± z 2σ̂/(n(n-1)).
#' @param x,y Eşli gözlemler (bağsız).
#' @param guven Güven düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
kendall_guven_araligi <- function(x, y, guven = 0.95, eksik = "hata") {
  z <- z_guven(guven)
  c0 <- cift_al(x, y, eksik, 3); n <- length(c0$x)
  a <- sign(outer(c0$x, c0$x, "-")) * sign(outer(c0$y, c0$y, "-"))
  C <- rowSums(a > 0)
  k <- kendall_say(c0$x, c0$y); tau <- (k$P - k$Q) / (n * (n - 1) / 2)
  s2 <- 4 * sum(C^2) - 2 * sum(C) - 2 * (2 * n - 3) * sum(C)^2 / (n * (n - 1))
  if (s2 > 0) {
    y0 <- z * 2 * sqrt(s2) / (n * (n - 1)); yol <- sprintf("ΣC = %s, ΣC² = %s, σ̂² = %s", sum(C), sum(C^2), sayi(s2))
  } else {
    # Noether kestirimi τ 1'e yakınken negatif çıkabilir; Hollander-Wolfe kestirimi her zaman pozitif (ek yöntem).
    Ci <- rowSums(a); v <- 2 / (n * (n - 1)) * (2 * (n - 2) / (n * (n - 1)^2) * sum((Ci - mean(Ci))^2) + 1 - tau^2)
    y0 <- z * sqrt(v); yol <- sprintf("Noether σ̂² = %s negatif, Hollander-Wolfe varyansı %s kullanıldı", sayi(s2), sayi(v))
  }
  ga <- c(max(-1, tau - y0), min(1, tau + y0))
  sonuc("Kendall τ güven aralığı (Noether)", tau,
        sprintf("τ = %s; %s güven aralığı [%s, %s] (%s). Aynı yöntemle kurulan aralıkların yaklaşık %s gerçek τ'yu kapsar.",
                sayi(tau), duzey(guven), sayi(ga[1]), sayi(ga[2]), yol, guven_ek(guven)),
        guven_araligi = ga, guven_duzeyi = guven, istatistik_adi = "τ",
        varsayimlar = list(bag_varsayimi(list(c0$x, c0$y), "x ve y"),
                           varsayim("Büyük örneklem", n >= 10, sprintf("n = %d; normal yaklaşım küçük n'de kabadır.", n)),
                           varsayim("Noether varyans kestirimi pozitif", s2 > 0,
                                    sprintf("σ̂² = %s.", sayi(s2)),
                                    "τ 1'e çok yakın; Hollander-Wolfe varyansına geçildi, aralık yine de kaba.")),
        ek = list(C = C, toplam_C = sum(C), toplam_C2 = sum(C^2), sigma2 = s2))
}

#' Olmstead-Tukey köşe (quadrant sum) testi
#'
#' Ortanca çizgileri üzerindeki noktalar atılır; dört uçtan (sağ, üst, sol, alt) başlayarak öbür ortanca
#' çizgisinin aynı yanında kalan ardışık noktalar sayılır ve ilişki yönüne göre işaretlenerek toplanır.
#' p, y'nin permütasyonuyla (Monte Carlo).
#' @param x,y Eşli gözlemler.
#' @param alfa Anlamlılık düzeyi.
#' @param tekrar,tohum Monte Carlo ayarları.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = S.
#' @export
olmstead_tukey <- function(x, y, alfa = 0.05, tekrar = 20000, tohum = 1, eksik = "hata") {
  alfa_denetle(alfa)
  c0 <- cift_al(x, y, eksik, 4)
  Sf <- function(x, y) {
    mx <- stats::median(x); my <- stats::median(y)
    tut <- x != mx & y != my; x <- x[tut]; y <- y[tut]
    if (length(x) < 2) return(0)
    yon_say <- function(sira, diger, isaret) {
      s <- sign(diger[sira]); ilk <- s[1]
      k <- which(s != ilk)[1]; adet <- if (is.na(k)) length(s) else k - 1
      adet * ilk * isaret
    }
    yon_say(order(-x), y - my, 1) + yon_say(order(-y), x - mx, 1) +
      yon_say(order(x), y - my, -1) + yon_say(order(y), x - mx, -1)
  }
  S <- Sf(c0$x, c0$y)
  m <- mc_p(function() Sf(c0$x, sample(c0$y)), S, "iki_yonlu", tekrar, tohum)
  sonuc("Olmstead-Tukey köşe testi", S,
        sprintf("Köşe toplamı S = %s; p = %s (permütasyon, %d tekrar); %s. %s", S, sayi(m$p), m$tekrar, karar_metni(m$p, alfa),
                if (m$p < alfa) sprintf("Uç değerlerde %s ilişki var.", if (S > 0) "pozitif" else "negatif") else ""),
        p = m$p, istatistik_adi = "S", varsayimlar = iliski_varsayim(c0, c0$x, c0$y),
        ek = list(n = length(c0$x), p_se = m$se, tekrar = m$tekrar))
}

#' Kendall uyum katsayısı W
#'
#' @param veri Değerlendirici × nesne matrisi (her satır bir değerlendiricinin değerleri ya da sıraları).
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = W; χ² = m(n - 1)W, sd = n - 1.
#' @export
kendall_w <- function(veri, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  veri <- blok_al(veri, eksik)
  m <- nrow(veri); n <- ncol(veri)
  R <- blok_siralari(veri); Rj <- colSums(R)
  S <- sum((Rj - mean(Rj))^2)
  T <- sum(apply(veri, 1, function(r) { t <- bag_boylari(r); sum(t^3 - t) }))
  W <- 12 * S / (m^2 * (n^3 - n) - m * T)
  x2 <- m * (n - 1) * W
  p <- stats::pchisq(x2, n - 1, lower.tail = FALSE)
  rort <- if (m > 1) (m * W - 1) / (m - 1) else NA
  sonuc("Kendall uyum katsayısı W", W,
        sprintf("%d değerlendirici, %d nesne; W = %s (S = %s); χ² = %s, sd = %d; %s. Değerlendiriciler arası ortalama Spearman = %s.",
                m, n, sayi(W), sayi(S), sayi(x2), n - 1, karar_metni(p, alfa), sayi(rort)),
        p = p, istatistik_adi = "W",
        etki = list(ad = "W", deger = W, yorum = "0 = uyum yok, 1 = tam uyum"),
        varsayimlar = list(varsayim("Değerlendiriciler bağımsız", NA, "Tasarımla sağlanmalı."),
                           varsayim("Ki-kare yaklaşımı için n > 7", n > 7, sprintf("n = %d nesne.", n),
                                    "Küçük n'de kesin dağılım için friedman_testi(kesin = TRUE) aynı p'yi verir.")),
        ek = list(sira_toplamlari = Rj, S = S, bag_T = T, ki_kare = x2, sd = n - 1, ortalama_spearman = rort))
}

#' Kendall kısmi τ
#'
#' τxy.z = (τxy - τxz τyz) / sqrt((1 - τxz²)(1 - τyz²)). Kesin örneklem dağılımı kapalı biçimde
#' yoktur; p verilmez, kritik değer için tablo (Maghsoodloo) kullanılır.
#' @param x,y,z Üç eşli değişken.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
kismi_kendall <- function(x, y, z, eksik = "hata") {
  if (length(z) != length(x)) stop("x, y, z aynı uzunlukta olmalı.", call. = FALSE)
  eksik <- eksik_politikasi(eksik)
  na <- is.na(x) | is.na(y) | is.na(z)
  if (any(na) && eksik == "hata") stop(sprintf("%d satırda eksik değer var.", sum(na)), call. = FALSE)
  x <- x[!na]; y <- y[!na]; z <- z[!na]
  tb <- function(a, b) { k <- kendall_say(a, b); n <- length(a); M <- n * (n - 1) / 2
    (k$P - k$Q) / sqrt((M - sum(choose(bag_boylari(a), 2))) * (M - sum(choose(bag_boylari(b), 2)))) }
  txy <- tb(x, y); txz <- tb(x, z); tyz <- tb(y, z)
  tk <- (txy - txz * tyz) / sqrt((1 - txz^2) * (1 - tyz^2))
  sonuc("Kendall kısmi τ", tk,
        sprintf("τxy = %s, τxz = %s, τyz = %s; z sabit tutulunca τxy.z = %s. %s", sayi(txy), sayi(txz), sayi(tyz), sayi(tk),
                if (abs(tk) < abs(txy)) "İlişkinin bir kısmı z üzerinden geliyor." else "z ilişkiyi açıklamıyor."),
        istatistik_adi = "τxy.z", etki = list(ad = "τxy.z", deger = tk, yorum = r_sinifi(tk)),
        varsayimlar = list(varsayim("Anlamlılık", NA, "Kısmi τ'nun p değeri bu fonksiyonda verilmez; kritik değer tablosuna bakın.")),
        ek = list(tau_xy = txy, tau_xz = txz, tau_yz = tyz, n = length(x), dusen = sum(na)))
}

#' Nokta çift serili (point-biserial) korelasyon
#'
#' r = (x̄1 - x̄0) / s · sqrt(n1 n0 / n²), s = sqrt(Σ(x - x̄)² / n); ikili değişkenle Pearson r'nin aynısı.
#' @param x Sürekli değişken.
#' @param ikili 0/1 (ya da iki düzeyli) değişken; ikinci düzey "1" sayılır.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
nokta_ciftserili <- function(x, ikili, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  if (length(x) != length(ikili)) stop("x ve ikili aynı uzunlukta olmalı.", call. = FALSE)
  na <- is.na(x) | is.na(ikili)
  if (any(na) && eksik_politikasi(eksik) == "hata") stop(sprintf("%d satırda eksik değer var.", sum(na)), call. = FALSE)
  x <- as.numeric(x[!na]); g <- ikili[!na]
  dz <- sort(unique(g)); if (length(dz) != 2) stop("ikili tam iki düzey içermeli.", call. = FALSE)
  b <- g == dz[2]; n <- length(x); n1 <- sum(b); n0 <- n - n1
  s <- sqrt(sum((x - mean(x))^2) / n)
  r <- (mean(x[b]) - mean(x[!b])) / s * sqrt(n1 * n0 / n^2)
  tt <- r * sqrt((n - 2) / (1 - r^2)); p <- 2 * stats::pt(-abs(tt), n - 2)
  sonuc("Nokta çift serili korelasyon", r,
        sprintf("'%s' grubunun ortalaması %s, '%s' grubunun %s; r = %s, t = %s (sd = %d); %s.", dz[2], sayi(mean(x[b])),
                dz[1], sayi(mean(x[!b])), sayi(r), sayi(tt), n - 2, karar_metni(p, alfa)),
        p = p, istatistik_adi = "r_pb", etki = list(ad = "r_pb", deger = r, yorum = r_sinifi(r)),
        varsayimlar = list(varsayim("Sürekli değişken her grupta yaklaşık normal, varyanslar eşit", NA,
                                    "t yaklaşımı bu varsayıma dayanır; çarpık veride mann_whitney() yeğlenir.", "mann_whitney()"),
                           varsayim("Eksik değer", !any(na), sprintf("%d satır çıkarıldı.", sum(na)))),
        ek = list(n1 = n1, n0 = n0, ortalama1 = mean(x[b]), ortalama0 = mean(x[!b]), s = s, t = tt))
}

#' Mann-Kendall eğilim testi
#'
#' S = Σ_{i<j} sign(x_j - x_i); τ = S / (n(n-1)/2). Bağsız n <= 60'ta kesin, değilse bağ düzeltmeli normal.
#' @param x Zaman sırasındaki gözlemler.
#' @param alternatif "iki_yonlu", "artan", "azalan".
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = τ.
#' @export
mann_kendall <- function(x, alternatif = c("iki_yonlu", "artan", "azalan"), alfa = 0.05, eksik = "hata") {
  alternatif <- match.arg(alternatif)
  x <- vektor_al(x, "x", eksik, 3)
  s <- kendall_tau(seq_along(x), as.numeric(x), c(iki_yonlu = "iki_yonlu", artan = "pozitif", azalan = "negatif")[[alternatif]], alfa)
  tau_a <- s$ek$tau_a
  sonuc("Mann-Kendall eğilim testi", tau_a,
        sprintf("Artış çifti P = %d, azalış çifti Q = %d, S = %d; τ = S / (n(n-1)/2) = %s; %s. %s", s$ek$P, s$ek$Q, s$ek$S,
                sayi(tau_a), karar_metni(s$p, alfa),
                if (s$p < alfa) sprintf("Seride %s eğilim var.", if (s$ek$S > 0) "artan" else "azalan") else "Anlamlı eğilim yok."),
        p = s$p, istatistik_adi = "τ", etki = list(ad = "τ", deger = tau_a, yorum = r_sinifi(tau_a)),
        varsayimlar = c(list(varsayim("Gözlemler ardışık bağımsız", NA, "Otokorelasyon p'yi küçültür; mevsimsellik varsa giderin.")),
                        Filter(Negate(is.null), list(eksik_notu(attr(x, "dusen"))))),
        ek = c(s$ek[c("P", "Q", "S", "varyans_S", "z")], list(n = length(x), alternatif = alternatif)))
}
