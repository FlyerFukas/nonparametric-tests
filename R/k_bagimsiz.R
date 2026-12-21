# Bölüm 5: k bağımsız örneklem (konum, yayılım, dağılım; çoklu karşılaştırma ve kontrast).

k_varsayim <- function(g, ek_list = list()) {
  c(list(varsayim("Gruplar içinde ve arasında bağımsız", NA, "Tasarımla güvence altına alınmalı.")),
    ek_list, Filter(Negate(is.null), list(eksik_notu(attr(g, "dusen")))))
}

#' k örneklem ortanca testi
#'
#' Birleşik ortancanın üstü / altı (eşit dahil) × grup tablosunda ki-kare (sd = k - 1).
#' @param gruplar Grup vektörlerinin listesi (ya da `grup` ile birlikte değer vektörü).
#' @param grup İsteğe bağlı grup etiketleri.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
k_ortanca_testi <- function(gruplar, grup = NULL, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  M <- stats::median(unlist(g))
  ust <- vapply(g, function(v) sum(v > M), numeric(1)); n <- lengths(g)
  m <- rbind(ust, n - ust); dimnames(m) <- list(c("ortanca üstü", "ortanca altı ya da eşit"), names(g))
  e <- beklenen_frekans(m)
  x2 <- sum((m - e)^2 / e); sd <- length(g) - 1
  p <- stats::pchisq(x2, sd, lower.tail = FALSE)
  V <- sqrt(x2 / sum(m))
  sonuc("k örneklem ortanca testi", x2,
        sprintf("Birleşik ortanca %s; gruplarda ortanca üstü oranlar %s. χ² = %s, sd = %d; %s. Cramér V = %s (%s).",
                sayi(M), paste(sprintf("%s %s", names(g), sayi(ust / n, 3)), collapse = ", "), sayi(x2), sd,
                karar_metni(p, alfa), sayi(V), r_sinifi(V)),
        p = p, istatistik_adi = "χ²", etki = list(ad = "Cramér V", deger = V, yorum = r_sinifi(V)),
        varsayimlar = k_varsayim(g, list(cochran_varsayimi(e, "Grupları birleştirin ya da kruskal_wallis() kullanın."))),
        ek = list(ortanca = M, tablo = m, beklenen = e, sd = sd))
}

# Kruskal-Wallis kesin dağılımı: tüm sıra atamaları sayılabiliyorsa.
kw_kesin_p <- function(r, n, H, C, sinir) {
  N <- length(r)
  sayi_atama <- exp(lfactorial(N) - sum(lfactorial(n)))
  if (sayi_atama > sinir) return(NULL)
  Hf <- function(toplamlar) (12 / (N * (N + 1)) * sum(toplamlar^2 / n) - 3 * (N + 1)) / C
  Hler <- numeric(0)
  yinele <- function(kalan, i, toplamlar) {
    if (i == length(n)) { Hler <<- c(Hler, Hf(c(toplamlar, sum(r[kalan])))); return(invisible()) }
    k <- utils::combn(length(kalan), n[i])
    for (j in seq_len(ncol(k))) yinele(kalan[-k[, j]], i + 1, c(toplamlar, sum(r[kalan[k[, j]]])))
  }
  yinele(seq_len(N), 1, numeric(0))
  mean(Hler >= H - 1e-9)
}

#' Kruskal-Wallis testi
#'
#' @param gruplar Grup vektörlerinin listesi (ya da `grup` ile değer vektörü).
#' @param grup İsteğe bağlı grup etiketleri.
#' @param alfa Anlamlılık düzeyi.
#' @param kesin NULL: atama sayısı `sinir`'i aşmıyorsa kesin p, değilse ki-kare (sd = k - 1).
#' @param sinir Kesin sayımda en çok atama sayısı.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = bağ düzeltmeli H.
#' @export
kruskal_wallis <- function(gruplar, grup = NULL, alfa = 0.05, kesin = NULL, sinir = 2e5, eksik = "hata") {
  alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  z <- unlist(g, use.names = FALSE); n <- lengths(g); N <- length(z); k <- length(g)
  r <- siralar(z); R <- c(tapply(r, rep(seq_len(k), n), sum)); names(R) <- names(g)
  t <- bag_boylari(z); C <- 1 - sum(t^3 - t) / (N^3 - N)
  H0 <- 12 / (N * (N + 1)) * sum(R^2 / n) - 3 * (N + 1); H <- H0 / C
  pk <- if (isFALSE(kesin)) NULL else kw_kesin_p(r, n, H, C, sinir)
  p <- if (!is.null(pk)) pk else stats::pchisq(H, k - 1, lower.tail = FALSE)
  eps <- H / (N - 1)
  sonuc("Kruskal-Wallis testi", H,
        sprintf("Sıra toplamları %s; H = %s%s, sd = %d; %s (%s). Etki ε² = %s (%s). %s",
                paste(sprintf("%s %s", names(g), sayi(R)), collapse = ", "), sayi(H),
                if (C < 1) sprintf(" (bağ düzeltmesi C = %s, düzeltmesiz %s)", sayi(C), sayi(H0)) else "", k - 1,
                karar_metni(p, alfa), if (!is.null(pk)) "kesin dağılım" else "ki-kare yaklaşımı", sayi(eps), r_sinifi(sqrt(eps)),
                if (p < alfa) "Hangi grupların farklı olduğu için dunn_karsilastirma() kullanın." else ""),
        p = p, istatistik_adi = "H", etki = list(ad = "ε² = H / (N - 1)", deger = eps, yorum = r_sinifi(sqrt(eps))),
        varsayimlar = k_varsayim(g, list(
          varsayim("Grup dağılımları aynı biçimde", NA, "Biçimler farklıysa test stokastik baskınlığı sınar."),
          varsayim("Ki-kare yaklaşımı için her grupta en az 5 gözlem", !is.null(pk) || all(n >= 5),
                   sprintf("grup büyüklükleri %s.", paste(n, collapse = ", ")), "Küçük gruplarda kesin = TRUE."),
          bag_varsayimi(z))),
        ek = list(sira_toplamlari = R, sira_ortalamalari = R / n, n = n, H_duzeltmesiz = H0, C = C, sd = k - 1,
                  kesin = !is.null(pk)))
}

#' Kayma (slippage) testi
#'
#' Her grubun en büyük değeri bulunur; en büyük değeri içeren grupta, en küçük maksimuma sahip grubun
#' maksimumunu aşan gözlem sayısı T'dir. p permütasyonla (Monte Carlo, tekrarlanabilir tohum).
#' @param gruplar Grup listesi (ya da `grup` ile).
#' @param grup İsteğe bağlı grup etiketleri.
#' @param alfa Anlamlılık düzeyi.
#' @param tekrar,tohum Monte Carlo ayarları.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
kayma_testi <- function(gruplar, grup = NULL, alfa = 0.05, tekrar = 20000, tohum = 1, eksik = "hata") {
  alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  n <- lengths(g); z <- unlist(g, use.names = FALSE); etiket <- rep(seq_along(g), n)
  Tf <- function(et) {
    mx <- tapply(z, et, max)
    sum(z[et == which.max(mx)] > min(mx))
  }
  T <- Tf(etiket)
  mx <- vapply(g, max, numeric(1))
  m <- mc_p(function() Tf(sample(etiket)), T, "buyuk", tekrar, tohum)
  sonuc("Kayma (slippage) testi", T,
        sprintf("En büyük maksimum %s grubunda (%s), en küçük maksimum %s grubunda (%s); %s grubunda %s'ı aşan %d gözlem var. p = %s (Monte Carlo, %d tekrar); %s.",
                names(g)[which.max(mx)], sayi(max(mx)), names(g)[which.min(mx)], sayi(min(mx)), names(g)[which.max(mx)],
                sayi(min(mx)), T, sayi(m$p), m$tekrar, karar_metni(m$p, alfa)),
        p = m$p, istatistik_adi = "T",
        varsayimlar = k_varsayim(g, list(varsayim("Grup büyüklükleri eşit", length(unique(n)) == 1,
                                                 sprintf("büyüklükler %s; klasik tablosu eşit n içindir, burada permütasyon p'si kullanıldı.", paste(n, collapse = ", "))))),
        ek = list(maksimumlar = mx, ust_grup = names(g)[which.max(mx)], alt_grup = names(g)[which.min(mx)],
                  p_se = m$se, tekrar = m$tekrar))
}

# J'nin bağsız kesin dağılımı: q-çok terimli katsayı [N]_q! / Π [n_i]_q!.
jt_dagilimi <- function(n) {
  carp <- function(a, b) { s <- numeric(length(a) + length(b) - 1); for (i in seq_along(a)) s[i:(i + length(b) - 1)] <- s[i:(i + length(b) - 1)] + a[i] * b; s }
  qfakt <- function(m) { p <- 1; if (m >= 2) for (j in 2:m) p <- carp(p, rep(1, j)); p }
  # Gauss binom katsayılarının çarpımı: [N; n1, n2, ...]_q = Π_i [n1+...+ni ; ni]_q
  qbinom <- function(a, b) {    # [a; b]_q katsayıları, özyineleme [a;b] = [a-1;b-1] + q^b [a-1;b]
    T <- vector("list", a + 1)
    for (i in 0:a) {
      T[[i + 1]] <- vector("list", min(i, b) + 1)
      for (j in 0:min(i, b)) {
        T[[i + 1]][[j + 1]] <- if (j == 0 || j == i) 1 else {
          u <- T[[i]][[j]]; v <- c(rep(0, j), T[[i]][[j + 1]])
          L <- max(length(u), length(v)); c(u, rep(0, L - length(u))) + c(v, rep(0, L - length(v)))
        }
      }
    }
    T[[a + 1]][[b + 1]]
  }
  p <- 1; toplam <- n[1]
  for (i in 2:length(n)) { toplam <- toplam + n[i]; p <- carp(p, qbinom(toplam, n[i])) }
  list(deger = seq_along(p) - 1, olasilik = p / sum(p))
}

#' Jonckheere-Terpstra sıralı alternatif testi
#'
#' J = Σ_{i<j} U_ij (U_ij: i. gruptaki gözlemlerin j. gruptakilerden küçük olduğu çift sayısı, bağ 1/2).
#' @param gruplar Beklenen sırayla (küçükten büyüğe) grup listesi.
#' @param grup İsteğe bağlı grup etiketleri (düzey sırası kullanılır).
#' @param alternatif "artan" (varsayılan: grup sırasıyla büyüyen konum), "azalan", "iki_yonlu".
#' @param alfa Anlamlılık düzeyi.
#' @param kesin NULL: bağ yoksa kesin dağılım, bağ varsa bağ düzeltmeli normal.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
jonckheere_terpstra <- function(gruplar, grup = NULL, alternatif = c("artan", "azalan", "iki_yonlu"), alfa = 0.05,
                                kesin = NULL, eksik = "hata") {
  alternatif <- match.arg(alternatif); alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  k <- length(g); n <- lengths(g); N <- sum(n); z <- unlist(g, use.names = FALSE)
  Uij <- matrix(0, k, k, dimnames = list(names(g), names(g)))
  for (i in 1:(k - 1)) for (j in (i + 1):k)
    Uij[i, j] <- sum(outer(g[[i]], g[[j]], "<")) + 0.5 * sum(outer(g[[i]], g[[j]], "=="))
  J <- sum(Uij)
  E <- (N^2 - sum(n^2)) / 4
  t <- bag_boylari(z)
  V <- if (length(t) == 0) (N^2 * (2 * N + 3) - sum(n^2 * (2 * n + 3))) / 72 else {
    (N * (N - 1) * (2 * N + 5) - sum(n * (n - 1) * (2 * n + 5)) - sum(t * (t - 1) * (2 * t + 5))) / 72 +
      sum(n * (n - 1) * (n - 2)) * sum(t * (t - 1) * (t - 2)) / (36 * N * (N - 1) * (N - 2)) +
      sum(n * (n - 1)) * sum(t * (t - 1)) / (8 * N * (N - 1))
  }
  yon <- c(artan = "buyuk", azalan = "kucuk", iki_yonlu = "iki_yonlu")[[alternatif]]
  if (is.null(kesin)) kesin <- length(t) == 0 && N <= 120
  dag <- if (kesin && length(t) == 0) jt_dagilimi(n) else NULL
  zz <- (J - E) / sqrt(V)
  p <- if (!is.null(dag)) kesin_p(dag, J, yon) else normal_p(zz, yon)
  tau <- (2 * J - 2 * E) / (2 * E)
  sonuc("Jonckheere-Terpstra testi", J,
        sprintf("J = %s (beklenen %s, Z = %s); %s (%s). %s", sayi(J), sayi(E), sayi(zz), karar_metni(p, alfa),
                if (!is.null(dag)) "kesin dağılım" else "normal yaklaşım",
                if (p < alfa) sprintf("Grupların konumu %s yönde sıralanıyor.", if (J > E) "verilen sırayla artan" else "verilen sırayla azalan") else "Sıralı eğilim kanıtı yok."),
        p = p, istatistik_adi = "J",
        etki = list(ad = "uyum oranı (J - E)/E", deger = tau, yorum = "0 = eğilim yok, 1 = tüm çiftler sıralı"),
        varsayimlar = k_varsayim(g, list(bag_varsayimi(z))),
        ek = list(U = Uij, beklenen = E, varyans = V, Z = zz, kesin = !is.null(dag), alternatif = alternatif))
}

#' Dunn çoklu karşılaştırma (Kruskal-Wallis sonrası)
#'
#' |R̄i - R̄j| / sqrt((N(N+1)/12 - Σ(t³-t)/(12(N-1))) (1/ni + 1/nj)); Bonferroni düzeltmesi.
#' @param gruplar Grup listesi (ya da `grup` ile).
#' @param grup İsteğe bağlı grup etiketleri.
#' @param alfa Deney bazında hata oranı.
#' @param kontrol NULL (tüm çiftler, α / (k(k-1))) ya da kontrol grubunun adı / numarası (α / (2(k-1))).
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: `ek$karsilastirmalar` tablo; deger = anlamlı çift sayısı.
#' @export
dunn_karsilastirma <- function(gruplar, grup = NULL, alfa = 0.05, kontrol = NULL, eksik = "hata") {
  if (!is.numeric(alfa) || alfa <= 0 || alfa >= 1) stop("alfa (0, 1) aralığında olmalı.", call. = FALSE)
  g <- gruplar_al(gruplar, grup, eksik)
  k <- length(g); n <- lengths(g); N <- sum(n); z <- unlist(g, use.names = FALSE)
  r <- siralar(z); Rb <- c(tapply(r, rep(seq_len(k), n), mean)); names(Rb) <- names(g)
  t <- bag_boylari(z); s2 <- N * (N + 1) / 12 - sum(t^3 - t) / (12 * (N - 1))
  if (is.null(kontrol)) { ciftler <- utils::combn(k, 2); m <- k * (k - 1) / 2 }
  else {
    c0 <- if (is.character(kontrol)) match(kontrol, names(g)) else kontrol
    if (is.na(c0)) stop("kontrol grubu bulunamadı.", call. = FALSE)
    ciftler <- rbind(c0, setdiff(seq_len(k), c0)); m <- k - 1
  }
  zk <- stats::qnorm(1 - alfa / (2 * m))
  tab <- do.call(rbind, lapply(seq_len(ncol(ciftler)), function(j) {
    a <- ciftler[1, j]; b <- ciftler[2, j]
    fark <- Rb[a] - Rb[b]; se <- sqrt(s2 * (1 / n[a] + 1 / n[b]))
    data.frame(grup1 = names(g)[a], grup2 = names(g)[b], fark = unname(fark), sinir = zk * se, z = unname(fark / se),
               p_duzeltilmis = min(1, 2 * stats::pnorm(-abs(fark / se)) * m), anlamli = abs(fark) > zk * se)
  }))
  anl <- tab[tab$anlamli, ]
  sonuc("Dunn çoklu karşılaştırma", sum(tab$anlamli),
        sprintf("%d karşılaştırma, deney bazında α = %s (z = %s). %s", nrow(tab), alfa, sayi(zk),
                if (nrow(anl)) paste("Anlamlı farklar:", paste(sprintf("%s-%s (fark %s > %s)", anl$grup1, anl$grup2, sayi(anl$fark), sayi(anl$sinir)), collapse = "; "))
                else "Hiçbir çift anlamlı farklı değil."),
        istatistik_adi = "anlamlı çift sayısı",
        varsayimlar = k_varsayim(g, list(bag_varsayimi(z))),
        ek = list(karsilastirmalar = tab, sira_ortalamalari = Rb, z_kritik = zk, karsilastirma_sayisi = m))
}

#' Kontrast kestirimi (Spjøtvoll; ortanca farkları)
#'
#' Z_hj = ortanca(x_h - x_j) çift farklarının ortancası; m_h = Σ_j n_j Z_hj / N; M_h - M_j kestirimi m_h - m_j.
#' @param gruplar Grup listesi (ya da `grup` ile).
#' @param grup İsteğe bağlı etiketler.
#' @param agirlik Kontrast katsayıları (toplamı 0); NULL ise tüm ikili farklar döner.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc: deger = kontrast kestirimi (agirlik verildiyse) ya da m vektörü.
#' @export
kontrast_kestirimi <- function(gruplar, grup = NULL, agirlik = NULL, eksik = "hata") {
  g <- gruplar_al(gruplar, grup, eksik)
  k <- length(g); n <- lengths(g); N <- sum(n)
  Z <- matrix(0, k, k, dimnames = list(names(g), names(g)))
  for (h in 1:k) for (j in 1:k) if (h != j) Z[h, j] <- stats::median(outer(g[[h]], g[[j]], "-"))
  m <- as.vector(Z %*% n) / N; names(m) <- names(g)
  farklar <- outer(m, m, "-")
  if (!is.null(agirlik)) {
    if (length(agirlik) != k || abs(sum(agirlik)) > 1e-9) stop("agirlik k uzunlukta olmalı ve toplamı 0 olmalı.", call. = FALSE)
    deger <- sum(agirlik * m)
    yorum <- sprintf("Kontrast Σ w M kestirimi %s (ağırlıklar %s).", sayi(deger), paste(agirlik, collapse = ", "))
  } else {
    deger <- m
    yorum <- sprintf("Düzeltilmiş konumlar m = %s; örnek M1 - M2 kestirimi %s.",
                     paste(sprintf("%s %s", names(g), sayi(m)), collapse = ", "), sayi(m[1] - m[2]))
  }
  sonuc("Kontrast kestirimi (Spjøtvoll)", deger, yorum, istatistik_adi = "kontrast",
        varsayimlar = k_varsayim(g),
        ek = list(Z = Z, m = m, ikili_farklar = farklar))
}

#' Bell-Doksum testi (rasgele normal skorlar)
#'
#' Sıralara karşılık sıralanmış rasgele standart normal sayılar atanır; BD = Σ n_j (z̄_j - z̄)² ~ χ²(k - 1).
#' Sonuç rasgele sayılara bağlıdır: `normal_sayilar` verilmezse `tohum` ile üretilir.
#' @param gruplar Grup listesi (ya da `grup` ile).
#' @param grup İsteğe bağlı etiketler.
#' @param normal_sayilar N uzunlukta standart normal sayılar (ör. klasik tablosundan).
#' @param tohum Üretim tohumu.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
bell_doksum <- function(gruplar, grup = NULL, normal_sayilar = NULL, tohum = 1, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  n <- lengths(g); N <- sum(n); k <- length(g); z <- unlist(g, use.names = FALSE)
  if (is.null(normal_sayilar)) {
    eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    set.seed(tohum); normal_sayilar <- stats::rnorm(N)
    if (is.null(eski)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", eski, envir = globalenv())
  }
  if (length(normal_sayilar) != N) stop(sprintf("normal_sayilar %d uzunlukta olmalı.", N), call. = FALSE)
  ns <- sort(normal_sayilar)
  o <- order(z); s <- numeric(N); s[o] <- ns
  s <- stats::ave(s, z)
  zb <- c(tapply(s, rep(seq_len(k), n), mean)); names(zb) <- names(g); zg <- mean(s)
  BD <- sum(n * (zb - zg)^2)
  p <- stats::pchisq(BD, k - 1, lower.tail = FALSE)
  sonuc("Bell-Doksum testi", BD,
        sprintf("Grup normal skor ortalamaları %s; BD = %s, sd = %d; %s. Sonuç seçilen rasgele normal sayılara bağlıdır; tekrarlanabilir karar için kruskal_wallis() yeğlenir.",
                paste(sprintf("%s %s", names(g), sayi(zb)), collapse = ", "), sayi(BD), k - 1, karar_metni(p, alfa)),
        p = p, istatistik_adi = "BD",
        varsayimlar = k_varsayim(g, list(varsayim("Konum (ortanca) karşılaştırması", NA,
                                                 "Bell-Doksum sıra konumunu sınar; yayılım için k_kare_sira_testi().",
                                                 "Yayılım sorusu için k_kare_sira_testi()."))),
        ek = list(skor_ortalamalari = zb, genel_ortalama = zg, sd = k - 1, normal_sayilar = normal_sayilar))
}

#' k örneklem kare sıra (Conover) yayılım testi
#'
#' Grup ortalamalarından mutlak sapmaların sıralarının kareleri; T ~ χ²(k - 1).
#' @param gruplar Grup listesi (ya da `grup` ile).
#' @param grup İsteğe bağlı etiketler.
#' @param alfa Anlamlılık düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
k_kare_sira_testi <- function(gruplar, grup = NULL, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  n <- lengths(g); N <- sum(n); k <- length(g)
  u <- unlist(lapply(g, function(v) abs(v - mean(v))), use.names = FALSE)
  r2 <- siralar(u)^2
  S <- c(tapply(r2, rep(seq_len(k), n), sum)); names(S) <- names(g); Sb <- mean(r2)
  D2 <- (sum(r2^2) - N * Sb^2) / (N - 1)
  T <- (sum(S^2 / n) - N * Sb^2) / D2
  p <- stats::pchisq(T, k - 1, lower.tail = FALSE)
  sonuc("k örneklem kare sıra yayılım testi", T,
        sprintf("Kare sıra toplamları %s; T = %s, sd = %d; %s.", paste(sprintf("%s %s", names(g), sayi(S)), collapse = ", "),
                sayi(T), k - 1, karar_metni(p, alfa)),
        p = p, istatistik_adi = "T", varsayimlar = k_varsayim(g, list(bag_varsayimi(u, "mutlak sapmalar"))),
        ek = list(kare_sira_toplamlari = S, D2 = D2, sd = k - 1))
}

#' k örneklem Kolmogorov-Smirnov testi (en büyük ve en küçük maksimumlu gruplar)
#'
#' En büyük maksimumu olan grupla en küçük maksimumu olan grubun birikimli dağılımları arasındaki
#' en büyük mutlak fark D1. p permütasyonla (aynı seçim kuralı her permütasyonda yeniden uygulanır).
#' @param gruplar Grup listesi (eşit büyüklükte önerilir).
#' @param grup İsteğe bağlı etiketler.
#' @param alfa Anlamlılık düzeyi.
#' @param tekrar,tohum Monte Carlo ayarları.
#' @param eksik "hata" ya da "dusur".
#' @return sonuc
#' @export
k_ks_testi <- function(gruplar, grup = NULL, alfa = 0.05, tekrar = 20000, tohum = 1, eksik = "hata") {
  alfa_denetle(alfa)
  g <- gruplar_al(gruplar, grup, eksik)
  n <- lengths(g); z <- unlist(g, use.names = FALSE); et <- rep(seq_along(g), n); u <- sort(unique(z))
  Df <- function(e) {
    mx <- tapply(z, e, max); a <- z[e == which.max(mx)]; b <- z[e == which.min(mx)]
    max(abs(vapply(u, function(t) mean(a <= t) - mean(b <= t), 0)))
  }
  D <- Df(et)
  mx <- vapply(g, max, 0)
  m <- mc_p(function() Df(sample(et)), D, "buyuk", tekrar, tohum)
  sonuc("k örneklem Kolmogorov-Smirnov testi", D,
        sprintf("En büyük maksimum %s, en küçük maksimum %s grubunda; aralarındaki en büyük birikimli fark D = %s. p = %s (permütasyon, %d tekrar); %s.%s",
                names(g)[which.max(mx)], names(g)[which.min(mx)], sayi(D), sayi(m$p), m$tekrar, karar_metni(m$p, alfa),
                if (m$p < alfa) " Klasik yöntemindeki gibi en büyük maksimumlu grubu çıkarıp testi kalan gruplarla yineleyin." else ""),
        p = m$p, istatistik_adi = "D1",
        varsayimlar = k_varsayim(g, list(varsayim("Grup büyüklükleri eşit", length(unique(n)) == 1,
                                                 sprintf("büyüklükler %s.", paste(n, collapse = ", "))))),
        ek = list(maksimumlar = mx, ust_grup = names(g)[which.max(mx)], alt_grup = names(g)[which.min(mx)], p_se = m$se))
}
