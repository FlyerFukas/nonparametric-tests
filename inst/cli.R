# JSON köprüsü: Python ya da başka bir dilden parametrikolmayan fonksiyonlarını çağırır.
#
#   Rscript cli.R girdi.json        (ya da "-" ile standart girişten)
#
# Girdi: {"islem": "<fonksiyon adı>", "argumanlar": {...}}
# Çıktı: sonuc nesnesinin JSON'u. Hata: {"hata": "<mesaj>"} ve çıkış kodu 1.
#
# Vektörler dizi olarak: "x": [1.2, 3.4]. Gruplar adlı nesne: "gruplar": {"A": [..], "B": [..]}.
# Blok × işlem verisi ve 2x2 tablolar satır satır: "veri": [[1, 2, 3], [2, 1, 3]], "tablo": [[9, 1], [1, 3]].
# Durbin için uygulanmayan hücre null yazılır. Matrisler JSON'da yine satır satır dizi olarak döner.

IZINLI <- c("isaret_testi", "wilcoxon_testi", "binom_testi", "oran_guven_araligi", "yuzdelik_testi",
            "yuzdelik_guven_araligi", "dizi_testi", "ki_kare_uyum", "cox_stuart_testi", "noether_testi",
            "ortanca_testi", "mann_whitney", "tukey_cabuk_testi", "ansari_bradley", "mood_testi", "siegel_tukey",
            "kare_sira_testi", "wald_wolfowitz", "hollander_testi", "fisher_kesin", "ks_iki_orneklem",
            "cvm_iki_orneklem", "esli_isaret_testi", "esli_wilcoxon", "mcnemar_testi", "k_ortanca_testi",
            "kruskal_wallis", "jonckheere_terpstra", "dunn_karsilastirma", "kontrast_kestirimi",
            "k_kare_sira_testi", "friedman_testi", "ayarlanmis_siralar", "friedman_coklu", "blok_kontrast",
            "page_testi", "durbin_testi", "cochran_q", "spearman", "kendall_tau", "kendall_guven_araligi",
            "hotelling_pabst", "daniel_egilim", "kendall_w", "kismi_kendall", "nokta_ciftserili", "mann_kendall")

paketi_yukle <- function() {
  if (suppressWarnings(requireNamespace("parametrikolmayan", quietly = TRUE))) return(asNamespace("parametrikolmayan"))
  # Kurulmamış geliştirme kopyası: inst/../R altındaki dosyalar.
  betik <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  kok <- normalizePath(file.path(dirname(betik), ".."), mustWork = FALSE)
  ortam <- new.env()
  for (f in list.files(file.path(kok, "R"), "\\.R$", full.names = TRUE)) sys.source(f, ortam, keep.source = FALSE)
  ortam
}

yaz <- function(metin) writeLines(enc2utf8(as.character(metin)), stdout(), useBytes = TRUE)

calistir <- function() {
  arg <- commandArgs(TRUE)
  metin <- if (length(arg) && arg[1] != "-") readLines(arg[1], encoding = "UTF-8", warn = FALSE)
           else readLines(file("stdin"), encoding = "UTF-8", warn = FALSE)
  girdi <- jsonlite::fromJSON(paste(metin, collapse = "\n"), simplifyVector = TRUE)
  if (is.null(girdi$islem) || !(girdi$islem %in% IZINLI))
    stop(sprintf("islem şunlardan biri olmalı: %s.", paste(IZINLI, collapse = ", ")), call. = FALSE)
  ns <- paketi_yukle()
  argumanlar <- as.list(girdi$argumanlar)
  for (ad in c("tablo", "veri")) if (!is.null(argumanlar[[ad]])) {
    m <- argumanlar[[ad]]
    if (!is.matrix(m)) stop(sprintf("%s satır satır iki boyutlu dizi olmalı: [[a, b], [c, d]].", ad), call. = FALSE)
    storage.mode(m) <- "double"
    argumanlar[[ad]] <- m
  }
  if (!is.null(argumanlar$gruplar)) argumanlar$gruplar <- lapply(argumanlar$gruplar, as.numeric)
  sonuc <- do.call(get(girdi$islem, envir = ns), argumanlar)
  yaz(get("sonuc_json", envir = ns)(sonuc))
}

tryCatch(calistir(), error = function(e) {
  yaz(jsonlite::toJSON(list(hata = conditionMessage(e)), auto_unbox = TRUE))
  quit(status = 1)
})
