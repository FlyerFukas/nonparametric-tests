# Uydurma veri: iki kayıt sayfası sürümünde kullanıcıların formu doldurma süresi (saniye).
# Süreler çarpık, aykırı değer içeriyor: t testi yerine Mann-Whitney ve konum farkı aralığı.
pkgload::load_all(".", quiet = TRUE)   # kuruluysa: library(parametrikolmayan)

eski <- c(48, 52, 61, 39, 75, 58, 44, 230, 66, 51, 57, 49)
yeni <- c(41, 38, 45, 36, 50, 47, 33, 42, 120, 39, 44)

s <- mann_whitney(eski, yeni, alternatif = "buyuk")
print(s)
cat("\nKonum farkı (Hodges-Lehmann):", s$ek$hodges_lehmann, "saniye\n")

# Yayılım da değişti mi? Ortanca farkını çıkarıp Siegel-Tukey.
print(siegel_tukey(eski, yeni + s$ek$hodges_lehmann))
