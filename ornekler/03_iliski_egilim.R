# Uydurma veri: 12 ay boyunca aylık destek talebi sayısı ve ortalama yanıt süresi (saat).
pkgload::load_all(".", quiet = TRUE)

talep <- c(120, 135, 128, 150, 162, 158, 171, 180, 176, 195, 201, 214)
yanit <- c(5.1, 5.6, 5.0, 6.2, 6.8, 6.1, 7.4, 7.0, 7.9, 8.3, 8.1, 9.0)

print(mann_kendall(talep, alternatif = "artan"))   # talep artıyor mu
print(kendall_tau(talep, yanit))                   # talep ile yanıt süresi birlikte mi artıyor
print(kendall_guven_araligi(talep, yanit))
print(kismi_kendall(talep, yanit, seq_along(talep)))   # zaman etkisi arındırılınca
