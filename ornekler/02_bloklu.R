# Uydurma veri: 8 değerlendirici 4 ekran tasarımını 1 (en iyi) - 4 arası sıraladı.
pkgload::load_all(".", quiet = TRUE)

sira <- matrix(c(1, 2, 3, 4,  1, 3, 2, 4,  2, 1, 3, 4,  1, 2, 4, 3,
                 1, 2, 3, 4,  2, 1, 4, 3,  1, 3, 2, 4,  1, 2, 3, 4), 8, byrow = TRUE,
               dimnames = list(NULL, c("A", "B", "C", "D")))

print(friedman_testi(sira))                 # tasarımlar farklı mı
print(friedman_coklu(sira, alfa = 0.05))    # hangi çiftler
print(kendall_w(sira))                      # değerlendiriciler ne kadar uyumlu
print(page_testi(sira))                     # sıralı beklenti: A < B < C < D
