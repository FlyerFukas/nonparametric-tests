# Seçim rehberi: hangi soruya hangi test

Parametrik olmayan test, "normal değilse bunu kullan" diye seçilmez; önce **soru** (konum mu, yayılım mı, biçim mi,
eğilim mi, ilişki mi), sonra **tasarım** (tek örneklem, iki bağımsız, eşli, k bağımsız, bloklu), sonra **ölçek**
(ikili, sıralı, sürekli) belirlenir.

## 1. Karar ağacı

```
Soru ne?
├─ Bir dağılım belirli bir biçimde mi (normal, Poisson, eşit olasılıklı)?
│    ├─ sayım / kategoriler ............................ ki_kare_uyum
│    ├─ sürekli, parametreler biliniyor ................ ks_uyum, cvm_uyum (ks_guven_bandi ile görsel)
│    └─ sürekli, parametreler veriden kestirildi ....... ks_uyum'un p'si fazla büyük çıkar; Lilliefors gerekir (pakette yok)
├─ Gözlemler rasgele sırada mı? ......................... dizi_testi (ortanca üstü / altı dizileri)
├─ Zamanla eğilim var mı?
│    ├─ tek seri ........................................ mann_kendall (önerilen), cox_stuart_testi, daniel_egilim
│    └─ birden çok kısa seri, yön önceden belli ......... noether_testi
├─ KONUM (ortanca) farkı
│    ├─ tek örneklem / eşli fark
│    │    ├─ simetrik dağılım ........................... wilcoxon_testi / esli_wilcoxon (+ Walsh aralığı)
│    │    ├─ simetri şüpheli, yalnız işaret ............. isaret_testi / esli_isaret_testi
│    │    └─ ikili sonuç önce / sonra ................... mcnemar_testi
│    ├─ iki bağımsız örneklem
│    │    ├─ biçimler benzer ............................ mann_whitney (Hodges-Lehmann farkı)
│    │    ├─ çok aykırı değer, yalnız ortanca ........... ortanca_testi
│    │    └─ hızlı ön bakış ............................. tukey_cabuk_testi
│    ├─ k bağımsız örneklem
│    │    ├─ yönsüz ..................................... kruskal_wallis → dunn_karsilastirma
│    │    ├─ sıralı beklenti (doz, düzey) ............... jonckheere_terpstra
│    │    ├─ bir grup ötekilerden kaymış mı ............. kayma_testi
│    │    └─ normal skorlarla daha güçlü ................ bell_doksum
│    └─ bloklu (her blokta tüm işlemler)
│         ├─ yönsüz ..................................... friedman_testi → friedman_coklu
│         ├─ bloklar arası karşılaştırma da önemli ...... ayarlanmis_siralar
│         ├─ sıralı beklenti ............................ page_testi
│         ├─ bir kontrolle karşılaştırma ................ rhyne_steel
│         ├─ her blokta yalnız bazı işlemler ............ durbin_testi (dengeli eksik blok)
│         └─ ikili sonuç ................................ cochran_q
├─ YAYILIM farkı (konumlar eşit ya da hizalanmış)
│    ├─ iki örneklem .................................... ansari_bradley, mood_testi, siegel_tukey
│    ├─ ortancalar farklı ............................... kare_sira_testi ya da önce Hodges-Lehmann farkını çıkar
│    ├─ ortancalar bilinmiyor ........................... moses_testi
│    └─ k örneklem ...................................... k_kare_sira_testi
├─ HER TÜRLÜ dağılım farkı (konum + yayılım + biçim)
│    ├─ iki örneklem .................................... ks_iki_orneklem, cvm_iki_orneklem, wald_wolfowitz
│    └─ k örneklem ...................................... k_ks_testi
└─ İLİŞKİ
     ├─ iki sıralı / sürekli değişken
     │    ├─ bağ çok ................................... kendall_tau (τb), Noether aralığı kendall_guven_araligi
     │    ├─ bağ az, yorum kolaylığı ................... spearman (Hotelling-Pabst aynı test)
     │    └─ ilişki yalnız uçlarda ..................... olmstead_tukey
     ├─ üçüncü değişken sabit tutularak ................ kismi_kendall
     ├─ ikiden çok değerlendirici uyumu ................ kendall_w
     ├─ sürekli × ikili ................................ nokta_ciftserili
     └─ 2x2 tablo, küçük n .............................. fisher_kesin
```

## 2. Varsayım tablosu

| Varsayım | Hangi testler | Pakette nasıl denetlenir | Bozulursa |
|---|---|---|---|
| Gözlemler bağımsız | hepsi | denetlenemez (`saglandi = NA`), uyarı yazar | tasarımı düzelt; zaman serisinde otokorelasyonu gider |
| Sürekli dağılım (bağ yok) | sıra testleri | bağ grupları sayılır, ortalama sıra + düzeltilmiş varyans | yoğun bağda sıralı kategorik yöntemler; Kendall'da τb |
| Simetri | Wilcoxon, Walsh aralığı | denetlenmez, uyarı | isaret_testi |
| Biçim eşitliği (yalnız kayma) | Mann-Whitney, Kruskal-Wallis, HL farkı | denetlenmez, uyarı | yayılım testi ya da K-S; sonucu P(X > Y) diye yorumla |
| Ortancalar eşit | Ansari-Bradley, Mood, Siegel-Tukey | denetlenmez, uyarı | hizala ya da Moses / kare sıra |
| Etkileşim yok | Friedman, Page, Durbin | denetlenmez | ayarlanmış sıralar, blok kontrastları |
| Büyük örneklem | normal / ki-kare yaklaşımları | n eşiği denetlenir | `kesin = TRUE` |
| Parametre veriden kestirilmedi | ks_uyum, cvm_uyum | kullanıcı bildirir | ki_kare_uyum'da sd'den kestirilen parametre sayısı düşülür (`tahmin_sayisi`) |
| Beklenen frekanslar | ki_kare_uyum, ortanca testleri | Cochran koşulu | kategori birleştir, fisher_kesin |

## 3. Sık yapılan yanlışlar

1. **"H0 reddedilemedi, demek ki eşit"**: Reddedilemeyen H0 kanıtlanmaz. Güç düşük olabilir; aralığa bakın.
2. **Mann-Whitney'i "ortanca testi" diye yorumlamak**: Biçimler farklıysa test P(X > Y)'yi sınar.
3. **Kestirilen parametreyle K-S**: Parametreleri veriden kestirip `ks_uyum` kullanmak p'yi şişirir.
4. **Ki-kare uyumunda serbestliği düşmemek**: Kestirilen her parametre bir sd götürür.
5. **Kategorileri sonuçtan sonra birleştirmek**: Rehber örneğinde kararı tersine çevirdi.
6. **Bağlı veride Kendall'ı bağsız formülle hesaplamak**: P + Q toplamı çift sayısını tutmaz.
7. **Tek yanlı tablo değerini iki yanlı testte kullanmak**: Çoklu karşılaştırmada α / (k(k-1)) gerekir.
8. **Durbin'de k ve r'yi karıştırmak**: k blok başına işlem, r işlem başına tekrar.
9. **Etki büyüklüğü vermemek**: Büyük n'de her fark anlamlıdır; r, ε², W, τ ile büyüklüğü söyleyin.

## 4. Literatür karşılığı

| Paket işlevi | R tabanında | Kaynak |
|---|---|---|
| `wilcoxon_testi`, `mann_whitney` | `wilcox.test` | Hollander, Wolfe, Chicken (2014) |
| `ansari_bradley`, `mood_testi` | `ansari.test`, `mood.test` | Conover (1999) |
| `kruskal_wallis`, `friedman_testi` | `kruskal.test`, `friedman.test` | Conover (1999) |
| `ks_uyum`, `ks_iki_orneklem` | `ks.test` | Marsaglia, Tsang, Wang (2003) |
| `kendall_tau`, `spearman` | `cor.test` | Kendall ve Gibbons (1990) |
| `jonckheere_terpstra`, `page_testi`, `durbin_testi`, `cochran_q` | yok | Hollander ve ark. (2014), Conover (1999) |
| `kendall_guven_araligi` | yok | Noether (1967); negatif varyansta Hollander ve ark. (2014) |
