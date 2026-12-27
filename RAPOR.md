# Ötegezegen Avı: Grup 15 Raporu

| Alan | Değer |
|---|---|
| Grup | 15 |
| Sözcü öğrenci no | 24\*\*\*135 |
| Depo | https://github.com/skarakoc-bil/openmp-exoplanet-hunt-grup15 |
| Gerçek veri | Sektör 61, `grup15.lcb` |

## 1. Özet

Bu çalışmada TESS ışık eğrilerinde Box Least Squares (BLS) geçiş araması yapan seri referans kod, OpenMP ile çok çekirdekli ve SIMD destekli `kod/bls_paralel.c` sürümüne dönüştürülmüştür. Son strateji olarak LPT yıldız sıralaması (İ2), iş payına göre uyarlamalı `task + taskloop` (Z4), thread-özel yeniden kullanılabilir tamponlar, paralel kayan medyan detrend (İ4) ve bölmesiz AVX2 vektörleştirmesi (İ1) birleştirilmiştir. Yerel Linux (WSL2, `P_fiz = 8`, `P_mant = 16`, `gcc-13.3`) ölçümlerinde `G2-karisik` üzerinde `p = 8`'de **6,79×** (`2,457 s`), `p = 16`'da **11,43×** (`1,460 s`) hızlanma elde edilmiştir. `D-dogrulama` kümesinde geri bulma oranı seri referansla birebir aynı (**%76,6**, yanlış alarm **%1,4**) kalmış; Sektör 61 Grup 15 dilimindeki 718 yıldız `67,57 s`'de (`10,63 yıldız/s`) taranarak **78 güçlü aday** ve **20/26 (%76,9)** bilinen TOI geri bulma oranı elde edilmiş, bayraksız **17 aday** görsel olarak incelenmiştir.

## 2. Paralelleştirme stratejisi

- **Z1 (Dış döngü):** `hepsini_isle` içindeki yıldız döngüsü `static`, `dynamic,1` ve `guided` zamanlayıcılarıyla gerçeklenmiştir. Yıldız maliyetleri 100 kata kadar değiştiği için `G2-karisik`'te `p = 2`'de `dynamic,1` (`9,679 s`), `static`'ten (`13,046 s`) belirgin biçimde hızlıdır; ancak `p ≥ 4`'te tüm dış stratejiler tek dev yıldızın süresine (~`7,8 s`) takılmaktadır.
- **Z2 (İç döngü):** `yildiz_ara_ic` içinde periyot ızgarası `#pragma omp for schedule(dynamic, 64)` ile paralelleştirilmiştir. Faz kutusu sayısı `nb` uzun periyotlarda 1248'e çıkıp kısa periyotlarda 48'e düştüğünden dinamik dağıtım kullanılmış; false sharing'i önlemek için 64 bayt dolgulu `ThreadBuf` tamponları her thread için paralel bölge başında bir kez ayrılmıştır.
- **Z3 (İndirgeme):** Spektrum ortalaması ve varyansı için `reduction(+:top, top2)`, en yüksek `SR'` indeksini deterministik biçimde bulmak için `MaxCift` yapısı üzerinde kullanıcı tanımlı `#pragma omp declare reduction(argmax:...)` tanımlanmış ve eşitlikte küçük `k`'nın kazanması korunmuştur.
- **Z4 (İç içe paralellik kararı):** Hem `omp_set_max_active_levels(2)` (`ic_ice_z4`) hem de tek paralel ekip içinde uyarlamalı `task + taskloop` (`taskloop_z4`) geliştirilmiştir. İlk denemede `taskloop`'ta sabit `CHUNK = 128` kullanımı 8 yıldızda ~2.800 görev üreterek GCC `libgomp`'un `64 × p` görev kısıtlama eşiğine takılmış ve `G2-karisik`'te `8,6 s`'ye düşmüştü. Bu sorun, yıldızın toplam işteki payına göre görev sayısı belirlenerek (`pay > 0,5/p` ise `nt = clamp(ceil(6·p·pay), 2, 6p)`, aksi hâlde `nt = 1`) çözülmüştür. Böylece `G1-ffi` ve 718 yıldızlı TESS paketinde iç görev ek yükü sıfırlanırken, `G2-karisik` ve `G3-uzun`'daki ağır yıldızlar tüm çekirdeklere dinamik olarak paylaştırılmaktadır. `taskloop_z4`, statik ekip bölünmesine bağlı kalmadan iş çalma (work-stealing) sağladığı için son strateji seçilmiştir.
- **İleri adımlar (İ1–İ5):** `dt[i] = tt[i] - tt[0]` yıldız başına bir kez hesaplanmış, kutu sayaçları `int` yapılarak L1 önbellek izi yarıya indirilmiştir. **İ1:** Katlama 1024'lük L1-yerleşik bloklarda `#pragma omp simd` ile ayrıştırılmış; kutu taraması 64 kutuluk bloklarda **bölmesiz, dallanmasız `#pragma omp simd reduction(|:hit)`** süzgeciyle yazılmıştır (`gcc -fopt-info-vec-optimized` çıktısında `bls_paralel.c:332` ve `345` satırları `loop vectorized using 32 byte vectors` ile doğrulanmıştır). **İ2:** Yıldızlar `n × taban` maliyetine göre LPT azalan sırada dağıtılmıştır. **İ3:** `--onbin 10` ile süre ve geri bulma değişimi ölçülmüştür. **İ4:** Kayan medyan `detrend`, ikili aramayla pencere sınırları bulunarak bloklar hâlinde paralelleştirilmiştir. **İ5:** `OMP_PLACES` ve `OMP_PROC_BIND` etkileri ölçülmüştür.

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı** *(Yerel WSL2 ölçümü; toplu sunucu koşumu için `kod/olcum_calistir.sh` hazırdır.)*

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | Yerel (WSL2 Ubuntu 24.04), 12th Gen Intel Core i5-12500H |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | Donanım: 12 çekirdek (4P + 8E) / 16 iş parçacığı; WSL2 `lscpu`: `P_fiz = 8` / `P_mant = 16` / 1 NUMA |
| Çekirdek türleri (ör. P/E) ve frekans | Hibrit Alder Lake: 4 P-çekirdek (4,5 GHz'e kadar, SMT) + 8 E-çekirdek (3,3 GHz'e kadar) |
| Derleyiciler ve sürümleri | `gcc (Ubuntu 13.3.0-6ubuntu2~24.04.2) 13.3.0` (`olcum_calistir.sh` sunucuda `clang`'ı da otomatik çalıştırır) |
| Derleme bayrakları | `-O3 -march=native -fopenmp -Wall -Wextra -lm` |
| `OMP_PLACES` / `OMP_PROC_BIND` | Varsayılan `cores` / `close` (İ5 ekseninde tüm 4 bileşim test edildi) |
| Tekrar sayısı / raporlanan istatistik | `ortak/bench.h`: 1 ısınma + 5 tekrar, medyan süre (`sonuc/olcumler.csv`) |

## 4. Süre ve hızlanma

**Tablo 2a. Süre (s), girdi: `G1-ffi.lcb`, derleyici: `gcc-13.3`**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 10,310 | 12,129 | 12,193 | 12,024 | 7,195 |
| 2 | — | 5,651 | 5,856 | 5,783 | 3,379 |
| 4 | — | 2,834 | 2,954 | 2,892 | 1,698 |
| 8 (`P_fiz`) | — | 1,936 | 1,919 | 1,908 | 1,237 |
| 16 (`P_mant`) | — | 1,108 | 1,118 | 1,227 | 0,810 |

**Tablo 2b. Süre (s), girdi: `G2-karisik.lcb`, derleyici: `gcc-13.3`**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 16,683 | 15,400 | 15,356 | 15,541 | 13,725 |
| 2 | — | 13,046 | 9,679 | 7,683 | 6,674 |
| 4 | — | 8,324 | 7,524 | 4,246 | 3,400 |
| 8 (`P_fiz`) | — | 7,814 | 7,882 | 3,075 | 2,457 |
| 16 (`P_mant`) | — | 7,948 | 7,965 | 2,186 | 1,460 |

**Tablo 2c. Süre (s), girdi: `G3-uzun.lcb`, derleyici: `gcc-13.3`**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 8,580 | 7,756 | 7,955 | 7,547 | 7,139 |
| 2 | — | 7,703 | 7,785 | 3,780 | 3,379 |
| 4 | — | 7,718 | 8,045 | 2,064 | 1,704 |
| 8 (`P_fiz`) | — | 7,734 | 7,756 | 1,479 | 1,256 |
| 16 (`P_mant`) | — | 7,839 | 7,884 | 0,991 | 0,738 |

**Tablo 3. Hızlanma `S = T_seri / T_p` ve verim `E = S / p`, `p = P_fiz = 8`**

| Girdi | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji: S | Son strateji: E |
|---|---|---|---|---|---|---|
| G1-ffi | 5,37 | 0,67 | 5,40 | 0,68 | 8,33 | 1,04 |
| G2-karisik | 2,12 | 0,26 | 5,42 | 0,68 | 6,79 | 0,85 |
| G3-uzun | 1,11 | 0,14 | 5,80 | 0,73 | 6,83 | 0,85 |

**Tablo 4. Verim hızı, `p = P_fiz = 8`, son strateji.** Katlama hızı = `Σ (n_kullanilan × n_periyot) / süre`.

| Girdi | yıldız/s | katlama hızı (`10⁹` nokta·periyot/s) |
|---|---|---|
| G1-ffi | 51,72 | 1,07 |
| G2-karisik | 3,26 | 2,09 |
| G3-uzun | 0,80 | 2,24 |

**Tablo 5. Karp–Flatt deneysel seri payı `e = (1/S − 1/p) / (1 − 1/p)`**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | -0,200 | -0,119 | -0,137 |
| 4 | -0,062 | -0,013 | -0,060 |
| 8 (`P_fiz`) | 0,025 | 0,054 | 0,008 |

**Tablo 6. Schedule ve strateji karşılaştırması, `p = P_fiz = 8`, süre (s)**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | 1,936 | 7,814 | 7,734 |
| Dış, `dynamic,1` | 1,919 | 7,882 | 7,756 |
| Dış, `guided` | 1,958 | 7,854 | 7,693 |
| Dış, LPT + `dynamic,1` (İ2) | 1,863 | 7,984 | 8,144 |
| İç, chunk = 64 | 1,908 | 3,075 | 1,479 |
| İç içe `ic_ice_z4` (Z4 alt.) | 1,247 | 2,318 | 1,253 |
| Task + taskloop (Z4, `SIMD=0`) | 1,957 | 2,421 | 1,262 |
| Task + taskloop + `simd` (İ1) | 1,237 | 2,457 | 1,256 |

![Şekil 1: OpenMP hızlanma karşılaştırması](sekil/hizlanma_grup15.png)

![Şekil 2: Strateji karşılaştırması ve Karp–Flatt analizi](sekil/strateji_kf_grup15.png)

**Araştırma eksenleri ve yorum:**
1. **Girdi duyarlılığı:** Dış döngü yalnızca `G1-ffi`'de verimli ölçeklenirken `G2-karisik`'te `S = 2,12`'de, `G3-uzun`'da `S = 1,11`'de tıkanmaktadır. İç paralellik `G3-uzun`'da güçlüdür ancak `G2-karisik`'te küçük yıldızlarda bariyer ek yükü ve seri detrend nedeniyle `3,075 s`'de kalmaktadır. Uyarlamalı `taskloop_z4` tüm girdilerde tutarlı biçimde en iyi genel profili vererek `p = 16`'da `11,4×–12,7×` hızlanmaya ulaşmaktadır.
2. **Model ile açıklama (Amdahl & Karp–Flatt):** `p = 1`'de `taskloop_z4`'ün `bls_seri`'den hızlı olması (`7,195 s` vs `10,310 s`, `G1-ffi`) `dt` ön-hesaplama, `int C` ve bölmesiz AVX2 SIMD'nin tek-çekirdek kazancından kaynaklanmaktadır; bu nedenle `p = 2, 4`'te `S > p` ve negatif Karp–Flatt `e` gözlenmektedir. `p = 4 → 8` geçişinde `e`'nin artması, `i5-12500H`'deki 4 hızlı P-çekirdekten sonra işin daha yavaş E-çekirdeklere taşmasıyla açıklanır. `G3-uzun`'da paralel detrend (İ4) seri payını `e = 0,054`'ten **`e = 0,008`**'e indirerek Amdahl darboğazını büyük ölçüde ortadan kaldırmıştır.
3. **Donanım topolojisi (İ5):** `G2-karisik`'te `p = 8` için `OMP_PLACES` / `OMP_PROC_BIND` süreleri şöyledir: `cores/close` = `2,457 s`, `cores/spread` = `2,446 s`, `threads/spread` = `2,426 s`, **`threads/close` = `2,365 s`**. `threads/close` ayarının %3,7 daha hızlı olması, 8 iş parçacığının daha yavaş E-çekirdekler yerine 4 hızlı P-çekirdeğin SMT kanallarına sıkıca yerleşmesinden kaynaklanmaktadır.

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (`D-dogrulama`, `SDE ≥ 7`, `p = P_fiz = 8`)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), `p = P_fiz` |
|---|---|---|---|---|---|---|
| Seri referans | 12/27 (0,44) | 31/36 (0,86) | 52/61 (0,85) | 95/124 (0,77) | 1/70 (0,014) | — |
| Paralel (son strateji) | 12/27 (0,44) | 31/36 (0,86) | 52/61 (0,85) | 95/124 (0,77) | 1/70 (0,014) | 31,10 |
| Paralel + `--onbin 10` (İ3) | 12/27 (0,44) | 31/36 (0,86) | 52/61 (0,85) | 95/124 (0,77) | 1/70 (0,014) | 12,98 |

`sonuc/olcumler.csv` içindeki 81 ölçümün tamamı seri referansla `dogru = 1` uyumu sağlamıştır (`G1`: 64/64, `G2`: 8/8, `G3`: 1/1). `D-dogrulama` kümesinde paralel sürüm seri sürümle birebir aynı geri bulma oranını (%76,6; yalnız `gezegen` senaryosunda %85, `aktif_gezegen` senaryosunda %39) ve 27/27 örten çift yakalama oranını vermiştir. `--onbin 10` seçeneği (İ3) süreyi `31,10 s`'den `12,98 s`'ye (**2,40×** ek algoritmik hızlanma) indirmiş; faz kutusu genişliği zaten 15 dakika olduğu için 10 dakikalık ön binleme geri bulma oranında hiç kayba yol açmamıştır.

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | Grup 15 / sentetik (1700'ün 1/17'si) | Grup 15 / Sektör 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | 100 / 100 / 0 | 718 / 718 / 0 |
| Toplam nokta sayısı | 1.525.111 | 11.184.744 |
| Süre (s), `p = P_fiz = 8` | 18,42 | 67,57 (`10,63 yıldız/s`) |
| Güçlü aday sayısı | 55 | 78 |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | 36 / 42 (%85,7) | 20 / 26 (%76,9) |
| `yanlis_pozitif_adayi` / `incelenecek` | 10 / 15 | 45 / 17 |

**Tablo 9. İnceleme formları özeti (`inceleme/TIC_*.md`, 17 aday)**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı |
|---|---|---|---|---|---|
| 156115723 | 2,5044 | 1634,8 | 8,22 | yok | Gezegen adayı |
| 388128308 | 1,1939 | 2041,8 | 9,35 | yok | Gezegen adayı |
| 134549022 | 11,5318 | 13569,0 | 8,93 | yok | Örten çift yıldız |
| 271799457 | 1,9086 | 13387,7 | 7,45 | yok | Örten çift yıldız |
| 145762697 | 4,5367 | 7038,4 | 7,79 | yok | Belirsiz |
| 122798370 | 12,0262 | 1067,7 | 7,54 | yok | Aletsel sistematik |
| 19521505 | 11,9979 | 14245,2 | 9,36 | yok | Aletsel sistematik |
| 238156722 | 11,9028 | 4986,6 | 8,53 | yok | Aletsel sistematik |
| 278684936 | 11,9034 | 14041,0 | 7,46 | yok | Aletsel sistematik |
| 294162230 | 11,9939 | 6647,8 | 9,24 | yok | Aletsel sistematik |
| 127752624 | 0,6185 | 2126,3 | 8,42 | yok | Yıldız değişkenliği |
| 140958120 | 0,6166 | 2953,8 | 8,03 | yok | Yıldız değişkenliği |
| 141509420 | 0,8323 | 4574,4 | 7,91 | yok | Yıldız değişkenliği |
| 142844055 | 0,6873 | 2434,4 | 8,22 | yok | Yıldız değişkenliği |
| 150357935 | 0,6467 | 344,6 | 8,13 | yok | Yıldız değişkenliği |
| 183357243 | 0,5586 | 513,1 | 9,81 | yok | Yıldız değişkenliği |
| 278269065 | 0,5382 | 4541,3 | 7,10 | yok | Yıldız değişkenliği / gürültü |

Sektör 61 Grup 15 diliminde (718 yıldız) `lcb.py --adim 20` örneklem denetimi seri referansla **36/36** (`dogru = 1`) uyumlu çıkmış, bilinen 26 TOI'den 20'si (%76,9) geri bulunmuştur (`bilinen_toi = 21`, `yanlis_pozitif_adayi = 45`, `incelenecek = 17`, `zayif = 635`). İncelenen 17 adayın **2'si** gezegen adayı olarak öne çıkmaktadır: **TIC 156115723** (8 temiz geçiş, %0,16 derinlik, 3,0 saat süre ≈ beklenen 2,5 saat, tek/çift uyumlu, ikincil yok) ve **TIC 388128308** (18 geçiş, SDE 9,35, %0,20 derinlik, ikincil yok). **TIC 134549022** ve **TIC 271799457** net ancak keskin V biçimli ~%2 taban derinlikli sıyırma örten çift profili sergilemektedir. **TIC 145762697** geniş V biçimi ve beklenen 3,0 saati aşan 4,5 saatlik süresi nedeniyle belirsiz bırakılmıştır. Kalan 12 adayın 5'i Sektör 61'in orta veri boşluğu (~2976 BTJD) ile sektör uçlarına denk gelen ~11,9–12,0 g aletsel rampaları (`çift = nan`), 6'sı kısa periyotlu sinüzoidal zonklama/aktif yıldız değişkenliği (`TIC 142844055`'te +200.000 ppm parlama mevcuttur), 1'i aşırı gürültülü yanlış alarmdır.

*Veri atfı:* Bu çalışma NASA'nın TESS görevi SPOC 2 dakikalık ışık eğrilerini (MAST, `doi:10.17909/t9-nmc8-f686`; Ricker vd., 2015; Jenkins vd., 2016) ve ExoFOP-TESS (`doi:10.26134/ExoFOP5`) kataloğunu kullanmaktadır.

## 7. Tartışma

- **Ortam ve yürütme deneyimi:** Kurulum sırasında WSL2'de varsayılan kabuğun Docker Desktop kabuğuna yönlenmesi ve `numpy`/`matplotlib` paketlerinin eksikliği giderilmiş; depo dosya izni ve G/Ç hızı sorunları nedeniyle Windows NTFS yerine Ubuntu ana dizinine (`~/`) taşınmıştır. `D-dogrulama` üzerinde seri BLS koşumu tek çekirdekte uzun sürdüğü için yerel doğrulama paralel kodla yürütülmüş, ortak ders sunucusunda `gcc` ve `clang` ölçümlerinin tek komutla tekrarlanabilmesi için `kod/olcum_calistir.sh` hazırlanmıştır.
- **Kaçırılan sinyallerin değerlendirilmesi:** Sentetik `D-dogrulama` kümesinde yalnızca `gezegen` senaryosunda geri bulma `%85` iken güçlü leke dönmesi içeren `aktif_gezegen` senaryosunda `%39`'a düşmektedir; `0,75` günlük kayan medyan detrend penceresi hızlı yıldız değişkenliğini tam bastıramadığında geçiş çukuru gürültü içinde kalabilmektedir. Benzer biçimde Sektör 61 diliminde bilinen 26 TOI'den 6'sının kaçırılması, düşük S/N'li sığ geçişler, aktif/değişken yıldızlar ve çok gezegenli sistemlerle açıklanmaktadır.
- **Görsel inceleme ve yanlış pozitif analizi:** Otomatik bayraklardan geçen 17 adayın görsel incelemesinde (`Tablo 9`) 5 adayın Sektör 61 orta veri boşluğu (`~2976 BTJD`) ve kenar rampalarına denk gelen `~11,9–12,0 g` aletsel sistematiklerden, 6 adayın ise `0,53–0,83 g` aralığındaki yıldız değişkenliği ve parlamalardan kaynaklandığı görülmüştür. Bu sonuç, yüksek SDE değerinin tek başına yeterli olmadığını ve inceleme formlarının gerçek aday ayrımında kritik rol oynadığını doğrulamaktadır.
- **Ölçekleme ve hibrit çekirdek etkisi:** `i5-12500H`'deki hibrit 4P + 8E çekirdek yapısı `p = 4 → 8` geçişinde Karp–Flatt seri payının (`e`) yükselmesine yol açmış, `OMP_PLACES=threads` ve `OMP_PROC_BIND=close` ayarıyla iş parçacıklarının hızlı P-çekirdeklerde tutulması `G2-karisik`'te ek `%3,7` süre kazancı sağlamıştır.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no: ilk 2 ve son 3 hane, ör. 23\*\*\*490) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| Selman (24\*\*\*135) | Z2, Z3, Z4, İ1, İ4 | İndirme, prova, inceleme formları; Tablo 1–9, `kod/bls_paralel.c` ve grafikler |
| Ahmet (23\*\*\*531) | Z1, İ5 | İnceleme doğrulaması; Tablo 1, 3, 5, 7, 8, 9 |
| Mücahit (23\*\*\*163) | İ2, İ3 | İnceleme doğrulaması, rapor tartışma ve tutarlılık denetimi; Tablo 1, 3, 5, 7, 8, 9 |

## 9. Hazır kod ve yapay zekâ beyanı

Tablo 1-3-5 için deney föylerinden yardım alınmıştır. Tablo 2 ve 6 hem föy hem yapay zeka yardımı ile oluşturulmuştur. Tablo 4-7-8-9 için yapay zekadan yardım alınmıştır.
