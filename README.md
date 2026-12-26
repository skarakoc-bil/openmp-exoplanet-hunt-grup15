# OpenMP ile Ötegezegen Avı: TESS Işık Eğrilerinde Geçiş Araması (Box Least Squares)

| | |
|---|---|
| **Anahtar OpenMP yapıları** | `parallel for` + `schedule(dynamic)`, thread-özel tamponlar, `reduction`, `declare reduction`, iç içe paralellik ya da `task` + `taskloop`, `simd` |
| **Temel ölçüt** | Süre (s), hızlanma, yıldız/s; geri bulma oranı |
| **Ortak ürün** | Sınıfın TESS aday kataloğu, bilinen TOI listesiyle çapraz eşleştirme, inceleme formları |
| **Ortak kurallar** | [Ölçüm kuralları](OLCUM_KURALLARI.md) |

## 0. Hiç bilmeyenler için: beş dakikada geçiş yöntemi

Bu ödev için astronomi bilgisi gerekmemektedir. Aşağıdaki bilgiler yeterlidir.

**Uzak bir yıldızın gezegeninin görülmesi.** Gezegen doğrudan görülememektedir. Gezegen çok küçük ve çok sönüktür, yıldızın ışığı içinde kaybolmaktadır. Ama gezegenin yörüngesi Dünya'dan bakış doğrultusuna denk geliyorsa gezegen her turda yıldızın önünden geçmekte ve ışığının küçük bir bölümünü bir süre kesmektedir. Uzaktaki bir sokak lambasının önünden bir sineğin geçtiği düşünülebilir: sinek görülmemektedir, ama lamba bir anlığına çok az kararmaktadır. Gezegenin yıldızın önünden geçerken ışığı kısa süre azaltmasına **geçiş** (transit) denilmektedir.

![Animasyon 1: geçiş](sekil/gecis.gif)

*Animasyon 1. Geçiş. Üstte yıldızın büyütülmüş çizimi, altta teleskobun ölçtüğü toplam ışık yer almaktadır. Gezegen yıldızın diskine girdiğinde ışık azalmakta, diskten çıktığında eski düzeyine dönmektedir. Yıldızın kenarları ortasından daha sönük olduğu için çukurun kenarları yuvarlaktır. Gösterim amacıyla gezegen büyütülmüştür (%6); gerçek gezegenlerde azalma %0,01–1 arasındadır.*

**Kararmanın büyüklüğü.** Jüpiter büyüklüğündeki bir gezegen yıldızın ışığını yaklaşık %1, Dünya büyüklüğündeki bir gezegen yaklaşık %0,01 azaltmaktadır. Kararma birkaç saat sürmekte ve gezegenin "yılı" (yörünge periyodu) dolunca aynen yinelenmektedir. Bu ödevde aranan periyotlar 0,5 ile 13 gün arasıdır.

**Verinin kaynağı.** NASA'nın TESS uydusu gökyüzünü parça parça taramaktadır. Her parçaya (**sektör**) yaklaşık 27 gün bakmakta ve seçilmiş binlerce yıldızın parlaklığını 2 dakikada bir ölçmektedir. Bir yıldızın zamana karşı parlaklık listesine **ışık eğrisi** denilmektedir. Bu ödevde yalnızca ışık eğrileri kullanılmaktadır: her yıldız için yaklaşık 15.000 satırlık `(zaman, parlaklık)` listesi. Görüntü (fotoğraf) bulunmamaktadır.

**Geçişlerin gözle bulunamaması.** Şekil 0'da gerçek TESS verisinden üç yıldız yer almaktadır. (a)'daki büyük gezegenin geçişleri ham veride bile görülmektedir. (b)'deki küçük gezegenin geçişleri gürültünün ve yıldızın kendi dalgalanmasının içinde kaybolmaktadır. Bu geçişleri ham veriye bakarak bulmak mümkün değildir.

![Gerçek TESS verisi](sekil/gercek_veri.png)

*Şekil 0. Gerçek TESS verisi (sektör 61). Sol: ham ışık eğrisi; gri noktalar 2 dakikalık ölçümler, siyah noktalar 30 dakikalık ortalamalar. Sağ: aynı veri, bulunan periyotla katlanmış. (a) Büyük gezegen: geçişler gözle de görülmektedir. (b) Küçük gezegen: ham veride görünmemektedir, katlandığında kutu biçimli düşüş açıkça çıkmaktadır. (c) Gezegeni olmayan yıldız: katlanmış eğride yalnızca gürültü vardır. (a) ve (b) satırlarındaki periyotlar bu ödevin seri koduyla bulunmuştur; katalog değerleriyle binde bir duyarlıkta aynıdır.*

**Katlama hilesi.** Periyodun bilindiği varsayılsın, örneğin 6,27 gün. Işık eğrisi 6,27 günlük parçalara kesilip parçalar üst üste konduğunda tüm geçişler aynı yere düşmekte ve birbirini güçlendirmektedir; gürültü ise rastgele olduğu için ortalamada sönmektedir. Bu işleme **katlama** denilmektedir. Şekil 0'ın sağ sütununda her yıldızın katlanmış eğrisi gösterilmektedir; katlamanın adım adım nasıl yapıldığı ise Animasyon 2'de izlenmektedir.

![Animasyon 2: katlama](sekil/katlama.gif)

*Animasyon 2. Katlama, gerçek TESS verisi (π Mensae c, sektör 61). Üstte ışık eğrisi 6,27 günlük parçalara ayrılmaktadır; ham veride geçişler gürültü içinde seçilememektedir. Altta parçalar tek tek üst üste konmakta ve siyah çizgi ortalamayı göstermektedir. Her yeni parçayla binde 0,3'lük çukur daha belirgin hâle gelmektedir.*

**Periyot bilinmediğinde.** Tüm olası periyotlar denenmektedir. Box Least Squares (**BLS**) algoritması bu periyot denemelerini yapmaktadır:

1. 0,5 ile 13 gün arasında yaklaşık 17.000 deneme periyodu seçilmektedir.
2. Her deneme periyodunda ışık eğrisi katlanmaktadır.
3. Katlanmış eğride "kutu biçimli bir çukur" aranmaktadır: her olası başlangıç noktası ve her olası süre (1–6 saat) denenmektedir.
4. Her periyotta bulunan en iyi çukurun ne kadar belirgin olduğu bir puanla ifade edilmektedir.
5. En yüksek puanlı periyot, o yıldız için aday periyottur. Bu puanın diğer periyotların puanlarından ne kadar ayrıştığı **SDE** (sinyal algılama verimi) ile ölçülmektedir; SDE büyüdükçe sinyal daha güvenilirdir. Bu ödevde SDE ≥ 7 olan sinyaller "aday" sayılmaktadır.

Doğru periyotta tüm geçişler üst üste gelmekte ve derin bir çukur oluşmaktadır. Yanlış periyotta ise geçişler faz boyunca dağılmakta ve çukur kaybolmaktadır.

![Animasyon 3: BLS taraması](sekil/bls_tarama.gif)

*Animasyon 3. BLS taraması, aynı gerçek veri. Üstte o anki deneme periyoduyla katlanmış eğri, altta o ana kadar denenen periyotların puanları yer almaktadır. Yanlış periyotlarda geçişler fazın farklı yerlerine dağılmaktadır. 6,27 günde tüm geçişler sıfır fazında üst üste gelmekte ve puan grafiğinde en yüksek tepe oluşmaktadır. Daha küçük tepeler, gerçek periyodun kesirlerinde ve katlarında (harmoniklerde) ortaya çıkan yan etkilerdir. Gösterimde 1–10 gün aralığı ve hazır bir BLS uygulaması (`astropy`) kullanılmıştır; ödevdeki kodda aynı tarama 0,5–13 gün aralığında yapılmaktadır.*

**Bilgisayar mühendisliğinin payı: iş yükü.** Bir yıldız için yaklaşık 17.000 periyot × 15.000 nokta, yani yüz milyonlarca işlem gerekmektedir. Bir sektörde 12.000'den fazla yıldız bulunmaktadır. Tüm sektörün seri kodla bir dizüstü bilgisayarda işlenmesi yaklaşık 8 saat sürmektedir. Ödevde bu kodun OpenMP ile çok çekirdekli çalışacak biçimde paralelleştirilmesi beklenmektedir. Astronomi kısmı hazırdır; algoritmanın seri hâli `kod/bls_seri.c` içindedir ve doğru çalışmaktadır.

**Sınıf olarak elde edilecek sonuç.** Her grup, sektörün farklı bir dilimini (yaklaşık 720 yıldız) işlemekle yükümlüdür. Grupların sonuçları tek bir aday listesinde birleştirilmekte ve bilinen adaylarla karşılaştırılmaktadır. Bilinen listede olmayan, güçlü ve hatalı ölçüm belirtisi göstermeyen bir sinyal, şimdiye kadar fark edilmemiş bir gezegen adayı olabilir. Yeni bir gezegen adayının bulunması sık rastlanan bir sonuç değildir; yeni bir aday bulunursa bu aday ek denetimlerden geçirilmekte ve gerekirse uygun kanala bildirilmektedir (bkz. §7).

**Sözlük**

| Terim | Anlamı |
|---|---|
| Geçiş (transit) | Gezegenin yıldızın önünden geçerken ışığı kısa süre azaltması |
| Işık eğrisi | Bir yıldızın zamana karşı parlaklık ölçümleri |
| Periyot | Gezegenin bir tam turu, yani iki geçiş arasındaki süre (gün) |
| Derinlik | Geçiş sırasındaki parlaklık düşüşü; ppm = milyonda bir, ‰ = binde bir |
| Katlama | Işık eğrisini periyot uzunluğunda parçalara kesip üst üste koymak |
| BLS | Box Least Squares: tüm deneme periyotlarında kutu biçimli çukur arayan algoritma |
| SDE | Sinyalin, diğer periyotların puanlarına göre ne kadar sıyrıldığı; ≥ 7 ise aday |
| TESS | NASA'nın 2018'den beri çalışan gezegen arama uydusu |
| Sektör | TESS'in 27 gün boyunca baktığı gök parçası; her sektör bir numara taşımaktadır |
| TIC | TESS Input Catalog: her yıldızın kimlik numarası (TIC 261136679 gibi) |
| TOI | TESS Object of Interest: TESS ekibinin bulduğu bilinen aday listesi |
| BTJD | Zaman birimi: gün cinsinden, TESS'e göre kaydırılmış Julian tarihi |
| Detrend | Yıldızın yavaş dalgalanmasını (şekil (b)'deki dalga) silip yalnızca kısa düşüşleri bırakmak |
| Yanlış pozitif | Gezegen olmayan ama gezegene benzeyen sinyal: örten çift yıldız, uydudan kaynaklı hata vb. |

Bundan sonraki bölümlerde aynı konu teknik dille ve formüllerle anlatılmaktadır.

## 1. Neden bu problem

Bir gezegen yıldızının önünden geçerken yıldızın parlaklığını kısa bir süre için az miktarda düşürmektedir. Jüpiter boyutlu bir gezegen Güneş benzeri bir yıldızda yaklaşık %1, Dünya boyutlu bir gezegen ise yaklaşık %0,01'lik bir düşüşe yol açmaktadır. Geçiş birkaç saat sürmekte ve gezegenin her yörünge turunda yinelenmektedir. NASA'nın TESS uydusu (Transiting Exoplanet Survey Satellite) 2018'den bu yana gökyüzünü yaklaşık 27 günlük "sektörler" hâlinde taramaktadır. Seçilmiş on binlerce yıldızın parlaklığını 2 dakikada bir, görüş alanındaki tüm yıldızları ise tam çerçeve görüntülerinde (FFI) 10 dakika ile 3 dakika 20 saniye aralıklarla ölçmektedir (ilk iki yılda 30 dakika). Bu ölçümlerden elde edilen zaman serilerine *ışık eğrisi* denilmektedir. Bu ışık eğrileri MAST arşivinde herkese açıktır. TESS ekibi bu verilerden binlerce "TESS ilgi nesnesi" (TOI) adayı çıkarmıştır. Adayların bir bölümü sonradan gezegen olarak doğrulanmıştır.

Resmî boru hatları her sinyali yakalayamamaktadır. Gürültülü yıldızlarda, veri boşluğuna denk gelen geçişlerde ya da eşik değerinin hemen altında kalan sinyallerde aday gözden kaçabilir. Planet Hunters TESS gibi gönüllü projeler bu tür gözden kaçmış adaylar bulmuştur. Bu adaylar ExoFOP-TESS'e "topluluk TOI'si" (CTOI) olarak bildirilebilir. Geçiş aramasının temel aracı Box Least Squares (BLS) algoritmasıdır (Kovács, Zucker ve Mazeh, 2002). BLS'de her yıldızın ışık eğrisi on binlerce deneme periyodunda katlanmakta ve kutu biçimli bir düşüş aranmaktadır. Hesap yükü yıldız sayısı × periyot sayısı × nokta sayısı ile büyümektedir. Bir sektörün yalnızca 2 dakikalık hedeflerinin işlenmesi bile tek çekirdekte saatler sürmektedir. Ayrıca yıldızların ışık eğrisi uzunlukları birbirinden çok farklıdır. Bu nedenle problem, OpenMP'de iş bölüşümü, yük dengesi ve iç içe paralellik kararlarının gerçek veri üzerinde çalışılması için uygundur.

## 2. Problem ve algoritma

Girdi: her yıldız için zaman `t[i]` (BTJD, gün) ve normalize akı `f[i]` dizileri, `i = 0..n-1`. Çıktı: her yıldız için en güçlü periyodik kutu sinyali (periyot, geçiş ortası, süre, derinlik) ve bu sinyalin anlamlılığı (SDE, S/N).

```
1) Detrend (kayan medyan, pencere W = 0,75 g):
     x[i] = f[i] / medyan{ f[j] : |t[j] - t[i]| <= W/2 } - 1
     x[i] > 4 * 1,4826 * MAD olan noktalar (parlama) atılır, x'in ortalaması sıfırlanır.  N = kalan nokta sayısı

2) Periyot ızgarası (geometrik frekans):
     f_k = f_min * (1 + eps)^k,  eps = Δ / (2T),  Δ = faz kutusu (15 dk),  T = taban (t[N-1] - t[0])
     P_k = 1 / f_k,  0,5 g <= P_k <= min(13 g, T/2)
     Tek sektör için yaklaşık 17.000, üç sektör için yaklaşık 51.000 periyot.

3) Her P için katlama ve kutu araması:
     nb   = ceil(P / Δ)
     b[i] = floor( frac((t[i] - t[0]) / P) * P / Δ )             faz kutusu
     S[b] = Σ x[i],  C[b] = nokta sayısı  (b[i] = b olanlar üzerinden)
     Başlangıç kutusu j ve süre k kutu (1; 1,5; 2; 3; 4,5; 6 saat; k <= 0,15 nb) için:
       s = Σ_{b=j}^{j+k-1} S[b mod nb],   r = Σ C[b mod nb]      (önek toplamıyla O(1))
     SR(P)^2 = max_{j,k; s<0; r>=3}  s^2 / (r (N - r))

4) Spektrum düzeltme ve aday:
     SR'(P_k) = SR(P_k) - medyan{ SR(P_k') : |k' - k| <= 250 }   (her 16 frekansta bir hesaplanıp aradeğerlenir)
     k* = argmax SR'  (eşitlikte küçük k)
     SDE = (SR'(k*) - ort SR') / std SR'
     derinlik δ = ort(x, geçiş dışı) - ort(x, geçiş içi),   S/N = δ / σ_dış * sqrt(n_iç)
     tek/çift geçiş derinlikleri, faz 0,5 derinliği (ikincil tutulma), gözlenen geçiş sayısı
```

`s^2 / (r (N - r))` ifadesi, Kovács vd. (2002) tanımındaki `s^2 / (r (1 - r))` ile eşittir (eşit ağırlık `w_i = 1/N`). Bir yıldızın maliyeti yaklaşık `n_periyot × (N + 6 nb)` işlemdir. Uzun ve sık örneklenmiş bir ışık eğrisi, kısa bir FFI eğrisinden 100 kat daha pahalı olabilir.

![Şekil 1](sekil/otegezegen_1.png)

*Şekil 1. (a) BLS'nin bir periyottaki işi: ışık eğrisi P ile katlanmakta, faz kutularında toplanmakta, (j, k) kutu penceresi taranmaktadır. Periyot başına en iyi değer SR(P) spektrumunu oluşturmaktadır. (b) Paralellik düzeyleri: yıldızlar (dış), bir yıldızın periyot ızgarası (iç), noktalar ve kutular (`simd`). argmax ve SDE toplamları birer indirgemedir. (c) Yük dengesi: tek bir uzun yıldız varsa yalnızca dış döngüyü paralelleştirmek, `dynamic` schedule ile bile, toplam süreyi o yıldızın süresinin altına indirememektedir. Periyot blokları görev olarak dağıtıldığında boştaki thread'ler uzun yıldızın işini paylaşabilmektedir.*

## 3. Seri referans kod

Klasör: `kod/`

| Dosya | İşlev |
|---|---|
| `bls_seri.c` | Seri referans: paket okuma, detrend, BLS, aday özellikleri, CSV çıktı, `bench.h` ile ölçüm, referansla karşılaştırma |
| `lcb.py` | `.lcb` paket biçimi (okuma/yazma); `python3 lcb.py paket.lcb --adim 20 -o ornek.lcb` ile alt küme |
| `csv2lcb.py` | CSV ↔ `.lcb` dönüştürücü |
| `sentetik_uret.py` | Enjekte edilmiş geçişli sentetik ışık eğrileri (deterministik, grup dilimi destekli) |
| `degerlendir.py` | Doğruluk (seri referansla), geri bulma oranı, hızlanma ve Karp–Flatt tablosu |
| `mast_indir.py` | Gerçek veri: TIC listesi, grup dilimi, MAST'tan indirme, TOI listesi |
| `katalog_birlestir.py` | Grupların adaylarını birleştirme, yanlış pozitif bayrakları, TOI eşleştirmesi |
| `inceleme_formu.py` | Güçlü ve eşleşmeyen adaylar için inceleme formu ve tanı şekli |

**Paket biçimi (`.lcb`, little-endian).** Başlık: `"TESSLCB1"` (8 bayt), `uint32` yıldız sayısı, `uint32` 0. Ardından her yıldız için `int64` TIC, `int32` sektör, `int32 n`, `float64 t[n]`, `float32 f[n]`. CSV biçimi ise `tic,sektor,zaman,aki` sütunlarından oluşmaktadır ve `csv2lcb.py` ile pakete çevrilmektedir.

**Derleme ve çalıştırma:**

```bash
cd kod
make                 # bls_seri (gcc -O3 -march=native -fopenmp, ortak/bench.h)
make veri            # sentetik girdiler: kucuk, G1-ffi, G2-karisik, G3-uzun, D-dogrulama (.lcb)
make dogrula         # küçük küme: seri çalıştır + geri bulma özeti
make ref             # G1, G2, G3 için seri referans çıktıları (*_seri.csv)

./bls_seri -i G2-karisik.lcb -o adaylar.csv                       # tek koşu, süre stderr'e
./bls_seri -i G2-karisik.lcb -o adaylar.csv --olc                 # bench.h: 1 ısınma + 5 tekrar, CSV kaydı
./bls_seri -i G2-karisik.lcb -o adaylar.csv --ref G2-karisik_seri.csv   # dogru sütunu için karşılaştırma
```

Seri ölçüm `OMP_NUM_THREADS=1` ile alınmaktadır (bench.h `p` sütununa `omp_get_max_threads()` yazmaktadır). `--olc` seçeneğiyle sonuç, `BENCH_CSV` ortam değişkeninde belirtilen dosyaya eklenmektedir (varsayılan `sonuc/olcumler.csv`; klasör önceden oluşturulmalıdır).

Diğer seçenekler: `--pmin`, `--pmax` (gün), `--kutu` (dk), `--detrend` (gün), `--onbin` (dk, önceden binleme). Ölçülen bölge yalnızca hesaplamadır (detrend + BLS + aday özellikleri). Dosya okuma ve yazma ölçüme girmemektedir. Çıktı CSV sütunları: `tic, sektor, n, n_kullanilan, n_periyot, periyot_g, t0_btjd, sure_saat, derinlik_ppm, snr, sde, sr, n_gecis, derinlik_tek_ppm, derinlik_cift_ppm, ikincil_ppm`.

Kodda `TODO(OpenMP)` ile işaretli yerler: yıldız döngüsü (`hepsini_isle`), periyot döngüsü ve tamponlar (`yildiz_ara`), spektrum düzeltme döngüsü, argmax/SDE indirgemesi, katlama döngüsü ve kutu tarama döngüsü (`bls_periyot`). Paralel sürüm `kod/bls_paralel.c` adıyla yazılmalı; `bench_kaydet` çağrısındaki yöntem adı `-DYONTEM_ADI=\"dis_dinamik\"` gibi bir derleme bayrağıyla verilmelidir.

## 4. Paralelleştirme görevleri

### Zorunlu adımlar (%50'lik doğruluk puanının ön koşulu)

| # | Adım | Öğrettiği kavram |
|---|---|---|
| Z1 | **Dış döngü.** Yıldız döngüsü `parallel for` ile paralelleştirilmelidir. `static`, `dynamic,1` ve `guided` schedule türleri G1 ve G2 üzerinde karşılaştırılmalıdır. | İş bölüşümü, yük dengesizliği, schedule seçimi |
| Z2 | **İç döngü.** Tek yıldızın periyot döngüsü paralelleştirilmelidir. `S`, `C` tamponları paralel bölgenin içinde, thread başına bir kez ayrılmalıdır. Kutu sayısı `nb` periyotla büyüdüğü için iterasyon maliyeti eşit değildir. Chunk boyu seçilmeli ve bu seçim gerekçelendirilmelidir. | `private` veri, paralel bölge içinde bellek ayırma, false sharing, eşit olmayan iterasyonlar |
| Z3 | **İndirgeme.** `Σ SR'` ve `Σ SR'^2` için `reduction(+:...)` kullanılmalıdır. argmax için `declare reduction` ile (değer, indeks) çifti tanımlanmalıdır. Eşitlik kuralı (eşit değerlerde küçük k'nın seçilmesi) korunmalıdır. Aksi hâlde sonuç seri sürümden farklı çıkabilir. | `reduction`, kullanıcı tanımlı indirgeme, determinizm |
| Z4 | **İç içe paralellik kararı.** G1'de dış, G3'te iç döngü yeterlidir. G2 karışıktır: 8 yıldızın biri toplam işin yaklaşık yarısıdır. Üç girdinin üçünde de iyi çalışan tek bir strateji yazılmalıdır. Seçenekler: `omp_set_max_active_levels(2)` ile iç içe `parallel for`, ya da yıldız başına `task` ve periyot blokları için `taskloop`. Seçim ölçümle gerekçelendirilmelidir. | Nested parallelism, `task`/`taskloop`, aşırı abonelik (oversubscription) |

### İleri adımlar (hız puanına ve rapora katkı)

| # | Adım | Öğrettiği kavram |
|---|---|---|
| İ1 | **`simd`.** Katlama döngüsü ikiye ayrılmalıdır: kutu indeksini `#pragma omp simd` ile hesaplayan döngü ve saçılımlı toplama döngüsü. Kutu tarama döngüsü dallanmasız yazılmalıdır. `-fopt-info-vec` çıktısı rapora eklenmelidir. | Vektörleştirme, saçılımlı yazmanın vektörleşmemesi |
| İ2 | **LPT sıralaması.** Yıldızlar tahmini maliyete (`n × T`) göre azalan sırada dağıtılmalı ve sonuç `dynamic,1` ile karşılaştırılmalıdır. | Liste zamanlaması, maliyet modeli |
| İ3 | **Önceden binleme.** `--onbin 10` ile 2 dakikalık eğriler 10 dakikalık kutulara indirilmektedir. Kazanılan süre ve D kümesindeki geri bulma oranındaki değişim birlikte raporlanmalıdır. Bu adım sonucu değiştirdiği için referans karşılaştırması `--onbin` olmadan yapılmalıdır. | Algoritmik iyileştirme ile paralel hızlanmayı ayırma |
| İ4 | **Detrend'in paralelleştirilmesi.** Kayan medyan her nokta için bağımsızdır. Yalnız iç paralellik kullanılan G3'te detrend'in seri payı Karp–Flatt ile ölçülmelidir. | Amdahl yasası, seri payı |
| İ5 | **Donanım.** `OMP_PLACES=cores/threads`, `OMP_PROC_BIND=close/spread`. Sunucuda farklı hızda çekirdekler (P/E) varsa `dynamic` ile `static` farkı bu açıdan yorumlanmalıdır. | Thread bağlama, heterojen çekirdekler |

## 5. Veri ve dilimleme

### Ölçüm ve doğruluk girdileri (tüm gruplar için aynı)

Bu girdiler `make veri` komutuyla üretilmektedir. Tohumlar sabit olduğu için her makinede aynı dosyalar elde edilmektedir.

| Kod | Komut (`sentetik_uret.py`) | Yıldız | Nokta | Amaç |
|---|---|---|---|---|
| kucuk | `--yildiz 6 --tohum 7 --kadans 10` | 6 | ~33 bin | Geliştirme, saniyeler |
| G1-ffi | `--yildiz 64 --tohum 11 --kadans 30 --sektor 1` | 64 | ~78 bin | Çok sayıda kısa yıldız: dış paralellik |
| G2-karisik | `--yildiz 8 --tohum 3` | 8 | ~146 bin | Karışık uzunluk: yük dengesi, iç içe paralellik |
| G3-uzun | `--yildiz 1 --tohum 5 --kadans 2 --sektor 3` | 1 | ~55 bin | Tek uzun yıldız: yalnızca iç paralellik etkilidir |
| D-dogrulama | `--yildiz 240 --tohum 2026` | 240 | ~3,2 milyon | Geri bulma oranı, katalog provası |

Sentetik senaryolar: `gezegen` (yamuk biçimli geçiş, hedef S/N 5–25), `sinyalsiz`, `aktif_gezegen` (güçlü leke dönmesi altında geçiş), `ortulen_cift` (birincil ve ikincil tutulma), `sistematik` (bu senaryodaki tüm yıldızlarda aynı anlarda kısa çukurlar; uydu momentum boşaltmalarını taklit etmektedir). Kadans 2, 10 ya da 30 dk, sektör sayısı 1–3'tür. Yıldızların nokta sayısı yaklaşık 1.200 ile 55.000 arasında değişmektedir. Sentetik TIC numaraları 10¹⁰'dan başlamakta ve gerçek TIC aralığının dışında kalmaktadır.

### Sınıf provası (sentetik dilim)

Gerçek veriye geçmeden önce tüm işlem hattı sentetik bir "sınıf kümesi" üzerinde denenmelidir. Her grubun dilimi, 1.700 yıldızlık kümede `sıra mod 17 = grup − 1` koşulunu sağlayan 100 yıldızdan oluşmaktadır ve her çalıştırmada aynıdır:

```bash
python3 sentetik_uret.py --yildiz 1700 --grup 07 --toplam 17 -o prova_grup07.lcb \
        --gercek prova_grup07_gercek.csv --toi prova_toi.csv
```

`prova_toi.csv` dosyası tüm gruplarda aynıdır. Enjekte edilen gezegenlerin ve örten çiftlerin yaklaşık %60'ı bu dosyada "bilinen" olarak yer almaktadır.

### Gerçek TESS verisi

Gerçek veri hazır paketler hâlinde [Deney Sonu Ödevi Veri Setleri](https://drive.google.com/drive/folders/19oTgUlT5caxayz8XfvqpnCJqI2KuR_c1?usp=drive_link) (bil.omu linki) klasöründe bulunmaktadır. MAST'tan ayrıca indirme yapılması gerekmemektedir.

1. Grubun numarası bu belgenin sonundaki [grup ve veri seti tahsisi](#grup-ve-veri-seti-tahsisi) tablosunda yer almaktadır.
2. Drive klasöründen yalnızca üç dosya indirilmelidir: grubun paketi, grubun TIC listesi ve ortak TOI listesi. Örneğin 7 numaralı grup için bu dosyalar `grup07.lcb`, `grup07_tic.txt` ve `toi.csv`'dir.
3. Dosyalar `kod/` klasörüne konmalıdır; `.gitignore` bu dosyaların depoya girmesini engellemektedir.
4. Paket paralel sürümle işlenmeli ve çıktı TOI listesiyle eşleştirilmelidir:

```bash
cd kod
python3 lcb.py grup07.lcb                       # paket özeti: yıldız ve nokta sayısı
./bls_paralel -i grup07.lcb -o ../sonuc/adaylar_grup07_s61.csv --olc
python3 katalog_birlestir.py ../sonuc/adaylar_grup07_s61.csv --toi toi.csv -o katalog_grup07.csv
```

Grupların dilimleri örtüşmemektedir. Paketlerin içeriği, kaynağı ve atıf metinleri [`VERI_KAYNAGI.md`](VERI_KAYNAGI.md) belgesinde verilmektedir; veri kullanıldığında bu atıflar yapılmalıdır.

**Verinin özellikleri (sektör 61):**

| | Değer |
|---|---|
| Kaynak | NASA TESS, sektör 61 (Ocak–Şubat 2023), SPOC 2 dakikalık ışık eğrileri |
| Kullanılan akı | PDCSAP (sistematikleri düzeltilmiş akı), yalnızca `QUALITY == 0` noktaları, medyana bölünmüş |
| Hedef sayısı | 12.211 yıldız; grup başına 718 ya da 719 yıldız |
| Paket boyutu | grup başına yaklaşık 135 MB |
| Seri BLS süresi (dizüstü, i5-1235U) | yaklaşık 2,4 s / yıldız; grup dilimi yaklaşık 30 dk |
| Sektördeki bilinen gezegenler | TOI listesinde 561 yıldız; bunların 72'si doğrulanmış ya da bilinen gezegen (CP/KP), periyodu 0,5–13 g |

Dilim kuralı şudur: TIC numaraları sayısal olarak sıralanmakta, `g` numaralı gruba `sıra mod 17 = g − 1` olan yıldızlar verilmektedir. Bu kural sayesinde gruplara düşen yük dengelenmektedir.

**Gerçek veride ilk deneme.** Ödev hazırlanırken sektör 61'den 8 bilinen gezegen ve grup 7 diliminin ilk 40 yıldızı (toplam 48 yıldız) seri BLS ile işlenmiştir. 8 gezegenin 6'sı doğru periyotla ve SDE ≥ 7 ile bulunmuştur: TOI-519, 966, 1909, 106, 1916 ve 144. TOI-560.01'in periyodu bulunmuş, ancak SDE 5,0 ile eşiğin altında kalmıştır. TOI-4504.02'de periyot bulunamamıştır. ExoFOP sütun adları `katalog_birlestir.py` tarafından değişiklik olmadan okunmuştur.

> Gerçek veride geri bulma oranı sentetik veriden düşük çıkabilir. Oranın düşük çıkması bir hata değil, araştırma sorusunun parçasıdır: işlem hattının hangi yıldız türlerinde (sönük, değişken, çok gezegenli) sinyali kaçırdığının incelenmesi beklenmektedir.

## 6. Doğruluk kontrolü ve otomatik değerlendirme

1. **Seri referansla uyum** (her ölçümde, `dogru` sütunu):
   ```bash
   ./bls_paralel -i G2-karisik.lcb -o adaylar.csv --olc --ref G2-karisik_seri.csv
   python3 degerlendir.py --aday adaylar.csv --ref G2-karisik_seri.csv
   ```
   Her yıldız için periyodun göreli farkı < 10⁻⁶ olmalıdır (iki tepenin neredeyse eşit olduğu durumda SR'nin göreli farkı < 10⁻⁶ yeterlidir). SDE'nin mutlak farkı < 10⁻³ olmalıdır. Periyot döngüsü paralelleştirildiğinde her `SR(P_k)` değeri yine aynı işlem sırasıyla hesaplanmaktadır. Bu nedenle doğru bir uygulamanın seri sürümle bit düzeyinde aynı spektrumu üretmesi gerekmektedir. Yalnızca SDE toplamlarının sırası değişebilir.
2. **Geri bulma oranı** (D kümesi, paralel kodla bir kez):
   ```bash
   python3 degerlendir.py --aday D_adaylar.csv --gercek D-dogrulama_gercek.csv
   ```
   Gezegen enjekte edilen yıldızda SDE ≥ 7 ve |P/P_gerçek − 1| < 0,005 ise geçiş "bulundu" sayılmaktadır. Sonuç S/N aralıklarına göre tablolanmaktadır. Sinyalsiz yıldızlarda SDE ≥ 7 yanlış alarmdır. Paralel sürümün oranı seri sürümünkiyle aynı olmalıdır. `--onbin` gibi algoritmik değişikliklerde fark raporlanmalıdır.
3. **Hızlanma tablosu:** `python3 degerlendir.py --olcum sonuc/olcumler.csv` her girdi, yöntem ve p için medyan süreyi, S, E ve Karp–Flatt e değerlerini yazmaktadır. `dogru = 0` olan satırlar hesaba katılmamaktadır.
4. **Dilim denetimi:** Değerlendirmede her grubun dilim paketinden her 20. yıldız alınmakta (`lcb.py --adim 20`), seri kodla çalıştırılmakta ve grubun dilim çıktısıyla `degerlendir.py --ref` ile karşılaştırılmaktadır. Ayrıca dilimdeki her TIC için çıktıda bir satır olup olmadığı kontrol edilmektedir.

Son satırdaki `OZET dogru=1 geri_bulma=… yanlis_alarm=…` notlandırma betiği tarafından okunmaktadır.

## 7. Ortak ürün

![Şekil 2](sekil/otegezegen_2.png)

*Şekil 2. Sınıf ölçeğinde akış. TIC listesi 17 dilime bölünmektedir. Her grubun dilimi paralel BLS ile işlenmektedir. Aday dosyaları tek katalogda birleştirilmekte ve TOI listesiyle eşleştirilmektedir. Güçlü, eşleşmeyen ve bayraksız adaylar, adayı bulan grup tarafından inceleme formuyla incelenmektedir. Bildirim yalnızca ek denetimlerden sonra yapılmaktadır.*

```bash
python3 katalog_birlestir.py teslim/adaylar_grup*_s61.csv --toi toi.csv -o katalog_s61.csv
python3 inceleme_formu.py --katalog katalog_s61.csv --paket grup*.lcb --durum incelenecek
```

`katalog_birlestir.py` tarafından her adaya aşağıdaki bilgiler eklenmektedir:

- **Güçlü aday:** SDE ≥ 7, S/N ≥ 7 ve en az 2 gözlenen geçiş.
- **Yanlış pozitif bayrakları:**
  - `tek_cift`: tek ve çift numaralı geçişlerin derinlikleri farklıdır. Gerçek periyodu iki katı olan bir örten çift olabilir.
  - `ikincil`: faz 0,5'te tutulma vardır.
  - `derin`: derinlik %3'ün üstündedir. Cisim gezegen için fazla büyük olabilir.
  - `ortak_periyot`: aynı periyot katalogda en az üç yıldızda bulunmuştur. Aletsel sistematik olabilir.
  - `yorunge`: periyot TESS yörüngesine (13,7 g) ya da yarısına yakındır.
- **TOI eşleşmesi:** `periyot`, `harmonik`, `ayni_yildiz` (bilinen sistemde farklı periyot; yeni bir gezegen de olabilir) ya da `yok`.
- **Durum:** `bilinen_toi`, `yanlis_pozitif_adayi`, `incelenecek` ya da `zayif`.

Katalogda ayrıca "TOI geri bulma" oranı verilmektedir. Bu oran, dilimlerdeki bilinen TOI'lerden (periyodu 0,5–13 g olanlar) kaçının periyodunun ya da harmoniğinin bulunduğunu göstermektedir. Gerçek veride sınıf hattının duyarlılığı bu oranla ölçülmektedir.

`inceleme_formu.py`, `incelenecek` durumundaki her aday için bir Markdown formu ve dört panelli bir tanı şekli üretmektedir. Şeklin panelleri şunlardır: ışık eğrisi, katlanmış eğri, tek/çift geçişler ve faz 0,5. Her grup, kendi dilimindeki adayların formlarını doldurmalıdır. Formdaki kontrol listesi en sık görülen yanlış pozitif türlerini kapsamaktadır:

- örten çift yıldız (V biçimi, tek/çift farkı, ikincil tutulma, aşırı derinlik),
- yakındaki bir örten çiftin ışığının karışması,
- aletsel sistematikler (momentum boşaltma, yörünge başı rampası, veri boşluğu kenarı),
- yıldız değişkenliği.

Grubun "gezegen adayı" dediği adaylar için merkez kayması (centroid) gibi hedef piksel düzeyindeki testler ayrıca yapılmaktadır. Bu testlerden geçen adaylar gerekirse ExoFOP-TESS'e CTOI olarak bildirilmektedir. Öğrencilerin herhangi bir platforma doğrudan bildirim yapmaması gerekmektedir.

Sınıf sonunda üç ürün elde edilmektedir:

1. Bir sektörün 2 dakikalık hedefleri için tek tip yöntemle üretilmiş aday kataloğu,
2. Bilinen TOI'lerin bu hatla geri bulunma oranı,
3. Az sayıda, incelenmiş ve belgelenmiş yeni aday (varsa).

## 8. Ortak sunucu kuralları

[Ölçüm kuralları](OLCUM_KURALLARI.md) belgesindeki kurallar (bench.h, thread sayıları, `OMP_PLACES=cores OMP_PROC_BIND=close`, iş kuyruğu, tek iş) aynen geçerlidir. Bu ödeve özgü ek kurallar:

- G1, G2 ve G3 ölçümleri iş kuyruğu üzerinden alınmalıdır. Seri ölçümün her girdi için bir kez alınması yeterlidir; toplam seri süre birkaç dakikadır.
- Grup dilimi kuyrukta paralel sürümle bir kez işlenmelidir. Seri sürüm dilimin tamamında çalıştırılmamalıdır.

## 9. Teslim ve notlandırma

### 9.1. Grup deposu (fork)

Her grup, bu depodan alınan **public bir fork** üzerinde çalışmakla yükümlüdür. Başka bir depo türü (template'ten kopya, private depo vb.) kabul edilmemektedir.

1. Depo, grup sözcüsü tarafından GitHub'daki **Fork** düğmesiyle kendi hesabına kopyalanmalıdır. Fork'a `openmp-exoplanet-hunt-grupNN` adı verilmelidir (ör. `openmp-exoplanet-hunt-grup07`).
2. Grup arkadaşları, sözcü tarafından **Settings → Collaborators** üzerinden depoya eklenmelidir.
3. Depo her üye tarafından klonlanmalı; her üyenin çalışması kendi GitHub hesabıyla commit'lenip push edilmelidir. Görev dağılımı commit geçmişinden de izlenmektedir.
4. Ana depodaki düzeltmeler duyuruyla bildirilmektedir. Grubun değiştirdiği bir dosyaya (ör. `RAPOR.md`) ait küçük düzeltmeler elle uygulanmalıdır. Fork sayfasındaki **Sync fork** düğmesi yalnızca grubun değiştirmediği dosyalardaki düzeltmeler için kullanılmalıdır. Sync fork sırasında çakışma çıkarsa **Discard commits** seçeneği seçilmemelidir; bu seçenek grubun kendi commit'lerini silmektedir.

Public bir deponun fork'u private yapılamamaktadır; bu nedenle grup depoları çalışma süresince herkese açıktır. Tüm fork'lar ana deponun **Forks** sayfasında listelenmekte; her fork'un ana depodan farkı GitHub'ın **Compare** görünümüyle izlenebilmektedir.

### 9.2. Teslim deposunun görünümü

Teslim anında grup deposu aşağıdaki düzende olmalıdır. "←" ile işaretli dosyalar grup tarafından eklenmeli ya da doldurulmalıdır; işaretsiz dosyalar ana depodan geldiği gibi bırakılmalıdır.

```
openmp-exoplanet-hunt-grupNN/            (forked from Omu-Ceng-Research/openmp-exoplanet-hunt)
├── README.md                            ödev metni (değiştirilmez)
├── RAPOR.md                          ←  şablondan doldurulan rapor
├── OLCUM_KURALLARI.md, VERI_KAYNAGI.md, LICENSE*
├── ortak/bench.h                        ölçüm düzeneği (değiştirilmez)
├── kod/
│   ├── bls_seri.c                       seri referans (değiştirilmez)
│   ├── bls_paralel.c                 ←  grubun paralel sürümü
│   ├── Makefile                      ←  bls_paralel hedefi eklenir
│   └── *.py                             yardımcı araçlar (değiştirilmez)
├── sonuc/                            ←
│   ├── olcumler.csv                     G1, G2, G3 için tüm ölçümler (bench.h)
│   ├── D_adaylar.csv                    D kümesi çıktısı (paralel)
│   ├── adaylar_grupNN_s61.csv           gerçek dilim çıktısı
│   └── prova_grupNN.csv                 sentetik sınıf provası çıktısı
├── inceleme/                         ←  grubun kendi dilimindeki adayların doldurulmuş formları
└── sekil/                            ←  ödevin şekillerine ek olarak raporda kullanılan grafikler
```

- **Rapor:** PDF olarak değil, [`RAPOR.md`](RAPOR.md) şablonu doldurularak hazırlanmalıdır. Bölüm 10'daki tablolar şablonda boş olarak yer almaktadır.
- **Veri:** Veri paketleri (`*.lcb`), MAST önbelleği ve derlenmiş programlar depoya konmamalıdır; `.gitignore` bu dosyaları zaten dışarıda bırakmaktadır.
- **Değiştirilmeyen dosyalar:** `bls_seri.c`, `bench.h` ve yardımcı araçlarda yapılan değişiklikler Compare görünümünde görülmekte ve ilgili ölçümlerin geçersiz sayılmasına yol açmaktadır.
- **Kişisel veri:** Depo public olduğundan öğrenci numaraları yalnızca ilk 2 ve son 3 hanesiyle (ör. 23\*\*\*490) yazılmalıdır.

### 9.3. Grup videosu

Her grup, çevrim içi bir toplantıda (Google Meet, Zoom vb.) 3–4 dakikalık bir video kaydetmekle yükümlüdür. Kayıt boyunca tüm üyelerin kamerası açık olmalı ve üyeler sırayla söz almalıdır. Şekil ve tablolar için ekran paylaşımı kullanılabilir. Video aşağıdaki akışla hazırlanmalıdır:

| Bölüm | Süre | İçerik |
|---|---|---|
| Tanışma | ≈ 45 sn | Her üye adını ve soyadını, teknik ilgi alanlarını ve grupta üstlendiği adımları (Z/İ) anlatmalıdır. |
| Problem | ≈ 30 sn | Geçiş yönteminin ve BLS'nin kısa özeti; problemin neden paralelleştirmeye uygun olduğu. |
| Strateji | ≈ 60 sn | Z4 kararı: seçilen strateji ve diğer stratejilerin hangi girdide neden geride kaldığı. En az bir hızlanma grafiği gösterilmelidir. |
| Sonuçlar | ≈ 45 sn | G2'de p = P_fiz hızlanması, D kümesindeki geri bulma oranı, dilimdeki güçlü aday sayısı ve bir adayın tanı şekli. |
| Kapanış | ≈ 30 sn | En çok zorlanılan nokta ve çalışmadan öğrenilenler. |

Her üye en az iki bölümde söz almalıdır; konuşma süreleri üyeler arasında yaklaşık eşit olmalıdır. Video, grup sözcüsünün bil.omu Drive alanına yüklenmeli ve paylaşım ayarı "Ondokuz Mayıs Üniversitesi içindeki bağlantıya sahip herkes" olarak yapılmalıdır. Video linki yalnızca teslim formu üzerinden gönderilmelidir. Video üyelerin görüntüsünü içerdiğinden linki public depoya ve `RAPOR.md`'ye konmamalıdır.

**İngilizce sunum yapan gruplara bonus puan verilecektir.**

### 9.4. Gönderim

Son teslim tarihinde grup sözcüsü tarafından bil.omu Google Classroom'daki teslim formu doldurulmalıdır. Formda üç bilgi istenmektedir:

1. Grup deposunun linki (ör. `github.com/kullanici/openmp-exoplanet-hunt-grup07`),
2. Teslim edilen son commit'in hash'i (ör. `a1b2c3d`),
3. Grup videosunun linki.

Değerlendirme yalnızca formda bildirilen commit üzerinden yapılmaktadır; sonraki commit'ler dikkate alınmamaktadır. Commit hash'i, GitHub'da deponun ana sayfasındaki son commit satırında ya da `git log -1 --format=%h` komutunun çıktısında görülebilmektedir.

Gruplar arasında fikir alışverişi serbesttir; başka bir gruptan alınan fikir ya da kod parçası `RAPOR.md`'nin 9. bölümünde belirtilmelidir. Savunmada her öğrenci kendi yazdığı kodu açıklayabilmelidir.

### 9.5. Notlandırma

| Bileşen | Ağırlık | Ölçüt |
|---|---|---|
| Doğruluk | %50 | G1, G2, G3'te tüm ölçümlerde `dogru = 1` (%25); D kümesinde geri bulma oranının seri sürümle aynı olması (%10); dilim çıktısının eksiksiz olması ve örneklem denetiminden geçmesi (%15) |
| Hız | %30 | G2'de p = P_fiz süresine göre sınıf içi sıra (%15); G1 ve G3'te hızlanmaların geometrik ortalamasına göre sıra (%15). Sıralamaya yalnızca doğru ölçümler dahil edilmektedir. |
| Kısa rapor | %20 | Tablolar eksiksiz; Z4 kararının ölçümle gerekçesi; inceleme formlarının özeni |

## 10. Doldurulacak tablolar

Aşağıdaki tablolar [`RAPOR.md`](RAPOR.md) şablonunda da yer almaktadır; tablolar o dosyada doldurulmalıdır.

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | |
| Çekirdek türleri (ör. P/E) ve frekans | |
| Derleyiciler ve sürümleri | |
| Derleme bayrakları | |
| `OMP_PLACES` / `OMP_PROC_BIND` | |
| Tekrar sayısı / raporlanan istatistik | |

**Tablo 2. Süre (s), girdi: ______ , derleyici: ______** (G1, G2, G3 için ayrı tablo)

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | | | | | |
| 2 | | | | | |
| 4 | | | | | |
| 8 | | | | | |
| 16 | | | | | |
| P_fiz = | | | | | |
| P_mant = | | | | | |

**Tablo 3. Hızlanma S = T_seri / T_p ve verim E = S / p, p = P_fiz**

| Girdi | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji: S | Son strateji: E |
|---|---|---|---|---|---|---|
| G1-ffi | | | | | | |
| G2-karisik | | | | | | |
| G3-uzun | | | | | | |

**Tablo 4. Verim hızı, p = P_fiz, son strateji.** "Katlama hızı" = Σ (n_kullanilan × n_periyot) / süre; çıktı CSV'sinden hesaplanmaktadır.

| Girdi | yıldız/s | katlama hızı (10⁹ nokta·periyot/s) |
|---|---|---|
| G1-ffi | | |
| G2-karisik | | |
| G3-uzun | | |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p)**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | | | |
| 4 | | | |
| 8 | | | |
| P_fiz | | | |

**Tablo 6. Schedule ve strateji karşılaştırması, p = P_fiz, süre (s)**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | | | |
| Dış, `dynamic,1` | | | |
| Dış, `guided` | | | |
| Dış, LPT + `dynamic,1` (İ2) | | | |
| İç, chunk = ____ | | | |
| İç içe / task + taskloop (Z4) | | | |
| + `simd` (İ1) | | | |

**Tablo 7. Geri bulma (D-dogrulama, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p = P_fiz |
|---|---|---|---|---|---|---|
| Seri referans | | | | | | — |
| Paralel (son strateji) | | | | | | |
| Paralel + `--onbin 10` (İ3) | | | | | | |

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | | |
| Dilimdeki TIC sayısı / indirilen / atlanan | | — |
| Toplam nokta sayısı | | |
| Süre (s), p = P_fiz | | |
| Güçlü aday sayısı | | |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | | |
| `yanlis_pozitif_adayi` / `incelenecek` | | |

**Tablo 9. İnceleme formları özeti**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı |
|---|---|---|---|---|---|
| | | | | | |
| | | | | | |

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| | | |
| | | |
| | | |

## 11. Kaynaklar

- G. Kovács, S. Zucker, T. Mazeh, "A box-fitting algorithm in the search for periodic transits," *Astronomy & Astrophysics*, 391, 369–377, 2002.
- G. R. Ricker vd., "Transiting Exoplanet Survey Satellite (TESS)," *Journal of Astronomical Telescopes, Instruments, and Systems*, 1(1), 014003, 2015.
- J. M. Jenkins vd., "The TESS science processing operations center," *Proc. SPIE* 9913, Software and Cyberinfrastructure for Astronomy IV, 2016.
- N. M. Guerrero vd., "The TESS Objects of Interest Catalog from the TESS Prime Mission," *The Astrophysical Journal Supplement Series*, 254, 39, 2021.
- C. X. Huang vd., "Photometry of 10 Million Stars from the First Two Years of TESS Full Frame Images: Part I," *Research Notes of the AAS*, 4, 204, 2020. (QLP)
- A. Ofir, "Optimizing the search for transiting planets in long time series," *Astronomy & Astrophysics*, 561, A138, 2014. (Periyot ızgarası)
- M. Hippke, R. Heller, "Optimized transit detection algorithm to search for periodic transits of small planets," *Astronomy & Astrophysics*, 623, A39, 2019. (TLS; SDE tanımı ve karşılaştırma)
- J. D. Twicken vd., "Kepler Data Validation I — Architecture, Diagnostic Tests, and Data Products for Vetting Transiting Planet Candidates," *Publications of the Astronomical Society of the Pacific*, 130, 064502, 2018. (Tek/çift ve ikincil tutulma testleri)
- N. L. Eisner vd., "Planet Hunters TESS II: findings from the first two years of TESS," *Monthly Notices of the Royal Astronomical Society*, 501, 4669–4690, 2021.
- Lightkurve Collaboration, "Lightkurve: Kepler and TESS time series analysis in Python," Astrophysics Source Code Library, ascl:1812.013, 2018.
- OpenMP Architecture Review Board, *OpenMP Application Programming Interface*, sürüm 5.2, 2021. (`declare reduction`, `taskloop`, `simd`)

> Not: Künyeler rapora konmadan önce DOI üzerinden doğrulanmalıdır.


## Lisans

Kaynak kod (`kod/`, `ortak/`, `sekil/*.py`) [MIT Lisansı](LICENSE) ile, ödev metni ve şekiller [CC BY 4.0](LICENSE-CC-BY-4.0.md) ile lisanslanmıştır. TESS verisinin kendisi bu lisansların kapsamında değildir; veri kullanımında [`VERI_KAYNAGI.md`](VERI_KAYNAGI.md) içindeki atıflar yapılmalıdır.

Hazırlayan: İsmail Hakkı Turan, Ondokuz Mayıs Üniversitesi Bilgisayar Mühendisliği, 2026.


## Grup ve veri seti tahsisi

Veri setleri grup oluşma sırasına göre tahsis edilmektedir. Her grup, yalnızca kendi satırındaki dosyalarla çalışmalıdır (dosyalar [Drive klasöründedir](https://drive.google.com/drive/folders/19oTgUlT5caxayz8XfvqpnCJqI2KuR_c1?usp=drive_link), bil.omu linki).

| Grup | Sözcü öğrenci no | Veri dosyaları |
|---|---|---|
| 01 | 23***490 | `grup01.lcb`, `grup01_tic.txt` |
| 02 | 22***689 | `grup02.lcb`, `grup02_tic.txt` |
| 03 | 23***491 | `grup03.lcb`, `grup03_tic.txt` |
| 04 | 22***327 | `grup04.lcb`, `grup04_tic.txt` |
| 05 | 23***021 | `grup05.lcb`, `grup05_tic.txt` |
| 06 | 23***153 | `grup06.lcb`, `grup06_tic.txt` |
| 07 | 21***612 | `grup07.lcb`, `grup07_tic.txt` |
| 08 | 23***500 | `grup08.lcb`, `grup08_tic.txt` |
| 09 | 22***010 | `grup09.lcb`, `grup09_tic.txt` |
| 10 | 23***557 | `grup10.lcb`, `grup10_tic.txt` |
| 11 | 23***543 | `grup11.lcb`, `grup11_tic.txt` |
| 12 | 24***826 | `grup12.lcb`, `grup12_tic.txt` |
| 13 | 22***355 | `grup13.lcb`, `grup13_tic.txt` |
| 14 | 23***483 | `grup14.lcb`, `grup14_tic.txt` |
| 15 | 24***135 | `grup15.lcb`, `grup15_tic.txt` |
| 16 | 21***339 | `grup16.lcb`, `grup16_tic.txt` |
| 17 | — | `grup17.lcb`, `grup17_tic.txt` |
