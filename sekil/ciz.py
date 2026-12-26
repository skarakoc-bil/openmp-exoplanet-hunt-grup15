"""ciz.py — Ötegezegen avı ödevinin şekilleri (uretim/sekil.py ile, gri tonlu).

Çalıştırma (depo kökünden):
    python3 kolektif/otegezegen_avi/sekil/ciz.py
Çıktı: bu klasörde otegezegen_1.{svg,png} ve otegezegen_2.{svg,png}
"""
import os, sys, math
BURA = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(BURA, "..", "..", "..", "uretim"))
from sekil import Fig, PAL
import cairosvg


def kaydet(f, ad):
    s = f.svg()
    open(os.path.join(BURA, ad + ".svg"), "w", encoding="utf-8").write(s)
    cairosvg.svg2png(bytestring=s.encode("utf-8"), write_to=os.path.join(BURA, ad + ".png"), scale=2)


TF = ["g1", "g2", "g3", "g4"]

# ===================================================================== Şekil 1
f = Fig(900, 420)
PW = 290

# (a) BLS: katlama + kutu araması --------------------------------------
x0 = 15
f.panel(x0, 18, "a"); f.text(x0 + 30, 18, "BLS: katlama ve kutu araması", weight="bold", anchor="start")
# ışık eğrisi
f.text(x0 + 5, 46, "detrend edilmiş ışık eğrisi x(t)", size=10, anchor="start")
X0, X1, Y = x0 + 10, x0 + 270, 72
d = f"M{X0},{Y}"
gecis = [X0 + 40, X0 + 120, X0 + 200]
xx = X0
import random
random.seed(3)
while xx < X1:
    yy = Y + random.uniform(-2.5, 2.5)
    if any(abs(xx - g) < 7 for g in gecis):
        yy = Y + 11 + random.uniform(-1.5, 1.5)
    d += f" L{xx:.1f},{yy:.1f}"
    xx += 2.5
f.path(d, sw=0.8)
for g in gecis:
    f.line(g, 90, g, 96, sw=0.8)
f.text(X0 + 80, 104, "P", size=10, italic=True)
f.arrow(X0 + 44, 100, X0 + 116, 100, sw=0.7)
f.arrow(X0 + 116, 100, X0 + 44, 100, sw=0.7)
f.arrow(x0 + 140, 112, x0 + 140, 134, sw=0.9)
f.text(x0 + 150, 123, "P ile katla: faz = (t / P) mod 1", size=10, anchor="start")
# faz kutuları
nb = 14
fills = ["w"] * nb
hat = [False] * nb
for b in (6, 7, 8):
    fills[b] = "g2"; hat[b] = True
f.array(x0 + 15, 140, [""] * nb, cw=18, ch=24, fills=fills, hatches=hat)
f.text(x0 + 15 + 7 * 18 + 9, 176, "j … j+k−1", size=10, mono=True)
f.text(x0 + 140, 192, "kutular: S[b] = Σx, C[b] = nokta sayısı", size=10)
f.code(x0 + 10, 206, ["s = S[j..j+k)   r = C[j..j+k)",
                      "SR²(P) = max  s² / (r (N − r))",
                      "         j,k   (s < 0)"], size=10, w=270)
# spektrum
SX, SY = x0 + 15, 330
f.line(SX, SY, SX + 255, SY, sw=0.8)
f.line(SX, SY, SX, SY - 50, sw=0.8)
d = f"M{SX},{SY - 10}"
random.seed(5)
for i in range(1, 86):
    xx = SX + i * 3
    yy = SY - 10 - random.uniform(0, 9) - i * 0.06
    if i == 47:
        yy = SY - 46
    d += f" L{xx:.1f},{yy:.1f}"
f.path(d, sw=0.8)
f.text(SX + 141 + 16, SY - 46, "argmax → aday", size=10, anchor="start")
f.text(SX + 128, SY + 10, "periyot ızgarası (geometrik)", size=10)
f.text(SX - 4, SY - 56, "SR(P)", size=10, anchor="start")
f.text(x0 + 140, 375, "Her periyot bağımsız: katla, önek topla,\n(j, k) üzerinde tara. SDE = (SR_max − ort) / std.", size=10)

# (b) paralellik düzeyleri -------------------------------------------
x0 = 15 + PW + 10
f.panel(x0, 18, "b"); f.text(x0 + 30, 18, "Paralellik düzeyleri", weight="bold", anchor="start")
# dış: yıldızlar
f.rect(x0 + 5, 40, 280, 70, fill="g0", sw=0.8)
f.text(x0 + 13, 52, "dış: yıldızlar", size=10, anchor="start", weight="bold")
gen = [70, 22, 40, 14, 18, 52, 30]
xx = x0 + 15
for i, w in enumerate(gen):
    f.box(xx, 64, w * 0.9, 22, "", fill=TF[i % 4])
    xx += w * 0.9 + 4
f.text(x0 + 145, 99, "farklı uzunluk → schedule(dynamic), LPT sırası", size=10)
# iç: periyotlar
f.rect(x0 + 5, 125, 280, 70, fill="g0", sw=0.8)
f.text(x0 + 13, 137, "iç: bir yıldızın periyot ızgarası", size=10, anchor="start", weight="bold")
for i in range(12):
    f.box(x0 + 15 + i * 22, 149, 20, 22, "", fill=TF[i // 3])
f.text(x0 + 145, 184, "parallel for / taskloop, thread-özel S, C", size=10)
# simd
f.rect(x0 + 5, 210, 280, 70, fill="g0", sw=0.8)
f.text(x0 + 13, 222, "en iç: noktalar ve kutular", size=10, anchor="start", weight="bold")
f.array(x0 + 15, 234, [""] * 8, cw=16, ch=22, fills=["g2"] * 8)
f.rect(x0 + 13, 232, 132, 26, fill="none", dash="3,3", sw=0.8)
f.text(x0 + 155, 245, "omp simd: faz → kutu", size=10, anchor="start")
f.text(x0 + 145, 269, "saçılımlı toplama ayrı döngüde", size=10)
f.arrow(x0 + 145, 110, x0 + 145, 125, sw=0.8)
f.arrow(x0 + 145, 195, x0 + 145, 210, sw=0.8)
f.code(x0 + 10, 295, ["argmax SR  → reduction / declare reduction",
                      "Σ SR, Σ SR² → reduction(+:...)  (SDE)"], size=10, w=275)
f.text(x0 + 145, 375, "İç içe paralellik ya da task + taskloop:\nbüyük yıldızın periyotlarını boştaki thread alır.", size=10)

# (c) yük dengesi ----------------------------------------------------
x0 = 15 + 2 * (PW + 10)
f.panel(x0, 18, "c"); f.text(x0 + 30, 18, "Yük dengesi (4 thread)", weight="bold", anchor="start")
LX, LW, LH = x0 + 40, 235, 16
f.text(x0 + 5, 48, "schedule(static), yalnız dış döngü", size=10, anchor="start", italic=True)
segs_s = [[(0, 0.95, "g4", "")], [(0, 0.22, "g1", ""), (0.22, 0.34, "g1", "")],
          [(0, 0.15, "g2", ""), (0.15, 0.40, "g2", "")], [(0, 0.18, "g3", "")]]
for t in range(4):
    f.thread_lane(LX, 60 + t * 20, LW, LH, f"T{t}", segs_s[t], size=10)
f.text(x0 + 5, 160, "dynamic + LPT, yalnız dış döngü", size=10, anchor="start", italic=True)
segs_d = [[(0, 0.95, "g4", "")], [(0, 0.25, "g1", ""), (0.25, 0.43, "g1", "")],
          [(0, 0.22, "g2", ""), (0.22, 0.40, "g2", "")], [(0, 0.15, "g3", ""), (0.15, 0.30, "g3", "")]]
for t in range(4):
    f.thread_lane(LX, 172 + t * 20, LW, LH, f"T{t}", segs_d[t], size=10)
f.text(x0 + 5, 272, "task + taskloop (periyot blokları)", size=10, anchor="start", italic=True)
segs_g = [[(0, 0.47, "g4", "")], [(0, 0.12, "g1", ""), (0.12, 0.47, "g4", "")],
          [(0, 0.14, "g2", ""), (0.14, 0.46, "g4", "")], [(0, 0.10, "g3", ""), (0.10, 0.48, "g4", "")]]
for t in range(4):
    f.thread_lane(LX, 284 + t * 20, LW, LH, f"T{t}", segs_g[t], size=10)
f.line(LX + 0.95 * LW, 56, LX + 0.95 * LW, 140, sw=0.8, dash="3,2")
f.line(LX + 0.48 * LW, 280, LX + 0.48 * LW, 364, sw=0.8, dash="3,2")
f.text(x0 + 145, 395, "Koyu blok: uzun yıldız (3 sektör, 2 dk).\nYalnız dış döngü onun süresinin altına inemez.", size=10)

f.line(15 + PW + 5, 40, 15 + PW + 5, 410, sw=0.5, dash="2,3")
f.line(15 + 2 * PW + 15, 40, 15 + 2 * PW + 15, 410, sw=0.5, dash="2,3")
kaydet(f, "otegezegen_1")

# ===================================================================== Şekil 2
f = Fig(900, 300)
f.text(15, 18, "Sınıf ölçeğinde veri akışı ve ortak ürün", weight="bold", anchor="start")
f.box(15, 70, 115, 46, "TIC listesi\n(sektör s, SPOC)", fill="g0", size=11)
f.text(72, 132, "dilim: sıra mod 17", size=10)
gruplar = ["grup 01", "grup 02", None, "grup 17"]
for i, g in enumerate(gruplar):
    y = 36 + i * 34
    if g is None:
        for k in range(3):
            f.circle(215, y + 5 + k * 8, 1.6, fill="k", sw=0.5)
            f.circle(365, y + 5 + k * 8, 1.6, fill="k", sw=0.5)
            f.circle(515, y + 5 + k * 8, 1.6, fill="k", sw=0.5)
        continue
    f.arrow(130, 93, 170, y + 13, sw=0.7)
    f.box(170, y, 90, 26, g, fill=TF[i % 4] if i < 3 else "g3", size=11)
    f.arrow(260, y + 13, 290, y + 13, sw=0.8)
    f.box(290, y, 150, 26, "indir → .lcb → BLS (OpenMP)", fill="w", size=10)
    f.arrow(440, y + 13, 470, y + 13, sw=0.8)
    f.box(470, y, 90, 26, "adaylar.csv", fill="g0", size=10, mono=True)
    f.arrow(560, y + 13, 588, 100, sw=0.7)
f.box(590, 80, 150, 40, "katalog_birlestir.py", fill="g1", size=10, mono=True)
f.box(600, 145, 130, 30, "TOI listesi (ExoFOP)", fill="w", size=10)
f.arrow(665, 145, 665, 122, sw=0.8)
f.line(740, 100, 752, 100, sw=0.9)
dur = [("bilinen_toi", "w"), ("yanlis_pozitif_adayi", "g1"), ("zayif", "w"), ("incelenecek", "g3")]
f.line(752, 54, 752, 144, sw=0.9)
for i, (d, fl) in enumerate(dur):
    y = 42 + i * 30
    f.arrow(752, y + 12, 760, y + 12, sw=0.8)
    f.box(762, y, 134, 24, d, fill=fl, size=10, mono=True, dash="3,2" if d == "zayif" else None)
f.arrow(827, 156, 827, 205, sw=0.9)
f.box(752, 205, 140, 36, "inceleme formu\n(adayı bulan grup)", fill="g2", size=10)
f.arrow(752, 223, 642, 223, sw=0.9)
f.box(480, 205, 160, 36, "öğretim üyesi onayı", fill="w", size=11)
f.arrow(480, 223, 382, 223, sw=0.9)
f.box(200, 205, 180, 36, "ExoFOP CTOI / Planet Hunters\nbildirimi (gerekirse)", fill="g0", size=10)
f.text(450, 275, "Bayraklar: tek_cift, ikincil, derin (örten çift); ortak_periyot, yorunge (sistematik).", size=10)
kaydet(f, "otegezegen_2")
print("tamam")
