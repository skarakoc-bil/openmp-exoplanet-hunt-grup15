import csv
from pathlib import Path

kok = Path(__file__).resolve().parent.parent
dosya = kok / "sonuc" / "olcumler.csv"

with dosya.open(encoding="utf-8") as f:
    veriler = list(csv.DictReader(f))

girdiler = ["G1-ffi.lcb", "G2-karisik.lcb", "G3-uzun.lcb"]

for girdi in girdiler:
    satirlar = [
        r for r in veriler
        if r["girdi"] == girdi and r["dogru"] == "1"
    ]

    seri = [
        float(r["sure_s"]) for r in satirlar
        if r["yontem"] == "seri" and r["p"] == "1"
    ]

    if not seri:
        continue

    t_seri = seri[0]

    paralel = [
        r for r in satirlar if r["p"] == "8"
    ]

    paralel.sort(key=lambda r: float(r["sure_s"]))

    print("\nVERI KUMESI:", girdi)
    print(f"Seri sure: {t_seri:.3f} saniye")
    print("-" * 78)
    print(f"{'Yontem':25} {'Sure(s)':>9} {'Hizlanma':>10} {'Verim':>9} {'Places/Bind':>18}")

    for r in paralel:
        sure = float(r["sure_s"])
        hizlanma = t_seri / sure
        verim = hizlanma / int(r["p"])
        ayar = r["places"] + "/" + r["bind"]

        print(f"{r['yontem']:25} {sure:9.3f} {hizlanma:9.2f}x {verim:8.1%} {ayar:>18}")
