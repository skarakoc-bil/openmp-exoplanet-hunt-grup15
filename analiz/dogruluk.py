import csv
from pathlib import Path

kok = Path(__file__).resolve().parent.parent

with (kok / "sonuc" / "olcumler.csv").open(encoding="utf-8") as f:
    olcumler = list(csv.DictReader(f))

with (kok / "sonuc" / "D_adaylar.csv").open(encoding="utf-8") as f:
    adaylar = list(csv.DictReader(f))

dogru = sum(r["dogru"] == "1" for r in olcumler)

guclu = [
    r for r in adaylar if float(r["sde"]) >= 7
]

print("=== OLCUM DOGRULUK KONTROLU ===")
print("Toplam olcum:", len(olcumler))
print("Dogru olcum:", dogru)
print("Uyumsuz olcum:", len(olcumler) - dogru)

if olcumler:
    print(f"Referans uyumu: %{100 * dogru / len(olcumler):.2f}")

print("\n=== D ADAY ANALIZI ===")
print("Toplam yildiz kaydi:", len(adaylar))
print("SDE >= 7 aday sayisi:", len(guclu))
print("SDE < 7 aday sayisi:", len(adaylar) - len(guclu))

print("\n=== EN YUKSEK SDE DEGERLERI ===")

sirali = sorted(
    adaylar,
    key=lambda r: float(r["sde"]),
    reverse=True
)

for r in sirali[:10]:
    print(f"TIC: {r['tic']} | SDE: {r['sde']} | Periyot: {r['periyot_g']} gun")

print("\nNot: Geri bulma ve yanlis alarm oranlari icin")
print("gercek sinyal etiketlerini iceren veri dosyasi gerekir.")
