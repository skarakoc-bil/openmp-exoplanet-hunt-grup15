#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

export OMP_PLACES="${OMP_PLACES:-cores}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"
export BENCH_CSV="${BENCH_CSV:-../sonuc/olcumler.csv}"
mkdir -p "$(dirname "$BENCH_CSV")"

# Fiziksel cekirdek (P_fiz) ve mantiksal islemci (P_mant) tespiti
P_MANT="$(nproc)"
if command -v lscpu >/dev/null 2>&1; then
    P_FIZ="$(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l)"
    [[ "${P_FIZ:-0}" -ge 1 ]] || P_FIZ="$P_MANT"
else
    P_FIZ="$P_MANT"
fi

# Thread listesi: 1, 2, 4, 8, 16, ..., P_fiz, P_mant
P_LIST=()
val=1
while (( val < P_FIZ )); do
    P_LIST+=("$val")
    val=$((val * 2))
done
P_LIST+=("$P_FIZ")
if (( P_MANT != P_FIZ )); then
    P_LIST+=("$P_MANT")
fi
readarray -t P_LIST < <(printf "%s\n" "${P_LIST[@]}" | sort -nu)

echo "=== Ortam: P_fiz=${P_FIZ}, P_mant=${P_MANT}, p={${P_LIST[*]}}, PLACES=${OMP_PLACES}, BIND=${OMP_PROC_BIND} ==="
echo "=== Cikti: ${BENCH_CSV} ==="

# Sentetik veriler eksikse uret
for f in G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb; do
    [[ -f "$f" ]] || make "$f"
done

# Derleyiciler (GCC ve kuruluysa Clang)
COMPILERS=()
command -v gcc   >/dev/null 2>&1 && COMPILERS+=(gcc)
command -v clang >/dev/null 2>&1 && COMPILERS+=(clang)

for CC_BIN in "${COMPILERS[@]}"; do
    echo ""
    echo ">>> Derleyici: ${CC_BIN} ($($CC_BIN --version | head -n 1))"
    make clean
    make CC="$CC_BIN" all stratejiler

    # Tablo 6 (+simd izolasyonu) icin SIMD kapali Z4 ikilisi
    "$CC_BIN" -O3 -march=native -fopenmp -I../ortak \
        -DSTRATEJI=6 -DCHUNK=128 -DUSE_LPT=1 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=1 \
        -DYONTEM_ADI=\"taskloop_nosimd\" bls_paralel.c -o bls_z4_nosimd -lm

    # Seri referans CSV'leri eksikse uret
    for g in G1-ffi G2-karisik G3-uzun; do
        [[ -f "${g}_seri.csv" ]] || OMP_NUM_THREADS=1 ./bls_seri -i "${g}.lcb" -o "${g}_seri.csv"
    done

    # Seri referans olcumu (OMP_NUM_THREADS=1)
    for g in G1-ffi G2-karisik G3-uzun; do
        OMP_NUM_THREADS=1 ./bls_seri -i "${g}.lcb" -o "/tmp/${g}_seri_olc.csv" --olc --ref "${g}_seri.csv" \
            || echo "UYARI: ${CC_BIN} seri ${g} dogru=0" >&2
    done

    # Tablo 2 & 3: tum p degerleri icin ana stratejiler
    for bin in bls_dis_static bls_dis_dinamik bls_ic_periyot bls_z4_taskloop; do
        for g in G1-ffi G2-karisik G3-uzun; do
            for p in "${P_LIST[@]}"; do
                OMP_NUM_THREADS="$p" ./"$bin" -i "${g}.lcb" -o "/tmp/${bin}_${g}_p${p}.csv" \
                    --olc --ref "${g}_seri.csv" \
                    || echo "UYARI: ${CC_BIN} ${bin} ${g} p=${p} dogru=0" >&2
            done
        done
    done

    # Tablo 5: G3 ic + paralel detrend (Karp-Flatt: 2, 4, 8, P_fiz)
    readarray -t KF_LIST < <(printf "%s\n" 2 4 8 "$P_FIZ" | sort -nu)
    for p in "${KF_LIST[@]}"; do
        (( p <= P_FIZ )) || continue
        OMP_NUM_THREADS="$p" ./bls_ic_detrend -i G3-uzun.lcb -o "/tmp/ic_detrend_G3_p${p}.csv" \
            --olc --ref G3-uzun_seri.csv \
            || echo "UYARI: ${CC_BIN} bls_ic_detrend G3-uzun p=${p} dogru=0" >&2
    done

    # Tablo 6: p = P_fiz ek strateji karsilastirmasi
    for bin in bls_dis_guided bls_dis_lpt bls_ic_ice bls_z4_nosimd; do
        for g in G1-ffi G2-karisik G3-uzun; do
            OMP_NUM_THREADS="$P_FIZ" ./"$bin" -i "${g}.lcb" -o "/tmp/${bin}_${g}_pfiz.csv" \
                --olc --ref "${g}_seri.csv" \
                || echo "UYARI: ${CC_BIN} ${bin} ${g} p=${P_FIZ} dogru=0" >&2
        done
    done

    # I5 Donanim topolojisi ekseni (G2-karisik uzerinde PLACES/BIND karsilastirmasi)
    for pl in cores threads; do
        for bd in close spread; do
            [[ "$pl" == "$OMP_PLACES" && "$bd" == "$OMP_PROC_BIND" ]] && continue
            OMP_PLACES="$pl" OMP_PROC_BIND="$bd" OMP_NUM_THREADS="$P_FIZ" \
                ./bls_z4_taskloop -i G2-karisik.lcb -o "/tmp/topo_${pl}_${bd}.csv" \
                --olc --ref G2-karisik_seri.csv \
                || echo "UYARI: ${CC_BIN} topo ${pl}/${bd} dogru=0" >&2
        done
    done

    rm -f bls_z4_nosimd /tmp/*_seri_olc.csv /tmp/bls_*_p*.csv /tmp/ic_detrend_*.csv /tmp/topo_*.csv
done

# Varsayilan GCC ikilisini tekrar birak
command -v gcc >/dev/null 2>&1 && make clean && make CC=gcc all

echo ""
echo "=== Ozet Tablo ==="
python3 degerlendir.py --olcum "$BENCH_CSV"
