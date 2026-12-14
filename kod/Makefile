# Ötegezegen avı: seri referans BLS ve paralel stratejiler.
# Ortak ölçüm düzeneği ortak/bench.h (değiştirmeden) kullanılır.
CC      ?= gcc
CFLAGS  ?= -O3 -march=native -fopenmp -Wall -Wextra
BENCH   := ../ortak
PY      ?= python3

all: bls_seri bls_paralel

bls_seri: bls_seri.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -o $@ $< -lm

bls_paralel: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DYONTEM_ADI=\"taskloop_z4\" -o $@ $< -lm

# Tablo 2, Tablo 5 ve Tablo 6 ölçümleri için tüm strateji ikilileri
STRATEJI_BINS := bls_dis_static bls_dis_dinamik bls_dis_guided bls_dis_lpt \
                 bls_ic_periyot bls_ic_detrend bls_ic_ice bls_z4_taskloop

stratejiler: $(STRATEJI_BINS)

bls_dis_static: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=1 -DUSE_LPT=0 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=0 -DYONTEM_ADI=\"dis_static\" -o $@ $< -lm

bls_dis_dinamik: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=2 -DUSE_LPT=0 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=0 -DYONTEM_ADI=\"dis_dinamik\" -o $@ $< -lm

bls_dis_guided: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=3 -DUSE_LPT=0 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=0 -DYONTEM_ADI=\"dis_guided\" -o $@ $< -lm

bls_dis_lpt: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=2 -DUSE_LPT=1 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=0 -DYONTEM_ADI=\"dis_lpt\" -o $@ $< -lm

bls_ic_periyot: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=4 -DCHUNK=64 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=0 -DYONTEM_ADI=\"ic_periyot\" -o $@ $< -lm

bls_ic_detrend: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=4 -DCHUNK=64 -DUSE_SIMD=0 -DUSE_PARALEL_DETREND=1 -DYONTEM_ADI=\"ic_detrend\" -o $@ $< -lm

bls_ic_ice: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=5 -DCHUNK=64 -DUSE_LPT=1 -DUSE_SIMD=1 -DUSE_PARALEL_DETREND=1 -DYONTEM_ADI=\"ic_ice_z4\" -o $@ $< -lm

bls_z4_taskloop: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DSTRATEJI=6 -DCHUNK=128 -DUSE_LPT=1 -DUSE_SIMD=1 -DUSE_PARALEL_DETREND=1 -DYONTEM_ADI=\"taskloop_z4\" -o $@ $< -lm

# ---------------------------------------------------------------- sentetik girdiler
veri: kucuk.lcb G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb D-dogrulama.lcb

kucuk.lcb:
	$(PY) sentetik_uret.py --yildiz 6 --tohum 7 --kadans 10 -o $@ --gercek kucuk_gercek.csv
G1-ffi.lcb:
	$(PY) sentetik_uret.py --yildiz 64 --tohum 11 --kadans 30 --sektor 1 -o $@ --gercek G1-ffi_gercek.csv
G2-karisik.lcb:
	$(PY) sentetik_uret.py --yildiz 8 --tohum 3 -o $@ --gercek G2-karisik_gercek.csv
G3-uzun.lcb:
	$(PY) sentetik_uret.py --yildiz 1 --tohum 5 --kadans 2 --sektor 3 -o $@ --gercek G3-uzun_gercek.csv
D-dogrulama.lcb:
	$(PY) sentetik_uret.py --yildiz 240 --tohum 2026 -o $@ --gercek D-dogrulama_gercek.csv --toi D-dogrulama_toi.csv

# ---------------------------------------------------------------- seri referans çıktıları
ref: bls_seri G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb
	./bls_seri -i G1-ffi.lcb -o G1-ffi_seri.csv
	./bls_seri -i G2-karisik.lcb -o G2-karisik_seri.csv
	./bls_seri -i G3-uzun.lcb -o G3-uzun_seri.csv

dogrula: bls_seri kucuk.lcb
	./bls_seri -i kucuk.lcb -o kucuk_seri.csv
	$(PY) degerlendir.py --aday kucuk_seri.csv --gercek kucuk_gercek.csv

clean:
	rm -f bls_seri bls_paralel $(STRATEJI_BINS) *.o

temizle: clean
	rm -f *.lcb *_gercek.csv *_toi.csv *_seri.csv

.PHONY: all veri ref dogrula clean temizle
